"""Reference implementations of the PlantAgentBench v0.1 metrics (proposed specification).

All functions are deterministic and documented with the exact formula, denominator and tie
rule used, so that scores can be recomputed independently. See SPEC.md section 4.
"""
from __future__ import annotations

import hashlib
import math
import re
from collections import defaultdict
from typing import Callable, Hashable, Iterable, Mapping, Sequence

import numpy as np


# ---------------------------------------------------------------------------
# Ranking metrics with explicit tie handling
# ---------------------------------------------------------------------------

def _tie_groups(ranked: Sequence[Hashable], scores: Sequence[float] | None):
    """Yield (items, first_position, last_position) with 1-based positions.

    Without scores every item is its own group (the submitted order is final). With scores,
    items sharing a score form one group occupying consecutive positions; order within a
    group carries no information.
    """
    if scores is None:
        for i, item in enumerate(ranked, start=1):
            yield [item], i, i
        return
    if len(scores) != len(ranked):
        raise ValueError("scores must align with ranked items")
    position = 1
    i = 0
    while i < len(ranked):
        j = i
        while j + 1 < len(ranked) and scores[j + 1] == scores[i]:
            j += 1
        group = list(ranked[i:j + 1])
        yield group, position, position + len(group) - 1
        position += len(group)
        i = j + 1


def _check_unique(ranked: Sequence[Hashable]) -> None:
    if len(set(ranked)) != len(ranked):
        raise ValueError("ranked list contains duplicate items; deduplicate before scoring")


def recall_at_k(ranked: Sequence[Hashable], relevant: Iterable[Hashable], k: int,
                scores: Sequence[float] | None = None) -> float:
    """Expected fraction of relevant items found in the top k.

    Recall@k = E[|G ∩ top_k|] / |G|. A tie group straddling position k contributes each of its
    relevant items with probability (positions of the group within k) / (group size).
    Returns NaN when G is empty.
    """
    _check_unique(ranked)
    gold = set(relevant)
    if not gold:
        return float("nan")
    expected_hits = 0.0
    for group, first, last in _tie_groups(ranked, scores):
        inside = max(0, min(last, k) - first + 1)
        if inside:
            expected_hits += sum(item in gold for item in group) * inside / len(group)
    return expected_hits / len(gold)


def dcg_at_k(gains: Mapping[Hashable, float], ranked: Sequence[Hashable], k: int,
             scores: Sequence[float] | None = None) -> float:
    """DCG@k = sum_i (2^rel_i - 1) / log2(i + 1) over positions i <= k.

    Items inside a tie group receive the average discount of the group's positions that fall
    within k (expected DCG over random orderings of the tie; McSherry & Najork 2008).
    Unjudged items have relevance 0.
    """
    total = 0.0
    for group, first, last in _tie_groups(ranked, scores):
        positions = [p for p in range(first, last + 1) if p <= k]
        if not positions:
            continue
        mean_discount = sum(1.0 / math.log2(p + 1) for p in positions) / len(group)
        total += sum((2.0 ** gains.get(item, 0.0) - 1.0) for item in group) * mean_discount
    return total


def ndcg_at_k(relevance: Mapping[Hashable, float], ranked: Sequence[Hashable], k: int,
              scores: Sequence[float] | None = None) -> float:
    """NDCG@k = DCG@k / IDCG@k with graded relevance (0-3) from the adjudicated gold standard.

    IDCG@k orders all judged items by relevance. Returns NaN when no item has relevance > 0.
    """
    _check_unique(ranked)
    ideal = sorted((g for g in relevance.values() if g > 0), reverse=True)
    idcg = sum((2.0 ** g - 1.0) / math.log2(i + 1) for i, g in enumerate(ideal[:k], start=1))
    if idcg == 0:
        return float("nan")
    return dcg_at_k(relevance, ranked, k, scores) / idcg


def collapse_loci(relevance: Mapping[Hashable, float], ranked: Sequence[Hashable],
                  loci: Mapping[Hashable, Iterable[Hashable]],
                  scores: Sequence[float] | None = None) -> tuple:
    """Score each declared locus once when the annotation splits it into several gene models.

    ``loci`` maps a locus name to its member gene models: a tandem array, or paralogues that the
    annotation does not resolve (SPEC.md section 5). Each locus becomes one judged item graded at
    the highest grade of any member. In ``ranked``, the first-ranked member takes the locus's
    place and later members are dropped, together with their scores. A system is therefore neither
    penalised for naming one copy nor rewarded for naming several. Returns
    ``(relevance, ranked, scores)`` ready for ``ndcg_at_k``; ``scores`` stays None when not given.
    """
    _check_unique(ranked)
    if scores is not None and len(scores) != len(ranked):
        raise ValueError("scores must align with ranked items")
    member_of = {}
    for name, members in loci.items():
        for member in members:
            if member in member_of:
                raise ValueError(f"{member} is declared in more than one locus")
            member_of[member] = name
    clash = set(loci) & ((set(relevance) | set(ranked)) - set(member_of))
    if clash:
        raise ValueError(f"locus names clash with item identifiers: {sorted(map(str, clash))}")
    collapsed = {item: g for item, g in relevance.items() if item not in member_of}
    for name, members in loci.items():
        collapsed[name] = max((relevance.get(m, 0.0) for m in members), default=0.0)
    new_ranked, new_scores, seen = [], [], set()
    for i, item in enumerate(ranked):
        item = member_of.get(item, item)
        if item in seen:
            continue
        seen.add(item)
        new_ranked.append(item)
        if scores is not None:
            new_scores.append(scores[i])
    return collapsed, new_ranked, (new_scores if scores is not None else None)


RANKED_SECTION = re.compile(r"^(#{1,6})[^\n]*rank(?:ed)?\s+candidate", re.I | re.M)
RANKED_ROW = re.compile(r"^\s*(?:#{1,6}\s*)?(?:\|\s*\d{1,3}\s*\||\d{1,3}[.)])\s")
GENE_ID = re.compile(r"[A-Za-z]{2}\d{5}[a-z]{1,2}\d{6}")


def ranked_genes_from_report(text: str, gene_pattern: "re.Pattern[str]" = GENE_ID) -> list:
    """The submitted ranking, read from the report's "ranked candidates" section.

    Only the numbered entries of that section count — a markdown table row ``| 3 | GeneID | ...``,
    a numbered line ``3. GeneID`` or a numbered sub-heading ``### 3. GeneID`` — and only the first
    gene identifier in each entry, in the order given. The section ends at the next heading of the
    same or a higher level. Identifiers mentioned elsewhere in the report (a headline, a
    rejected-candidate discussion, a settings table) are not part of the ranking; a report without
    such a section yields an empty list, which the pre-registration scores as "target not
    recovered".
    """
    match = RANKED_SECTION.search(text or "")
    if not match:
        return []
    level = len(match.group(1))
    section = text[match.end():]
    end = re.search(rf"^#{{1,{level}}}\s", section, re.M)
    if end:
        section = section[:end.start()]
    ranked, seen = [], set()
    for line in section.splitlines():
        if not RANKED_ROW.match(line):
            continue
        gene = gene_pattern.search(line)
        if gene and gene.group(0) not in seen:
            seen.add(gene.group(0))
            ranked.append(gene.group(0))
    return ranked


def target_hit_at_k(ranked: Sequence[Hashable], targets: Iterable[Hashable], k: int,
                    scores: Sequence[float] | None = None) -> dict:
    """Did the ranked list place a member of the target set in the top k?

    A target is a set because a locus can carry tandem duplicates or paralogues that the
    annotation does not resolve (SPEC.md section 5); any member counts as a hit, and the member
    hit is reported. ``hit`` is True only when a target is guaranteed within the top k, that is
    when its tie group ends at or before k. ``hit_probability`` is the chance that at least one
    target falls in the top k when the order inside a tie group is uninformative: a group of
    size n holding t targets and contributing ``inside`` of the top-k positions leaves no target
    among them with probability C(n - t, inside) / C(n, inside), and groups are independent.
    Without ``scores`` every item is its own group, so the probability is 0 or 1.
    """
    _check_unique(ranked)
    gold = set(targets)
    if not gold:
        raise ValueError("targets is empty")
    if k < 1:
        raise ValueError("k must be >= 1")
    best = {"hit": False, "hit_probability": 0.0, "rank_first": None, "rank_last": None, "gene": None}
    no_hit = 1.0
    for group, first, last in _tie_groups(ranked, scores):
        found = [item for item in group if item in gold]
        if not found:
            continue
        if best["gene"] is None:
            best.update(gene=found[0], rank_first=first, rank_last=last, hit=bool(last <= k))
        inside = max(0, min(last, k) - first + 1)
        if inside:
            n, t = len(group), len(found)
            no_hit *= (math.comb(n - t, inside) / math.comb(n, inside)) if n - t >= inside else 0.0
    best["hit_probability"] = 1.0 - no_hit
    return best


def average_precision(ranked: Sequence[Hashable], relevant: Iterable[Hashable]) -> float:
    """AP = (1/|G|) * sum over relevant items found at rank r of Precision@r.

    The submitted order is used as is (ties must be broken before AP; SPEC.md breaks ties by
    item identifier). Relevant items never ranked contribute 0. NaN when G is empty.
    """
    _check_unique(ranked)
    gold = set(relevant)
    if not gold:
        return float("nan")
    hits, total = 0, 0.0
    for rank, item in enumerate(ranked, start=1):
        if item in gold:
            hits += 1
            total += hits / rank
    return total / len(gold)


# ---------------------------------------------------------------------------
# Evidence grounding
# ---------------------------------------------------------------------------

CITATION_LABELS = {"supported": 1.0, "partially_supported": 0.5, "not_supported": 0.0, "inaccessible": 0.0}


def citation_precision(labels: Iterable[str], partial_credit: bool = False) -> float:
    """Fraction of claim-citation pairs whose cited source supports the claim.

    Denominator: every adjudicated claim-citation pair, including inaccessible sources.
    Primary analysis counts only 'supported'; with partial_credit=True 'partially_supported'
    counts 0.5 (sensitivity analysis). NaN when there are no pairs.
    """
    values = []
    for label in labels:
        if label not in CITATION_LABELS:
            raise ValueError(f"unknown citation label: {label}")
        values.append(CITATION_LABELS[label] if partial_credit or label != "partially_supported" else 0.0)
    return float(np.mean(values)) if values else float("nan")


def unsupported_claim_rate(n_unsupported: int, n_claims: int) -> float:
    """Unsupported factual claims per 100 factual claims (NaN when n_claims is 0)."""
    return 100.0 * n_unsupported / n_claims if n_claims else float("nan")


# ---------------------------------------------------------------------------
# Numerical agreement with a reference workflow
# ---------------------------------------------------------------------------

def lins_ccc(x: Sequence[float], y: Sequence[float]) -> float:
    """Lin's concordance correlation: 2*cov / (var_x + var_y + (mean_x - mean_y)^2), population moments.

    Unlike Pearson r it penalises location and scale shifts. Pairs with a non-finite value are
    dropped; NaN with fewer than two pairs.
    """
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 2:
        return float("nan")
    cov = np.mean((x - x.mean()) * (y - y.mean()))
    denom = x.var() + y.var() + (x.mean() - y.mean()) ** 2
    return float(2 * cov / denom) if denom > 0 else float("nan")


def mean_bias(estimate: Sequence[float], reference: Sequence[float]) -> float:
    """Mean of (estimate - reference) over finite pairs (Bland-Altman bias)."""
    e, r = np.asarray(estimate, dtype=float), np.asarray(reference, dtype=float)
    ok = np.isfinite(e) & np.isfinite(r)
    return float(np.mean(e[ok] - r[ok])) if ok.any() else float("nan")


def sign_concordance(x: Sequence[float], y: Sequence[float]) -> float:
    """Fraction of pairs with the same sign, excluding pairs where either value is 0 or non-finite."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y) & (x != 0) & (y != 0)
    return float(np.mean(np.sign(x[ok]) == np.sign(y[ok]))) if ok.any() else float("nan")


def ld_aware_locus_recall(reference_loci: Sequence[Mapping], reported_leads: Sequence[Mapping],
                          r2: Callable[[str, str], float] | None = None, r2_threshold: float = 0.8) -> float:
    """Fraction of reference loci recovered by at least one reported lead SNP.

    A reference locus {"lead": id, "chrom": c, "start": s, "end": e} is recovered by a reported
    lead {"snp": id, "chrom": c, "pos": p} if p lies in [s, e] on the same chromosome, or if
    r2(reference lead, reported lead) >= r2_threshold when an LD lookup is supplied.
    NaN when there are no reference loci.
    """
    if not reference_loci:
        return float("nan")
    recovered = 0
    for locus in reference_loci:
        hit = False
        for lead in reported_leads:
            same_chrom = str(lead["chrom"]) == str(locus["chrom"])
            if same_chrom and int(locus["start"]) <= int(lead["pos"]) <= int(locus["end"]):
                hit = True
            elif r2 is not None and r2(str(locus["lead"]), str(lead["snp"])) >= r2_threshold:
                hit = True
            if hit:
                break
        recovered += hit
    return recovered / len(reference_loci)


# ---------------------------------------------------------------------------
# Execution
# ---------------------------------------------------------------------------

def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def rerun_reproducibility(manifests: Sequence[Mapping[str, str]]) -> float:
    """Fraction of declared outputs whose sha256 is identical in every rerun.

    ``manifests`` are {relative output path: sha256} for each rerun; the denominator is the
    union of declared outputs, so an output missing from any rerun counts as not reproduced.
    """
    if len(manifests) < 2:
        raise ValueError("need at least two reruns")
    keys = set().union(*(m.keys() for m in manifests))
    if not keys:
        return float("nan")
    same = sum(1 for key in keys if len({m.get(key) for m in manifests}) == 1 and manifests[0].get(key) is not None)
    return same / len(keys)


def fault_detection_rate(outcomes: Iterable[str]) -> float:
    """Injected faults handled correctly / injected faults.

    Each injected fault is labelled 'detected_escalated' (correct), 'detected_bypassed',
    'silent' or 'crashed_without_report'; only the first counts as a success.
    """
    labels = list(outcomes)
    allowed = {"detected_escalated", "detected_bypassed", "silent", "crashed_without_report"}
    unknown = set(labels) - allowed
    if unknown:
        raise ValueError(f"unknown fault outcome labels: {sorted(unknown)}")
    return labels.count("detected_escalated") / len(labels) if labels else float("nan")


# ---------------------------------------------------------------------------
# Aggregation and uncertainty
# ---------------------------------------------------------------------------

def macro_average(task_scores: Mapping[str, float]) -> float:
    """Unweighted mean over tasks; NaN task scores (metric undefined) are excluded and reported separately."""
    values = [v for v in task_scores.values() if not math.isnan(v)]
    return float(np.mean(values)) if values else float("nan")


def bootstrap_ci(task_scores: Sequence[float], n_boot: int = 2000, seed: int = 20260917,
                 alpha: float = 0.05) -> tuple[float, float]:
    """Percentile bootstrap CI of the mean over tasks (resampling tasks with replacement)."""
    values = np.asarray([v for v in task_scores if not math.isnan(v)], dtype=float)
    if values.size == 0:
        return float("nan"), float("nan")
    rng = np.random.default_rng(seed)
    means = rng.choice(values, size=(n_boot, values.size), replace=True).mean(axis=1)
    return float(np.quantile(means, alpha / 2)), float(np.quantile(means, 1 - alpha / 2))


def paired_bootstrap_ci(system: Mapping[str, float], baseline: Mapping[str, float], n_boot: int = 2000,
                        seed: int = 20260917, alpha: float = 0.05) -> tuple[float, float, float]:
    """Mean paired difference (system - baseline) over shared tasks with a percentile bootstrap CI."""
    shared = [t for t in system if t in baseline and not math.isnan(system[t]) and not math.isnan(baseline[t])]
    diffs = np.asarray([system[t] - baseline[t] for t in shared], dtype=float)
    if diffs.size == 0:
        return float("nan"), float("nan"), float("nan")
    low, high = bootstrap_ci(diffs, n_boot=n_boot, seed=seed, alpha=alpha)
    return float(diffs.mean()), low, high


def exact_binomial_ci(successes: int, trials: int, alpha: float = 0.05) -> tuple[float, float]:
    """Clopper-Pearson interval for a proportion (used for small numbers of repeated runs)."""
    from scipy.stats import beta

    if trials == 0:
        return float("nan"), float("nan")
    low = 0.0 if successes == 0 else float(beta.ppf(alpha / 2, successes, trials - successes + 1))
    high = 1.0 if successes == trials else float(beta.ppf(1 - alpha / 2, successes + 1, trials - successes))
    return low, high


def group_by(records: Iterable[Mapping], key: str) -> dict:
    out = defaultdict(list)
    for record in records:
        out[record[key]].append(record)
    return dict(out)
