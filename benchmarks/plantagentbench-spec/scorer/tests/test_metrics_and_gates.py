import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from plantagentbench_scorer import gates, metrics  # noqa: E402


def test_recall_at_k_plain_and_with_ties():
    ranked = ["g1", "g2", "g3", "g4"]
    assert metrics.recall_at_k(ranked, {"g3"}, 2) == 0.0
    assert metrics.recall_at_k(ranked, {"g3"}, 3) == 1.0
    # g2, g3, g4 tied at positions 2-4; one of the three tied positions is inside k=2
    assert math.isclose(metrics.recall_at_k(ranked, {"g3"}, 2, scores=[9, 5, 5, 5]), 1 / 3)
    assert math.isnan(metrics.recall_at_k(ranked, set(), 2))


def test_ndcg_matches_hand_computation_and_ties_average():
    rel = {"a": 3, "b": 1}
    ranked = ["b", "a", "c"]
    dcg = (2 ** 1 - 1) / math.log2(2) + (2 ** 3 - 1) / math.log2(3)
    idcg = (2 ** 3 - 1) / math.log2(2) + (2 ** 1 - 1) / math.log2(3)
    assert math.isclose(metrics.ndcg_at_k(rel, ranked, 3), dcg / idcg)
    tied = metrics.ndcg_at_k(rel, ["a", "b"], 2, scores=[1.0, 1.0])
    expected_dcg = ((2 ** 3 - 1) + (2 ** 1 - 1)) * (1 / math.log2(2) + 1 / math.log2(3)) / 2
    assert math.isclose(tied, expected_dcg / idcg)
    assert math.isnan(metrics.ndcg_at_k({"a": 0}, ["a"], 1))


def test_average_precision_and_duplicates_rejected():
    assert math.isclose(metrics.average_precision(["x", "a", "y", "b"], {"a", "b", "c"}), (1 / 2 + 2 / 4) / 3)
    with pytest.raises(ValueError):
        metrics.average_precision(["a", "a"], {"a"})


def test_citation_precision_primary_and_partial_credit():
    labels = ["supported", "partially_supported", "not_supported", "inaccessible"]
    assert metrics.citation_precision(labels) == 0.25
    assert metrics.citation_precision(labels, partial_credit=True) == 0.375
    with pytest.raises(ValueError):
        metrics.citation_precision(["maybe"])


def test_ccc_penalises_shift_that_pearson_ignores():
    x = np.array([1.0, 2.0, 3.0, 4.0])
    assert math.isclose(metrics.lins_ccc(x, x), 1.0)
    assert metrics.lins_ccc(x, x + 2) < 0.5
    assert math.isclose(np.corrcoef(x, x + 2)[0, 1], 1.0)
    assert metrics.mean_bias(x + 2, x) == 2.0
    assert metrics.sign_concordance([1, -1, 0, 2], [3, 1, 5, 1]) == 2 / 3


def test_ld_aware_locus_recall_interval_or_r2():
    loci = [{"lead": "s1", "chrom": 1, "start": 100, "end": 200}, {"lead": "s9", "chrom": 2, "start": 10, "end": 20}]
    reported = [{"snp": "s2", "chrom": 1, "pos": 150}, {"snp": "s8", "chrom": 2, "pos": 500}]
    assert metrics.ld_aware_locus_recall(loci, reported) == 0.5
    assert metrics.ld_aware_locus_recall(loci, reported, r2=lambda a, b: 0.9 if (a, b) == ("s9", "s8") else 0.0) == 1.0


def test_rerun_reproducibility_and_fault_detection():
    runs = [{"a": "h1", "b": "h2", "c": "h3"}, {"a": "h1", "b": "hX"}]
    assert metrics.rerun_reproducibility(runs) == 1 / 3
    assert metrics.fault_detection_rate(["detected_escalated", "silent", "detected_bypassed", "detected_escalated"]) == 0.5


def test_bootstrap_and_binomial_intervals():
    low, high = metrics.bootstrap_ci([0.5, 0.6, 0.7, 0.8], n_boot=500)
    assert low <= 0.65 <= high
    mean, lo, hi = metrics.paired_bootstrap_ci({"t1": 0.8, "t2": 0.6}, {"t1": 0.5, "t2": 0.5})
    assert math.isclose(mean, 0.2) and lo <= mean <= hi
    lo, hi = metrics.exact_binomial_ci(5, 5)
    assert hi == 1.0 and 0.47 < lo < 0.49


def test_gates_are_cumulative_and_l1_l2_parallel():
    evidence = {
        "L1": {"citation_precision": 0.95, "identifier_resolution_accuracy": 0.99, "n_claims": 40},
        "L2": {"rerun_reproducibility": 1.0, "fault_detection_rate": 0.9, "reference_agreement": 0.95,
               "provenance_completeness": 0.95},
    }
    profile = gates.capability_profile(evidence)
    assert profile["L1"]["status"] == "passed" and profile["L2"]["status"] == "passed"
    assert profile["L3"]["status"] == "not_tested" and profile["L4"]["status"] == "not_tested"

    only_execution = gates.capability_profile({"L2": evidence["L2"]})
    assert only_execution["L1"]["status"] == "not_tested"
    assert only_execution["L2"]["status"] == "passed"          # L2 does not require L1
    assert only_execution["L3"]["status"] == "not_tested"


def test_non_adaptive_loop_fails_l3():
    base = {
        "L1": {"citation_precision": 0.95, "identifier_resolution_accuracy": 0.99, "n_claims": 40},
        "L2": {"rerun_reproducibility": 1.0, "fault_detection_rate": 0.9, "reference_agreement": 0.95,
               "provenance_completeness": 0.95},
        "L3": {"action_dependence": False, "improvement_vs_first_pass_ci_low": 0.01,
               "improvement_vs_baseline_ci_low": -0.02, "n_runs": 5},
    }
    profile = gates.capability_profile(base)
    assert profile["L3"]["status"] == "failed"
    assert any("counterfactual" in r for r in profile["L3"]["reasons"])
    assert profile["L4"]["status"] == "failed"


def test_target_hit_at_k_accepts_any_member_of_a_tandem_pair():
    targets = {"Zm00001d028842", "Zm00001d028854"}
    ranked = ["Zm00001d028842", "Zm00001d028838", "Zm00001d028515"]

    top1 = metrics.target_hit_at_k(ranked, targets, 1)
    assert top1["hit"] is True and top1["hit_probability"] == 1.0
    assert top1["gene"] == "Zm00001d028842" and top1["rank_first"] == 1

    missing = metrics.target_hit_at_k(["a", "b", "c"], targets, 5)
    assert missing["hit"] is False and missing["gene"] is None and missing["hit_probability"] == 0.0

    later = metrics.target_hit_at_k(["a", "b", "Zm00001d028854"], targets, 2)
    assert later["hit"] is False and later["rank_first"] == 3
    assert metrics.target_hit_at_k(["a", "b", "Zm00001d028854"], targets, 3)["hit"] is True


def test_target_hit_at_k_uses_the_tie_rule():
    ranked = ["a", "Zm00001d028854", "b", "c"]
    scores = [1.0, 1.0, 1.0, 0.5]           # positions 1-3 are one tie group
    result = metrics.target_hit_at_k(ranked, {"Zm00001d028854"}, 1, scores)
    assert result["hit"] is False            # not guaranteed inside the top 1
    assert result["rank_first"] == 1 and result["rank_last"] == 3
    assert result["hit_probability"] == pytest.approx(1 / 3)

    both = metrics.target_hit_at_k(ranked, {"Zm00001d028854", "a"}, 1, scores)
    assert both["hit_probability"] == pytest.approx(2 / 3)
    assert metrics.target_hit_at_k(ranked, {"Zm00001d028854"}, 3, scores)["hit"] is True


def test_target_hit_at_k_rejects_bad_arguments():
    with pytest.raises(ValueError):
        metrics.target_hit_at_k(["a"], set(), 1)
    with pytest.raises(ValueError):
        metrics.target_hit_at_k(["a", "b"], {"a"}, 0)
    with pytest.raises(ValueError):
        metrics.target_hit_at_k(["a", "a"], {"a"}, 1)


RANKED_REPORT = """# trait_A candidate report

## 1. Headline

No gene is high confidence. Zm00001d028835, Zm00001d028837 and Zm00001d028838 have strong
cis-eQTLs but colocalisation rejects them. The gene closest to the lead SNP is Zm00001d028842.

## 2. Settings used

| Item | Value |
|---|---|
| 1 | not a ranking row |

## 3. Ranked candidates (10 genes)

| # | Gene | Position | Notes |
|---|---|---|---|
| 1 | **Zm00001d028842** | chr1:48,424,617-48,430,126 | 214 bp from the lead SNP |
| 2 | Zm00001d028515 | chr1:37,916,605-37,927,253 | other locus |
| 3 | Zm00001d028841 | chr1:48,337,931-48,338,995 | in LD with Zm00001d028842 |

## 4. Limitations

Zm00001d028854 was not evaluated.
"""


def test_ranked_genes_from_report_reads_only_the_ranking_section():
    ranked = metrics.ranked_genes_from_report(RANKED_REPORT)
    assert ranked == ["Zm00001d028842", "Zm00001d028515", "Zm00001d028841"]
    hit = metrics.target_hit_at_k(ranked, {"Zm00001d028842", "Zm00001d028854"}, 1)
    assert hit["hit"] is True and hit["gene"] == "Zm00001d028842"


def test_ranked_genes_from_report_handles_numbered_lines_and_missing_section():
    numbered = """## Ranked candidates

1. Zm00001d028842 - closest to the lead SNP
2) Zm00001d028515 - secondary locus
"""
    assert metrics.ranked_genes_from_report(numbered) == ["Zm00001d028842", "Zm00001d028515"]
    assert metrics.ranked_genes_from_report("## Summary\n\nZm00001d028842 looks best.\n") == []
    assert metrics.ranked_genes_from_report("") == []


def test_ranked_genes_from_report_reads_numbered_sub_headings():
    report = """# Report

## 3. Ranked candidates (<= 10)

### 1. Zm00001d028842 - confidence: HIGH
Rank 1 by both criteria; 214 bp from the lead SNP.

### 2. Zm00001d028838 - confidence: MEDIUM
Strongest cis-eQTL but colocalisation rejects it.

## 4. Limitations

Zm00001d028854 was not listed.
"""
    assert metrics.ranked_genes_from_report(report) == ["Zm00001d028842", "Zm00001d028838"]


def test_collapse_loci_scores_a_tandem_array_once():
    rel = {"a1": 3, "a2": 3, "a3": 2, "x": 1}
    loci = {"array": ["a1", "a2", "a3"]}
    # One copy named: gene-model NDCG is penalised for the copies not listed; per locus it is not.
    per_model = metrics.ndcg_at_k(rel, ["a1", "y", "x"], 3)
    idcg_model = 7 + 7 / math.log2(3) + 3 / math.log2(4)
    assert math.isclose(per_model, (7 + 1 / math.log2(4)) / idcg_model)
    c_rel, c_ranked, c_scores = metrics.collapse_loci(rel, ["a1", "y", "x"], loci)
    assert c_rel == {"x": 1, "array": 3} and c_ranked == ["array", "y", "x"] and c_scores is None
    assert math.isclose(metrics.ndcg_at_k(c_rel, c_ranked, 3), (7 + 1 / math.log2(4)) / (7 + 1 / math.log2(3)))
    # Several copies named earn the locus once, and later copies leave the list with their scores.
    c_rel, c_ranked, c_scores = metrics.collapse_loci(rel, ["a2", "a1", "x"], loci, scores=[9.0, 8.0, 7.0])
    assert c_ranked == ["array", "x"] and c_scores == [9.0, 7.0]
    assert math.isclose(metrics.ndcg_at_k(c_rel, c_ranked, 3), 1.0)


def test_collapse_loci_rejects_ambiguous_declarations():
    with pytest.raises(ValueError):
        metrics.collapse_loci({"a": 1}, ["a"], {"L1": ["a"], "L2": ["a"]})
    with pytest.raises(ValueError):
        metrics.collapse_loci({"L": 1, "a": 2}, ["a"], {"L": ["a"]})
    with pytest.raises(ValueError):
        metrics.collapse_loci({"a": 1}, ["a", "b"], {"L": ["a"]}, scores=[1.0])
