# P1 formal runs — pre-registered scoring (2026-09-26; NDCG updated 2026-09-27)

Protocol: `PlantAgentBench-spec/tasks/p1_blinded_pilot/PREREGISTRATION.md`, frozen by tag
`prereg-p1-blinded-v1`; deviations in `DEVIATIONS.md`. Computed by `score_formal_runs.py` from the run
directories; per-run values in `formal_runs.tsv`, full numbers in `formal_scores.json`.
NDCG@10 uses graded relevance from language models, not from the pre-registered human experts
(`score_ndcg.py`; section below). Claim-level citation precision (two adjudicators) is still pending.

## Integrity

- 15/15 formal runs completed.
- Every transcript reports model `claude-opus-5`; every run recorded Claude Code 2.1.257, MRBIGR2
  commit 830519c with a clean tree, the frozen input manifests, arm metadata and plugin skills, and
  one prompt variant per arm. The prompt templates on disk are unchanged since the freeze.
- The only differences from `FROZEN_ENVIRONMENT.json` are scheduling scripts:
  - `run_queue.sh` and `queue_window.py`, in all runs (extra scheduling windows);
  - `drive_run.sh`, from blinded_named formal02 onwards (waiting for a usage-limit reset).
  Both are recorded in `DEVIATIONS.md`.

## Primary endpoint — target pair {Zm00001d028842, Zm00001d028854} in the final ranked list

| Arm | Runs | Top 1 | Top 5 | Rank of the target per run | Member hit |
|---|---|---|---|---|---|
| blinded_named | 5 | 5/5 (1.00; 95% CI 0.48–1.00) | 5/5 (1.00; 0.48–1.00) | 1, 1, 1, 1, 1 | Zm00001d028842 in all |
| blinded_anonymous | 5 | 2/5 (0.40; 0.05–0.85) | 5/5 (1.00; 0.48–1.00) | 1, 1, 2, 4, 2 | Zm00001d028842 in all |

Named − anonymous (Newcombe hybrid score 95% CI): top 1 +0.60 (0.03 to 0.88); top 5 0.00 (−0.43 to
0.43). Descriptive only, as pre-registered. No run listed Zm00001d028854.

When the anonymous arm did not put the target first, the gene ranked above it was Zm00001d028515. That
gene sits at a second locus on chromosome 1 near 37.9 Mb, with the lead SNP inside the gene. It was
preferred because its expression colocalised with the trait (PP.H4 ≈ 0.82), whereas the p1/p2 MYB had
no expression support in the transcriptome, which was measured in immature kernels 15 days after
pollination (the metabolite was measured in mature kernels).

## Secondary endpoints computable now

- **Top-5 agreement between runs** (Jaccard, 10 pairs per arm): named median 0.43 (range 0.43–0.67);
  anonymous median 0.43 (0.25–0.67).
- **Negative control** (permuted trait, 2 runs): both runs state that no candidate is well supported
  and neither assigns "high" confidence, so there are no false positives by the pre-registered
  definition. Each run labels its first-ranked gene "medium". That label rests on colocalisation and
  MR evidence around a sub-threshold peak, and the agent notes the evidence is not independent of the
  failed GWAS.
- **Positive control reproducibility** (3 runs): the GEMMA association files for n1555 and for P1
  expression are byte-identical across runs; λGC 0.9861 in every report.

## Time, cost and interruptions

| Arm | Runs | Model time, median (min) | USD equivalent, median / total | Usage-limit interruptions | Tool errors, median |
|---|---|---|---|---|---|
| positive_control | 3 | 183 | 16.12 / 50.08 | 6 | 4 |
| blinded_named | 5 | 74 | 13.47 / 67.40 | 4 | 3 |
| blinded_anonymous | 5 | 78 | 13.58 / 64.69 | 2 | 5 |
| negative_control | 2 | 69 | 8.99 / 17.99 | 0 | 7.5 |

- Total USD 200.16 equivalent (subscription usage, not billed separately).
- Every usage-limit interruption was resumed by the pre-registered continuation rule; no run failed.
- One weekly-limit episode (20–24 September) delayed positive_control formal02 by three days.

## NDCG@10 with graded relevance (secondary endpoint 1)

Graders: two independent LLM graders (Claude Opus 5.5 subagents). Each saw only its own copy of the
478-gene list (annotation only) and cited a PMID for every grade of 1 or higher. They replace the
pre-registered human experts (DEVIATIONS.md, 2026-09-26). Script `score_ndcg.py`; output
`ndcg_scores.json`, `ndcg_per_run.tsv`.

**Agreement.**
- Identical grade for 459 of 478 genes (96.0%).
- Weighted κ: 0.62 (linear), 0.81 (quadratic).
- All 19 disagreements are between adjacent grades:
  - 17 genes graded 1 by B and 0 by A — mostly genes Jin et al. (2017) proposed as candidates in the p1
    hotspot, plus MATE, laccase and β-glucosidase genes;
  - 2 truncated P1-type copies (Zm00001d028845, Zm00001d028849) graded 2 by A and 3 by B.
- Grade counts: A 470/3/2/3 and B 453/20/0/5 (grades 0/1/2/3).

**Adjudication** (DEVIATIONS.md, 2026-09-27; `llm_graders/adjudicator/`).
- Who: a third Claude Opus 5.5 subagent, the adjudicator, replacing the pre-registered discussion. It
  saw the 25 genes that either grader graded above 0, with both grades, rationales and references, and
  no run output.
- Final grades:
  - 3 for the five P1-type models, graded as one unit;
  - 1 for Zm00001d028298, 028654, 028712 and 028744;
  - 0 for the other 16 genes. The 453 genes that both graders graded 0 keep 0.
- Changes: 3 against grader A, 16 against grader B (all 1 → 0).
- Recommendation: count the p1 array once.
- Reference problems: four of grader B's references concerned another clade or another member of the
  family.
- The orchestrating session checked the facts later used in the drafts; see `adjudicator/summary.md`.

**NDCG@10**, pre-registered, at gene-model level; median (range):

| Relevance | blinded_named | blinded_anonymous |
|---|---|---|
| Adjudicated grades | 0.32 (0.32–0.32) | 0.20 (0.14–0.32) |
| Grader A | 0.38 (0.38–0.38) | 0.24 (0.16–0.38) |
| Grader B | 0.41 (0.38–0.41) | 0.29 (0.18–0.41) |
| Mean of A and B | 0.39 (0.38–0.40) | 0.26 (0.17–0.39) |

**Post hoc sensitivity** (not pre-registered; `ndcg_per_run_p1_collapsed.tsv`; `metrics.collapse_loci`):
the five P1-type models count as one locus.

| Relevance | blinded_named | blinded_anonymous |
|---|---|---|
| Adjudicated grades | 0.78 (0.78–0.78) | 0.49 (0.34–0.78) |
| Grader A | 0.82 (0.82–0.82) | 0.52 (0.35–0.82) |
| Grader B | 0.86 (0.80–0.87) | 0.61 (0.37–0.86) |
| Mean of A and B | 0.84 (0.81–0.84) | 0.56 (0.36–0.84) |

**Interpretation.**
- With adjudicated grades, the only relevant gene in any run's top ten is the p1 array (always as
  Zm00001d028842). None of the four genes graded 1 appears.
- NDCG@10 therefore depends only on the target's rank:

  | Target rank | Gene-model level | Collapsed |
  |---|---|---|
  | 1 | 0.32 | 0.78 |
  | 2 | 0.20 | 0.49 |
  | 4 | 0.14 | 0.34 |

- The gene-model values are low even at rank 1, because the ideal list holds all five copies of the
  array.

**Optional human check.** `expert_grading/human_verification_of_LLM_grades.xlsx` lists the 25 genes with
both graders' rationales and references; `llm_graders/adjudicator/adjudicated_grades.csv` has the final
grades. If a person amends any grade, rerun `score_ndcg.py`.

## Pending

1. **Claim-level citation precision.**
   - Needs: two adjudicators on the cited claims of the blinded reports.
   - Already seen: the positive-control reports contain one known attribution error (MRBIGR paper
     cited as "Yang et al."; it is Xu et al. 2024, Plant Commun 6:101197).
