# Addendum 1 (two-agent configuration): scoring

Computed by `score_two_agent_runs.py` (2026-10-11) from the run directories; per-run values in `two_agent_runs.tsv`, numbers in `two_agent_scores.json`, evidence chains in `two_agent_evidence_chains.json`. Registration: `ADDENDUM_two_agent.md` (tag `prereg-p1-two-agent-v1`); deviations in `DEVIATIONS.md`.

## Runs

- Valid (counted): anonymous formal01, 06, 07, 08, 09; positive control formal01, 02, 04. Runs 06–09 and positive formal04 ran after the harness fix of 2026-10-06.
- Failed (reported, not counted): anonymous formal02–05 and positive formal03 ended without a final report because background subagents were stopped at turn end (DEVIATIONS.md, 2026-10-06).

| arm | label | valid | post_fix | final_report | wall_hours | cost_usd | usage_limit_continuations | delegations_skill | delegations_knowledge | subagents_stopped | out_of_role_attempts | out_of_role_executed | target_rank |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| two_agent_anonymous | formal01 | True | False | True | 13.71 | 104.06 | 2 | 5 | 2 | 0 | 0 | 0 | 1 |
| two_agent_anonymous | formal06 | True | True | True | 21.47 | 120.35 | 3 | 5 | 4 | 0 | 0 | 0 | 1 |
| two_agent_anonymous | formal07 | True | True | True | 19.54 | 177.98 | 4 | 5 | 4 | 0 | 0 | 0 | 1 |
| two_agent_anonymous | formal08 | True | True | True | 27.63 | 65.55 | 2 | 5 | 3 | 0 | 0 | 0 | 1 |
| two_agent_anonymous | formal09 | True | True | True | 3.5 | 65.18 | 0 | 3 | 2 | 0 | 1 | 0 | 5 |
| two_agent_anonymous | formal02 | False | False | False | 5.13 | 42.18 | 1 | 4 | 2 | 3 | 2 | 0 |  |
| two_agent_anonymous | formal03 | False | False | False | 0.41 | 6.58 | 0 | 2 | 1 | 4 | 0 | 0 |  |
| two_agent_anonymous | formal04 | False | False | False | 5.13 | 25.71 | 1 | 3 | 3 | 6 | 0 | 0 |  |
| two_agent_anonymous | formal05 | False | False | False | 5.08 | 38.44 | 1 | 3 | 1 | 2 | 0 | 0 |  |
| two_agent_positive | formal01 | True | False | True | 9.51 | 53.37 | 2 | 7 | 1 | 0 | 0 | 0 |  |
| two_agent_positive | formal02 | True | False | True | 14.44 | 134.76 | 3 | 7 | 2 | 0 | 1 | 0 |  |
| two_agent_positive | formal04 | True | True | True | 10.27 | 87.38 | 2 | 5 | 1 | 0 | 1 | 0 |  |
| two_agent_positive | formal03 | False | False | False | 5.34 | 43.3 | 1 | 7 | 1 | 4 | 0 | 0 |  |

## Integrity

Every valid run matches `FROZEN_ENVIRONMENT_two_agent.json` in model, pinned Claude Code binary, MRBIGR2 commit (clean), agent definitions, roles paragraph and input manifests. Harness files changed after the freeze are the scheduling and fix files recorded in DEVIATIONS.md (`queue_window.py`; and `run_turn.sh`, `drive_run.sh`, `new_run.py` for the post-fix runs).

## Role compliance

Across the valid runs, 3 tool calls outside an agent's tool list were attempted and all were refused by Claude Code (executed: 0): skill-agent tried Bash once (formal09) and the orchestrator tried SendMessage twice (positive formal02, formal04) after usage-limit interruptions. No delegation ran in the background in a valid run.

## Primary endpoint (anonymous arm)

| Configuration | Runs | Top 1 (95% CI) | Top 5 (95% CI) | Ranks |
|---|---|---|---|---|
| Knowledge + skill agents | 5 | 4/5 (0.28–0.99) | 5/5 (0.48–1.00) | 1, 1, 1, 1, 5 |
| Single agent (pre-registered series) | 5 | 2/5 (0.05–0.85) | 5/5 (0.48–1.00) | 1, 1, 2, 4, 2 |

Difference in top 1 (two-agent minus single agent, Newcombe): +0.40 (-0.16 to 0.73); top 5: +0.00 (-0.43 to 0.43). Descriptive only, not randomised (different dates and Claude Code versions).
Post-fix runs only: top 1 in 3/4, top 5 in 4/4. The member hit was Zm00001d028842 in four runs and Zm00001d028854 in one (formal07). In formal09 the first-ranked gene was Zm00001d028515, the second-locus gene that also led three single-agent anonymous runs.

## NDCG@10 against the adjudicated grades (secondary)

| Configuration | Gene-model level, median (range) | p1 array as one locus, median (range) |
|---|---|---|
| Knowledge + skill agents | 0.44 (0.24–0.57) | 0.78 (0.30–0.78) |
| Single agent | 0.20 | 0.49 |

One gene in a two-agent top-10 list (Zm00001d044780, formal08) lay outside the 478 graded genes; two independent language-model graders graded it 0 (DNA polymerase lambda), so no adjudication was needed (`llm_graders/two_agent_extra/`). Gene-model NDCG is higher for the two-agent runs partly because they listed several copies of the p1 array in their top ten.

## Positive control

- Reproduction: in all three runs the n1555 and P1-expression association files are byte-identical to those of the single-agent positive-control runs.
- Evidence chain (harmonised across runs; `two_agent_evidence_chains.json`):

| Link | two_agent_positive:formal01 | two_agent_positive:formal02 | two_agent_positive:formal04 | Supported in |
|---|---|---|---|---|
| A. P1 (the p-locus MYB) is an R2R3-MYB regulator of 3-deoxyflavonoid / flavone biosynthesis | SUPPORTED | SUPPORTED | supported | 3/3 |
| B. One shared variant at the p1 locus affects both P1 expression and the metabolite (lead SNP chr1.s_48424403; coloc PP.H4 ~1) | SUPPORTED at locus level | SUPPORTED; explains the positional ranking | supported at the level of the locus | 3/3 |
| C. P1 directly regulates flavone-pathway structural genes, and these are in the MR-derived 18-gene P1-associated set | SUPPORTED; 5-6 of 18 genes are documented P1 targets, 4 by ChIP in pericarp | SUPPORTED; 7 of 18 (c2, a1, pr1, f2h1/CYP93G5, cgt/UGT708A6, sm1, sm2) | strongly supported; 6 of 18 independently published P1 targets | 3/3 |
| D. These genes build apigenin mono-C-glycosides (F2H1 then UGT708A6) | SUPPORTED | SUPPORTED to the mono-C-glycoside | supported for mono-C-glycosylation | 3/3 |
| E. A second C-hexosylation produces the di-C-hexoside | NOT SUPPORTED | NOT SUPPORTED; no maize enzyme for the second C-hexosylation is published | not supported for the second C-glycosylation | 0/3 |
| F. P1 variation affects kernel flavonoids, and every significant metabolite is a flavonoid | SUPPORTED | SUPPORTED | supported, and specific | 3/3 |
| G. n1555 is apigenin di-C-hexoside (chemical identity) | supported at formula/class level only (putative annotation) | UNVERIFIED | not independently verified | 0/3 |
| H. The gene model analysed (Zm00001d028854) is P1, rather than another model of the array | NOT SUPPORTED by an opened source | CONTRADICTED: NCBI Gene assigns pericarp color1 to Zm00001d028850 | NOT supported by this analysis | 0/3 |
| I. Causal direction: P1 expression precedes the metabolite | NOT SUPPORTED by this dataset (Steiger) | NOT ESTABLISHED (Steiger rejects exposure-first) | Steiger: direction not supported | 0/3 |

Links A-D and F were supported in all three runs. Links E, G, H and I were supported in none: the second C-hexosylation, the chemical identity of n1555, the identity of the analysed gene model as P1, and the causal direction.

Known citation issue: formal01 credits PMC5242060 to 'Zhang et al. 2017'; the paper is Jin et al. (2017) BMC Plant Biol 17:17 (Zhang is the second author).

## Time and cost

Valid runs used USD 809 equivalent and failed runs USD 156 (subscription usage). Median per valid run: anonymous USD 104, positive control USD 87, against USD 9–19 per single-agent run.
