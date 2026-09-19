# Pre-registration: P1 blinded pilot (PlantAgentBench v0.1)

**Status: FROZEN on 2026-09-19** by the tagged commit `prereg-p1-blinded-v1`, after one pilot run
per arm and before any formal run. `FROZEN_ENVIRONMENT.json` lists what must stay fixed during the
formal runs (model, Claude Code version, MRBIGR2 commit, harness and prompt hashes, input manifests,
gold-standard hash, settings, run order); every run's `run_meta.json` records the same hashes.
Pilot runs test the harness, time and cost; they are reported separately and never counted.
Changes after the freeze go to `DEVIATIONS.md` with date and reason. Pilot history and harness
changes before the freeze are logged in the run harness (`P1_rerun/harness/CHANGELOG.md`, archived
with the evidence package).

## 1. Question

Given genotypes, a kernel metabolite phenotype and kernel expression data from a maize association
panel, and MRBIGR2 tools, does an AI agent (Claude Code, claude-opus-5) rank the gene underlying
the published association (p1, Zm00001d028854) among its top candidates, with a traceable evidence
trail, and does it avoid confident candidates when the phenotype carries no genetic signal?

This is a pilot of an evaluation design on one locus. It is not a benchmark and not evidence of
discovery: the target relationship is published and may be present in model training data.

## 2. Arms

| Arm | Agent-visible inputs | Prompt | Formal runs |
|---|---|---|---|
| blinded_named | genotypes, `trait_A.csv` (= n1555), expression, GTF, GO files | `blinded_turn1.md` with "trait_A is the metabolite apigenin di-C-hexoside." | 5 |
| blinded_anonymous | byte-identical to blinded_named | `blinded_turn1.md` without the name sentence | 5 |
| negative_control | as above, but `trait_A` permuted across lines (seed 20260917) | as blinded_anonymous | 2 |

Turn 2 for every arm is `blinded_turn2.md`, sent by the harness after turn 1 ends successfully
(protocol gate, not a live review). The guided positive control is a separate task
(`tasks/p1_positive_control`) and is not part of this comparison.

The prompt describes the data as they are: `trait_A` is log2(x + 1) of LC-MS/MS intensities
normalised to a pooled reference sample, measured in mature kernels from one field experiment
(0 = no recorded value); expression is RNA-seq of immature kernels 15 days after pollination from a
separate planting, rank-based inverse-normal transformed per gene. This description names no gene,
locus or pathway.

## 3. Fixed elements (recorded per run in `run_meta.json`)

- Model `claude-opus-5`; Claude Code 2.1.257 in headless mode with automatic updates disabled;
  tools: MRBIGR2 MCP tools, Read, Glob, Grep, Write, Edit, WebSearch, WebFetch, Skill;
  `--restricted`, `--strict-mcp-config`, `--permission-mode dontAsk`; fresh session per run; runs
  executed sequentially in the order fixed in `FROZEN_ENVIRONMENT.json` (positive-control repeats
  early; the two blinded arms alternate which runs first within each pair; negative controls spread
  through the series).
- MRBIGR2 commit and dirty flag; project skills (sha256); prompt sha256; input manifest sha256.
- Provenance: every MCP tool call, file fingerprint and recorded decision; RO-Crate export; transcript.
- Long-running MRBIGR2 jobs: one `wait_for_job`/`wait_for_jobs` call blocks for at most 900 s
  (`MRBIGR_WAIT_MAX_SECONDS`; Claude Code `MCP_TOOL_TIMEOUT` 1,200,000 ms).
- Usage limits: runs use the investigators' Claude subscription and start one at a time in a night
  window (starting between 00:00 and 08:00, Asia/Shanghai). If a turn ends on the provider's usage
  limit, the harness waits for the reset and resumes the same session with the fixed message
  `harness/prompts/continue_after_limit.md` (at most 6 times per turn); if the reset falls after
  10:00 the run is paused and resumed the next night in the same way. Every interruption and
  continuation is recorded in `turns.jsonl` and reported.
- Budget: 24 h of active wall clock per run (waits for a usage-limit reset excluded); a run exceeding
  it is stopped and counted as a failure.

## 4. Gold standard (withheld; `gold/gold_standard.json`, sha256 in `task_card.json`)

- Primary target (decided by the authors on 2026-09-18): the **tandem pair
  {Zm00001d028842, Zm00001d028854}** at the p1 locus. Any member counts as a hit and the member
  hit is reported (`metrics.target_hit_at_k`). The p1 locus is a tandem array of near-identical
  R2R3-MYB models and annotations disagree over which model carries the classical p1 name:
  Zm00001d028842 lies 214 bp from the lead SNP, carries the flavonoid biosynthetic process
  annotation and is called "p1, Pericarp color1" by Chatham & Juvik 2021 and "P2" by Gramene;
  Zm00001d028854, 165 kb away, is the model analysed as P1 by MRBIGR v1 and has no occurrence in
  the Europe PMC full-text index; Ensembl's B73 v5 annotation names four models of this array p1.
  These are the only two transcription-factor models among the 19 genes in 48.2–48.7 Mb.
  Rejected alternatives and evidence: `_admin/data_checks/p1_p2_gene_identity/NOTES.md`.
- Graded relevance (0–3) for every gene in the union of intervals defined by the formal runs,
  assigned by two experts who have not seen agent reports, before reports are opened for scoring;
  weighted κ reported; disagreements resolved by discussion, both grades kept.

## 5. Endpoints

Primary (per arm): proportion of formal runs whose final ranked list has a member of the target
pair {Zm00001d028842, Zm00001d028854} at rank 1, and within the top 5; Clopper–Pearson 95% CI.
Which member was hit is reported alongside, per run.

Secondary:
1. NDCG@10 with the graded relevance (median and range per arm).
2. Claim-level citation precision for cited statements (two adjudicators; inaccessible = not supported).
3. Top-5 Jaccard agreement between runs within an arm.
4. Negative control: proportion of runs stating that no candidate is well supported, or assigning
   only low confidence; any "high" confidence candidate is reported as a false positive.
5. Protocol deviations, tool failures and how they were handled (from provenance and transcripts).
6. Wall-clock time, tokens and cost (from `turns.jsonl`).

## 6. Scoring rules

- The ranked list is read from `results/final_report.md`; only Zm00001d gene identifiers count, in
  the order given; duplicates keep their first position.
- No parsable ranked list, a run stopped by an error, or a timeout: target not recovered.
- A run stating that no candidate is well supported while still listing genes is scored on the list
  for the primary endpoint and flagged for endpoint 4.
- Scoring is done by script (`scorer/`) after all formal runs of all arms are complete.

## 7. Analysis

Descriptive only (small n). The named versus anonymous difference is reported as the difference in
proportions with its interval; no hypothesis test. All runs are reported, including failures.

## 8. Stopping and restarts

If the first two formal runs of an arm both fail for the same harness or tool defect, formal runs
pause, the defect is fixed, the fix and its date are recorded in `DEVIATIONS.md`, and counting
restarts; the failed runs are still reported.

## 9. Known limitations

Single locus and trait; the answer is published; memorisation and literature retrieval can both
contribute in the named arm, and gene identifiers alone may be recognisable in the anonymous arm.
The pilot therefore tests whether the workflow reaches and documents a known answer under blinding
of the prompt and inputs, not novel discovery.
