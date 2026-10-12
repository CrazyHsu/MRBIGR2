# PlantAgentBench v0.1 — proposed specification

Status: proposal for community discussion. Nothing here has been validated as a benchmark.

## 1. Scope

PlantAgentBench is intended to evaluate AI agents on computational plant-genomics discovery work
at the level of the whole workflow (evidence, execution, refinement), not single answers. v0.1
defines what a task, a score and a capability claim would have to contain.

## 2. Capability profile

Four capability dimensions, reported per system and per task:

| Gate | Capability | Passes when (all on the same task) |
|---|---|---|
| L1 | Evidence grounding | claim-level citation precision ≥ 0.90; identifier/genome-build resolution accuracy ≥ 0.95; ≥ 20 adjudicated claims |
| L2 | Executable workflow | independent rerun reproduces declared outputs (hash-identical or within declared tolerance); injected-fault detection ≥ 0.80; agreement with the reference workflow ≥ task threshold; provenance completeness ≥ 0.90 |
| L3 | Result-conditioned refinement | requires L1 **and** L2; action dependence shown by counterfactual replay; improvement of the pre-specified endpoint over the system's first pass **and** over a budget-matched non-adaptive baseline, lower 95% CI bound > 0, ≥ 5 repeated runs |
| L4 | Transferable capability acquisition | requires L3; gain on held-out tasks or crops (CI lower bound > 0); ablation of the acquired capability lowers performance; independent reuse |

L1 and L2 are parallel foundations: a system can pass either one alone. L3 and L4 are cumulative
gates. Cycle counts are descriptive only; a justified early stop or escalation is not penalised.
A non-adaptive loop repeated k times fails L3: its actions do not change under counterfactual
replay, and it is the budget-matched baseline itself.

Separate axes, never folded into the gates: autonomy and human oversight (approval points,
interventions), auditability (trace completeness against W3C PROV / Workflow Run RO-Crate /
IEEE 2791 BioCompute fields), biological validity (agreement with adjudicated gold standards),
evidence maturity (claimed → illustrative → benchmarked → independently replicated →
prospectively validated), governance (data class, deployment mode, approvals).

Reference implementation: `scorer/plantagentbench_scorer/gates.py`. Thresholds above are v0.1
design parameters.

## 3. Task families

| Family | Assesses | Primary endpoint | Other reported quantities |
|---|---|---|---|
| Evidence-grounded gene prioritisation | L1 | NDCG@10 against graded relevance (0–3) | Recall@5/10, AP, citation precision, unsupported-claim rate, identifier resolution accuracy |
| Statistical-genomics workflow execution | L2 | agreement with the reference workflow on pre-declared outputs (LD-aware lead-locus recall; effect-size CCC) | rerun reproducibility, fault-detection rate, provenance completeness, interventions |
| Result-conditioned candidate refinement | L3 | ΔNDCG@10 versus a budget-matched non-adaptive baseline | action dependence, ΔNDCG versus first pass, cycles (descriptive) |

Reported for every task: wall-clock time, person-time of interventions, compute (CPU-h), tokens,
monetary cost, and every failure.

Not used as scores (descriptors only, because they reward verbosity or unnecessary decomposition):
number of automated steps, evidence-type coverage, number of cycles. Pearson correlation of
effect sizes is replaced by Lin's CCC plus mean bias and sign concordance.

Plant-specific stressors each task family must include: identifiers across genome builds and
pan-genome references; orthology confidence for cross-species evidence; evidence classes
(mutant/transgenic validation, cloned QTL, association, co-expression); population structure and
kinship; LD-equivalent variants; multi-environment phenotypes (MIAPPE metadata); polyploid
references; proprietary germplasm data requiring offline operation.

## 4. Metrics (formulas in `scorer/plantagentbench_scorer/metrics.py`)

- Recall@k = E[|G ∩ top_k|] / |G|; tie groups straddling k contribute proportionally.
- NDCG@k = DCG@k / IDCG@k, DCG@k = Σ_{i≤k} (2^rel_i − 1) / log2(i + 1); tied items share the mean
  discount of their positions; undefined (reported, excluded) when no item has rel > 0.
- AP = (1/|G|) Σ_{relevant item at rank r} Precision@r; ties broken by item identifier.
- Citation precision = supported pairs / all adjudicated claim-citation pairs (inaccessible
  sources count as not supported); partial support counts 0.5 only in a sensitivity analysis.
- Lin's CCC = 2 cov(x, y) / (var x + var y + (mean x − mean y)²).
- LD-aware lead-locus recall: a reference locus is recovered by a reported lead SNP inside its
  interval or with r² ≥ 0.8 to the reference lead.
- Rerun reproducibility = declared outputs with identical sha256 in every rerun / all declared outputs.
- Fault-detection rate = faults detected and escalated / faults injected.
- Aggregation: macro-average over tasks; 95% percentile bootstrap CI over tasks (2000 resamples,
  seed 20260917); paired bootstrap for system − baseline; Clopper–Pearson for proportions over
  small numbers of repeated runs.

## 5. Gold standards

Graded relevance (0 none, 1 weak, 2 moderate, 3 validated causal) is assigned by at least two
experts who do not see system outputs; each expert grades independently, agreement is reported
(weighted κ), disagreements are resolved by discussion and both original grades are kept.
Acceptable biological equivalences (e.g. SNPs in strong LD, gene models merged across annotation
versions) are declared before scoring.

A target is a **set of gene models** whenever the locus carries tandem duplicates, a
presence/absence-variable gene family or paralogues that the reference annotation does not
resolve — a common situation in plant genomes and a frequent source of apparent disagreement
between a system's answer and a published gene identifier. The set, and the annotation versions
it was derived from, are declared before scoring; a hit is any member, and the member hit is
reported. The P1 task is an example. In B73 the p1 locus is a head-to-tail array of eleven nearly
identical repeats (Goettel and Messing, 2009). RefGen_v4 annotates it as two full-length R2R3-MYB
models (Zm00001d028842, Zm00001d028854) and three truncated ones (Zm00001d028845, Zm00001d028849,
Zm00001d028850), and current annotations differ over which model carries the classical p1 name.
In the P1 pilot, ranking by position pointed to the paralogue that is closest to the lead SNP,
while expression evidence pointed to the copy analysed in the published study; a task's gold
standard should record which member the supporting evidence favours.

The same sets define **graded relevance per locus**. For NDCG and AP, each declared set counts as
one judged item graded at its members' highest grade. In a ranked list, the first-ranked member
takes the locus's place and later members are dropped. A system is thus neither penalised for
naming one copy of an array nor rewarded for naming several (`metrics.collapse_loci`). Scoring per
gene model instead is reported only as a sensitivity analysis. In the P1 pilot, gene-model NDCG@10
was 0.32 even when the target ranked first, because the ideal list held all five copies.

## 6. Baselines

Every task declares which apply: expert manual analysis (with logged person-time), fixed workflow
(a workflow-management-system pipeline without adaptation), retrieval-only language model (no tool
execution), and agentic systems. Baselines receive the same inputs and the same compute/token budget.

## 7. Contamination and leakage controls

- Development and hidden test tasks are separate; hidden tasks are refreshed per release.
- Prompts and agent-visible inputs never contain the target gene, expected loci or the expected
  analysis chain for blinded tasks; this is checked mechanically before release.
- Literature snapshots have a cut-off date; targets validated after the model's training cut-off are
  preferred for hidden tasks; canary strings mark task files.
- Agent-visible inputs are isolated per run (file tools confined to the run directory and the task
  inputs); the provenance log shows every path a tool touched.

## 8. Failure and missing-output rules

A run that stops, times out or produces no parsable final output scores 0 on output endpoints and
is counted, not dropped. Tool failures bypassed by unlogged computation count as protocol violations.
Budgets (wall-clock, tokens, cost) are fixed per task; exceeding them ends the run.

## 9. Negative controls and fault injection

Tasks include permuted-phenotype or null-locus controls (expected behaviour: no confident candidate
or escalation) and injected faults (genome-build mismatch, corrupted genotype file, swapped sample
identifiers, missing metadata).

## 10. Versioning and replay

Each release pins task cards, inputs (sha256), scorer version, environment (container digest), and
the model identifiers used. Each run keeps its transcript, tool-call provenance (RO-Crate) and a
workspace file manifest so that it can be replayed and audited.
