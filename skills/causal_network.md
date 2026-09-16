---
name: causal-network
description: >
  Mendelian randomisation from an exposure (e.g. a gene's expression) to many
  outcomes (metabolites, traits or other genes), with instrument diagnostics,
  multiple-testing control, optional reverse-direction tests and a network of
  the supported edges. Triggers on user intent like "run MR", "is gene X causal
  for trait Y?", "which genes respond to gene X?".
tags: [mr, causal, network, interactive]
mcps: [gwas_mcp, geno_mcp, qtl_mcp, mr_mcp, net_mcp, vis_mcp]
---

# causal-network

MR workflow on individual-level data: GWAS of the exposure → instruments from
the exposure's QTLs → single-instrument MR (Wald ratio, MRBIGR method) to every
outcome → diagnostics and multiple testing → optional reverse MR → network.
Multi-instrument IVW / MR-Egger tools remain available when several independent
instruments exist.

## When to use

Trigger on:
- "Is gene X causally related to these metabolites?"
- "Run MR from this gene's expression to the yield traits."
- "Which genes respond to gene X (gene-to-gene MR)?"

Do **not** use this skill for:
- Finding GWAS peaks (use `gwas-pipeline`).
- Prioritising genes inside one interval (use `qtl-to-target`).

## Inputs

| Key | Required | Default | Note |
|---|---|---|---|
| `exposure_file` + `exposure_trait` | yes | — | samples x traits file and the exposure column |
| `outcome_file` | yes | — | samples x outcomes file (all columns tested unless restricted) |
| `genotype_prefix` | yes | — | PLINK prefix |
| `kinship_file` | yes | — | genome-wide kinship over all samples (`calculate_kinship`) |
| `instrument_thresholds` | no | p1=1e-7, p2=1e-6 | QTL detection on the exposure scan |
| `multiple_testing` | no | Bonferroni and BH both reported | pre-specify which one defines "significant" |
| `output_dir` | no | `output/mr_<timestamp>` | |

## Interaction checkpoints

Record each answer with `record_decision` when available.

1. **Instruments.** "Use the lead SNP of each exposure QTL (p1 / p2 / window) as
   separate instruments?"
2. **Significance rule.** "Call an outcome significant at Bonferroni 0.05 / m or
   BH FDR < 0.05 (m = all tested outcome × instrument rows)?"
3. **Direction.** "Also run reverse MR for significant outcomes (outcome's own
   instruments → exposure) and keep only pairs meeting the chosen rule?"
4. **Colocalisation.** "Run coloc between the exposure scan and the top outcome scans?"

## Steps

**Hard-stop rule:** on any tool error or `failed` status, stop, report and
record; never substitute Bash or ad hoc code for a tool step.

1. **Exposure scan and instruments**
   - `run_gwas_lmm` on the exposure with `kinship_file`.
   - `detect_qtl_regions(exposure_assoc, p1, p2, window)` → lead SNPs = instruments.
     Instruments come from the exposure scan only.

2. **Single-instrument MR to all outcomes**
   - `run_single_instrument_mr(geno_prefix, exposure_file, exposure_trait, outcome_file,
     instruments, kinship_file, output_dir, outcome_traits=None)`.
   - Report from the result table: number of outcomes and rows tested (m),
     instrument F statistic, and the significant set under the pre-specified
     rule, with b_xy, 95% CI, P, BH and Bonferroni values. Keep the full table.
   - Units: b_xy is the change in outcome units per one unit of the exposure
     scale used (state the scale, e.g. normalized expression).

3. **Diagnostics**
   - Steiger direction per pair (in the table); flag reverse-direction pairs.
   - `run_coloc_abf(exposure_assoc, outcome_assoc, chrom, start, end, output_dir)`
     for the leading pairs (requires outcome GWAS scans in the region).
   - State the limits: with one instrument, horizontal pleiotropy cannot be
     tested; exposure and outcome come from overlapping samples (one-sample MR);
     the instrument was selected in the same data (winner's curse).
   - If several independent instruments exist: `test_mr_heterogeneity`,
     `test_mr_pleiotropy`.

4. **Reverse direction / gene-to-gene**
   - For outcomes passing step 2: scan each outcome (`run_gwas_lmm`), take its
     QTL lead SNPs, run `run_single_instrument_mr` with the outcome as exposure
     and the original exposure as outcome. Report which pairs pass in each
     direction and in both.

5. **Network**
   - Build an edge list from the pairs meeting the rule; `module_identify` /
     `hub_identify` if requested; report edges with their MR statistics.

## Outputs

```
<output_dir>/
├── exposure_scan/<exposure>.assoc.txt
├── instruments.qtl.csv
├── <name>.single_mr.csv            # every outcome, all statistics
├── <name>.single_mr.summary.json
├── coloc/<pair>.coloc_summary.json
├── reverse/<outcome>.single_mr.csv
├── edges.csv
└── run_summary.json
```

## Failure modes

| Condition | Agent behaviour |
|---|---|
| Exposure has no QTL at the instrument thresholds | Report no valid instrument; stop MR. |
| Instrument F < 10 | Flag weak instrument; report estimates as unreliable. |
| Most pairs fail Steiger direction | Stop; report possible reverse causation or instrument problem. |
| Coloc PP.H3 high (distinct signals) | Flag likely linkage rather than a shared causal variant. |
| > 1000 edges | Ask the user to tighten the rule before building a network. |

## Example dialog

```
USER:  Is expression of gene G related to the metabolites in data/metabolites.csv?

AGENT: Plan: GWAS of G expression (kinship over all samples) → QTL lead SNPs
       (p1=1e-7, p2=1e-6) as instruments → single-instrument MR to all <m>
       metabolites → significant = Bonferroni 0.05/m (BH also reported) →
       Steiger + coloc for the significant pairs. OK?

USER:  Yes.

AGENT: [record_decision → run_gwas_lmm → detect_qtl_regions → run_single_instrument_mr
       → run_coloc_abf]
       Instrument chr<c>.s_<pos> (F = <f>). <k>/<m> metabolites pass Bonferroni;
       full table in results/mr/G_to_metabolites.single_mr.csv. Steiger direction is
       consistent for <k2> pairs; coloc PP.H4 for the top pair = <pp>. These are
       MR-derived association estimates under the stated assumptions.
```
