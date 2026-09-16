---
name: qtl-to-target
description: >
  Prioritise candidate causal genes in a GWAS-associated interval using an
  explicit gene ranking, variant annotation, cis-eQTL colocalisation,
  single-instrument MR from gene expression to the trait and haplotype tests.
  Triggers on intent like "prioritise candidate genes for this QTL", "which
  gene under this peak drives the phenotype?".
tags: [qtl, annotation, haplotype, prioritization, interactive]
mcps: [qtl_mcp, anno_mcp, geno_mcp, gwas_mcp, peak_mcp, mr_mcp, vis_mcp]
---

# qtl-to-target

Post-GWAS prioritisation. Given an interval (bed, coordinates or a lead SNP),
the agent ranks every gene in it, annotates lead variants, tests whether gene
expression and the trait share a signal (coloc) and whether expression
predicts the trait (single-instrument MR), checks haplotype effects, and
returns a candidate table in which every column comes from a tool output.

## When to use

Trigger on:
- "Which gene under this chromosome-5 peak is the causal one?"
- "Prioritise candidate genes for this QTL."
- "Annotate the lead SNP and test haplotype effects."

Do **not** use this skill:
- To discover peaks in the first place — use `gwas-pipeline`.
- For genome-wide MR sweeps from one exposure — use `causal-network`.

## Inputs

| Key | Required | Default | Note |
|---|---|---|---|
| `region` | yes | — | `qtl_bed` path OR (`chrom, start, end`) OR `lead_snp` |
| `trait` | yes | — | phenotype column the region was called on |
| `gwas_file` | yes | — | GEMMA assoc file of the trait |
| `expression_matrix` | no | — | samples x genes (needed for coloc / MR) |
| `genotype_prefix` | yes | — | PLINK prefix |
| `kinship_file` | yes for MR | — | the same genome-wide kinship used for the GWAS |
| `gtf_file` | yes | — | gene coordinates |
| `output_dir` | no | `output/qtl_target_<timestamp>` | |

## Interaction checkpoints

Record each answer with `record_decision` when available.

1. **Interval.** "Use chr<X>:<start>-<end> (<N> genes), or the LD interval at r² ≥ <t>?"
2. **Ranking rule.** "Rank by minimum P within gene ± flank, by distance to the
   lead SNP, or report both?" (default: both, table sorted by minimum P)
3. **Expression evidence.** "Run a cis-eQTL GWAS for the top-K genes, then
   coloc with the trait and single-instrument MR (expression → trait)?"
4. **Thresholds.** "Coloc PP.H4 ≥ 0.8 and MR Bonferroni over the tested genes?"

## Steps

**Hard-stop rule:** if any MCP tool call returns an error or a `failed` status,
stop, report the tool, inputs and message, and record it with `record_decision`.
Never re-create a step with Bash or ad hoc code.

1. **Interval and genes**
   - `define_ld_interval(geno_prefix, lead_snp, output_prefix, r2_threshold, phenotype_csv, trait)`
     when the interval is LD-based; keep the QTL-cluster interval for comparison.
   - `parse_gtf(gtf_file, output_file)` once, then
     `rank_genes_in_region(gwas_file, annotation_file, chrom, start, end, output_file, flank)`.

2. **Variant annotation**
   - `annotate_snps(snp_df, gtf_file, window)` for the lead SNP and the top SNPs.
   - `predict_variant_effect` where alleles are known.

3. **Expression evidence for the top-K genes** (if `expression_matrix`)
   - `run_gwas_lmm` on each candidate gene's expression with the same
     `kinship_file` (these are the gene's eQTL scans).
   - `run_coloc_abf(eqtl_assoc, trait_assoc, chrom, start, end, output_dir)`
     → PP.H0–H4 per gene.
   - `detect_qtl_regions` on each eQTL scan; take its lead SNP(s) as instruments
     (chosen from the expression scan, not from the trait scan).
   - `run_single_instrument_mr(geno_prefix, expression_matrix, gene, phenotype_file,
     instruments, kinship_file, output_dir, outcome_traits=[trait])`
     → Wald ratio, 95% CI, F statistic, Steiger direction, BH / Bonferroni.

4. **Haplotype effect**
   - `calculate_qtl_haplo(geno_prefix, qtl_snp_list, output_prefix)`.
   - `haplotype_test(pheno_df, geno_df, snp_id=lead_snp)`.

5. **Visualisation + table**
   - `plot_qtl_region(gwas_file, chr_val, start, end, output_file)`.
   - Candidate table: gene, rank_min_p, rank_distance, variant consequence,
     coloc PP.H4, MR estimate (CI, P, F, Steiger), haplotype P — with the file
     each value came from. State plainly that association, coloc and MR are
     statistical evidence under stated assumptions, not functional proof.

## Outputs

```
<output_dir>/
├── genes_ranked.csv
├── ld_interval*.json
├── snp_annotation.csv
├── eqtl/<gene>.assoc.txt
├── coloc/<gene>.coloc_summary.json
├── mr/<gene>.single_mr.csv
├── haplotype_test.csv
├── candidates.csv
└── run_summary.json
```

## Failure modes

| Condition | Agent behaviour |
|---|---|
| Interval has > 200 genes | Ask the user to tighten the interval (e.g. higher r²) before expression steps. |
| No gene has an eQTL passing the instrument threshold | Report no MR evidence; keep ranking, coloc and haplotype columns. |
| Instrument F statistic < 10 | Flag weak instrument; do not report the MR estimate as supportive. |
| Steiger test indicates trait → expression | Flag reverse direction; do not call it a causal effect. |
| Haplotype groups < 20 samples | Merge or skip; report sample sizes. |

## Example dialog

```
USER:  For the chr5 interval from the trait_A GWAS, which genes are the best candidates?

AGENT: The interval chr5:<start>-<end> contains <N> genes. Plan:
       1. rank all genes by minimum P (±2 kb) and by distance to the lead SNP
       2. eQTL scans for the top 10 genes, coloc with trait_A, single-instrument MR
       3. haplotype test at the lead SNP
       Thresholds: coloc PP.H4 >= 0.8; MR Bonferroni over 10 genes. OK?

USER:  Yes.

AGENT: [record_decision → rank_genes_in_region → run_gwas_lmm ×10 → run_coloc_abf ×10 →
       detect_qtl_regions → run_single_instrument_mr → haplotype_test]
       Candidate table written to results/qtl_target/candidates.csv with source files per
       column. <k> genes have PP.H4 >= 0.8; MR supports <g1> (F = <f>, Steiger direction
       consistent). These are prioritised hypotheses for experimental follow-up.
```
