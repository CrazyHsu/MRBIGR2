---
name: gwas-pipeline
description: >
  Run a GWAS end-to-end from genotype + phenotype to QTL regions, an explicit
  interval definition and a ranked list of every gene in each interval, in an
  interactive dialog. Triggers on user intent like "run GWAS", "find peaks for
  this trait", "do association analysis on these traits".
tags: [gwas, qtl, interactive]
mcps: [geno_mcp, pheno_mcp, gwas_mcp, vis_mcp, qtl_mcp, anno_mcp]
---

# gwas-pipeline

End-to-end GWAS as a dialog. The agent drives QC → kinship → PCA →
association → diagnostics → QTL detection → interval definition → gene
ranking, and **pauses at defined checkpoints to confirm key parameters with
the user**.

## When to use

Trigger on user intent such as:
- "run GWAS on these metabolite traits"
- "find significant loci for grain weight"
- "从基因型和表型开始做关联分析"
- "map QTL for this trait"

Do **not** use this skill when:
- The user already has GWAS summary statistics and only wants MR / enrichment
  (use `causal-network` or `functional-enrichment`).
- The user only wants post-GWAS prioritization on a known region
  (use `qtl-to-target`).

## Inputs

| Key | Required | Default | Note |
|---|---|---|---|
| `genotype_prefix` | yes | — | PLINK bed/bim/fam prefix or VCF path |
| `phenotype_file` | yes | — | CSV, first column = sample ID |
| `traits` | no | all columns | list of phenotype columns |
| `model` | no | `lmm` | `lmm` \| `lm` \| `plink` |
| `gtf_file` | no | — | needed for gene ranking at the last step |
| `output_dir` | no | `output/gwas_<timestamp>` | all artifacts land here |

If `genotype_prefix` is a VCF, the skill first converts it via `convert_vcf`.

## Interaction checkpoints

The agent **must** ask before running the heavy steps, and record every
answer with `record_decision(decision, rationale, actor="human")` when that
tool is available:

1. **QC thresholds.** "Use MAF ≥ 0.05 and SNP missing rate ≤ 0.1? Or change them?"
2. **Phenotype handling.** "Use the phenotype values as provided, or remove
   outliers / rescale first?"
3. **Population structure.** "Kinship only, or kinship plus K PCs as covariates?"
4. **Model.** "LMM (GEMMA, accounts for kinship) or a linear model?" — skip if
   `model` already specified.
5. **Thresholds.** "Genome-wide significance (Bonferroni 0.05 / N, or a fixed
   value) and QTL detection p1 / p2 / window?"
6. **Interval definition.** "Define the interval from the QTL cluster, from LD
   with the lead SNP (r² threshold), or both as a sensitivity check?"

The agent announces the concrete numbers chosen before each run.

## Steps

Tool names below are the actual `@mcp.tool()` registrations.

**Hard-stop rule:** if any MCP tool call returns an error or a `failed`
status, stop the workflow and report the failing tool, the exact inputs and
the error message to the user, and record it with `record_decision`. Do
**not** re-implement the step with Bash, Python snippets or source
inspection; a result that did not come from the registered tool is not part
of the auditable run.

1. **Genotype ingest + QC**
   - If VCF: `convert_vcf` → PLINK prefix.
   - `run_snp_qc(input_prefix, output_prefix, maf, missing_rate)`
   - `get_snp_statistics` and report SNP and sample counts before and after QC.

2. **Population structure**
   - `calculate_kinship(input_prefix, output_prefix)` on the genotype fileset
     (all genotyped samples); pass the resulting `.cXX.txt` as `kinship_file`
     to every LMM so exposure and outcome scans share one kinship.
   - `run_genotype_pca(n_components)`; pass the PCA file as `cov` only if the
     user chose PCs. Do not say PCs were used unless `cov` was passed.

3. **Phenotype prep** (only if the user asked for it)
   - `filter_missing` → `remove_outliers` → `scale_phenotype`; pass the
     returned file to GWAS. Never write a substitute phenotype file with Bash/Python.

4. **Association**
   - `run_gwas_lmm(phe, geno_prefix, output_dir, kinship_file=..., auto_plot=True, cov=...)`
     (or `run_gwas_lm` / `run_gwas_plink` based on model choice).
   - Report the sample summary: phenotype rows, matched non-missing samples
     (the analysed N), genotype FAM rows.
   - `calculate_lambda(<assoc file>)` per trait; report lambda_GC and n. A
     lambda_GC near 1 does not by itself prove the model is well calibrated;
     also inspect the Q–Q plot.

5. **Diagnostics and summary**
   - `plot_manhattan` + `plot_qq` per trait (if `auto_plot=False` above).
   - `gwas_summary` → one-row-per-trait summary CSV.

6. **QTL detection and interval**
   - `detect_qtl_regions(gwas_file, p1, p2, window)` with the confirmed values.
   - `get_lead_snp` for each region.
   - `define_ld_interval(geno_prefix, lead_snp, output_prefix, r2_threshold, phenotype_csv, trait)`
     for the confirmed r² threshold(s); report both the cluster interval and
     the LD interval. Call it a "GWAS-associated interval", not a resolved QTL.

7. **Gene ranking** (if `gtf_file` provided)
   - `parse_gtf(gtf_file, output_file)` once; use its gene table as `annotation_file`.
   - `rank_genes_in_region(gwas_file, annotation_file, chrom, start, end, output_file, flank)`
     → every gene in the interval with SNP count, minimum P, distance to the
     lead SNP and both ranks. Report the ranking rule and the full table path;
     do not show only a hand-picked subset.

8. **Report back to user**
   - Parameters, sample counts, lambda_GC, significant SNP counts, intervals
     (with sensitivity), gene tables and plot paths — every number traceable
     to a tool output file.

## Outputs

```
<output_dir>/
├── qc/                         # post-QC PLINK files
├── kinship/                    # GEMMA kinship (.cXX.txt)
├── pca/                        # PCs CSV
├── gwas/
│   ├── <trait>.assoc.txt       # raw GEMMA / PLINK output
│   ├── <trait>_manhattan.png
│   └── <trait>_qq.png
├── qtl/
│   ├── <trait>.qtl.csv
│   ├── <trait>.ld_interval.json
│   └── <trait>.genes_ranked.csv
└── run_summary.json
```

## Failure modes

| Condition | Agent behaviour |
|---|---|
| Sample ID overlap between genotype and phenotype < 50 | Stop; report overlap; ask the user to reconcile IDs. |
| lambda_GC > 1.2 for a trait | Pause; report inflation; ask whether to add covariates or change the model. |
| Kinship or GEMMA failure | Stop and report (hard-stop rule); do not switch models silently. |
| MAF threshold removes > 80 % of SNPs | Stop; ask the user to confirm the threshold. |
| No QTL region at the confirmed threshold | Report "0 regions"; offer to relax thresholds only with explicit approval. |

## Example dialog

```
USER:  Genotypes are at data/panel.{bed,bim,fam} and a metabolite matrix is at
       data/metabolites.csv. Run GWAS for trait_A and rank the genes in any
       significant interval. The GTF is data/genome.gtf.gz.

AGENT: Proposed settings:
       - QC: MAF >= 0.05, missing <= 0.1
       - kinship over all genotyped samples; LMM via GEMMA; no PCs unless you want them
       - significance: Bonferroni 0.05 / N SNPs; QTL detection p1=1e-7, p2=1e-6, window=500 kb
       - interval: QTL cluster, plus LD with the lead SNP at r2 >= 0.5 and 0.2
       - genes: every gene in the interval ranked by minimum P (flank 2 kb) and by distance
       Confirm, or change any of these?

USER:  Confirmed.

AGENT: [record_decision → run_snp_qc → calculate_kinship → run_gwas_lmm →
       calculate_lambda → detect_qtl_regions → define_ld_interval ×2 →
       parse_gtf → rank_genes_in_region]
       trait_A: N = <n>, lambda_GC = <value>; <k> SNPs pass Bonferroni.
       Interval chr<c>:<start>-<end> (cluster), <start2>-<end2> (LD r2 >= 0.5);
       <m> genes ranked in results/qtl/trait_A.genes_ranked.csv.
       Continue with candidate prioritization (qtl-to-target)?
```
