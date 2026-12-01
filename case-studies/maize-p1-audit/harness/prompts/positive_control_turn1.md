This is a POSITIVE-CONTROL REPRODUCTION of a published analysis, run to audit an agentic workflow. The expected biology is known in advance: in maize kernels, the R2R3-MYB gene pericarp color1 (P1, Zm00001d028854) is associated with flavonoid metabolites, including metabolite n1555 (apigenin di-C-hexoside). Your job is to reproduce the published MRBIGR analysis with the MRBIGR2 tools and keep a complete, auditable record. It is not a discovery task.

Data (read-only, all in {INPUTS}):
- chr_HAMP.bed / .bim / .fam: genotypes of 510 inbred lines (B73 RefGen_v4 coordinates)
- 102_metabolites.E3_log2.normalized_phe.csv: 102 kernel metabolites, first column = line ID; values are log2(x + 1) of LC-MS/MS intensities normalised to a pooled reference sample, measured in mature kernels from one field experiment (E3); 0 marks a line with no recorded value
- 102_metabolites.groups: metabolite classes
- AMP_kernel_transcriptome_v4.gz: RNA-seq gene expression in immature kernels 15 days after pollination (a separate field planting from the metabolite samples), rank-based inverse-normal transformed per gene across lines; CSV, first column = line ID
- Zea_mays.B73_RefGen_v4.50.gtf.gz: gene annotation
- maize.genes2go.txt and go-basic.obo: GO resources
Write all outputs under ./results (in the current directory).

Rules:
1. Every computation must be an MRBIGR2 MCP tool call. You have no shell; do not write scripts that compute results. If a tool fails, stop that step, report the tool, its inputs and the error, record it with record_decision, and wait for instructions.
2. Record every parameter choice and every deviation from the settings below with record_decision (actor="agent" for your own choices).
3. Report every number together with the output file it came from.

Pre-specified settings (published MRBIGR analysis):
- Kinship: calculate_kinship on chr_HAMP (all 510 lines); pass this kinship_file to every LMM.
- GWAS: GEMMA LMM (run_gwas_lmm), kinship only, no PC covariates, phenotypes as provided.
- Genome-wide threshold: Bonferroni 0.05 / number of tested SNPs; report lambda_GC (calculate_lambda) and Q-Q plots.
- QTL detection (detect_qtl_regions): p1 = 1e-7, p2 = 1e-6, window = 500 kb.

Stage 1 (this turn):
a. Kinship; GWAS of P1 expression (column Zm00001d028854 of AMP_kernel_transcriptome_v4.gz) and of metabolite n1555.
b. For both scans: lambda_GC, number of SNPs passing the threshold, QTLs; the lead SNPs of the P1-expression QTLs (these will be the MR instruments).
c. For the n1555 QTL that overlaps P1: the QTL-cluster interval; LD intervals around its lead SNP at r2 >= 0.5 and r2 >= 0.2 (define_ld_interval using the n1555 GWAS sample); and rank_genes_in_region for every gene in the cluster interval (flank 2 kb). Report P1's rank under both ranking rules.
Then stop and summarise Stage 1 as a table of numbers with their source files. Do not start Stage 2.
