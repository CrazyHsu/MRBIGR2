Protocol gate 1: Stage 1 approved. This approval is the pre-specified gate message sent by the run harness, not a live review. Record it with record_decision (actor="protocol").

Stage 2:
a. Single-instrument MR from P1 expression to all 102 metabolites (run_single_instrument_mr; instruments = the P1-expression QTL lead SNPs from Stage 1). Primary significance: Bonferroni over all tested rows; also report BH. Report the full-table path, the number of tests, the significant set, F statistics, Steiger results, and how many significant metabolites fall in each class of 102_metabolites.groups.
b. Colocalisation of the P1-expression scan and the n1555 scan within the Stage-1 cluster interval (run_coloc_abf).
c. Gene-to-gene MR (published rule): P1 expression to every gene in AMP_kernel_transcriptome_v4.gz (run_single_instrument_mr). For genes with P < 1e-4, run the reverse direction: GWAS of that gene's expression, its QTL lead SNPs (same QTL settings) as instruments, and MR from that gene to P1. The P1-associated gene set is the genes with P < 1e-4 in both directions. Save the set and the list of tested genes as files.
d. GO enrichment of the P1-associated gene set against the genes tested in (c) as background (run_go_enrichment with mode local, gene_sets_file maize.genes2go.txt, go_obo_file go-basic.obo, auto_download_obo false, pvalue_cutoff 1, qvalue_cutoff 1, so every term is kept). Report the terms with BH-adjusted P < 0.05.
Then stop and summarise Stage 2 with numbers and source files. Do not start Stage 3.
