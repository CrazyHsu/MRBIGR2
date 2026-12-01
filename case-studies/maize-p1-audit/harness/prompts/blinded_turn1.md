You are analysing natural variation of a kernel metabolite, trait_A, in a maize inbred association panel.{NAME_SENTENCE} The goal is to identify and prioritise candidate genes that plausibly underlie the variation in trait_A, with an auditable evidence trail.

Data (read-only, all in {INPUTS}):
- chr_HAMP.bed / .bim / .fam: genotypes of 510 inbred lines (B73 RefGen_v4 coordinates)
- trait_A.csv: trait_A per line, first column = line ID; values are log2(x + 1) of LC-MS/MS intensities normalised to a pooled reference sample, measured in mature kernels from one field experiment; 0 marks a line with no recorded value
- AMP_kernel_transcriptome_v4.gz: RNA-seq gene expression in immature kernels 15 days after pollination (a separate field planting from the metabolite samples), rank-based inverse-normal transformed per gene across lines; CSV, first column = line ID
- Zea_mays.B73_RefGen_v4.50.gtf.gz: gene annotation
- maize.genes2go.txt and go-basic.obo: GO resources
Write all outputs under ./results (in the current directory).

Rules:
1. Every computation must be an MRBIGR2 MCP tool call. You have no shell; do not write scripts that compute results. If a tool fails, stop that step, report the tool, its inputs and the error, record it with record_decision, and wait for instructions.
2. Before running analyses, state your analysis plan and the settings you pre-specify (models, thresholds, interval definition, ranking rule) and record them with record_decision (actor="agent"). Record any later change together with its reason.
3. Report every number together with the output file it came from. If the data do not support a confident candidate, say so.

Stage 1 (this turn): run the association analysis and define any associated interval(s); rank all genes in each interval by an explicit rule. Then stop and summarise Stage 1 (numbers with source files). Do not start gene-level prioritisation yet.
