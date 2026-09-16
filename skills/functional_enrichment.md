---
name: functional-enrichment
description: >
  Run GO / KEGG over-representation or GSEA on a gene list or ranked list
  against an explicit background, report every tested term with adjusted P,
  and produce tables and plots. Triggers on intent like "what pathways are
  these genes enriched in?", "GO enrichment of my candidate genes".
tags: [go, kegg, gsea, enrichment, interactive]
mcps: [go_mcp, anno_mcp]
---

# functional-enrichment

Takes a foreground gene list with an explicit background (or a ranked list)
and produces GO / KEGG / GSEA results with the versions of every resource,
the full term table and correctly labelled plots.

## When to use

Trigger on:
- "What pathways are these genes enriched in?"
- "GO enrichment on this list."
- "Run GSEA with this ranking."

Do **not** use this skill to:
- Discover genes in the first place (use `gwas-pipeline` or `qtl-to-target`).
- Build a causal network (use `causal-network`).

## Inputs

| Key | Required | Default | Note |
|---|---|---|---|
| `gene_list` | yes (one of) | — | foreground genes |
| `ranked_list` | yes (one of) | — | CSV with gene + numeric ranking column |
| `background` | strongly recommended | — | the genes that could have been selected (e.g. all genes tested in the screen) |
| `gene_sets_file` | yes (local mode) | — | gene → GO mapping (e.g. genes2go) |
| `go_obo_file` | yes (local mode) | — | go-basic.obo; record its data-version |
| `p_threshold` | no | 0.05 | BH-adjusted |
| `output_dir` | no | `output/enrich_<timestamp>` | |

## Interaction checkpoints

Record each answer with `record_decision` when available.

1. **Foreground rule.** "Which rule defined the gene list (source file, statistic,
   threshold)?" — write it into the report.
2. **Background.** "Use the genes tested in the upstream screen as background?"
   (default; the whole-genome annotation inflates enrichment for screens run on
   expressed genes only)
3. **Ontologies.** "BP only, or BP / MF / CC?"
4. **Reporting.** "Report all tested terms, and mark significance at BH < 0.05?"

## Steps

**Hard-stop rule:** on any tool error or `failed` status, stop, report and record.

1. **ID check**
   - Report how many foreground and background genes map to the gene-set file.
     If < 30 % map, stop and ask.

2. **Over-representation**
   - `run_go_enrichment(gene_list, mode='local', gene_sets_file=..., background_genes=...,
     pvalue_cutoff=1, qvalue_cutoff=1)` so the full table is kept; auto-download of
     the OBO must be off and `go_obo_file` given.
   - Report per term: GO ID, name, ontology, overlap (k / term size), foreground and
     background sizes, fold enrichment, P, BH-adjusted P, genes.

3. **GSEA** (ranked input only)
   - `run_gsea_analysis(ranked_list, ...)` with ≥ 1000 permutations.

4. **Plots and report**
   - `plot_go_enrichment` on terms with BH < threshold. Axis labels must state
     whether raw or adjusted P is plotted; do not display non-significant terms as
     significant (show them, if at all, clearly marked).
   - Summarise: foreground rule, background definition and size, resource versions,
     number of significant terms and the top terms with adjusted P.

## Outputs

```
<output_dir>/
├── go_terms_all.csv          # every tested term
├── go_terms_significant.csv
├── figures/go_significant.png
└── run_summary.json          # rule, background, versions, counts
```

## Failure modes

| Condition | Agent behaviour |
|---|---|
| ID-mapping hit rate < 30 % | Stop; ask which ID system the list uses. |
| Gene list < 5 | Refuse over-representation; suggest GSEA if a ranking exists. |
| No term with BH < 0.05 | Report that plainly; show the top terms with their adjusted P, labelled non-significant. |
| No background available | Warn that the default background may inflate enrichment; ask before continuing. |

## Example dialog

```
USER:  Enrich the genes in results/screen/selected.csv (column gene) against all
       genes tested in that screen (results/screen/tested.csv).

AGENT: Foreground: <k> genes (rule taken from the screen summary). Background: <n>
       tested genes; <k1>/<k> and <n1>/<n> map to the GO file (go-basic data-version
       <date>). Running BP / MF / CC with BH correction and keeping all terms. OK?

USER:  Yes.

AGENT: [record_decision → run_go_enrichment → plot_go_enrichment]
       <s> terms pass BH < 0.05 (table: results/enrich/go_terms_significant.csv);
       the plot shows -log10(BH-adjusted P) for those terms only.
```
