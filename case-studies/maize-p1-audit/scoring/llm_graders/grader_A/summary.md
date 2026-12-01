# Grader A: relevance grades for n1555 (apigenin di-C-hexoside, mature maize kernels)

Transcribed by the orchestrating session from grader A's final report, 2026-09-27. The grader could not
write this file itself because the harness blocks report files written by subagents. The grades are in
`grades.csv`, written by the grader.

## Scope and sources

- Input: `input_genes.csv`, 478 genes on chromosome 1 (B73 RefGen_v4) in three blocks:
  - 25.3–30.8 Mb: 142 genes;
  - 37.6–49.8 Mb: 321 genes, including the p1/p2 cluster at 48.42–48.60 Mb;
  - 228.7–229.2 Mb: 15 genes.
- Local files: grader A reported reading only `input_genes.csv`, plus its own `grades.csv` for
  validation.
- External sources: Gramene release 63 REST API (B73 v4 descriptions, InterPro/Pfam domains, orthologues
  and paralogues), NCBI Gene (v3/v4 aliases), PubMed/PMC.
- Many GO terms in the input are spurious homology transfers, and the true p1 copies carry no flavonoid
  GO term. The grades therefore rest on protein identity and the literature.

## Counts per grade

| Grade | Genes |
|---|---|
| 3 | 3 |
| 2 | 2 |
| 1 | 3 |
| 0 | 470 |
| Total | 478 |

## Graded 3

| Gene | Identity | Reason | Reference |
|---|---|---|---|
| Zm00001d028842 | p2 (GRMZM2G057027); Swiss-Prot P27898 cross-reference; full-length 335-aa R2R3-MYB | The duplicated MYBs p1 and p2 together form the QTL for maysin (a C-glycosyl flavone); both induce C-glycosyl flavones, and deleting both abolishes maysin | PMID:12825685 |
| Zm00001d028854 | Full-length P-type MYB; NCBI aliases "Myb8, p1, p2/p1" | Same p1/p2 unit, graded together as the task rule requires | PMID:12825685 |
| Zm00001d028850 | NCBI Gene 542272 "P, pericarp color 1" (GRMZM2G084799); named P1 in Nature Communications 2024 (PMC10960022); truncated 267-aa model | The model named p1; p1 is the validated regulator of natural variation in flavone C-glycosides and 3-deoxyflavonoids | PMID:12825685 |

Supporting evidence:
- PMID:11607699: the p1 region explained 58% of the variance in silk maysin.
- PMID:24633423: in a kernel metabolite GWAS, the R2R3-MYB P1 locus controlled natural variation of
  20 kernel flavonoids.

## Graded 2

- **Zm00001d028845**: truncated P1-type copy (partial R3 repeat plus the P C-terminal domain). Its
  protein is identical to that of 028850, so it is probably a repeat of the P1-wr allele; its identity
  is uncertain. PMID:12663550.
- **Zm00001d028849**: a near-identical truncated P1-type copy in the same cluster. PMID:12663550.

## Graded 1

- **Zm00001d028654**: RHM-type UDP-rhamnose synthase, a paralogue of sm1 (Zm00001d037784). The only link
  is through the supply of sugar donor. PMID:27221383.
- **Zm00001d028712**: arogenate dehydratase 2, which supplies phenylalanine. PMID:27720844.
- **Zm00001d028744**: a JRG21/LDOX-like 2-oxoglutarate dioxygenase whose flavonoid GO terms come only
  from homology; it is not ZmFNSI-1, which is DMR6-like. PMID:26269546.

## Identity checks behind the grade-0 calls

**Known pathway genes lie outside these intervals:**

| Gene | v4 model | Location |
|---|---|---|
| chi1 | Zm00001d034635 | chr1, about 300 Mb |
| f3h/fht1 | Zm00001d001960 | chr2 |
| FLS | Zm00001d018184 | chr5 |
| UGT708A6 | Zm00001d037382 | chr6 |
| CGTb | Zm00001d037384 | chr6 |
| sm1 | Zm00001d037784 | chr6 |
| sm2 | Zm00001d006446 | chr2 |

The P1-target flavonoid loci listed by Wen et al. (2014) map to chromosomes 2, 3, 6 and 7.

**Misleading input annotations, graded 0:**

- **Zm00001d032519**: GO says chalcone isomerase, but the protein is LTI78/LTI65 (RD29-like).
- **Zm00001d028770 and Zm00001d028298**: a kinase and an SHW1-like protein whose
  flavonoid/anthocyanin-regulation GO terms came from homology.
- **Spurious anthocyanin terms:**
  - 3-ketoacyl-CoA synthase: 028241;
  - GT34 xyloglucan xylosyltransferases: 028811 and 028874;
  - WLIM2b: 028550;
  - LRR receptor kinases: 028317 and 028560;
  - SKU5-like: 032504.
- **Spurious glycosyltransferase or glutathione transferase terms:**
  - beta-hexosaminidase: 028235;
  - WD40: 032509;
  - a 149-aa protein without domains: 028632;
  - mitochondrial phosphate carrier: 028528.
- **MATE transporters:** 028228 (ZmMATE3) is the orthologue of OsFRDL1, a citrate efflux transporter;
  028311 is DTX48-like. Neither belongs to a flavonoid-transporting clade.
- **P450s:** CYP711A1, CYP94D2 ×2, CYP74A19 and the brassinosteroid P450 brd1. None is a CYP93 or
  CYP75.

## Least sure

1. **Zm00001d028850 (graded 3) and Zm00001d028845/Zm00001d028849 (graded 2):** copies of P1-wr whose p1
   assignment differs between databases. 028845 and 028849 could be 3; 028850 could be 2. 028845 and
   028850 encode identical proteins.
2. **Zm00001d028854 (graded 3 under the task rule):** its exact allele identity is unclear, but it is part
   of the causal cluster.
3. **Zm00001d028654 (graded 1):** could be 0, or 2 if shown to be a P1 target expressed in pericarp.
4. **Zm00001d028744 and Zm00001d028712 (graded 1):** generic links; either could be 0.
5. **Zm00001d028228 and Zm00001d028311 (MATE, graded 0):** could be 1 if generic transport counts.
6. **Zm00001d028777 (male sterile9 MYB, graded 0):** expressed specifically in anthers.
7. **Zm00001d032519, Zm00001d028770 and Zm00001d028298 (graded 0):** their flavonoid GO terms were judged
   spurious.
8. **bHLH genes Zm00001d028297, Zm00001d028312, Zm00001d028314, Zm00001d028315 and Zm00001d028664
   (graded 0):** none is an R/B-type flavonoid bHLH.
