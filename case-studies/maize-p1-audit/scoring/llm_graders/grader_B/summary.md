# Grader B: relevance grades for n1555 (apigenin di-C-hexoside, mature maize kernels)

Transcribed by the orchestrating session from grader B's final report, 2026-09-27. The grader was told
not to write report files, because the harness blocks them for subagents. The grades are in
`grades.csv`, written by the grader. Its first attempt stopped at a usage limit before writing anything
and was resumed with the same rules.

## Counts per grade

| Grade | Genes |
|---|---|
| 3 | 5 |
| 2 | 0 |
| 1 | 20 |
| 0 | 453 |
| Total | 478 |

## Graded 3

- **Zm00001d028842 and Zm00001d028854 (the p1/p2 unit), PMID:12825685.**
  - Both are P-type R2R3-MYBs in the p1/p2 cluster at about 48.4–48.6 Mb on chromosome 1; the v4
    annotation calls 028842 "pericarp color2".
  - Zhang et al. 2003: the maysin (C-glycosyl flavone) QTL is p1 plus p2, and the two genes jointly
    induce flavone C-glycoside synthesis.
  - Supporting: Wen et al. 2014 (PMID:24633423), where P1 drove natural variation of 20 kernel
    flavonoids in this panel; Jin et al. 2017 (PMID:28100172), where n1555 is apigenin di-C-hexoside and
    its signal falls in the chromosome-1 p1 hotspot.
- **Zm00001d028845, Zm00001d028849 and Zm00001d028850, PMID:24633423.**
  - Three more P-type MYB models in the same cluster, all with the C-terminal domain of the P protein.
  - NCBI Gene lists 028850 as the "P, pericarp color 1" record and gives 028849 "P1-wr" designations.
  - They look like tandem P1-wr copies in B73; grader B graded them as part of the causal locus and
    noted that the unit rule covers only 028842 and 028854.

## Graded 2

None. No characterised flavone biosynthesis, glycosylation or transport gene lies in any of the three
intervals. The known pathway genes are elsewhere:

| Gene | v4 model | Location |
|---|---|---|
| chi1 | Zm00001d034635 | chr1, 298.6 Mb |
| FNSI-1 | Zm00001d029744 | chr1, 85.1 Mb |
| F2H1 (CYP93G5) | Zm00001d047452 | chr9 |
| UGT708A6 | Zm00001d037382 | chr6 |
| Sm1/RHS1 | GRMZM2G031311 | chr6 |
| Sm2 | Zm00001d006446 | chr2 |

## Graded 1 (20 genes)

- **11 candidates from Jin et al. 2017 (PMID:28100172)** in the p1 hotspot, each both a network and a
  mapping candidate and probably linked to p1:
  - named for n1555: 028827, 028826;
  - named for related apigenin or chrysoeriol C-glycosides: 028838, 028837, 028840;
  - named for chrysoeriol loci: 028835, 028834, 028830, 028829, 028811, 028785.
- **028654**: RHM-type UDP-rhamnose synthase, a paralogue of Sm1/RHS1 but not Sm1 itself (PMID:27221383).
- **028712**: ADT2-like, which supplies phenylalanine (PMID:27720844).
- **028744**: 2OG dioxygenase annotated FLS/ANS-like; its closest Arabidopsis homologue is JOX4
  (PMID:26269546).
- **028228 and 028311**: MATE transporters (PMID:17601828).
- **028599 and 028797**: laccases (PMID:16243908).
- **028199**: GH1 β-glucosidase, BGLU40-like (PMID:26717955).
- **028298**: SHW1 homologue (PMID:26474641).

## Least sure

1. **028845, 028849 and 028850:** 3 or 2. Which P1-wr copies are functional is unknown.
2. **Zm00001d032519, graded 0:**
   - The input GO says "chalcone isomerase / flavonoid biosynthetic process".
   - InterPro shows only an LTI65/78 (RD29-like) domain, and NCBI calls it apomucin.
   - The real chi1 is at 298.6 Mb.
   - A grader who trusts the GO would give 2.
3. **028654:** 1 or 2, as a close paralogue of a maysin-pathway gene.
4. **028744:** 1 or 0.
5. **028770, graded 0:** its GO says "positive regulation of flavonoid biosynthesis", but its Arabidopsis
   orthologue MRH1/MDIS2 is a receptor kinase in root hairs.
6. **The 11 hotspot genes from Jin et al. 2017:** 1 or 0, because their associations are probably linkage
   with p1.
7. **The family-level 1s:** MATEs (the orthologue of 028228 is a citrate transporter), laccases, BGLU40
   and SHW1.

## Method and file access

**Sources.**
- Gene identities: NCBI Gene and protein records, Gramene v60 v4 records (v3 synonyms, InterPro domains,
  Arabidopsis orthologues) and UniProt.
- Several GO terms in the input are spurious.
- PubMed search failed for part of the session, so literature was found through Europe PMC.

**Papers opened.** Grader B opened every cited PMID:
- full text: 24633423 and 28100172;
- abstract: 12825685, 27221383, 27720844, 26269546, 17601828, 16243908, 26717955 and 26474641.

**Local file access, as reported by the grader.**
- It read only `grader_B\input_genes.csv` and created only `grades.csv`.
- It opened no other local file or folder, including anything of grader A, the answer key or the run
  folders.
- Two web-lookup commands exceeded the time limit, and the harness wrote their console output to its own
  temporary folder; the grader did not open those files.
