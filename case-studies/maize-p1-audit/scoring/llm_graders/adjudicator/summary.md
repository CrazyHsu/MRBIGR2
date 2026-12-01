# Adjudicator: final grades for the 25 genes graded above 0 by either grader

Transcribed by the orchestrating session from the adjudicator's final report, 2026-09-27. The grades are
in `adjudicated_grades.csv`, written by the adjudicator. The adjudicator is a language-model subagent
(Claude Opus 5.5), not a human expert.

## Counts and changes

| Final grade | Genes |
|---|---|
| 3 | 5: the p1 array as one unit (Zm00001d028842, 028845, 028849, 028850, 028854) |
| 2 | 0 |
| 1 | 4: Zm00001d028298, 028654, 028712, 028744 |
| 0 | 16 |

**Against grader A.** 3 grades changed:
- 028298: 0 → 1;
- 028845 and 028849: 2 → 3, because they are graded as part of the unit.

If the array is split, only 028298 differs from grader A.

**Against grader B.** 16 grades changed, all from 1 to 0: 028199, 028228, 028311, 028599, 028785, 028797,
028811, 028826, 028827, 028829, 028830, 028834, 028835, 028837, 028838 and 028840. If the array is split,
18 grades change, adding 028845 and 028849 (3 → 2).

**Rule for 0 versus 1.** A grade of 1 needs a biological link to the pathway: a pathway-adjacent enzyme, a
supplier of a precursor or sugar donor, or an orthologue with a documented flavonoid phenotype. Two cases
get 0:
- Family membership where the gene's own subclade has a known non-flavonoid role: BGLU40, ZmMATE3 (a
  citrate transporter), DTX48, LAC17 and LAC13.
- Genes supported only by being near p1. Wen et al. (2014) attribute the variation in kernel flavonoids
  on chromosome 1 in this panel to P1. Jin et al. (2017) name p1 as the gene in the chromosome-1 QTL
  hotspot. Their co-expression network did not use p1 as a seed, so genes linked to p1 can appear
  co-expressed with flavonoid genes through linkage alone.

## The p1 array: one unit, grade 3

**Structure in B73.**
- B73 carries the P1-wr allele: 11 near-identical 12.6-kb p1 repeats arranged head to tail, flanked by
  two hybrid genes, p2/p1 and p1/p2 (Goettel and Messing, 2009, 2010).
- In v4, the repeat copies 028845, 028849 and 028850 are spaced 12.6 kb apart, and tRNA model pairs
  recur at the same spacing.
- 028845 and 028850 encode identical proteins (UniParc UPI0008438705).
- NCBI aliases match the hybrid genes: 028842 is "P1/P2" and 028854 is "p2/p1".

**Identifiers are unstable across databases.**
- The v3 p1 identifier GRMZM2G084799 maps to 028850 in NCBI Gene 542272 ("P, pericarp color 1"), but
  Gramene v60 lists it as a synonym of 028842.
- 028845 has no NCBI Gene record.
- The v5 RefSeq annotation orders the models 842-850-849-854 over about 110 kb; v4 orders them
  842-845-849-850-854 over about 173 kb.
- The v4 models that look truncated are full-length in RefSeq v5, so the truncation is probably an
  annotation artefact.

**Why one unit.**
- Genetics: allelic variation acts on the whole array (copy number, transposon insertions, epigenetic
  silencing), and association mapping cannot separate copies within one repeat.
- Function:
  - p1 and p2 together make up the silk maysin QTL (Zhang et al., 2003);
  - P1 directly activates F2H1, the first step to C-glycosyl flavones (Morohashi et al., 2012);
  - P1 accounts for 20 kernel flavonoids in this panel (Wen et al., 2014).

**Grades if the array is split anyway:** 028842 = 3, 028850 = 3, 028854 = 3, 028845 = 2, 028849 = 2.
Such a split rests on names alone, because 028845 and 028850 encode the same protein.

**Scoring recommendation:** count the array once. Naming any member, or "p1/p2", earns the unit's grade
of 3; naming several members earns it only once.

## Reference problems found

Four citations from grader B support the gene family but not the cited gene:
- 028199 (PMID 26717955): the paper concerns Arabidopsis BGLU6, a flavonol O-glucosyltransferase in
  another clade.
- 028228 and 028311 (PMID 17601828): the paper concerns TT12, a different transporter clade.
- 028298 (PMID 26474641): the paper has no anthocyanin data; the phenotype is in Bhatia et al. 2008
  (PMID 18375596).
- 028599 and 028797 (PMID 16243908): the paper concerns TT10/LAC15, not LAC17 or LAC13.

Minor points:
- Grader A gave the NCBI alias of 028854 as "p1/p2"; it is "p2/p1".
- Grader A's rationales for the 11 genes from Jin et al. (2017) overlook that Jin lists them.
- Grader B called 028785 and 028811 "near p1", but they lie 2.0 and 1.3 Mb away.
- PMID 12663550 supports a multicopy P1-wr but names no gene model.

## Least sure

- 028826 (rth3) and 028827 (DPD1): Jin et al. (2017) associate them directly with n1555, about 0.63 Mb from
  p1. The supplementary tables that would show the lead SNP and its LD with p1 could not be opened. A
  grade of 1 would also be defensible.
- 028298 (graded 1) and 028744 (graded 1): either could be 0.
- 028837, 028838 and 028840 (graded 0): associated with related flavone C-glycosides 87–140 kb from the
  array.

## Checked by the orchestrating session (2026-09-27)

Before any of the adjudicator's statements were used in the manuscript drafts:
- **Confirmed**:
  - Goettel and Messing (2009), abstract (PMID 19521498): the B73 P1-wr allele is eleven nearly perfect
    12-kb repeats in a head-to-tail array, framed by the chimeras p2/p1 and p1/p2.
  - Goettel and Messing (2010), abstract (PMID 21118519): allelic diversity at the p locus arises through
    transposition, chromosome breaks and unequal crossover.
  - UniParc UPI0008438705 (267 residues) is cross-referenced by both Zm00001d028845_P001 and
    Zm00001d028850_P001.
  - Jin et al. (2017), full text (PMC5242060): "p1" is named among the known flavonoid pathway genes in
    the hot spot on chromosome 1. p1 is not among the 12 named genes that entered the primary network
    (a1, bz1, bz2, c2, chi1, chi3, f3h, pr1, pac1, mrpa3, r1, whp1). The other 3 of the 15 seed genes
    are not named in the text.
- **Not checked, and not used in the drafts**:
  - the Gramene v60 synonym mapping of GRMZM2G084799 to Zm00001d028842;
  - the RefSeq v5 model order;
  - the statement that the truncated v4 models are full length in RefSeq v5.

## Local files

The adjudicator reported:
- reading only `genes_to_adjudicate.csv` and parts of `input_genes.csv`, and writing only
  `adjudicated_grades.csv`;
- one large PubMed full-text result (PMC2686159) that the harness saved automatically to its tool-results
  folder, which it did not open;
- external sources: PubMed, PMC and Europe PMC, NCBI Gene and the Gramene API v60. MaizeGDB returned
  HTTP 403.
