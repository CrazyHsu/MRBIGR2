# Worked gate assignment: maize p1 positive control

Rerun reproducibility (2 declared outputs x 6 runs): 1.00
MR estimates at chr1.s_48424403, max |difference| from single agent formal01: single agent formal02 0; single agent formal03 0; knowledge agent + skill agent formal01 0; knowledge agent + skill agent formal02 0.00053; knowledge agent + skill agent formal04 0
Reference agreement (single agent formal01 vs MRBIGR, 102 metabolites): Lin's CCC 0.997, Pearson r 1.0000, mean bias 0.023, sign concordance 1.00, slope 0.929; LD-aware locus recall 1.00
Provenance completeness per run: single agent formal01 1.000 (115/115), single agent formal02 1.000 (126/126), single agent formal03 1.000 (121/121), knowledge agent + skill agent formal01 1.000 (194/194), knowledge agent + skill agent formal02 1.000 (253/253), knowledge agent + skill agent formal04 1.000 (222/222)

| Gate | Status | Reasons |
|---|---|---|
| L1 | not_tested | missing evidence: citation_precision, identifier_resolution_accuracy, n_claims |
| L2 | not_tested | missing evidence: fault_detection_rate |
| L3 | not_tested | prerequisite L1 not_tested; prerequisite L2 not_tested |
| L4 | not_tested | prerequisite L3 not_tested |
