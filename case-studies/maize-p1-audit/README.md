# Audited Maize *p1* Case Study: Harness, Scoring Scripts & Metadata

This directory contains the lightweight execution harness, prompts, scoring scripts, software environment specifications, input SHA-256 manifests, and run index supporting the audited maize *pericarp color1* (*p1*) positive-control reproduction and prespecified blinded pilot in:

> Xu, F., Wu, T., Cheng, Q., Zhang, L., Wang, X., & Yan, J. (2026). Reframing the discovery frontier in plant genomics through auditable agents.

## Companion Components

1. **Tool-agnostic benchmark specification**: [`benchmarks/plantagentbench-spec/`](../../benchmarks/plantagentbench-spec/) contains the complete PlantAgentBench v0.1 specification (`SPEC.md`), task-card JSON schema, reference Python scorer + unit tests, maize task cards, and preregistration/deviation records. Although distributed alongside this repository for single-entry reproducibility, PlantAgentBench is designed as a backend-independent community specification.
2. **Full audited maize *p1* evidence package** (all 28 run transcripts, Workflow Run RO-Crate provenance archives, full GWAS/MR result tables, and sensitivity analyses): Attached as **`maize_p1_evidence_package_v1.0.tar.gz`** (`133.4 MB`, SHA-256 `0d3cea818631a550f9d7ab68e9c4bd047eddbff17aebc3b369487afcee41edd1`) in GitHub Release **`v2.0.0`** of `https://github.com/CrazyHsu/MRBIGR2` and permanently archived on Zenodo.
3. **Original maize datasets**: Permanently archived in the MRBIGR public data release (`https://doi.org/10.5281/zenodo.13955396`), verified via `inputs_metadata/manifests/*.sha256.txt`.
4. **Software version pinning**: All formal maize *p1* agent runs were executed with MRBIGR2 commit `830519c` (tagged `case-p1-830519c`). Commit `2dbd50d` subsequently fixed gene-file header parsing discovered during post-run audit and is included in release `v2.0.0`.
