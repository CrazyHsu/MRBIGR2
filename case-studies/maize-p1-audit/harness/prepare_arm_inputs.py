"""Build the agent-visible input folder of each evaluation arm from the frozen inputs.

    python prepare_arm_inputs.py

Arms (P1_rerun/arm_inputs/<arm>/, one independent copy each):
  positive_control   full metabolite matrix + groups + v1 expression file (target named in the prompt)
  blinded_named      trait_A.csv = target metabolite only; the prompt gives the metabolite name
  blinded_anonymous  identical files to blinded_named; the prompt gives no name
  negative_control   trait_A.csv with the target values permuted across samples (fixed seed)
Common to all: genotypes, expression matrix, GTF, gene-to-GO mapping, go-basic.obo.

What each arm is derived from (source column, permutation seed) is written to
P1_rerun/arm_meta/<arm>.json, which is outside every agent-visible directory.
"""
import hashlib
import json
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
RERUN = HERE.parent
FROZEN = RERUN / "inputs"
ARMS = RERUN / "arm_inputs"
META = RERUN / "arm_meta"
TARGET_COLUMN = "n1555"
NEUTRAL_NAME = "trait_A"
PERMUTATION_SEED = 20260917

COMMON = ["chr_HAMP.bed", "chr_HAMP.bim", "chr_HAMP.fam", "AMP_kernel_transcriptome_v4.gz",
          "Zea_mays.B73_RefGen_v4.50.gtf.gz", "maize.genes2go.txt", "go-basic.obo"]
POSITIVE_ONLY = ["102_metabolites.E3_log2.normalized_phe.csv", "102_metabolites.groups"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def copy_files(names, dest):
    for name in names:
        shutil.copy2(FROZEN / name, dest / name)


def write_manifest(dest):
    lines = [f"{sha256(p)}  {p.name}" for p in sorted(dest.iterdir()) if p.is_file() and p.name != "SHA256SUMS.txt"]
    (dest / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    return {line.split("  ", 1)[1]: line.split("  ", 1)[0] for line in lines}


def main():
    metabolites = pd.read_csv(FROZEN / "102_metabolites.E3_log2.normalized_phe.csv", index_col=0)
    target = metabolites[[TARGET_COLUMN]].rename(columns={TARGET_COLUMN: NEUTRAL_NAME})
    target.index.name = "ID"

    rng = np.random.default_rng(PERMUTATION_SEED)
    permuted = target.copy()
    permuted[NEUTRAL_NAME] = rng.permutation(target[NEUTRAL_NAME].to_numpy())

    arms = {
        "positive_control": {"extra_files": POSITIVE_ONLY, "trait_table": None,
                             "derivation": "full 102-metabolite matrix; target named explicitly in the prompt"},
        "blinded_named": {"extra_files": [], "trait_table": target,
                          "derivation": f"{NEUTRAL_NAME} = {TARGET_COLUMN} values; metabolite name given in prompt"},
        "blinded_anonymous": {"extra_files": [], "trait_table": target,
                              "derivation": f"{NEUTRAL_NAME} = {TARGET_COLUMN} values; no name in prompt"},
        "negative_control": {"extra_files": [], "trait_table": permuted,
                             "derivation": f"{NEUTRAL_NAME} = {TARGET_COLUMN} values permuted across samples "
                                           f"(numpy default_rng seed {PERMUTATION_SEED}); anonymous prompt"},
    }
    META.mkdir(parents=True, exist_ok=True)
    for arm, spec in arms.items():
        dest = ARMS / arm
        if dest.exists():
            raise SystemExit(f"{dest} exists; remove it deliberately before rebuilding")
        dest.mkdir(parents=True)
        copy_files(COMMON + spec["extra_files"], dest)
        if spec["trait_table"] is not None:
            spec["trait_table"].to_csv(dest / f"{NEUTRAL_NAME}.csv")
        hashes = write_manifest(dest)
        meta = {
            "arm": arm,
            "created_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            "agent_visible_dir_wsl": "/mnt/e/工作项目/wanglab/ai_agent_for_biology/草稿/mp修订-20260916/"
                                     f"claude_修订_20260916/P1_rerun/arm_inputs/{arm}",
            "derivation": spec["derivation"],
            "source_frozen_manifest_sha256": sha256(FROZEN / "SHA256SUMS.txt"),
            "files_sha256": hashes,
        }
        if spec["trait_table"] is not None:
            meta["trait_n_samples"] = int(spec["trait_table"][NEUTRAL_NAME].notna().sum())
        if arm == "negative_control":
            meta["permutation_seed"] = PERMUTATION_SEED
            meta["correlation_with_original"] = float(np.corrcoef(target[NEUTRAL_NAME], permuted[NEUTRAL_NAME])[0, 1])
        (META / f"{arm}.json").write_text(json.dumps(meta, ensure_ascii=False, indent=2), encoding="utf-8")
        print(arm, len(hashes), "files")


if __name__ == "__main__":
    main()
