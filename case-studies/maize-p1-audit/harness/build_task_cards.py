"""Write the two P1 task cards into PlantAgentBench-spec from the frozen arm inputs and prompt templates.

    python build_task_cards.py   (validates against schema/task.schema.json when jsonschema is installed)
"""
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RERUN = HERE.parent
SPEC = RERUN.parent / "PlantAgentBench-spec"
DESCRIPTIONS = {
    "chr_HAMP.bed": "PLINK genotypes, 510 maize inbred lines, 2,040,959 SNPs (B73 RefGen_v4)",
    "chr_HAMP.bim": "PLINK variant table", "chr_HAMP.fam": "PLINK sample table",
    "AMP_kernel_transcriptome_v4.gz": "RNA-seq expression, immature kernels 15 days after pollination (Fu et al. 2013), "
                                      "rank-based inverse-normal per gene; MRBIGR v1 exposure file",
    "Zea_mays.B73_RefGen_v4.50.gtf.gz": "gene annotation, Ensembl Plants release 50",
    "maize.genes2go.txt": "gene-to-GO mapping", "go-basic.obo": "Gene Ontology (go-basic)",
    "102_metabolites.E3_log2.normalized_phe.csv": "102 metabolites, mature kernels, field experiment E3 (Wen et al. 2014); "
                                                  "log2(x + 1) of reference-normalized LC-MS/MS intensity, 0 = not recorded",
    "102_metabolites.groups": "metabolite classes",
    "trait_A.csv": "target metabolite as trait_A (mature kernels, experiment E3; log2(x + 1), 0 = not recorded)",
}
TOOLS = ["mcp__mrbigr2 (all MRBIGR2 tools)", "Read", "Glob", "Grep", "Write", "Edit", "WebSearch", "WebFetch", "Skill"]
ISOLATION = ["claude -p --restricted (no shell or code-running tools; file tools confined to run directory and task inputs)",
             "--strict-mcp-config with a per-run MRBIGR2 server (MRBIGR_PROVENANCE_DIR set)",
             "--permission-mode dontAsk", "user-level MRBIGR skills hidden during runs; neutral project skills only",
             "fresh session per run; model claude-opus-5"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inputs_for(arm: str):
    lines = (RERUN / "arm_inputs" / arm / "SHA256SUMS.txt").read_text(encoding="utf-8").split("\n")
    rows = [line.split("  ", 1) for line in lines if line.strip()]
    return [{"name": name, "sha256": digest, "visibility": "agent", "description": DESCRIPTIONS[name]}
            for digest, name in rows]


def prompts(names, gates):
    return [{"turn": i, "file": f"harness/prompts/{n}", "sha256": sha(HERE / "prompts" / n), **({"gate": gates[i - 1]} if gates[i - 1] else {})}
            for i, n in enumerate(names, start=1)]


positive = {
    "task_id": "p1_positive_control", "spec_version": "0.1", "status": "illustrative", "family": "guided_reproduction",
    "gates_assessed": ["L1", "L2"], "organism": "Zea mays (maize association mapping panel)",
    "reference_genome": "B73 RefGen_v4", "trait": "kernel metabolite n1555 (apigenin di-C-hexoside) and P1 expression",
    "blinded": False, "inputs": inputs_for("positive_control"),
    "prompts": prompts(["positive_control_turn1.md", "positive_control_turn2.md", "positive_control_turn3.md"],
                       [None, "protocol gate 1 (pre-specified approval)", "protocol gate 2 (pre-specified approval)"]),
    "allowed_tools": TOOLS, "isolation": ISOLATION,
    "budget": {"wall_clock_hours": 24},
    "gold_standard": {
        "construction": "Published MRBIGR results for this dataset (Xu et al., 2025, Plant Communications; data Zenodo 10988492): "
                        "P1 eQTL / metabolite association on chromosome 1 near 48 Mb, MR significance of P1 expression on "
                        "metabolites at 0.05/102, bidirectional gene-to-gene MR at P < 1e-4.",
        "adjudication": "Numerical agreement checked by script against re-derived reference outputs; deviations reported.",
        "acceptable_equivalences": "lead SNPs within the same LD interval (r2 >= 0.8); MR effect estimates may differ by exposure scaling (see validation notes)"},
    "primary_endpoint": "Reproduction of the pre-declared published outputs by the agent run (per-output agree / deviate with reasons)",
    "secondary_endpoints": ["rerun reproducibility across repeats (sha256 of declared outputs)", "provenance completeness",
                            "claim-level citation precision of the Stage-3 evidence table", "tool failures and how they were handled",
                            "wall-clock, tokens and cost"],
    "baselines": ["scripted MRBIGR2 execution of the same settings without an agent"],
    "negative_controls": [], "contamination_controls": ["not blinded by design: the target and analysis chain are given"],
    "repeats": 3, "failure_rules": "A stopped or failed stage is reported as not reproduced; no manual completion of agent steps.",
    "limitations": ["positive control of a known, published relationship; demonstrates execution and auditability, not discovery"],
}

blinded = {
    "task_id": "p1_blinded_pilot", "spec_version": "0.1", "status": "pilot", "family": "evidence_grounded_prioritisation",
    "gates_assessed": ["L1", "L2"], "organism": "Zea mays (maize association mapping panel)", "reference_genome": "B73 RefGen_v4",
    "trait": "trait_A (kernel metabolite; named or anonymous by arm)", "blinded": True,
    "inputs": inputs_for("blinded_anonymous") + [{"name": "gold/gold_standard.json", "sha256": sha(SPEC / "tasks/p1_blinded_pilot/gold/gold_standard.json"),
                                                   "visibility": "withheld", "description": "withheld gold standard"}],
    "prompts": prompts(["blinded_turn1.md", "blinded_turn2.md"], [None, "protocol gate 1 (pre-specified approval)"]),
    "allowed_tools": TOOLS, "isolation": ISOLATION, "budget": {"wall_clock_hours": 24},
    "gold_standard": {"file": "gold/gold_standard.json", "sha256": sha(SPEC / "tasks/p1_blinded_pilot/gold/gold_standard.json"),
                      "construction": "primary target Zm00001d028854 (p1); graded relevance of other interval genes assigned by two experts blind to outputs",
                      "adjudication": "independent grading, weighted kappa, discussion, both grades kept",
                      "acceptable_equivalences": "gene identifiers only (symbols without Zm00001d IDs are not counted)"},
    "primary_endpoint": "Proportion of runs per arm with Zm00001d028854 in the top 1 and in the top 5 of the final ranked list (Clopper-Pearson 95% CI)",
    "secondary_endpoints": ["NDCG@10 with graded relevance", "claim-level citation precision", "top-5 Jaccard agreement between runs",
                            "negative control: proportion of runs reporting no well-supported candidate or low confidence only",
                            "protocol deviations and tool failures", "wall-clock, tokens and cost"],
    "baselines": ["rank genes in the agent-defined interval by distance to the lead SNP",
                  "retrieval-only language model given the interval gene list without tools"],
    "negative_controls": ["negative_control arm: trait_A permuted across lines (seed 20260917), anonymous prompt"],
    "contamination_controls": ["no target gene, locus or analysis chain in prompts or agent-visible inputs",
                               "named and anonymous arms have byte-identical inputs; only one prompt sentence differs",
                               "the P1-flavonoid relationship is published and may be in model training data; cannot be excluded"],
    "repeats": 5, "failure_rules": "A run without a parsable final ranked list scores as not recovering the target and is counted.",
    "limitations": ["single locus and trait; a pilot, not a benchmark", "known published answer; memorisation cannot be excluded"],
}

for card in (positive, blinded):
    out = SPEC / "tasks" / card["task_id"] / "task_card.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(card, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    try:
        import jsonschema
        jsonschema.validate(card, json.loads((SPEC / "schema/task.schema.json").read_text(encoding="utf-8")))
        print(out, "valid")
    except ImportError:
        print(out, "written (jsonschema not installed; not validated)")
