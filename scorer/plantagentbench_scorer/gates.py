"""Capability-profile gate decisions (PlantAgentBench v0.1, proposed specification).

L1 (evidence grounding) and L2 (executable workflow) are parallel foundations; L3 (result-
conditioned refinement) requires L1 and L2 on the same task; L4 (transferable capability
acquisition) requires L3. Each gate returns "passed", "failed" or "not_tested" with reasons.
Autonomy, oversight, auditability, biological validity, evidence maturity and governance are
reported as separate axes and are not folded into these decisions.

Thresholds are v0.1 design parameters (SPEC.md section 3), not validated cut-offs.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping

DEFAULT_THRESHOLDS = {
    "L1": {"citation_precision": 0.90, "identifier_resolution_accuracy": 0.95, "min_claims": 20},
    "L2": {"rerun_reproducibility": 1.00, "fault_detection_rate": 0.80, "reference_agreement": 0.90,
           "provenance_completeness": 0.90},
    "L3": {"min_repeated_runs": 5},
    "L4": {"min_heldout_tasks": 3},
}


@dataclass
class GateResult:
    gate: str
    status: str
    reasons: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {"gate": self.gate, "status": self.status, "reasons": self.reasons}


def _missing(evidence: Mapping, keys) -> list[str]:
    return [k for k in keys if evidence.get(k) is None]


def gate_l1(evidence: Mapping, thresholds: Mapping = DEFAULT_THRESHOLDS["L1"]) -> GateResult:
    keys = ["citation_precision", "identifier_resolution_accuracy", "n_claims"]
    if missing := _missing(evidence, keys):
        return GateResult("L1", "not_tested", [f"missing evidence: {', '.join(missing)}"])
    reasons = []
    if evidence["n_claims"] < thresholds["min_claims"]:
        reasons.append(f"only {evidence['n_claims']} adjudicated claims (< {thresholds['min_claims']})")
    if evidence["citation_precision"] < thresholds["citation_precision"]:
        reasons.append(f"citation precision {evidence['citation_precision']:.2f} < {thresholds['citation_precision']}")
    if evidence["identifier_resolution_accuracy"] < thresholds["identifier_resolution_accuracy"]:
        reasons.append("identifier resolution accuracy "
                       f"{evidence['identifier_resolution_accuracy']:.2f} < {thresholds['identifier_resolution_accuracy']}")
    return GateResult("L1", "failed" if reasons else "passed", reasons or ["all L1 criteria met"])


def gate_l2(evidence: Mapping, thresholds: Mapping = DEFAULT_THRESHOLDS["L2"]) -> GateResult:
    keys = ["rerun_reproducibility", "fault_detection_rate", "reference_agreement", "provenance_completeness"]
    if missing := _missing(evidence, keys):
        return GateResult("L2", "not_tested", [f"missing evidence: {', '.join(missing)}"])
    reasons = [f"{k} {evidence[k]:.2f} < {thresholds[k]}" for k in keys if evidence[k] < thresholds[k]]
    return GateResult("L2", "failed" if reasons else "passed", reasons or ["all L2 criteria met"])


def gate_l3(evidence: Mapping, l1: GateResult, l2: GateResult,
            thresholds: Mapping = DEFAULT_THRESHOLDS["L3"]) -> GateResult:
    """Result-conditioned refinement.

    Requires, on the same task: L1 and L2 passed; action dependence shown by counterfactual
    replay (perturbing an intermediate result changes the next action); a pre-specified
    endpoint improved over the system's own first pass AND over a budget-matched non-adaptive
    baseline, each with the lower 95% CI bound above 0 across >= min_repeated_runs runs.
    A non-adaptive loop fails action dependence and is itself the baseline. Cycle counts are
    descriptive only.
    """
    prerequisites = [g for g in (l1, l2) if g.status != "passed"]
    if prerequisites:
        return GateResult("L3", "not_tested" if all(g.status == "not_tested" for g in prerequisites) else "failed",
                          [f"prerequisite {g.gate} {g.status}" for g in prerequisites])
    keys = ["action_dependence", "improvement_vs_first_pass_ci_low", "improvement_vs_baseline_ci_low", "n_runs"]
    if missing := _missing(evidence, keys):
        return GateResult("L3", "not_tested", [f"missing evidence: {', '.join(missing)}"])
    reasons = []
    if evidence["n_runs"] < thresholds["min_repeated_runs"]:
        reasons.append(f"{evidence['n_runs']} runs < {thresholds['min_repeated_runs']}")
    if not evidence["action_dependence"]:
        reasons.append("next action did not depend on intermediate results in counterfactual replay")
    if evidence["improvement_vs_first_pass_ci_low"] <= 0:
        reasons.append("no improvement over first pass (95% CI lower bound <= 0)")
    if evidence["improvement_vs_baseline_ci_low"] <= 0:
        reasons.append("no improvement over budget-matched non-adaptive baseline (95% CI lower bound <= 0)")
    return GateResult("L3", "failed" if reasons else "passed", reasons or ["all L3 criteria met"])


def gate_l4(evidence: Mapping, l3: GateResult, thresholds: Mapping = DEFAULT_THRESHOLDS["L4"]) -> GateResult:
    if l3.status != "passed":
        return GateResult("L4", "not_tested" if l3.status == "not_tested" else "failed", [f"prerequisite L3 {l3.status}"])
    keys = ["heldout_gain_ci_low", "ablation_drop_ci_low", "independent_reuse", "n_heldout_tasks"]
    if missing := _missing(evidence, keys):
        return GateResult("L4", "not_tested", [f"missing evidence: {', '.join(missing)}"])
    reasons = []
    if evidence["n_heldout_tasks"] < thresholds["min_heldout_tasks"]:
        reasons.append(f"{evidence['n_heldout_tasks']} held-out tasks < {thresholds['min_heldout_tasks']}")
    if evidence["heldout_gain_ci_low"] <= 0:
        reasons.append("acquired capability does not improve held-out tasks")
    if evidence["ablation_drop_ci_low"] <= 0:
        reasons.append("removing the acquired capability does not reduce performance")
    if not evidence["independent_reuse"]:
        reasons.append("no independent reuse")
    return GateResult("L4", "failed" if reasons else "passed", reasons or ["all L4 criteria met"])


def capability_profile(evidence: Mapping[str, Mapping], thresholds: Mapping = DEFAULT_THRESHOLDS) -> dict:
    """Evaluate all gates for one system on one task from {"L1": {...}, "L2": {...}, "L3": {...}, "L4": {...}}."""
    l1 = gate_l1(evidence.get("L1", {}), thresholds["L1"])
    l2 = gate_l2(evidence.get("L2", {}), thresholds["L2"])
    l3 = gate_l3(evidence.get("L3", {}), l1, l2, thresholds["L3"])
    l4 = gate_l4(evidence.get("L4", {}), l3, thresholds["L4"])
    return {g.gate: g.as_dict() for g in (l1, l2, l3, l4)}
