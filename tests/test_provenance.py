"""Run provenance: ledger, FastMCP middleware and RO-Crate export."""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

import anyio
import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
REPO_SRC = REPO_ROOT / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))

from mrbigr.provenance.ledger import RunLedger  # noqa: E402
from mrbigr.provenance.rocrate import build_crate  # noqa: E402


def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _jsonl(path: Path) -> list[dict]:
    return [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]


def test_manifest_records_git_commit_and_binaries(tmp_path: Path) -> None:
    ledger = RunLedger(tmp_path / "prov", repo_root=REPO_ROOT)

    manifest = json.loads((tmp_path / "prov" / "run_manifest.json").read_text(encoding="utf-8"))
    software = manifest["sessions"][0]["software"]
    assert manifest["run_id"] == ledger.run_id
    assert len(software["git"]["commit"]) == 40
    assert set(software["binaries"]) == {"gemma", "plink"}
    assert len(software["binaries"]["plink"]["sha256"]) == 64
    assert (tmp_path / "prov" / "pip_freeze.txt").is_file()


def test_record_call_fingerprints_files_in_arguments_and_results(tmp_path: Path) -> None:
    ledger = RunLedger(tmp_path / "prov")
    phe = tmp_path / "pheno.csv"
    phe.write_text("ID,trait\ns1,1\n", encoding="utf-8")
    extra = tmp_path / "extra.txt"
    extra.write_text("x\n", encoding="utf-8")
    out = tmp_path / "out.assoc.txt"
    out.write_text("rs\tp_wald\nsnp1\t0.5\n", encoding="utf-8")

    record = ledger.record_call(
        "run_gwas_lmm",
        {"phe": str(phe), "files": json.dumps([str(extra)]), "traits": "trait"},
        "2026-09-16T00:00:00+00:00", "2026-09-16T00:00:01+00:00", 1.0, "ok",
        {"status": "completed", "result_files": [str(out)]},
    )

    arg_hashes = {Path(r["path"]).name: r["sha256"] for r in record["files_in_arguments"]}
    assert arg_hashes == {"pheno.csv": _sha(phe), "extra.txt": _sha(extra)}
    assert [r["sha256"] for r in record["files_in_result"]] == [_sha(out)]
    assert record["tool_reported_status"] == "completed"
    assert _jsonl(tmp_path / "prov" / "tool_calls.jsonl")[0]["seq"] == 1


def test_plink_prefix_arguments_fingerprint_the_fileset(tmp_path: Path) -> None:
    ledger = RunLedger(tmp_path / "prov")
    for suffix in (".bed", ".bim", ".fam"):
        (tmp_path / f"geno{suffix}").write_text(suffix, encoding="utf-8")

    record = ledger.record_call("get_snp_statistics", {"input_prefix": str(tmp_path / "geno")},
                                "s", "e", 0.0, "ok", {"n_snps": 1})

    assert sorted(Path(r["path"]).name for r in record["files_in_arguments"]) == ["geno.bed", "geno.bim", "geno.fam"]


def test_reopening_a_run_keeps_run_id_and_sequence(tmp_path: Path) -> None:
    first = RunLedger(tmp_path / "prov")
    first.record_call("t", {}, "a", "b", 0.0, "ok", {})
    first.record_decision("proceed", rationale="checked")

    second = RunLedger(tmp_path / "prov")
    record = second.record_call("t", {}, "a", "b", 0.0, "ok", {})

    manifest = json.loads((tmp_path / "prov" / "run_manifest.json").read_text(encoding="utf-8"))
    assert second.run_id == first.run_id
    assert len(manifest["sessions"]) == 2
    assert record["seq"] == 2
    assert second.record_decision("stop")["seq"] == 2


def test_middleware_logs_successful_and_failed_calls(monkeypatch, tmp_path: Path) -> None:
    from fastmcp import Client, FastMCP

    from mrbigr.provenance.middleware import attach_provenance

    prov = tmp_path / "prov"
    monkeypatch.setenv("MRBIGR_PROVENANCE_DIR", str(prov))
    mcp = FastMCP("provenance-test")

    @mcp.tool()
    def make_file(path: str) -> dict:
        Path(path).write_text("hello\n", encoding="utf-8")
        return {"status": "completed", "output_file": path}

    @mcp.tool()
    def boom() -> dict:
        raise ValueError("bad input")

    ledger = attach_provenance(mcp)
    target = tmp_path / "made.txt"

    async def drive() -> None:
        async with Client(mcp) as client:
            await client.call_tool("make_file", {"path": str(target)})
            with pytest.raises(Exception):
                await client.call_tool("boom", {})
            await client.call_tool("record_decision", {"decision": "accept QC", "rationale": "lambda ok"})

    anyio.run(drive)

    calls = _jsonl(prov / "tool_calls.jsonl")
    assert [c["tool"] for c in calls] == ["make_file", "boom", "record_decision"]
    assert calls[0]["status"] == "ok"
    assert calls[0]["files_in_result"][0]["sha256"] == _sha(target)
    assert calls[1]["status"] == "error"
    assert "bad input" in calls[1]["error"]
    assert _jsonl(prov / "decisions.jsonl")[0]["decision"] == "accept QC"
    assert ledger.status()["tool_calls_logged"] == 3


def test_rocrate_export_links_actions_files_and_decisions(tmp_path: Path) -> None:
    ledger = RunLedger(tmp_path / "prov")
    inp = tmp_path / "in.csv"
    inp.write_text("a\n", encoding="utf-8")
    out = tmp_path / "out.csv"
    out.write_text("b\n", encoding="utf-8")
    ledger.record_call("scale_phenotype", {"d": str(inp)}, "s", "e", 0.1, "ok", {"output_file": str(out)})
    ledger.record_decision("use z-score scaling", rationale="skewed trait", related_tool_call=1)

    crate = build_crate(tmp_path / "prov")

    graph = {entity["@id"]: entity for entity in crate["@graph"]}
    action = graph["#call-1"]
    assert action["@type"] == "CreateAction"
    assert graph[action["result"][0]["@id"]]["identifier"] == f"sha256:{_sha(out)}"
    assert graph[action["object"][0]["@id"]]["identifier"] == f"sha256:{_sha(inp)}"
    assert graph["#decision-1"]["object"] == {"@id": "#call-1"}
    assert {"@id": "#call-1"} in graph["./"]["mentions"]
