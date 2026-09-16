"""Export a provenance directory as RO-Crate JSON-LD (Process Run Crate style).

Each MCP tool call becomes a ``CreateAction`` whose ``instrument`` is the MRBIGR2 tool,
``object`` the files named in its arguments and ``result`` the files named in its result;
recorded decisions become ``ChooseAction`` entities. Files keep their absolute locations
(``file://`` identifiers) with size, modification time and ``sha256:`` identifiers.

Usage: ``python -m mrbigr.provenance.rocrate <provenance_dir> [--name NAME]``
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from urllib.parse import quote

RO_CRATE_1_1 = "https://w3id.org/ro/crate/1.1"
PROCESS_RUN_CRATE = "https://w3id.org/ro/wfrun/process/0.5"


def _read_jsonl(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with open(path, encoding="utf-8") as handle:
        return [json.loads(line) for line in handle if line.strip()]


def _file_id(record: dict) -> str:
    return "file://" + quote(record.get("realpath") or record["path"])


def build_crate(prov_dir: str | Path, name: str | None = None) -> dict:
    prov_dir = Path(prov_dir)
    manifest = json.loads((prov_dir / "run_manifest.json").read_text(encoding="utf-8"))
    calls = _read_jsonl(prov_dir / "tool_calls.jsonl")
    decisions = _read_jsonl(prov_dir / "decisions.jsonl")

    session = manifest["sessions"][0] if manifest.get("sessions") else {}
    software = session.get("software") or {}
    git = software.get("git") or {}
    mrbigr_id = "#mrbigr2"

    graph: dict[str, dict] = {}

    def add(entity: dict) -> None:
        graph.setdefault(entity["@id"], entity)

    add({"@id": "ro-crate-metadata.json", "@type": "CreativeWork",
         "conformsTo": {"@id": RO_CRATE_1_1}, "about": {"@id": "./"}})
    add({"@id": PROCESS_RUN_CRATE, "@type": "CreativeWork", "name": "Process Run Crate", "version": "0.5"})
    add({"@id": mrbigr_id, "@type": "SoftwareApplication", "name": "MRBIGR2",
         "version": software.get("mrbigr2_version"),
         "url": git.get("remote_origin"),
         "identifier": f"git:{git['commit']}" if git.get("commit") else None,
         "description": ("uncommitted changes present: " + "; ".join(git.get("dirty_files", [])))
         if git.get("dirty") else "clean working tree at run start"})
    for binary, info in (software.get("binaries") or {}).items():
        add({"@id": f"#binary-{binary}", "@type": "SoftwareApplication", "name": binary,
             "identifier": f"sha256:{info.get('sha256')}",
             "description": " | ".join(info.get("version_banner") or [])})

    has_part = []
    for fname in ("run_manifest.json", "tool_calls.jsonl", "decisions.jsonl", "pip_freeze.txt"):
        if (prov_dir / fname).is_file():
            add({"@id": fname, "@type": "File", "name": fname,
                 "encodingFormat": "application/json" if fname.endswith(("json", "jsonl")) else "text/plain"})
            has_part.append({"@id": fname})

    def file_entity(record: dict) -> dict | None:
        if record.get("type") != "file" or record.get("error"):
            return None
        entity = {"@id": _file_id(record), "@type": "File", "name": Path(record["path"]).name,
                  "contentSize": str(record.get("size")), "dateModified": record.get("modified")}
        if record.get("sha256"):
            entity["identifier"] = f"sha256:{record['sha256']}"
        add(entity)
        return {"@id": entity["@id"]}

    actions = []
    for call in calls:
        tool_id = f"#tool-{call['tool']}"
        add({"@id": tool_id, "@type": "SoftwareApplication", "name": call["tool"], "isPartOf": {"@id": mrbigr_id}})
        inputs = [ref for ref in map(file_entity, call.get("files_in_arguments", [])) if ref]
        input_ids = {ref["@id"] for ref in inputs}
        outputs = [ref for ref in map(file_entity, call.get("files_in_result", []))
                   if ref and ref["@id"] not in input_ids]
        action = {"@id": f"#call-{call['seq']}", "@type": "CreateAction",
                  "name": f"{call['tool']} (call {call['seq']})",
                  "instrument": {"@id": tool_id}, "startTime": call["started_at"], "endTime": call["finished_at"],
                  "actionStatus": {"@id": "http://schema.org/FailedActionStatus" if call["status"] == "error"
                                   else "http://schema.org/CompletedActionStatus"},
                  "object": inputs, "result": outputs,
                  "description": json.dumps(call.get("arguments"), ensure_ascii=False)[:2000]}
        if call.get("error"):
            action["error"] = call["error"]
        add(action)
        actions.append({"@id": action["@id"]})

    for decision in decisions:
        actor_id = f"#actor-{decision.get('actor') or 'unknown'}"
        add({"@id": actor_id, "@type": "Person" if decision.get("actor") == "human" else "SoftwareApplication",
             "name": decision.get("actor")})
        entity = {"@id": f"#decision-{decision['seq']}", "@type": "ChooseAction", "name": decision["decision"],
                  "description": decision.get("rationale"), "startTime": decision["recorded_at"],
                  "agent": {"@id": actor_id}}
        if decision.get("related_tool_call"):
            entity["object"] = {"@id": f"#call-{decision['related_tool_call']}"}
        add(entity)
        actions.append({"@id": entity["@id"]})

    add({"@id": "./", "@type": "Dataset",
         "name": name or f"MRBIGR2 run {manifest['run_id']}",
         "description": "Provenance of an MRBIGR2 MCP analysis run (tool calls, files, decisions).",
         "identifier": f"urn:uuid:{manifest['run_id']}",
         "datePublished": manifest.get("created_at"),
         "conformsTo": [{"@id": PROCESS_RUN_CRATE}],
         "hasPart": has_part, "mentions": actions})

    cleaned = [{k: v for k, v in entity.items() if v is not None} for entity in graph.values()]
    return {"@context": f"{RO_CRATE_1_1}/context", "@graph": cleaned}


def export_crate(prov_dir: str | Path, name: str | None = None) -> Path:
    crate = build_crate(prov_dir, name=name)
    out = Path(prov_dir) / "ro-crate-metadata.json"
    out.write_text(json.dumps(crate, ensure_ascii=False, indent=2), encoding="utf-8")
    return out


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("provenance_dir")
    parser.add_argument("--name", default=None)
    args = parser.parse_args(argv)
    print(export_crate(args.provenance_dir, name=args.name))


if __name__ == "__main__":
    main()
