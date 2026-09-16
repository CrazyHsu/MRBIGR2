"""Append-only run ledger: manifest, tool calls, human decisions, file fingerprints.

Layout of a provenance directory (one per analysis run)::

    run_manifest.json     run id, sessions, MRBIGR2 git commit, binary versions, env
    pip_freeze.txt        python packages of the server environment
    tool_calls.jsonl      one JSON object per MCP tool call
    decisions.jsonl       human / agent decisions recorded via ``record_decision``

Every file path found in tool arguments or results is fingerprinted
(realpath, size, mtime, sha256) at the moment the call finishes.
"""
from __future__ import annotations

import datetime as dt
import getpass
import hashlib
import json
import os
import platform
import socket
import subprocess
import sys
import threading
import uuid
from pathlib import Path
from typing import Any, Iterable

ENV_DIR = "MRBIGR_PROVENANCE_DIR"
SCHEMA = "mrbigr2-provenance/0.1"
MAX_HASH_BYTES = int(os.environ.get("MRBIGR_PROVENANCE_MAX_HASH_BYTES", str(4 * 1024 ** 3)))
MAX_TEXT = 4000
MAX_PATHS = 500
PLINK_SUFFIXES = (".bed", ".bim", ".fam")


def utcnow() -> str:
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="milliseconds")


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _run_quiet(cmd: list[str], cwd: str | Path | None = None, timeout: int = 20) -> str | None:
    try:
        out = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.SubprocessError):
        return None
    text = (out.stdout or "") + (out.stderr or "")
    return text.strip() or None


def _json_safe(value: Any, limit: int = MAX_TEXT) -> Any:
    """Make ``value`` JSON-serialisable, truncating long strings and big containers."""
    if value is None or isinstance(value, (bool, int, float)):
        return value
    if isinstance(value, str):
        return value if len(value) <= limit else value[:limit] + f"...<truncated {len(value) - limit} chars>"
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        items = list(value.items())
        out = {str(k): _json_safe(v, limit) for k, v in items[:200]}
        if len(items) > 200:
            out["<truncated>"] = f"{len(items) - 200} more keys"
        return out
    if isinstance(value, (list, tuple, set)):
        seq = list(value)
        out = [_json_safe(v, limit) for v in seq[:200]]
        if len(seq) > 200:
            out.append(f"<truncated {len(seq) - 200} more items>")
        return out
    return _json_safe(repr(value), limit)


def iter_candidate_paths(value: Any, _depth: int = 0) -> Iterable[str]:
    """Yield strings in a nested argument/result structure that name existing files or directories."""
    if _depth > 12:
        return
    if isinstance(value, dict):
        for item in value.values():
            yield from iter_candidate_paths(item, _depth + 1)
    elif isinstance(value, (list, tuple, set)):
        for item in value:
            yield from iter_candidate_paths(item, _depth + 1)
    elif isinstance(value, Path):
        yield from iter_candidate_paths(str(value), _depth + 1)
    elif isinstance(value, str):
        text = value.strip()
        if text[:1] in "[{" and len(text) < 5_000_000:
            try:
                yield from iter_candidate_paths(json.loads(text), _depth + 1)
                return
            except ValueError:
                pass
        if ("/" in text or "\\" in text) and "\n" not in text and len(text) < 4096:
            if os.path.exists(text):
                yield text
            else:
                # PLINK filesets are passed as a prefix without extension.
                for suffix in PLINK_SUFFIXES:
                    if os.path.isfile(text + suffix):
                        yield text + suffix


class RunLedger:
    """Thread-safe writer for one provenance directory."""

    def __init__(self, directory: str | Path, repo_root: str | Path | None = None) -> None:
        self.dir = Path(directory).expanduser().resolve()
        self.dir.mkdir(parents=True, exist_ok=True)
        self.repo_root = Path(repo_root).resolve() if repo_root else None
        self.manifest_path = self.dir / "run_manifest.json"
        self.calls_path = self.dir / "tool_calls.jsonl"
        self.decisions_path = self.dir / "decisions.jsonl"
        self._lock = threading.Lock()
        self._hash_cache: dict[tuple[str, int, int], str] = {}
        self._seq = self._count_lines(self.calls_path)
        self._decision_seq = self._count_lines(self.decisions_path)
        self.run_id = self._open_manifest()

    # ---- manifest -----------------------------------------------------

    @staticmethod
    def _count_lines(path: Path) -> int:
        if not path.is_file():
            return 0
        with open(path, encoding="utf-8") as handle:
            return sum(1 for line in handle if line.strip())

    def _git_state(self) -> dict | None:
        if self.repo_root is None:
            return None
        commit = _run_quiet(["git", "-C", str(self.repo_root), "rev-parse", "HEAD"])
        if commit is None or " " in commit:
            return None
        status = _run_quiet(["git", "-C", str(self.repo_root), "--no-optional-locks", "status", "--porcelain",
                             "--untracked-files=no"])
        return {
            "repo_root": str(self.repo_root),
            "commit": commit,
            "branch": _run_quiet(["git", "-C", str(self.repo_root), "rev-parse", "--abbrev-ref", "HEAD"]),
            "remote_origin": _run_quiet(["git", "-C", str(self.repo_root), "config", "--get", "remote.origin.url"]),
            "dirty": bool(status),
            "dirty_files": status.splitlines() if status else [],
        }

    def _binary_versions(self) -> dict:
        versions = {}
        if self.repo_root is None:
            return versions
        utils = self.repo_root / "utils"
        for name, cmd in (("gemma", [str(utils / "gemma.linux")]), ("plink", [str(utils / "plink"), "--version"])):
            if Path(cmd[0]).is_file():
                text = _run_quiet(cmd, timeout=15) or ""
                banner = [ln.strip() for ln in text.splitlines() if ln.strip()][:3]
                versions[name] = {"path": cmd[0], "sha256": sha256_file(cmd[0]), "version_banner": banner}
        return versions

    def _software(self) -> dict:
        try:
            from importlib.metadata import version

            package_version = version("mrbigr2")
        except Exception:  # noqa: BLE001 - metadata missing in source checkouts
            package_version = None
        freeze = _run_quiet([sys.executable, "-m", "pip", "freeze"], timeout=120)
        freeze_path = self.dir / "pip_freeze.txt"
        if freeze:
            freeze_path.write_text(freeze + "\n", encoding="utf-8")
        return {
            "mrbigr2_version": package_version,
            "git": self._git_state(),
            "binaries": self._binary_versions(),
            "python_packages_file": freeze_path.name if freeze else None,
            "python_packages_sha256": sha256_file(freeze_path) if freeze else None,
        }

    def _session(self) -> dict:
        keep = {k: v for k, v in os.environ.items()
                if k.startswith(("MRBIGR_", "CONDA_DEFAULT_ENV", "LD_LIBRARY_PATH", "CLAUDE_CODE_"))}
        return {
            "started_at": utcnow(),
            "pid": os.getpid(),
            "hostname": socket.gethostname(),
            "user": getpass.getuser(),
            "platform": platform.platform(),
            "python": sys.version.split()[0],
            "python_executable": sys.executable,
            "cwd": os.getcwd(),
            "environment": keep,
            "software": self._software(),
        }

    def _open_manifest(self) -> str:
        with self._lock:
            if self.manifest_path.is_file():
                manifest = json.loads(self.manifest_path.read_text(encoding="utf-8"))
            else:
                manifest = {"schema": SCHEMA, "run_id": str(uuid.uuid4()), "created_at": utcnow(), "sessions": []}
                input_manifest = os.environ.get("MRBIGR_INPUT_MANIFEST")
                if input_manifest and Path(input_manifest).is_file():
                    manifest["input_manifest"] = {"path": str(Path(input_manifest).resolve()),
                                                  "sha256": sha256_file(input_manifest)}
            manifest["sessions"].append(self._session())
            self.manifest_path.write_text(json.dumps(manifest, ensure_ascii=False, indent=2), encoding="utf-8")
            return manifest["run_id"]

    # ---- fingerprints -------------------------------------------------

    def fingerprint(self, path: str) -> dict:
        real = os.path.realpath(path)
        try:
            stat = os.stat(real)
        except OSError as exc:
            return {"path": path, "realpath": real, "error": str(exc)}
        record = {
            "path": path,
            "realpath": real,
            "modified": dt.datetime.fromtimestamp(stat.st_mtime, dt.timezone.utc).isoformat(timespec="seconds"),
        }
        if os.path.isdir(real):
            record["type"] = "directory"
            return record
        record.update({"type": "file", "size": stat.st_size})
        if stat.st_size > MAX_HASH_BYTES:
            record["sha256"] = None
            record["sha256_skipped"] = f"larger than {MAX_HASH_BYTES} bytes"
            return record
        key = (real, stat.st_size, stat.st_mtime_ns)
        if key not in self._hash_cache:
            self._hash_cache[key] = sha256_file(real)
        record["sha256"] = self._hash_cache[key]
        return record

    def fingerprints_for(self, value: Any) -> list[dict]:
        seen, records = set(), []
        for path in iter_candidate_paths(value):
            if path in seen:
                continue
            seen.add(path)
            records.append(self.fingerprint(path))
            if len(records) >= MAX_PATHS:
                break
        return records

    # ---- records ------------------------------------------------------

    def _append(self, path: Path, record: dict) -> None:
        with open(path, "a", encoding="utf-8") as handle:
            handle.write(json.dumps(record, ensure_ascii=False, default=str) + "\n")

    def record_call(self, tool: str, arguments: Any, started_at: str, finished_at: str, duration_s: float,
                    status: str, result: Any = None, error: str | None = None) -> dict:
        files_in_arguments = self.fingerprints_for(arguments)
        files_in_result = self.fingerprints_for(result)
        reported = result.get("status") if isinstance(result, dict) else None
        with self._lock:
            self._seq += 1
            record = {
                "seq": self._seq,
                "call_id": str(uuid.uuid4()),
                "run_id": self.run_id,
                "tool": tool,
                "started_at": started_at,
                "finished_at": finished_at,
                "duration_s": round(duration_s, 3),
                "status": status,
                "tool_reported_status": reported,
                "error": _json_safe(error),
                "arguments": _json_safe(arguments),
                "result_excerpt": _json_safe(result),
                "files_in_arguments": files_in_arguments,
                "files_in_result": files_in_result,
            }
            self._append(self.calls_path, record)
        return record

    def record_decision(self, decision: str, rationale: str = "", actor: str = "human",
                        related_tool_call: int | None = None) -> dict:
        with self._lock:
            self._decision_seq += 1
            record = {
                "seq": self._decision_seq,
                "run_id": self.run_id,
                "recorded_at": utcnow(),
                "actor": actor,
                "decision": decision,
                "rationale": rationale,
                "related_tool_call": related_tool_call,
            }
            self._append(self.decisions_path, record)
        return record

    def status(self) -> dict:
        return {
            "provenance_dir": str(self.dir),
            "run_id": self.run_id,
            "tool_calls_logged": self._seq,
            "decisions_logged": self._decision_seq,
        }


def ledger_from_env(repo_root: str | Path | None = None) -> RunLedger | None:
    directory = os.environ.get(ENV_DIR)
    return RunLedger(directory, repo_root=repo_root) if directory else None
