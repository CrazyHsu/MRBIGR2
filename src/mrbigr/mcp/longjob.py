"""Shared long-running job framework for MRBIGR2 MCP servers.

Any tool whose underlying work takes more than a few seconds (gemma, plink,
ClusterONE, MR loops, large-GTF parsing, ...) should be wrapped via
``start_or_poll(JobSpec(...))``. The first call spawns a detached worker and
returns ``status="running"`` instantly; repeating the same call (same
``kind`` + ``output_dir`` + ``output_name``) polls the existing job.

Companion tools ``wait_for_job(job_file, max_wait_seconds)`` and
``wait_for_jobs(job_files, max_wait_seconds, return_when)`` block server-side
(default cap 180 s, see ``MRBIGR_WAIT_MAX_SECONDS``) and return the latest
status — registered in each server via ``register_wait_for_job(mcp)``.

Worker entry: ``python -m mrbigr.mcp.longjob_worker <job_file>``. The job
JSON tells the worker whether to spawn a subprocess (``runner.type ==
"shell"``) or call into a Python adapter (``runner.type == "python"``).

Goal: every wrapped MCP tool returns the same response shape so all coding
agents (Claude Code, codex, opencode, cursor, aider, ...) see one contract.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Optional

# Hard cap on the server-side blocking helpers. The MCP client's tool/request
# timeout must exceed it by >= 60 s (codex CLI default 60 s requires bumping
# request_timeout_sec; Claude Code reads MCP_TOOL_TIMEOUT). Clients configured
# with a longer timeout can raise the cap with MRBIGR_WAIT_MAX_SECONDS (<= 3600);
# every wait is one agent turn, so a longer cap means fewer polling turns.
WAIT_FOR_JOB_DEFAULT_MAX_SECONDS = 180


def _wait_cap_from_env(default: int = WAIT_FOR_JOB_DEFAULT_MAX_SECONDS) -> int:
    raw = os.environ.get("MRBIGR_WAIT_MAX_SECONDS", "").strip()
    if not raw:
        return default
    try:
        value = int(raw)
    except ValueError:
        return default
    return max(10, min(value, 3600))


WAIT_FOR_JOB_MAX_SECONDS = _wait_cap_from_env()
FINAL_JOB_STATUSES = ("completed", "failed", "unknown")

# Live subprocess.Popen handles, keyed by the job_file path. Lets the same
# server process recognise its own children even before they finish writing
# the completion marker.
_LIVE_PROCS: dict[str, subprocess.Popen] = {}


# ---------------------------------------------------------------------------
# JobSpec
# ---------------------------------------------------------------------------


@dataclass
class JobSpec:
    """Description of a long-running job — fully JSON-serializable."""

    kind: str  # e.g. "gwas_lmm", "kinship", "mr_analysis"
    runner: dict  # see _spawn_worker for accepted shapes
    output_dir: str
    output_name: str
    expected_files: list[str]
    completion_marker: dict  # {"type": "file_nonempty"} | {"type": "log_contains", ...}
    eta_seconds: int = 0
    do_not_bypass_hint: str = (
        "Re-call this same tool with the same arguments to poll. "
        "Do not bypass via shell gemma/plink/java; the server already runs "
        "it detached and dedup-keys by (kind, output_dir, output_name)."
    )
    # Free-form extras callers want surfaced in the job JSON / responses.
    extras: dict = field(default_factory=dict)

    def as_json(self) -> dict:
        return asdict(self)


# ---------------------------------------------------------------------------
# Filesystem / process helpers (migrated from gwas_mcp + geno_mcp)
# ---------------------------------------------------------------------------


def _job_file_for(spec: JobSpec) -> Path:
    out_dir = Path(spec.output_dir).resolve()
    return out_dir / f"{spec.output_name}.{spec.kind}.mcp_job.json"


def _pid_running(pid) -> bool:
    try:
        pid_int = int(pid)
        os.kill(pid_int, 0)
    except (OSError, ValueError, TypeError):
        return False
    stat_path = Path("/proc") / str(pid_int) / "stat"
    try:
        stat_fields = stat_path.read_text(errors="ignore").split()
    except OSError:
        return True
    if len(stat_fields) > 2 and stat_fields[2] == "Z":
        return False
    return True


TRANSIENT_READ_RETRIES = 3
TRANSIENT_READ_DELAY = 0.5


def _retry_read(call, default=None):
    """Retry a filesystem read: polling job files over /mnt or a network share can fail
    transiently (OSError 61 "No data available" was seen while a worker was writing)."""
    for attempt in range(TRANSIENT_READ_RETRIES):
        try:
            return call()
        except OSError:
            if attempt == TRANSIENT_READ_RETRIES - 1:
                raise
            time.sleep(TRANSIENT_READ_DELAY)
    return default


def _file_nonempty(path) -> bool:
    def check():
        p = Path(path)
        return p.is_file() and p.stat().st_size > 0
    try:
        return bool(_retry_read(check))
    except OSError:
        return False


def _read_job(job_file: Path) -> Optional[dict]:
    """The job dict, or None when there is no job file. A read error that survives the retries
    propagates, so that callers can tell "no such job" from "could not read it"."""
    try:
        text = _retry_read(lambda: job_file.read_text(encoding="utf-8"))
    except FileNotFoundError:
        return None
    try:
        return json.loads(text)
    except (TypeError, json.JSONDecodeError):
        return None


def _write_job(job_file: Path, data: dict) -> None:
    job_file.parent.mkdir(parents=True, exist_ok=True)
    job_file.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")


# ---------------------------------------------------------------------------
# Completion markers
# ---------------------------------------------------------------------------


def _completion_check(spec_or_job) -> bool:
    """Return True if the job's expected output exists and matches its marker.

    Accepts either a JobSpec or a job dict (as loaded from the job file).
    """
    if isinstance(spec_or_job, JobSpec):
        expected = list(spec_or_job.expected_files)
        marker = dict(spec_or_job.completion_marker or {})
    else:
        expected = list(spec_or_job.get("expected_files") or [])
        marker = dict(spec_or_job.get("completion_marker") or {})

    if not expected:
        return False
    for path in expected:
        if not _file_nonempty(path):
            return False

    mtype = (marker or {}).get("type", "file_nonempty")
    if mtype == "file_nonempty":
        return True
    if mtype == "log_contains":
        log_files = marker.get("log_files") or [
            str(Path(p).with_suffix("").with_suffix(".log.txt"))
            for p in expected
        ]
        pattern = marker.get("pattern", "")
        for lf in log_files:
            try:
                text = Path(lf).read_text(errors="ignore")
            except OSError:
                return False
            if pattern and pattern not in text:
                return False
        return True
    if mtype == "log_regex":
        log_files = marker.get("log_files") or [
            str(Path(p).with_suffix("").with_suffix(".log.txt"))
            for p in expected
        ]
        pattern = marker.get("pattern", "")
        rx = re.compile(pattern)
        for lf in log_files:
            try:
                text = Path(lf).read_text(errors="ignore")
            except OSError:
                return False
            if not rx.search(text):
                return False
        return True
    if mtype == "returncode_zero":
        # Marker only meaningful after process exits; checked elsewhere.
        return True
    return True


# ---------------------------------------------------------------------------
# Spawn / poll
# ---------------------------------------------------------------------------


def _mrbigr_src_parent() -> str:
    """Path that needs to be on PYTHONPATH for `import mrbigr` to work in
    the worker subprocess. Resolved from this file's location."""
    return str(Path(__file__).resolve().parent.parent.parent)  # .../src


def _spawn_worker(spec: JobSpec, job_file: Path, stdout_file: Path, stderr_file: Path) -> subprocess.Popen:
    """Spawn the worker subprocess. Returns Popen handle (already started)."""
    cmd = [sys.executable, "-m", "mrbigr.mcp.longjob_worker", str(job_file)]
    env = os.environ.copy()
    src_parent = _mrbigr_src_parent()
    existing = env.get("PYTHONPATH", "")
    env["PYTHONPATH"] = src_parent + (os.pathsep + existing if existing else "")
    with stdout_file.open("w", encoding="utf-8") as so, stderr_file.open("w", encoding="utf-8") as se:
        proc = subprocess.Popen(
            cmd,
            stdout=so,
            stderr=se,
            text=True,
            start_new_session=True,
            env=env,
        )
    return proc


def _running_response(spec: JobSpec, job: dict) -> dict:
    return {
        "status": "running",
        "kind": spec.kind,
        "job_id": job.get("job_id"),
        "job_file": str(_job_file_for(spec)),
        "pid": job.get("pid"),
        "output_dir": str(Path(spec.output_dir).resolve()),
        "output_name": spec.output_name,
        "expected_files": list(spec.expected_files),
        "started_at": job.get("started_at"),
        "eta_seconds": spec.eta_seconds,
        "recommended_poll_seconds": _recommended_poll(spec.eta_seconds),
        "do_not_bypass": True,
        "hint": spec.do_not_bypass_hint,
        "stdout_file": job.get("stdout_file"),
        "stderr_file": job.get("stderr_file"),
    }


def _completed_response(spec: JobSpec, job: dict) -> dict:
    response = {
        "status": "completed",
        "kind": spec.kind,
        "job_id": job.get("job_id"),
        "job_file": str(_job_file_for(spec)),
        "output_dir": str(Path(spec.output_dir).resolve()),
        "output_name": spec.output_name,
        "result_files": list(spec.expected_files),
        "expected_files": list(spec.expected_files),
        "started_at": job.get("started_at"),
        "completed_at": job.get("completed_at"),
        "stdout_file": job.get("stdout_file"),
        "stderr_file": job.get("stderr_file"),
    }
    if "result" in job:
        response["result"] = job.get("result")
    return response


def _failed_response(spec: JobSpec, job: dict, returncode) -> dict:
    return {
        "status": "failed",
        "kind": spec.kind,
        "job_id": job.get("job_id"),
        "job_file": str(_job_file_for(spec)),
        "output_dir": str(Path(spec.output_dir).resolve()),
        "output_name": spec.output_name,
        "expected_files": list(spec.expected_files),
        "returncode": returncode,
        "started_at": job.get("started_at"),
        "completed_at": job.get("completed_at"),
        "error": job.get("error"),
        "stdout_file": job.get("stdout_file"),
        "stderr_file": job.get("stderr_file"),
    }


def _recommended_poll(eta_seconds: int) -> int:
    if not eta_seconds or eta_seconds <= 0:
        return 30
    return max(30, min(eta_seconds // 4, WAIT_FOR_JOB_MAX_SECONDS))


def start_or_poll(spec: JobSpec) -> dict:
    """First call: spawn detached worker, return ``status='running'`` instantly.
    Repeated call with the same dedup key: poll job state. Same response shape
    is reused across all wrapped MCP tools.
    """
    output_dir = Path(spec.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    spec.output_dir = str(output_dir)

    job_file = _job_file_for(spec)

    # Already complete? (idempotent re-call after success)
    if _completion_check(spec):
        existing = _read_job(job_file) or {}
        existing.setdefault("job_id", f"{spec.kind}:{output_dir}:{spec.output_name}")
        existing.setdefault("started_at", time.time())
        existing.setdefault("completed_at", time.time())
        return _completed_response(spec, existing)

    job = _read_job(job_file)
    if job:
        if job.get("status") == "failed":
            return _failed_response(spec, job, job.get("returncode"))
        if job.get("status") == "completed":
            marker_type = dict(job.get("completion_marker") or {}).get("type")
            if _completion_check(spec) or (marker_type == "returncode_zero" and job.get("returncode") == 0):
                return _completed_response(spec, job)
            job["status"] = "failed"
            job.setdefault("completed_at", time.time())
            job.setdefault("returncode", 1)
            job.setdefault("error", "job marked completed but expected output marker is missing")
            _write_job(job_file, job)
            return _failed_response(spec, job, job.get("returncode"))
        proc = _LIVE_PROCS.get(str(job_file))
        returncode = proc.poll() if proc is not None else None
        if returncode is None and _pid_running(job.get("pid")):
            return _running_response(spec, job)

        # Process is gone. Re-check completion in case of race.
        if _completion_check(spec):
            job["status"] = "completed"
            job["completed_at"] = time.time()
            job["returncode"] = 0 if returncode is None else returncode
            _write_job(job_file, job)
            return _completed_response(spec, job)

        job["status"] = "failed"
        job["completed_at"] = time.time()
        job["returncode"] = returncode
        _write_job(job_file, job)
        return _failed_response(spec, job, returncode)

    # New job: spawn worker.
    stdout_file = output_dir / f"{spec.output_name}.{spec.kind}.mcp_stdout.log"
    stderr_file = output_dir / f"{spec.output_name}.{spec.kind}.mcp_stderr.log"

    job_id = f"{spec.kind}:{output_dir}:{spec.output_name}"
    job_payload = {
        "job_id": job_id,
        "kind": spec.kind,
        "status": "running",
        "runner": spec.runner,
        "output_dir": str(output_dir),
        "output_name": spec.output_name,
        "expected_files": list(spec.expected_files),
        "completion_marker": dict(spec.completion_marker or {}),
        "do_not_bypass_hint": spec.do_not_bypass_hint,
        "eta_seconds": spec.eta_seconds,
        "extras": dict(spec.extras or {}),
        "started_at": time.time(),
        "stdout_file": str(stdout_file),
        "stderr_file": str(stderr_file),
    }
    _write_job(job_file, job_payload)

    proc = _spawn_worker(spec, job_file, stdout_file, stderr_file)
    job_payload["pid"] = proc.pid
    _LIVE_PROCS[str(job_file)] = proc
    _write_job(job_file, job_payload)
    return _running_response(spec, job_payload)


def poll_job(job_file: str | Path) -> dict:
    """Poll a job file directly (no JobSpec needed). Used by wait_for_job.

    A filesystem error that survives the retries is reported as ``status="unknown"`` with
    ``transient=True`` instead of raising, so one bad read never fails the caller's tool call;
    the wait helpers keep waiting on such a result.
    """
    try:
        return _poll_job(job_file)
    except OSError as exc:
        return {"status": "unknown", "transient": True, "job_file": str(job_file),
                "hint": "filesystem error while polling; poll again", "error": str(exc)}


def _poll_job(job_file: str | Path) -> dict:
    job_file = Path(job_file)
    job = _read_job(job_file)
    if not job:
        return {"status": "unknown", "job_file": str(job_file), "hint": "job file not found"}

    spec_for_check = JobSpec(
        kind=job.get("kind", "unknown"),
        runner=job.get("runner", {}),
        output_dir=job.get("output_dir", "."),
        output_name=job.get("output_name", ""),
        expected_files=list(job.get("expected_files") or []),
        completion_marker=dict(job.get("completion_marker") or {}),
        eta_seconds=int(job.get("eta_seconds") or 0),
        do_not_bypass_hint=job.get("do_not_bypass_hint", ""),
    )

    if job.get("status") == "failed":
        return _failed_response(spec_for_check, job, job.get("returncode"))
    if job.get("status") == "completed":
        marker_type = dict(job.get("completion_marker") or {}).get("type")
        if _completion_check(spec_for_check) or (marker_type == "returncode_zero" and job.get("returncode") == 0):
            return _completed_response(spec_for_check, job)
        job["status"] = "failed"
        job.setdefault("completed_at", time.time())
        job.setdefault("returncode", 1)
        job.setdefault("error", "job marked completed but expected output marker is missing")
        _write_job(job_file, job)
        return _failed_response(spec_for_check, job, job.get("returncode"))

    proc = _LIVE_PROCS.get(str(job_file))
    returncode = proc.poll() if proc is not None else None
    if returncode is None and _pid_running(job.get("pid")):
        return _running_response(spec_for_check, job)

    if _completion_check(spec_for_check):
        if job.get("status") != "completed":
            job["status"] = "completed"
            job.setdefault("completed_at", time.time())
            job["returncode"] = 0 if returncode is None else returncode
            _write_job(job_file, job)
        return _completed_response(spec_for_check, job)

    job["status"] = "failed"
    job["completed_at"] = time.time()
    job["returncode"] = returncode
    _write_job(job_file, job)
    return _failed_response(spec_for_check, job, returncode)


# ---------------------------------------------------------------------------
# wait_for_job — registered as an MCP tool by every server
# ---------------------------------------------------------------------------


def _is_final(result: dict) -> bool:
    """A transient polling failure is not a final status — keep waiting."""
    return result.get("status") in FINAL_JOB_STATUSES and not result.get("transient")


def _capped_wait(max_wait_seconds) -> int:
    try:
        max_wait = int(max_wait_seconds)
    except (TypeError, ValueError):
        max_wait = WAIT_FOR_JOB_MAX_SECONDS
    return max(0, min(max_wait, WAIT_FOR_JOB_MAX_SECONDS))


def wait_for_job(job_file: str | Path, max_wait_seconds: int = WAIT_FOR_JOB_MAX_SECONDS) -> dict:
    """Block server-side up to ``max_wait_seconds`` (hard-capped at
    ``WAIT_FOR_JOB_MAX_SECONDS``), then return latest poll result. Polls
    every 2 s. Requires the calling MCP client's request timeout to be
    >= max_wait_seconds + 60 s — see plan doc."""
    deadline = time.time() + _capped_wait(max_wait_seconds)
    while True:
        result = poll_job(job_file)
        if _is_final(result):
            return result
        if time.time() >= deadline:
            return result
        time.sleep(2)


def _job_file_list(job_files) -> list[str]:
    """Accept a list of paths, a JSON array string, or one path."""
    if isinstance(job_files, (str, Path)):
        text = str(job_files).strip()
        if text.startswith("["):
            try:
                job_files = json.loads(text)
            except ValueError:
                job_files = [text]
        else:
            job_files = [text]
    files = [str(f) for f in job_files if str(f).strip()]
    return list(dict.fromkeys(files))


def wait_for_jobs(job_files, max_wait_seconds: int = WAIT_FOR_JOB_MAX_SECONDS,
                  return_when: str = "all") -> dict:
    """Block until every job has finished (``return_when="all"``) or at least
    one has (``"any"``), or until ``max_wait_seconds`` (capped at
    ``WAIT_FOR_JOB_MAX_SECONDS``) elapse. Polls every 5 s and returns the
    latest poll result of every job plus status counts."""
    files = _job_file_list(job_files)
    if not files:
        raise ValueError("job_files is empty")
    mode = str(return_when).strip().lower()
    if mode not in ("all", "any"):
        raise ValueError("return_when must be 'all' or 'any'")
    deadline = time.time() + _capped_wait(max_wait_seconds)
    while True:
        results = [poll_job(f) for f in files]
        n_final = sum(_is_final(r) for r in results)
        if n_final == len(files) or (mode == "any" and n_final) or time.time() >= deadline:
            break
        time.sleep(5)
    counts: dict[str, int] = {}
    for r in results:
        counts[str(r.get("status"))] = counts.get(str(r.get("status")), 0) + 1
    overall = "all_finished" if n_final == len(files) else ("some_finished" if n_final else "running")
    return {
        "status": overall,
        "n_jobs": len(files),
        "n_finished": n_final,
        "status_counts": counts,
        "jobs": [{"job_file": f, **r} for f, r in zip(files, results)],
    }


def register_wait_for_job(mcp) -> None:
    """Attach the universal ``wait_for_job`` and ``wait_for_jobs`` tools to the given FastMCP."""
    cap = WAIT_FOR_JOB_MAX_SECONDS

    def wait_for_job(job_file: str, max_wait_seconds: int = cap):
        return _wait_for_job_impl(job_file, max_wait_seconds=max_wait_seconds)

    wait_for_job.__doc__ = (
        f"Block server-side up to ``max_wait_seconds`` (default and cap: {cap} s) and return the "
        "latest status of the job at ``job_file``; returns as soon as the job finishes. Use this "
        "instead of re-calling the originating tool to poll. Returns the same response shape as the "
        "originating tool's poll. Your MCP client's tool timeout must exceed the wait by >= 60 s."
    )
    mcp.tool()(wait_for_job)

    def wait_for_jobs(job_files: list[str], max_wait_seconds: int = cap, return_when: str = "all"):
        return _wait_for_jobs_impl(job_files, max_wait_seconds=max_wait_seconds, return_when=return_when)

    wait_for_jobs.__doc__ = (
        "Wait for several long-running jobs in one call. Blocks server-side until every job in "
        "``job_files`` has finished (``return_when='all'``, default) or at least one has "
        f"(``return_when='any'``), or until ``max_wait_seconds`` (default and cap: {cap} s) elapse. "
        "Returns overall status (all_finished / some_finished / running), status counts and each "
        "job's latest poll result. Use this instead of polling jobs one by one."
    )
    mcp.tool()(wait_for_jobs)


# Internal aliases so the tool functions above can call our public helpers
# without colliding with their own names.
_wait_for_job_impl = wait_for_job
_wait_for_jobs_impl = wait_for_jobs


# ---------------------------------------------------------------------------
# Public re-exports
# ---------------------------------------------------------------------------

__all__ = [
    "JobSpec",
    "start_or_poll",
    "poll_job",
    "wait_for_job",
    "wait_for_jobs",
    "register_wait_for_job",
    "WAIT_FOR_JOB_MAX_SECONDS",
]
