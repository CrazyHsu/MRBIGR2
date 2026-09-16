"""Run provenance for MRBIGR2 MCP sessions.

Set ``MRBIGR_PROVENANCE_DIR`` before starting the server to log the run manifest,
every tool call (arguments, timing, status, sha256 of files in arguments and results)
and recorded decisions; export with ``python -m mrbigr.provenance.rocrate <dir>``.
"""
from .ledger import ENV_DIR, RunLedger, ledger_from_env

__all__ = ["ENV_DIR", "RunLedger", "ledger_from_env"]
