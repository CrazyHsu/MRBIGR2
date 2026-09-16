"""FastMCP middleware that writes every tool call to a :class:`RunLedger`."""
from __future__ import annotations

import functools
import time
from pathlib import Path
from typing import Any

import anyio
from fastmcp.server.middleware.middleware import Middleware, MiddlewareContext

from .ledger import RunLedger, ledger_from_env, utcnow


def _result_payload(result: Any) -> Any:
    structured = getattr(result, "structured_content", None)
    if structured is not None:
        # FastMCP wraps non-object return values as {"result": value}.
        if isinstance(structured, dict) and set(structured) == {"result"}:
            return structured["result"]
        return structured
    content = getattr(result, "content", None) or []
    texts = [getattr(block, "text", None) for block in content]
    return [text for text in texts if text is not None]


class ProvenanceMiddleware(Middleware):
    def __init__(self, ledger: RunLedger) -> None:
        self.ledger = ledger

    async def on_call_tool(self, context: MiddlewareContext, call_next):
        name = context.message.name
        arguments = dict(context.message.arguments or {})
        started_at = utcnow()
        t0 = time.monotonic()
        try:
            result = await call_next(context)
        except Exception as exc:
            await anyio.to_thread.run_sync(functools.partial(
                self.ledger.record_call, name, arguments, started_at, utcnow(), time.monotonic() - t0,
                "error", None, f"{type(exc).__name__}: {exc}"))
            raise
        is_error = bool(getattr(result, "is_error", False))
        await anyio.to_thread.run_sync(functools.partial(
            self.ledger.record_call, name, arguments, started_at, utcnow(), time.monotonic() - t0,
            "error" if is_error else "ok", _result_payload(result)))
        return result


def attach_provenance(mcp, repo_root: str | Path | None = None) -> RunLedger | None:
    """Enable provenance logging on ``mcp`` when MRBIGR_PROVENANCE_DIR is set; otherwise a no-op."""
    ledger = ledger_from_env(repo_root=repo_root)
    if ledger is None:
        return None
    mcp.add_middleware(ProvenanceMiddleware(ledger))

    @mcp.tool()
    def record_decision(decision: str, rationale: str = "", actor: str = "human",
                        related_tool_call: int | None = None) -> dict:
        """Record a human or agent decision in this run's provenance log.

        Use it for gate confirmations, deviations from the plan, threshold choices and
        stop/escalation decisions, with the rationale. `related_tool_call` is the `seq`
        of the tool call the decision refers to, if any.
        """
        return ledger.record_decision(decision, rationale=rationale, actor=actor,
                                      related_tool_call=related_tool_call)

    @mcp.tool()
    def provenance_status() -> dict:
        """Return the provenance directory, run id and counts of logged tool calls and decisions."""
        return ledger.status()

    return ledger
