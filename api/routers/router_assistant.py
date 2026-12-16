"""Assistant endpoint — the single grounded orchestrator entrypoint.

POST /assistant/query  { text, page_context? }  ->  AssistantResult

This is the consolidation target for the three legacy /nl_query/* endpoints.
They remain live during migration; the frontend is cut over page-by-page.
"""
from __future__ import annotations

import logging
from typing import Any, Dict, Optional

from fastapi import APIRouter
from pydantic import BaseModel, Field

from api.nl_translator.orchestrator import AssistantResult, run_assistant
from api.query_log import log_query

logger = logging.getLogger(__name__)

router_assistant = APIRouter()


# Longest question the assistant will run. The endpoint is public and every call
# spends tokens on a key issued to one person, so a long paste is declined before
# any model call. Real questions in the query log are well under 200 characters.
MAX_QUERY_CHARS = 600

# Shown when the loop raises (provider down, bad config). Never the exception text.
ASSISTANT_FAILURE_REASON = "The assistant could not answer just now. Please try again in a moment."


class AssistantQueryRequest(BaseModel):
    text: str
    page_context: Optional[Dict[str, Any]] = None


class QueryLogBeacon(BaseModel):
    source: str = Field(..., max_length=40)  # "landing" | "filters" | "viewer"
    text: str = Field(..., max_length=2000)
    context: Optional[Dict[str, Any]] = None


@router_assistant.post("/query", response_model=AssistantResult, operation_id="assistant_query")
def assistant_query(req: AssistantQueryRequest) -> AssistantResult:
    """Run the grounded assistant loop. Always returns an AssistantResult — on
    any internal failure we return kind='cannot' with a reason so the UI has a
    usable shape rather than a 500."""
    if len(req.text) > MAX_QUERY_CHARS:
        log_query("assistant:too_long", req.text[:MAX_QUERY_CHARS], req.page_context)
        return AssistantResult(
            kind="cannot",
            reason=f"That question is too long ({len(req.text)} characters; the limit is {MAX_QUERY_CHARS}). Please shorten it.",
        )
    log_query("assistant", req.text, req.page_context)
    error: Optional[str] = None
    try:
        result = run_assistant(req.text, req.page_context, cache=True)
    except Exception as e:  # config error, provider error, etc.
        logger.exception("assistant_query failed")
        # The visitor gets a fixed sentence; the exception goes to the server log
        # and the query log only.
        error = f"{type(e).__name__}: {str(e)[:200]}"
        result = AssistantResult(kind="cannot", reason=ASSISTANT_FAILURE_REASON)
    record = _result_record(result)
    if error:
        record["error"] = error
    log_query("assistant:result", req.text, req.page_context, record)
    return result


def _result_record(r: AssistantResult) -> Dict[str, Any]:
    """What the loop did for one query, for the query log: outcome, run
    diagnostics (model, latency, per-call stats) and the tool trace."""
    return {
        "kind": r.kind,
        "reason": r.reason,
        "meta": r.meta,
        "trace": [t.model_dump() for t in r.trace],
        "answer_chars": len(r.answer_markdown or ""),
        "cards": [c.action for c in r.cards],
        "viewer_actions": [a.type for a in r.viewer_actions],
        "suggested_actions": [s.action.type for s in r.suggested_actions],
        "dropped_actions": r.dropped_actions,
    }


@router_assistant.post("/query-log", status_code=204, operation_id="assistant_query_log")
def assistant_query_log(beacon: QueryLogBeacon) -> None:
    """Write-only sink for the frontend query mirror. Records the query the user
    submitted from a chatbox (before/independent of the real request), so we keep
    a record even if that request later fails. Returns nothing."""
    log_query(f"client:{beacon.source}", beacon.text, beacon.context)
