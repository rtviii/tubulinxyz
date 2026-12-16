"""Factory that picks a translator based on the NL_TRANSLATOR_PROVIDER env var."""
from __future__ import annotations

import json
import logging
import os
from functools import lru_cache
from typing import Any, Dict

from api.nl_translator.interface import NLTranslator

logger = logging.getLogger(__name__)


def llm_extra_body(var: str = "OPENAI_EXTRA_BODY") -> Dict[str, Any]:
    """Provider-specific request fields merged into every chat-completions call,
    read from OPENAI_EXTRA_BODY (a JSON object). This is where reasoning gets
    switched off on vLLM-served models, e.g.

        OPENAI_EXTRA_BODY='{"chat_template_kwargs":{"thinking":false,"enable_thinking":false}}'

    It lives in env, not code, because the switch differs per model family and
    strict providers reject fields they don't know. Unset / empty / malformed -> {}.
    """
    raw = (os.environ.get(var) or "").strip()
    # An env file read verbatim (the deploy setup.sh does this) hands over the
    # wrapping quotes as part of the value; drop one layer.
    if len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in "'\"":
        raw = raw[1:-1].strip()
    if not raw:
        return {}
    try:
        val = json.loads(raw)
    except ValueError:
        logger.warning("%s is not valid JSON; ignoring it", var)
        return {}
    if not isinstance(val, dict):
        logger.warning("%s must be a JSON object; ignoring it", var)
        return {}
    return val


def env_number(name: str, default: float) -> float:
    """A numeric env var; unset, empty or malformed falls back to `default`."""
    try:
        return float(os.environ.get(name) or default)
    except ValueError:
        return default


@lru_cache(maxsize=1)
def get_translator() -> NLTranslator:
    provider = os.environ.get("NL_TRANSLATOR_PROVIDER", "anthropic").lower().strip()

    if provider == "anthropic":
        from api.nl_translator.anthropic_impl import AnthropicNLTranslator
        return AnthropicNLTranslator()

    if provider in ("openai_compat", "openai-compat", "vllm"):
        from api.nl_translator.openai_compat_impl import OpenAICompatNLTranslator
        return OpenAICompatNLTranslator()

    raise ValueError(
        f"Unknown NL_TRANSLATOR_PROVIDER={provider!r}. "
        "Expected one of: anthropic, openai_compat."
    )
