"""Call the Anthropic API for LLM interpretation (ADR 0006).

Requires:
  - anthropic SDK:      pip install anthropic
  - ANTHROPIC_API_KEY   set in environment or .env

Model choice (ADR 0006):
  Harness: claude-haiku-4-5-20251001  (cheap, fast; used for the 8-variant harness)
  Production: claude-sonnet-4-6       (higher quality for the deployed product)

Public interface:
  call_llm(payload, model=HARNESS_MODEL) → (OutputPayload, ValidationResult)

Raises:
  MissingKeyError   if ANTHROPIC_API_KEY is not set
  LLMCallError      on API failure, JSON parse failure, or schema mismatch
"""

from __future__ import annotations

import json
import os
import re

from .contracts import InputPayload, OutputPayload
from .prompt_builder import build_system_prompt, build_user_prompt
from .validator import validate, ValidationResult

HARNESS_MODEL = "claude-haiku-4-5-20251001"
PROD_MODEL = "claude-sonnet-4-6"

_FENCE_RE = re.compile(r"^```[a-z]*\n?(.*?)\n?```$", re.DOTALL)


class MissingKeyError(RuntimeError):
    """ANTHROPIC_API_KEY is not set."""


class LLMCallError(RuntimeError):
    """API call, JSON parse, or schema construction failed."""


def _strip_fences(text: str) -> str:
    """Remove accidental markdown code fences the model may wrap around JSON."""
    m = _FENCE_RE.match(text.strip())
    return m.group(1).strip() if m else text.strip()


def call_llm(
    payload: InputPayload,
    model: str = HARNESS_MODEL,
    retrieved_context: list[dict] | None = None,
) -> tuple[OutputPayload, ValidationResult]:
    """Call the LLM, parse the response, and run deterministic validation.

    Args:
        payload:            Assembled InputPayload for this variant.
        model:              Anthropic model ID.
        retrieved_context:  Optional BM25 hits to inject as a literature block.

    Returns (OutputPayload, ValidationResult) regardless of whether validation
    passes — the caller decides what to do with a failed result.

    Raises MissingKeyError or LLMCallError on hard failures.
    """
    api_key = os.environ.get("ANTHROPIC_API_KEY")
    if not api_key:
        raise MissingKeyError(
            "ANTHROPIC_API_KEY is not set. "
            "Add it to .env or export it before running the harness."
        )

    try:
        import anthropic  # noqa: PLC0415
    except ImportError as exc:
        raise LLMCallError("anthropic SDK not installed — run: pip install anthropic") from exc

    client = anthropic.Anthropic(api_key=api_key)

    try:
        message = client.messages.create(
            model=model,
            max_tokens=1024,
            system=build_system_prompt(),
            messages=[{
                "role": "user",
                "content": build_user_prompt(payload, retrieved_context=retrieved_context),
            }],
        )
    except Exception as exc:
        raise LLMCallError(f"Anthropic API call failed: {exc}") from exc

    raw = _strip_fences(message.content[0].text)

    try:
        d = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise LLMCallError(
            f"LLM response is not valid JSON: {exc}\n--- raw ---\n{raw}"
        ) from exc

    try:
        out = OutputPayload.from_dict(d)
    except (KeyError, TypeError) as exc:
        raise LLMCallError(
            f"LLM response does not conform to OutputPayload: {exc}\n--- raw ---\n{raw}"
        ) from exc

    result = validate(payload, out)
    return out, result
