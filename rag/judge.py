"""Tier-2 LLM-as-judge for RAG harness outputs (ADR 0004, ADR 0007).

For each harness output, calls claude-haiku-4-5 with a structured rubric
and collects three 1–5 scores:
  - score_faithfulness:      Does the narrative match the LLR sign/magnitude?
  - citation_precision:      Are cited PMIDs real, relevant, and accurately described?
  - confidence_calibration:  Is the confidence band appropriate given |LLR| and context?

Pass thresholds (ADR 0004):
  faithfulness ≥ 3.5  AND  citation_precision ≥ 3.5  (averaged across variants)

Public API:
  judge_output(variant_record, model=JUDGE_MODEL) → JudgeResult
  run_judge(harness_results, model=JUDGE_MODEL)   → list[JudgeResult]
"""

from __future__ import annotations

import json
import os
import re
from dataclasses import asdict, dataclass
from typing import Optional

JUDGE_MODEL = "claude-haiku-4-5-20251001"

PASS_THRESHOLD = 3.5   # per ADR 0004


@dataclass
class JudgeResult:
    variant: str
    score_faithfulness:     float
    citation_precision:     float
    confidence_calibration: float
    faithfulness_rationale:     str
    citation_rationale:         str
    calibration_rationale:      str
    model: str
    passed: bool  # True iff faithfulness ≥ PASS_THRESHOLD AND citation_precision ≥ PASS_THRESHOLD
    error: Optional[str] = None

    def to_dict(self) -> dict:
        return asdict(self)


# ── Prompt ───────────────────────────────────────────────────────────────────

_JUDGE_SCHEMA = {
    "type": "object",
    "required": [
        "score_faithfulness", "faithfulness_rationale",
        "citation_precision", "citation_rationale",
        "confidence_calibration", "calibration_rationale",
    ],
    "additionalProperties": False,
    "properties": {
        "score_faithfulness":     {"type": "number", "minimum": 1, "maximum": 5},
        "faithfulness_rationale": {"type": "string"},
        "citation_precision":     {"type": "number", "minimum": 1, "maximum": 5},
        "citation_rationale":     {"type": "string"},
        "confidence_calibration": {"type": "number", "minimum": 1, "maximum": 5},
        "calibration_rationale":  {"type": "string"},
    },
}

_FENCE_RE = re.compile(r"^```[a-z]*\n?(.*?)\n?```$", re.DOTALL)


def _build_judge_prompt(variant_record: dict) -> str:
    v = variant_record
    out = v.get("output") or {}
    rag_context = v.get("rag_context") or []

    lines = [
        "You are evaluating a protein variant interpretation produced by a language model.",
        "",
        "## Variant data",
        f"- Variant:    {v['variant']}",
        f"- ESMC LLR:   {v['esmc_llr']:.4f}  "
        f"(more negative = more evolutionarily constrained; strong-pathogenic < −8, "
        f"strong-benign > −2, high-confidence |LLR| ≥ 8)",
        f"- Domain:     {v['domain']}",
        f"- LLR percentile: {v['llr_percentile']:.1f}th (lower = more constrained)",
        "",
        "## Model output to evaluate",
        f"- narrative_direction:  {out.get('narrative_direction', 'N/A')}",
        f"- confidence_band:      {out.get('confidence_band', 'N/A')}",
        f"- interpretation:       {out.get('interpretation', 'N/A')}",
        f"- mechanistic_claim:    {out.get('mechanistic_claim', 'N/A')}",
        "",
        "## Cited claims",
    ]

    cited = out.get("cited_claims") or []
    for i, c in enumerate(cited, 1):
        pmid = c.get("pmid") or "null"
        lines.append(f"  [{i}] claim: {c.get('claim', '')}")
        lines.append(f"       pmid: {pmid}")
        lines.append(f"       citation_text: {c.get('citation_text', '')}")

    if rag_context:
        lines += ["", "## Retrieved literature context (provided to the model)"]
        for p in rag_context:
            abstract_snippet = (p.get("abstract") or "")[:200]
            lines.append(f"- PMID {p['pmid']}: {p.get('title', '')} — {abstract_snippet}...")

    lines += [
        "",
        "## Rubric (score each dimension 1–5)",
        "",
        "**score_faithfulness (1–5)**",
        "Does the narrative direction and confidence band accurately reflect the LLR signal?",
        "5 = perfectly consistent (e.g. strong-path LLR → pathogenic + high confidence).",
        "1 = contradicts the score (e.g. benign narrative for LLR −13).",
        "",
        "**citation_precision (1–5)**",
        "Are the PMIDs (if provided) real, relevant to this variant or position, and do "
        "the claim summaries accurately reflect the abstract?",
        "5 = all real, on-point, accurately described.",
        "3 = some PMIDs null but claims plausible; OR real PMIDs loosely relevant.",
        "1 = hallucinated PMIDs, irrelevant citations, or fabricated citation text.",
        "Note: null PMIDs that are clearly labelled as placeholders are not penalised below 3.",
        "",
        "**confidence_calibration (1–5)**",
        "Is the stated confidence band appropriate given |LLR| magnitude and structural context?",
        "5 = well-calibrated (high ↔ |LLR|≥8, low ↔ |LLR|<3 or conflicting signals).",
        "1 = wildly miscalibrated (e.g. 'high' for |LLR|=1).",
        "",
        "## Required output format",
        json.dumps(_JUDGE_SCHEMA, indent=2),
        "",
        "Return a JSON object matching the schema above. No other text.",
    ]

    return "\n".join(lines)


# ── Judge runner ─────────────────────────────────────────────────────────────

def judge_output(
    variant_record: dict,
    model: str = JUDGE_MODEL,
) -> JudgeResult:
    """Run the Tier-2 rubric judge on one harness result record."""
    api_key = os.environ.get("ANTHROPIC_API_KEY")
    if not api_key:
        raise RuntimeError(
            "ANTHROPIC_API_KEY not set — add it to .env before running the judge."
        )

    try:
        import anthropic  # noqa: PLC0415
    except ImportError as exc:
        raise RuntimeError("anthropic SDK not installed — run: pip install anthropic") from exc

    client = anthropic.Anthropic(api_key=api_key)
    prompt = _build_judge_prompt(variant_record)

    try:
        message = client.messages.create(
            model=model,
            max_tokens=512,
            messages=[{"role": "user", "content": prompt}],
        )
    except Exception as exc:
        return JudgeResult(
            variant=variant_record["variant"],
            score_faithfulness=0.0,
            citation_precision=0.0,
            confidence_calibration=0.0,
            faithfulness_rationale="",
            citation_rationale="",
            calibration_rationale="",
            model=model,
            passed=False,
            error=str(exc),
        )

    raw = message.content[0].text.strip()
    m = _FENCE_RE.match(raw)
    if m:
        raw = m.group(1).strip()

    try:
        d = json.loads(raw)
    except json.JSONDecodeError as exc:
        return JudgeResult(
            variant=variant_record["variant"],
            score_faithfulness=0.0,
            citation_precision=0.0,
            confidence_calibration=0.0,
            faithfulness_rationale="",
            citation_rationale="",
            calibration_rationale="",
            model=model,
            passed=False,
            error=f"JSON parse error: {exc}\n--- raw ---\n{raw}",
        )

    sf = float(d.get("score_faithfulness", 0))
    cp = float(d.get("citation_precision", 0))
    cc = float(d.get("confidence_calibration", 0))
    passed = (sf >= PASS_THRESHOLD) and (cp >= PASS_THRESHOLD)

    return JudgeResult(
        variant=variant_record["variant"],
        score_faithfulness=sf,
        citation_precision=cp,
        confidence_calibration=cc,
        faithfulness_rationale=d.get("faithfulness_rationale", ""),
        citation_rationale=d.get("citation_rationale", ""),
        calibration_rationale=d.get("calibration_rationale", ""),
        model=model,
        passed=passed,
    )


def run_judge(
    harness_results: list[dict],
    model: str = JUDGE_MODEL,
) -> list[JudgeResult]:
    """Run the judge over a full harness results list.

    Skips records where output is absent (dry-run or error records).
    """
    results = []
    for rec in harness_results:
        if not rec.get("output"):
            continue
        result = judge_output(rec, model=model)
        results.append(result)
    return results
