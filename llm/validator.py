"""Deterministic validation of LLM output against its input payload (ADR 0006).

All six checks run in code only — no model call involved. This gate runs before
any output is surfaced to the human approval step.

Check IDs
---------
V1  Schema compliance — required fields present; enum values valid; length bounds met.
V2  Parse round-trip  — parsed_variant matches input wt_aa / position / mut_aa exactly.
V3  Sign consistency  — narrative_direction consistent with LLR magnitude (hard thresholds).
V4  Confidence calibration — "high" confidence requires |LLR| > LLR_HIGH_CONF_THRESHOLD.
V5  Citation format   — PMID, when present, must be digits only (no accession noise).
V6  Claim coverage    — mechanistic_claim non-empty and at least one cited_claim present.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import List

from .contracts import InputPayload, OutputPayload

# ── LLR thresholds (locked by ADR 0006) ──────────────────────────────────────

# LLR below this → model strongly predicts pathogenic; "benign" direction is a hard fail.
LLR_STRONG_PATH_THRESHOLD: float = -8.0

# LLR above this → model is not predicting pathogenic; "pathogenic" direction is a hard fail.
LLR_STRONG_BENIGN_THRESHOLD: float = -2.0

# "high" confidence requires |LLR| ≥ this (i.e., LLR ≤ −8 or LLR ≥ +8).
LLR_HIGH_CONF_THRESHOLD: float = 8.0

VALID_DIRECTIONS = frozenset({"pathogenic", "benign", "uncertain"})
VALID_CONFIDENCE  = frozenset({"high", "moderate", "low"})

_PMID_RE = re.compile(r"^\d+$")


# ── Result types ─────────────────────────────────────────────────────────────

@dataclass
class ValidationFailure:
    check_id: str
    message: str

    def __str__(self) -> str:
        return f"[{self.check_id}] {self.message}"


@dataclass
class ValidationResult:
    passed: bool
    failures: List[ValidationFailure]

    def add_failure(self, check_id: str, message: str) -> None:
        self.failures.append(ValidationFailure(check_id, message))
        self.passed = False

    @property
    def summary(self) -> str:
        if self.passed:
            return "PASS (all 6 checks)"
        failed = sorted({f.check_id for f in self.failures})
        return f"FAIL ({', '.join(failed)})"

    def __str__(self) -> str:
        lines = [self.summary]
        for f in self.failures:
            lines.append(f"  {f}")
        return "\n".join(lines)


# ── Main entry point ─────────────────────────────────────────────────────────

def validate(inp: InputPayload, out: OutputPayload) -> ValidationResult:
    """Run all deterministic checks and return a ValidationResult.

    Does not raise — callers inspect result.passed and result.failures.
    """
    r = ValidationResult(passed=True, failures=[])

    # V1 — schema compliance
    if out.narrative_direction not in VALID_DIRECTIONS:
        r.add_failure("V1", f"narrative_direction '{out.narrative_direction}' not in {set(VALID_DIRECTIONS)}")
    if out.confidence_band not in VALID_CONFIDENCE:
        r.add_failure("V1", f"confidence_band '{out.confidence_band}' not in {set(VALID_CONFIDENCE)}")
    interp_len = len(out.interpretation or "")
    if not (50 <= interp_len <= 600):
        r.add_failure("V1", f"interpretation length {interp_len} not in [50, 600]")

    # V2 — parse round-trip
    pv = out.parsed_variant
    if pv.wt_aa != inp.wt_aa:
        r.add_failure("V2", f"parsed wt_aa '{pv.wt_aa}' ≠ input '{inp.wt_aa}'")
    if pv.position != inp.position:
        r.add_failure("V2", f"parsed position {pv.position} ≠ input {inp.position}")
    if pv.mut_aa != inp.mut_aa:
        r.add_failure("V2", f"parsed mut_aa '{pv.mut_aa}' ≠ input '{inp.mut_aa}'")

    # V3 — sign consistency
    llr = inp.esmc_llr
    direction = out.narrative_direction
    if llr < LLR_STRONG_PATH_THRESHOLD and direction == "benign":
        r.add_failure(
            "V3",
            f"LLR {llr:.3f} < {LLR_STRONG_PATH_THRESHOLD} (strong pathogenic signal) "
            f"but narrative_direction is 'benign'",
        )
    if llr > LLR_STRONG_BENIGN_THRESHOLD and direction == "pathogenic":
        r.add_failure(
            "V3",
            f"LLR {llr:.3f} > {LLR_STRONG_BENIGN_THRESHOLD} (weak pathogenic signal) "
            f"but narrative_direction is 'pathogenic'",
        )

    # V4 — confidence calibration
    if out.confidence_band == "high" and abs(llr) < LLR_HIGH_CONF_THRESHOLD:
        r.add_failure(
            "V4",
            f"confidence_band 'high' but |LLR| {abs(llr):.3f} < {LLR_HIGH_CONF_THRESHOLD}",
        )

    # V5 — citation PMID format
    for i, cc in enumerate(out.cited_claims):
        if cc.pmid is not None and not _PMID_RE.fullmatch(cc.pmid):
            r.add_failure("V5", f"cited_claims[{i}].pmid '{cc.pmid}' is not digits-only")

    # V6 — claim coverage
    if not out.mechanistic_claim or len(out.mechanistic_claim.strip()) < 20:
        r.add_failure("V6", f"mechanistic_claim too short or empty")
    if not out.cited_claims:
        r.add_failure("V6", "cited_claims is empty — at least one claim required")

    return r
