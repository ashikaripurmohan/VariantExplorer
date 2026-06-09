"""Input/output data contracts for the LLM interpretation layer (ADR 0006).

Two dataclasses define the exact interface:
  InputPayload  — structured data assembled by deterministic code and sent to the LLM.
  OutputPayload — structured JSON the LLM must return; validated before use.

OUTPUT_SCHEMA is the JSON Schema the LLM prompt references when requesting
structured output. It is the normative definition of what the LLM must produce.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import List, Optional

# ── Domain classification ────────────────────────────────────────────────────

DOMAIN_BOUNDARIES = {
    "pbd":                    (1,   14),
    "phosphatase_catalytic":  (120, 135),  # WPD-like loop / active-site core
    "phosphatase":            (15,  185),
    "c2":                     (186, 351),
    "c_tail":                 (352, 403),
}

def classify_domain(position: int) -> str:
    """Assign a PTEN domain label to a 1-based residue position (P60484, 403 aa)."""
    if 120 <= position <= 135:
        return "phosphatase_catalytic"
    if position <= 14:
        return "pbd"
    if position <= 185:
        return "phosphatase"
    if position <= 351:
        return "c2"
    return "c_tail"


# ── Input payload ────────────────────────────────────────────────────────────

@dataclass
class InputPayload:
    """All context passed to the LLM for one variant.

    Assembled entirely by deterministic code — no model call involved.
    The ClinVar label is intentionally excluded: the LLM must reason from
    biology, not look up the answer.
    """
    protein: str            # "PTEN"
    uniprot: str            # "P60484"
    variant: str            # "R130Q"  (compact wt-pos-mut notation)
    wt_aa: str              # single-letter wild-type amino acid
    position: int           # 1-based residue position
    mut_aa: str             # single-letter mutant amino acid
    esmc_llr: float         # single-pass pseudo-LLR (ADR 0005; more negative → more surprising)
    llr_percentile: float   # percentile among all scored PTEN variants (lower = more constrained)
    sequence_context: str   # 21-residue window centred on position; wt residue is upper-case
    domain: str             # from classify_domain()
    known_hotspot: bool     # True if ≥2 P/LP submissions at this position in ClinVar train set

    def to_dict(self) -> dict:
        return asdict(self)


# ── Output payload ───────────────────────────────────────────────────────────

@dataclass
class ParsedVariant:
    """The LLM's parse of the variant string — checked round-trip by the validator (V2)."""
    wt_aa: str
    position: int
    mut_aa: str


@dataclass
class CitedClaim:
    """One cited claim in the interpretation.

    In Step 6 (no RAG yet) the LLM may supply a placeholder citation_text and
    set pmid to null. Step 7 replaces placeholders with real PMIDs via RAG.
    """
    claim: str
    pmid: Optional[str] = None      # digits-only string if set; null is fine until Step 7
    citation_text: str = ""


@dataclass
class OutputPayload:
    """Structured JSON the LLM must return.

    Constructed from the LLM's raw JSON response by OutputPayload.from_dict().
    All fields listed in OUTPUT_SCHEMA are required.
    """
    parsed_variant: ParsedVariant
    narrative_direction: str        # "pathogenic" | "benign" | "uncertain"
    confidence_band: str            # "high" | "moderate" | "low"
    interpretation: str             # 2–4 sentence plain-language summary
    mechanistic_claim: str          # one specific biological mechanism
    cited_claims: List[CitedClaim]  # 1–3 claims; RAG fills real PMIDs in Step 7
    model_note: Optional[str] = None  # optional caveat (approximation warnings, etc.)

    def to_dict(self) -> dict:
        return asdict(self)

    @classmethod
    def from_dict(cls, d: dict) -> "OutputPayload":
        pv = ParsedVariant(**d["parsed_variant"])
        ccs = [CitedClaim(**c) for c in d.get("cited_claims", [])]
        return cls(
            parsed_variant=pv,
            narrative_direction=d["narrative_direction"],
            confidence_band=d["confidence_band"],
            interpretation=d["interpretation"],
            mechanistic_claim=d["mechanistic_claim"],
            cited_claims=ccs,
            model_note=d.get("model_note"),
        )


# ── JSON Schema (normative output spec for the LLM prompt) ──────────────────

OUTPUT_SCHEMA: dict = {
    "type": "object",
    "required": [
        "parsed_variant",
        "narrative_direction",
        "confidence_band",
        "interpretation",
        "mechanistic_claim",
        "cited_claims",
    ],
    "additionalProperties": False,
    "properties": {
        "parsed_variant": {
            "type": "object",
            "required": ["wt_aa", "position", "mut_aa"],
            "additionalProperties": False,
            "properties": {
                "wt_aa":    {"type": "string", "pattern": "^[ACDEFGHIKLMNPQRSTVWY]$"},
                "position": {"type": "integer", "minimum": 1, "maximum": 403},
                "mut_aa":   {"type": "string", "pattern": "^[ACDEFGHIKLMNPQRSTVWY]$"},
            },
        },
        "narrative_direction": {
            "type": "string",
            "enum": ["pathogenic", "benign", "uncertain"],
            "description": "Overall functional verdict consistent with the LLR sign.",
        },
        "confidence_band": {
            "type": "string",
            "enum": ["high", "moderate", "low"],
            "description": "'high' only when |LLR| > 8 and strong structural rationale exists.",
        },
        "interpretation": {
            "type": "string",
            "minLength": 50,
            "maxLength": 600,
            "description": "2–4 sentence plain-language explanation for a clinician audience.",
        },
        "mechanistic_claim": {
            "type": "string",
            "minLength": 20,
            "description": "One specific, falsifiable biological mechanism statement.",
        },
        "cited_claims": {
            "type": "array",
            "minItems": 1,
            "maxItems": 3,
            "items": {
                "type": "object",
                "required": ["claim", "citation_text"],
                "additionalProperties": False,
                "properties": {
                    "claim":         {"type": "string"},
                    "pmid":          {"type": ["string", "null"]},
                    "citation_text": {"type": "string"},
                },
            },
        },
        "model_note": {
            "type": ["string", "null"],
            "description": "Optional caveat about model limitations or approximations.",
        },
    },
}
