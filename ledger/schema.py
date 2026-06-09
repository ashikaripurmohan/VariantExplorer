"""Behavior-ledger schema for Variant Explorer.

The behavior ledger is the project's reproducibility spine (ADR 0001 §"No moat
from labels"): every scored variant is stamped with *exactly* what produced it,
so any result can be replayed and audited later. The seven provenance groups
below are the ones pinned in `architecture.html` (the "written every run" panel):

    model / checkpoint · sequence version · structure source · score method
    corpus version · prompt / schema version · timestamp + result

Design choices
--------------
* **Append-only JSONL.** One self-describing JSON object per line. The ledger is
  never mutated in place — the human-approval gate (architecture "Review" stage)
  appends a *state-change* event that references the original record's
  ``ledger_id``. This keeps the full history auditable, which is the whole point.
* **Stdlib only.** No third-party deps, so the portfolio repo stays
  zero-friction to clone and run (ADR 0001 §"reproducibility story").
* **Two event kinds** share one file:
    - ``scored``        — the full provenance record, written at the "Assemble"
                          step with ``state = "draft"``.
    - ``state_change``  — a thin event that moves a prior record between states
                          (draft → approved / rejected / superseded).
* **Self-versioned.** ``LEDGER_SCHEMA_VERSION`` is stamped on every record so old
  lines remain interpretable after the schema evolves.

Scope guardrails (ADR 0002): v1 is single missense substitutions on a canonical
isoform. The schema validates that shape and refuses anything else.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from enum import Enum
from typing import Any, Optional

# Bump when the record shape changes. Old lines keep their own stamp, so a reader
# can branch on it. Semantic: MAJOR.MINOR — MINOR is additive/back-compatible.
LEDGER_SCHEMA_VERSION = "1.0"

# The 20 standard amino-acid one-letter codes. Missense-only scope (ADR 0002):
# no stop ("*"), no gaps, no ambiguity codes.
_AA = set("ACDEFGHIKLMNPQRSTVWY")

# e.g. "R130Q" or "p.Arg130Gln" is *not* accepted here — we take the compact
# one-letter form the UI parses to. wt-pos-mut, 1-based position.
_VARIANT_RE = re.compile(r"^(?P<wt>[A-Z])(?P<pos>[1-9][0-9]*)(?P<mut>[A-Z])$")


class EventKind(str, Enum):
    """The two kinds of line in the ledger."""

    SCORED = "scored"
    STATE_CHANGE = "state_change"


class ReviewState(str, Enum):
    """Lifecycle of a scored variant. Mirrors the architecture's draft → gate flow.

    Nothing is final without the human gate; ``DRAFT`` is the only state the
    writer assigns automatically. ``ERROR`` records a run that failed before a
    clean result existed (still logged — failures are behavior too).
    """

    DRAFT = "draft"
    APPROVED = "approved"
    REJECTED = "rejected"
    SUPERSEDED = "superseded"  # replaced by a later re-score of the same input
    ERROR = "error"


# Legal state transitions for a state_change event. Keys are the *prior* state.
_ALLOWED_TRANSITIONS: dict[ReviewState, set[ReviewState]] = {
    ReviewState.DRAFT: {
        ReviewState.APPROVED,
        ReviewState.REJECTED,
        ReviewState.SUPERSEDED,
        ReviewState.ERROR,
    },
    ReviewState.APPROVED: {ReviewState.SUPERSEDED},
    ReviewState.REJECTED: {ReviewState.SUPERSEDED},
    ReviewState.ERROR: {ReviewState.SUPERSEDED},
    ReviewState.SUPERSEDED: set(),
}


class LedgerSchemaError(ValueError):
    """Raised when a record/input violates the ledger schema."""


# --------------------------------------------------------------------------- #
# Variant parsing — the deterministic-code half of the LLM/code boundary.
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class VariantInput:
    """A single validated missense substitution.

    ``raw`` is whatever the user typed (kept verbatim for the audit trail);
    ``wt_aa``/``position``/``mut_aa`` are the parsed, validated components.
    ``validated`` records whether the wild-type residue was confirmed against
    the reference sequence at ``position`` — the "won't answer based on a typo"
    check from the user journey. The writer sets it; the schema only checks shape.
    """

    raw: str
    protein: str
    uniprot_id: str
    wt_aa: str
    position: int
    mut_aa: str
    validated: bool = False

    @classmethod
    def parse(
        cls,
        variant: str,
        *,
        protein: str,
        uniprot_id: str,
        raw: Optional[str] = None,
        validated: bool = False,
    ) -> "VariantInput":
        """Parse a compact ``wt-pos-mut`` token (e.g. ``"R130Q"``).

        Validates the missense shape only (ADR 0002 scope). Sequence-position
        confirmation (does R *really* sit at 130?) is the writer's job and is
        recorded via ``validated`` — not done here, because the schema layer has
        no sequence.
        """
        token = variant.strip()
        m = _VARIANT_RE.match(token)
        if not m:
            raise LedgerSchemaError(
                f"variant {variant!r} is not a single missense substitution "
                f"(expected e.g. 'R130Q'); v1 scope excludes indels/splice/nonsense"
            )
        wt, mut = m["wt"], m["mut"]
        if wt not in _AA or mut not in _AA:
            raise LedgerSchemaError(
                f"variant {variant!r} uses a non-standard amino-acid code "
                f"(allowed: {''.join(sorted(_AA))})"
            )
        if wt == mut:
            raise LedgerSchemaError(
                f"variant {variant!r} is synonymous (wt == mut), not a missense change"
            )
        return cls(
            raw=raw if raw is not None else variant,
            protein=protein.strip(),
            uniprot_id=uniprot_id.strip(),
            wt_aa=wt,
            position=int(m["pos"]),
            mut_aa=mut,
            validated=validated,
        )


# --------------------------------------------------------------------------- #
# Provenance groups — one dataclass per "written every run" field.
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class ModelProvenance:
    """Which model scored it, and how. (ESMC 6B via Biohub `logits`, ADR 0001.)"""

    name: str = "ESMC"
    checkpoint: str = "esmc-6b-2024-12"
    score_method: str = "masked-marginal-log-likelihood"
    api_base: str = "https://biohub.ai"


@dataclass(frozen=True)
class SequenceProvenance:
    """The exact reference sequence scored against.

    ``checksum`` is a SHA-256 over the upper-cased sequence — the cheapest way to
    prove two runs scored the *same* residues even if the source version string
    drifts. The writer computes it from the sequence it actually used.
    """

    source: str = "UniProt"
    accession: str = "P60484"  # canonical PTEN (ADR 0002)
    entry_version: Optional[str] = None  # UniProt entry version, if known
    length: Optional[int] = None
    checksum: Optional[str] = None  # sha256 of the sequence


@dataclass(frozen=True)
class StructureProvenance:
    """Where the 3D structure came from and its confidence (architecture "Structure")."""

    source: Optional[str] = None  # "ESM Atlas" | "ESMFold2" | None if not fetched
    structure_id: Optional[str] = None
    plddt: Optional[float] = None
    ptm: Optional[float] = None


@dataclass(frozen=True)
class CorpusProvenance:
    """The version-pinned evidence corpus used for the cited read-out (RAG, Step 7).

    ``source_ids`` records which curated sources were actually retrieved, so a
    citation can be traced to a pinned corpus snapshot.
    """

    version: Optional[str] = None
    source_ids: list[str] = field(default_factory=list)


@dataclass(frozen=True)
class GenerationProvenance:
    """Versions of the prompt + output contract that produced the explanation.

    Separated from the model because the *same* model + different prompt/schema
    is a different behavior — and the ledger exists to make that distinction
    auditable (Step 6, LLM↔code boundary + output contract).
    """

    prompt_version: Optional[str] = None
    output_schema_version: Optional[str] = None
    explainer_model: Optional[str] = None  # the LLM that wrote the read-out


@dataclass(frozen=True)
class Cost:
    """Optional credit/token accounting (Biohub free tier = 100 credits/day)."""

    tokens: Optional[int] = None
    credits: Optional[float] = None


# --------------------------------------------------------------------------- #
# The record itself.
# --------------------------------------------------------------------------- #
def _now_iso() -> str:
    """UTC, second precision, ISO-8601 with explicit offset."""
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


def canonical_hash(payload: dict[str, Any]) -> str:
    """Stable SHA-256 over a record, excluding the hash field itself.

    Sorted keys + compact separators → byte-identical for equal content, so two
    runs that produced the same record produce the same hash. This is the
    integrity stamp on every line.
    """
    body = {k: v for k, v in payload.items() if k != "record_hash"}
    blob = json.dumps(body, sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


@dataclass
class ScoredRecord:
    """One fully-stamped scored variant — the ``scored`` event.

    This is the canonical record the writer appends at the "Assemble" step. All
    seven provenance groups are present; ``result`` carries the deterministic +
    generated outputs (score, percentile, summary, cited claims, confidence) as a
    free-form dict so the schema doesn't have to chase every product change.
    """

    ledger_id: str
    timestamp: str
    input: VariantInput
    model: ModelProvenance
    sequence: SequenceProvenance
    structure: StructureProvenance
    corpus: CorpusProvenance
    generation: GenerationProvenance
    result: dict[str, Any] = field(default_factory=dict)
    cost: Cost = field(default_factory=Cost)
    state: ReviewState = ReviewState.DRAFT
    run_id: Optional[str] = None
    schema_version: str = LEDGER_SCHEMA_VERSION
    event: EventKind = EventKind.SCORED
    record_hash: Optional[str] = None

    def to_line(self) -> dict[str, Any]:
        """Serialize to a JSON-ready dict with a fresh integrity hash."""
        payload = _to_jsonable(self)
        payload["record_hash"] = canonical_hash(payload)
        return payload


@dataclass
class StateChangeRecord:
    """A lifecycle transition for a prior ``scored`` record — the ``state_change`` event.

    Append-only: approving a draft does not edit the draft line, it appends this.
    Replaying the ledger means folding these onto their ``ledger_id``.
    """

    ledger_id: str
    timestamp: str
    prev_state: ReviewState
    new_state: ReviewState
    reviewer: Optional[str] = None
    note: Optional[str] = None
    run_id: Optional[str] = None
    schema_version: str = LEDGER_SCHEMA_VERSION
    event: EventKind = EventKind.STATE_CHANGE
    record_hash: Optional[str] = None

    def __post_init__(self) -> None:
        allowed = _ALLOWED_TRANSITIONS.get(self.prev_state, set())
        if self.new_state not in allowed:
            raise LedgerSchemaError(
                f"illegal transition {self.prev_state.value} → {self.new_state.value}"
            )

    def to_line(self) -> dict[str, Any]:
        payload = _to_jsonable(self)
        payload["record_hash"] = canonical_hash(payload)
        return payload


# --------------------------------------------------------------------------- #
# Serialization helpers.
# --------------------------------------------------------------------------- #
def _to_jsonable(obj: Any) -> Any:
    """dataclass/enum tree → plain JSON types."""
    if isinstance(obj, Enum):
        return obj.value
    if hasattr(obj, "__dataclass_fields__"):
        return {k: _to_jsonable(v) for k, v in asdict(obj).items()}
    if isinstance(obj, dict):
        return {k: _to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_to_jsonable(v) for v in obj]
    return obj


def verify_line(payload: dict[str, Any]) -> bool:
    """True iff the stored ``record_hash`` matches a recomputed canonical hash."""
    stored = payload.get("record_hash")
    return stored is not None and stored == canonical_hash(payload)


__all__ = [
    "LEDGER_SCHEMA_VERSION",
    "EventKind",
    "ReviewState",
    "LedgerSchemaError",
    "VariantInput",
    "ModelProvenance",
    "SequenceProvenance",
    "StructureProvenance",
    "CorpusProvenance",
    "GenerationProvenance",
    "Cost",
    "ScoredRecord",
    "StateChangeRecord",
    "canonical_hash",
    "verify_line",
]
