"""Variant Explorer behavior ledger — schema + append-only writer.

The behavior ledger stamps every scored variant with the exact provenance that
produced it (model/checkpoint, sequence version, structure source, score method,
corpus version, prompt/schema version, timestamp + result) so any result can be
replayed and audited. See `ledger.schema` for the record shape and
`ledger.writer.LedgerWriter` for the stamp/approve API.

Step 3 of the execution plan (architecture.html → "Behavior ledger").
"""

from __future__ import annotations

from .schema import (
    LEDGER_SCHEMA_VERSION,
    Cost,
    CorpusProvenance,
    EventKind,
    GenerationProvenance,
    LedgerSchemaError,
    ModelProvenance,
    ReviewState,
    ScoredRecord,
    SequenceProvenance,
    StateChangeRecord,
    StructureProvenance,
    VariantInput,
    canonical_hash,
    verify_line,
)
from .writer import DEFAULT_LEDGER_PATH, LedgerWriter, sequence_checksum

__all__ = [
    "LEDGER_SCHEMA_VERSION",
    "DEFAULT_LEDGER_PATH",
    "LedgerWriter",
    "sequence_checksum",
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
