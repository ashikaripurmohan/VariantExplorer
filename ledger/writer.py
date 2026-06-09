"""Append-only writer for the Variant Explorer behavior ledger.

`LedgerWriter` is the one object the pipeline calls at the "Assemble" step to
stamp a scored variant, and again at the human-gate step to record an approval
or rejection. It owns the file handle, the ID/timestamp generation, sequence
checksumming, and append-only integrity — callers just hand it provenance.

Usage (the happy path)::

    writer = LedgerWriter("data/ledger/behavior-ledger.jsonl")

    record = writer.stamp_scored(
        variant="R130Q", protein="PTEN", uniprot_id="P60484",
        sequence=PTEN_SEQUENCE,                 # checksum + length derived here
        result={"score": -7.2, "percentile": 0.04, "summary": "...", "confidence": "high"},
        structure={"source": "ESM Atlas", "structure_id": "MGYP...", "plddt": 91.3},
        corpus={"version": "2026-06-03", "source_ids": ["clinvar:VCV000...", "uniprot:P60484"]},
        generation={"prompt_version": "explain@0.1", "output_schema_version": "result@0.1"},
    )

    # ...human reviews it...
    writer.change_state(record.ledger_id, to=ReviewState.APPROVED, reviewer="avinash")

Every write returns the in-memory record so the caller has the ``ledger_id``
without re-reading the file. Concurrency: a single line is written with one
``write()`` under an exclusive advisory lock, so concurrent writers interleave
*lines*, never bytes within a line.
"""

from __future__ import annotations

import hashlib
import os
import uuid
from pathlib import Path
from typing import Any, Iterator, Optional, Union

from .schema import (
    Cost,
    CorpusProvenance,
    GenerationProvenance,
    LedgerSchemaError,
    ModelProvenance,
    ReviewState,
    ScoredRecord,
    SequenceProvenance,
    StateChangeRecord,
    StructureProvenance,
    VariantInput,
    _now_iso,
    verify_line,
)

# Optional file locking — POSIX only; degrades gracefully on platforms without it.
try:
    import fcntl  # type: ignore

    _HAVE_FCNTL = True
except ImportError:  # pragma: no cover - non-POSIX
    _HAVE_FCNTL = False


DEFAULT_LEDGER_PATH = "data/ledger/behavior-ledger.jsonl"


def sequence_checksum(sequence: str) -> str:
    """SHA-256 over the upper-cased residue string — proves which residues were scored."""
    return hashlib.sha256(sequence.strip().upper().encode("ascii")).hexdigest()


def _coerce(value: Any, cls: Any, default: Any) -> Any:
    """Accept either a ready dataclass instance or a plain dict of overrides."""
    if value is None:
        return default
    if isinstance(value, cls):
        return value
    if isinstance(value, dict):
        return cls(**value)
    raise LedgerSchemaError(f"expected {cls.__name__} or dict, got {type(value).__name__}")


class LedgerWriter:
    """Stamps scored variants into an append-only JSONL behavior ledger."""

    def __init__(
        self,
        path: Union[str, Path] = DEFAULT_LEDGER_PATH,
        *,
        run_id: Optional[str] = None,
        model: Optional[ModelProvenance] = None,
    ) -> None:
        """
        Args:
            path: ledger file; parent dirs are created on first write.
            run_id: groups every record written by this instance (one pipeline
                run / session). Auto-generated if omitted.
            model: default model provenance for ``stamp_scored`` (override per call
                if a record used a different checkpoint).
        """
        self.path = Path(path)
        self.run_id = run_id or f"run-{uuid.uuid4().hex[:12]}"
        self.default_model = model or ModelProvenance()

    # ----------------------------------------------------------------- write
    def stamp_scored(
        self,
        *,
        variant: str,
        protein: str,
        uniprot_id: str,
        result: dict[str, Any],
        sequence: Optional[str] = None,
        wt_validated: Optional[bool] = None,
        model: Optional[ModelProvenance] = None,
        sequence_meta: Union[SequenceProvenance, dict[str, Any], None] = None,
        structure: Union[StructureProvenance, dict[str, Any], None] = None,
        corpus: Union[CorpusProvenance, dict[str, Any], None] = None,
        generation: Union[GenerationProvenance, dict[str, Any], None] = None,
        cost: Union[Cost, dict[str, Any], None] = None,
        raw_input: Optional[str] = None,
    ) -> ScoredRecord:
        """Build, validate, and append one ``scored`` record (state = draft).

        The wild-type residue is confirmed against ``sequence`` when supplied:
        if the letter the caller named doesn't sit at that 1-based position, the
        write is refused — the "won't answer based on a typo" guarantee. Pass
        ``wt_validated`` explicitly to override (e.g. validation done upstream).
        """
        parsed = VariantInput.parse(
            variant, protein=protein, uniprot_id=uniprot_id, raw=raw_input
        )

        seq_meta = _coerce(sequence_meta, SequenceProvenance, SequenceProvenance())
        validated = bool(wt_validated)
        if sequence is not None:
            seq = sequence.strip().upper()
            self._check_wt(parsed, seq)
            validated = True if wt_validated is None else bool(wt_validated)
            # Derive length + checksum from the sequence actually used, unless the
            # caller already pinned them.
            seq_meta = SequenceProvenance(
                source=seq_meta.source,
                accession=seq_meta.accession or uniprot_id,
                entry_version=seq_meta.entry_version,
                length=seq_meta.length if seq_meta.length is not None else len(seq),
                checksum=seq_meta.checksum or sequence_checksum(seq),
            )

        parsed = VariantInput(
            raw=parsed.raw,
            protein=parsed.protein,
            uniprot_id=parsed.uniprot_id,
            wt_aa=parsed.wt_aa,
            position=parsed.position,
            mut_aa=parsed.mut_aa,
            validated=validated,
        )

        record = ScoredRecord(
            ledger_id=f"lg-{uuid.uuid4().hex}",
            timestamp=_now_iso(),
            input=parsed,
            model=model or self.default_model,
            sequence=seq_meta,
            structure=_coerce(structure, StructureProvenance, StructureProvenance()),
            corpus=_coerce(corpus, CorpusProvenance, CorpusProvenance()),
            generation=_coerce(generation, GenerationProvenance, GenerationProvenance()),
            result=dict(result),
            cost=_coerce(cost, Cost, Cost()),
            state=ReviewState.DRAFT,
            run_id=self.run_id,
        )
        self._append(record.to_line())
        return record

    def change_state(
        self,
        ledger_id: str,
        *,
        to: ReviewState,
        reviewer: Optional[str] = None,
        note: Optional[str] = None,
    ) -> StateChangeRecord:
        """Append a ``state_change`` event moving a prior record to a new state.

        The prior state is read back from the ledger (the latest event for that
        ``ledger_id``); the transition is validated against the schema's allowed
        edges. Raises if the ledger_id is unknown or the transition is illegal.
        """
        prev = self.current_state(ledger_id)
        if prev is None:
            raise LedgerSchemaError(f"unknown ledger_id {ledger_id!r}")
        record = StateChangeRecord(
            ledger_id=ledger_id,
            timestamp=_now_iso(),
            prev_state=prev,
            new_state=to,
            reviewer=reviewer,
            note=note,
            run_id=self.run_id,
        )
        self._append(record.to_line())
        return record

    # ----------------------------------------------------------------- read
    def read_all(self) -> Iterator[dict[str, Any]]:
        """Yield every ledger line as a dict, in write order. Empty if no file yet."""
        import json

        if not self.path.exists():
            return
        with self.path.open("r", encoding="utf-8") as fh:
            for n, line in enumerate(fh, 1):
                line = line.strip()
                if not line:
                    continue
                try:
                    yield json.loads(line)
                except json.JSONDecodeError as exc:  # pragma: no cover
                    raise LedgerSchemaError(f"corrupt ledger line {n}: {exc}") from exc

    def current_state(self, ledger_id: str) -> Optional[ReviewState]:
        """Fold the ledger to the latest state of one record, or None if unknown."""
        state: Optional[ReviewState] = None
        for line in self.read_all():
            if line.get("ledger_id") != ledger_id:
                continue
            if line.get("event") == "scored":
                state = ReviewState(line["state"])
            elif line.get("event") == "state_change":
                state = ReviewState(line["new_state"])
        return state

    def verify(self) -> tuple[int, list[int]]:
        """Re-hash every line. Returns (lines_checked, [1-based line numbers that failed])."""
        bad: list[int] = []
        checked = 0
        for n, line in enumerate(self.read_all(), 1):
            checked += 1
            if not verify_line(line):
                bad.append(n)
        return checked, bad

    # --------------------------------------------------------------- internal
    @staticmethod
    def _check_wt(parsed: VariantInput, sequence: str) -> None:
        pos = parsed.position
        if pos > len(sequence):
            raise LedgerSchemaError(
                f"position {pos} is past the end of the {len(sequence)}-residue sequence"
            )
        actual = sequence[pos - 1]
        if actual != parsed.wt_aa:
            raise LedgerSchemaError(
                f"wild-type mismatch: variant claims {parsed.wt_aa} at position {pos}, "
                f"but the reference sequence has {actual} (refusing to score a typo)"
            )

    def _append(self, payload: dict[str, Any]) -> None:
        import json

        self.path.parent.mkdir(parents=True, exist_ok=True)
        line = json.dumps(payload, ensure_ascii=False, separators=(",", ":")) + "\n"
        with self.path.open("a", encoding="utf-8") as fh:
            if _HAVE_FCNTL:
                fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
            try:
                fh.write(line)
                fh.flush()
                os.fsync(fh.fileno())
            finally:
                if _HAVE_FCNTL:
                    fcntl.flock(fh.fileno(), fcntl.LOCK_UN)


__all__ = ["LedgerWriter", "sequence_checksum", "DEFAULT_LEDGER_PATH"]
