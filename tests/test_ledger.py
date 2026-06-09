"""Tests for the behavior ledger — schema validation, the writer, and integrity.

Run from the repo root::

    python3 -m unittest discover -s tests -v
    # or
    python3 tests/test_ledger.py

Uses a synthetic reference sequence (R pinned at position 130) so wild-type
validation is deterministic and doesn't depend on shipping the real PTEN
sequence into the test.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

# Make the repo root importable when run as a bare script.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from ledger import (  # noqa: E402
    LedgerSchemaError,
    LedgerWriter,
    ReviewState,
    VariantInput,
    sequence_checksum,
    verify_line,
)

# Synthetic 140-residue sequence: all alanine except R at 1-based position 130.
SEQ = ("A" * 129) + "R" + ("A" * 10)
assert SEQ[129] == "R" and len(SEQ) == 140


class VariantParsing(unittest.TestCase):
    def test_valid_missense(self):
        v = VariantInput.parse("R130Q", protein="PTEN", uniprot_id="P60484")
        self.assertEqual((v.wt_aa, v.position, v.mut_aa), ("R", 130, "Q"))
        self.assertEqual(v.raw, "R130Q")

    def test_rejects_nonstandard_and_shape(self):
        for bad in ["R130", "130Q", "R130*", "RX130Q", "p.Arg130Gln", "B130Q"]:
            with self.assertRaises(LedgerSchemaError, msg=bad):
                VariantInput.parse(bad, protein="PTEN", uniprot_id="P60484")

    def test_rejects_synonymous(self):
        with self.assertRaises(LedgerSchemaError):
            VariantInput.parse("R130R", protein="PTEN", uniprot_id="P60484")


class WriterHappyPath(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "ledger.jsonl"
        self.w = LedgerWriter(self.path, run_id="run-test")

    def tearDown(self):
        self.tmp.cleanup()

    def test_stamp_writes_full_draft_record(self):
        rec = self.w.stamp_scored(
            variant="R130Q",
            protein="PTEN",
            uniprot_id="P60484",
            sequence=SEQ,
            result={"score": -7.2, "percentile": 0.04, "confidence": "high"},
            structure={"source": "ESM Atlas", "structure_id": "MGYP123", "plddt": 91.3},
            corpus={"version": "2026-06-03", "source_ids": ["clinvar:VCV1", "uniprot:P60484"]},
            generation={"prompt_version": "explain@0.1", "output_schema_version": "result@0.1"},
            cost={"tokens": 140, "credits": 0.014},
        )
        self.assertEqual(rec.state, ReviewState.DRAFT)
        self.assertTrue(rec.ledger_id.startswith("lg-"))

        line = next(self.w.read_all())
        # All seven provenance groups present and stamped.
        self.assertEqual(line["model"]["checkpoint"], "esmc-6b-2024-12")
        self.assertEqual(line["sequence"]["length"], 140)
        self.assertEqual(line["sequence"]["checksum"], sequence_checksum(SEQ))
        self.assertTrue(line["input"]["validated"])
        self.assertEqual(line["structure"]["source"], "ESM Atlas")
        self.assertEqual(line["corpus"]["version"], "2026-06-03")
        self.assertEqual(line["generation"]["prompt_version"], "explain@0.1")
        self.assertEqual(line["result"]["score"], -7.2)
        self.assertEqual(line["run_id"], "run-test")
        self.assertTrue(verify_line(line))

    def test_wild_type_mismatch_is_refused(self):
        # Sequence has R at 130, so claiming Q130A is a typo and must be rejected.
        with self.assertRaises(LedgerSchemaError):
            self.w.stamp_scored(
                variant="Q130A", protein="PTEN", uniprot_id="P60484",
                sequence=SEQ, result={"score": 0.0},
            )
        # Nothing should have been written.
        self.assertEqual(list(self.w.read_all()), [])

    def test_position_past_end_is_refused(self):
        with self.assertRaises(LedgerSchemaError):
            self.w.stamp_scored(
                variant="A200V", protein="PTEN", uniprot_id="P60484",
                sequence=SEQ, result={"score": 0.0},
            )


class StateMachine(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "ledger.jsonl"
        self.w = LedgerWriter(self.path)
        self.rec = self.w.stamp_scored(
            variant="R130Q", protein="PTEN", uniprot_id="P60484",
            sequence=SEQ, result={"score": -7.2},
        )

    def tearDown(self):
        self.tmp.cleanup()

    def test_approve_appends_not_mutates(self):
        self.w.change_state(self.rec.ledger_id, to=ReviewState.APPROVED, reviewer="avinash")
        lines = list(self.w.read_all())
        self.assertEqual(len(lines), 2)  # draft + state_change, append-only
        self.assertEqual(lines[0]["event"], "scored")
        self.assertEqual(lines[1]["event"], "state_change")
        self.assertEqual(lines[1]["reviewer"], "avinash")
        self.assertEqual(self.w.current_state(self.rec.ledger_id), ReviewState.APPROVED)

    def test_illegal_transition_refused(self):
        self.w.change_state(self.rec.ledger_id, to=ReviewState.APPROVED)
        with self.assertRaises(LedgerSchemaError):
            # approved → rejected is not an allowed edge
            self.w.change_state(self.rec.ledger_id, to=ReviewState.REJECTED)

    def test_unknown_ledger_id_refused(self):
        with self.assertRaises(LedgerSchemaError):
            self.w.change_state("lg-does-not-exist", to=ReviewState.APPROVED)


class Integrity(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "ledger.jsonl"
        self.w = LedgerWriter(self.path)
        self.w.stamp_scored(
            variant="R130Q", protein="PTEN", uniprot_id="P60484",
            sequence=SEQ, result={"score": -7.2},
        )

    def tearDown(self):
        self.tmp.cleanup()

    def test_verify_clean_ledger(self):
        checked, bad = self.w.verify()
        self.assertEqual((checked, bad), (1, []))

    def test_tamper_is_detected(self):
        # Flip a scored value without updating the hash → integrity check fails.
        line = json.loads(self.path.read_text().strip())
        line["result"]["score"] = 999.0
        self.path.write_text(json.dumps(line) + "\n")
        checked, bad = self.w.verify()
        self.assertEqual(checked, 1)
        self.assertEqual(bad, [1])


if __name__ == "__main__":
    unittest.main(verbosity=2)
