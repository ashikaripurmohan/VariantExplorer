"""Step 9 pipeline tests — mocked ESMC + LLM calls.

Tests assert:
  - All 7 event types fire in order for R130Q (parse → score → retrieve →
    interpret → validate → ledger → gate).
  - Error paths: bad format, wt mismatch, missing API key.
  - Ledger state transitions: draft → approved, draft → rejected.
"""

from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from llm.contracts import InputPayload, OutputPayload, ParsedVariant, CitedClaim


# ── Fixtures ─────────────────────────────────────────────────────────────────

def _make_output(direction="pathogenic", confidence="high") -> OutputPayload:
    return OutputPayload(
        parsed_variant=ParsedVariant(wt_aa="R", position=130, mut_aa="Q"),
        narrative_direction=direction,
        confidence_band=confidence,
        interpretation=(
            "The R130Q substitution at the catalytic arginine of PTEN disrupts "
            "phosphatase activity, resulting in PI3K/AKT pathway hyperactivation. "
            "This variant is a well-characterised pathogenic mutation in Cowden syndrome."
        ),
        mechanistic_claim=(
            "R130 directly contacts the phosphate group of the PIP3 substrate; "
            "the Q substitution abolishes this interaction."
        ),
        cited_claims=[
            CitedClaim(
                claim="R130 is essential for PTEN catalytic activity.",
                pmid="10862623",
                citation_text="Lee et al. 2004",
            )
        ],
        model_note=None,
    )


def _make_validation_pass():
    from llm.validator import ValidationResult
    return ValidationResult(passed=True, failures=[])


def _make_validation_fail():
    from llm.validator import ValidationResult, ValidationFailure
    r = ValidationResult(passed=False, failures=[])
    r.failures.append(ValidationFailure(check_id="V4", message="confidence 'high' but |LLR| < 8"))
    r.passed = False
    return r


# ── Helpers ───────────────────────────────────────────────────────────────────

def collect_events(variant: str, *, extra_patches=None) -> list[dict]:
    """Run the pipeline with mocked ESMC + LLM, return all events as a list."""
    out = _make_output()
    val = _make_validation_pass()

    patches = {
        "call_llm": MagicMock(return_value=(out, val)),
    }
    if extra_patches:
        patches.update(extra_patches)

    with tempfile.TemporaryDirectory() as tmp:
        ledger_path = Path(tmp) / "ledger.jsonl"
        # Patch the module-level _ledger so writes go to a temp file
        from ledger.writer import LedgerWriter
        mock_ledger = LedgerWriter(ledger_path)

        with patch("explorer.pipeline._ledger", mock_ledger), \
             patch("explorer.pipeline._score_lookup", None), \
             patch("explorer.pipeline._all_llrs", None), \
             patch("explorer.pipeline._hotspot_positions", None), \
             patch("explorer.pipeline._rag_index", None):
            # Patch _load_score_lookup to return R130Q in the pre-computed set
            mock_lookup = {"R130Q": (-11.8918, 32.9)}
            mock_all = [-11.8918, -5.2, -1.54, -0.41]
            with patch("explorer.pipeline._load_score_lookup",
                       return_value=(mock_lookup, mock_all)):
                with patch.multiple("explorer.pipeline", **patches):
                    from explorer.pipeline import run_pipeline
                    return list(run_pipeline(variant))


# ── Tests ─────────────────────────────────────────────────────────────────────

class TestPipelineHappyPath(unittest.TestCase):

    def setUp(self):
        self.events = collect_events("R130Q")

    def test_event_steps_fire_in_order(self):
        steps = [e["step"] for e in self.events]
        expected = ["parse", "parse", "score", "score", "retrieve", "retrieve",
                    "interpret", "interpret", "validate", "validate",
                    "ledger", "ledger", "gate"]
        self.assertEqual(steps, expected)

    def test_final_event_is_gate_ready(self):
        last = self.events[-1]
        self.assertEqual(last["step"], "gate")
        self.assertEqual(last["status"], "ready")
        self.assertIn("ledger_id", last["payload"])

    def test_parse_done_payload(self):
        done = next(e for e in self.events if e["step"] == "parse" and e["status"] == "done")
        p = done["payload"]
        self.assertEqual(p["wt_aa"], "R")
        self.assertEqual(p["position"], 130)
        self.assertEqual(p["mut_aa"], "Q")
        self.assertIn("domain", p)
        self.assertIn("sequence_context", p)

    def test_score_done_payload(self):
        done = next(e for e in self.events if e["step"] == "score" and e["status"] == "done")
        p = done["payload"]
        self.assertAlmostEqual(p["esmc_llr"], -11.8918, places=3)
        self.assertAlmostEqual(p["llr_percentile"], 32.9, places=1)
        self.assertEqual(p["source"], "pre-computed")

    def test_interpret_done_payload(self):
        done = next(e for e in self.events if e["step"] == "interpret" and e["status"] == "done")
        p = done["payload"]
        self.assertEqual(p["narrative_direction"], "pathogenic")
        self.assertEqual(p["confidence_band"], "high")
        self.assertGreater(len(p["interpretation"]), 50)
        self.assertIsInstance(p["cited_claims"], list)
        self.assertGreater(len(p["cited_claims"]), 0)

    def test_validate_done_passes(self):
        done = next(e for e in self.events if e["step"] == "validate" and e["status"] == "done")
        self.assertTrue(done["payload"]["passed"])
        self.assertEqual(done["payload"]["failures"], [])

    def test_ledger_done_has_id(self):
        done = next(e for e in self.events if e["step"] == "ledger" and e["status"] == "done")
        self.assertIn("ledger_id", done["payload"])
        ledger_id = done["payload"]["ledger_id"]
        self.assertTrue(ledger_id.startswith("lg-"))

    def test_gate_ready_ledger_id_matches_ledger_done(self):
        ledger_done = next(e for e in self.events if e["step"] == "ledger" and e["status"] == "done")
        gate_ready  = next(e for e in self.events if e["step"] == "gate"   and e["status"] == "ready")
        self.assertEqual(ledger_done["payload"]["ledger_id"], gate_ready["payload"]["ledger_id"])

    def test_no_error_events(self):
        errors = [e for e in self.events if e["status"] == "error"]
        self.assertEqual(errors, [])


class TestParseErrors(unittest.TestCase):

    def _run(self, variant):
        from explorer.pipeline import run_pipeline
        with patch("explorer.pipeline._score_lookup", None), \
             patch("explorer.pipeline._all_llrs", None), \
             patch("explorer.pipeline._hotspot_positions", None), \
             patch("explorer.pipeline._rag_index", None):
            mock_lookup = {}
            mock_all = []
            with patch("explorer.pipeline._load_score_lookup",
                       return_value=(mock_lookup, mock_all)):
                return list(run_pipeline(variant))

    def test_invalid_format_yields_parse_error(self):
        events = self._run("INVALID")
        self.assertTrue(any(e["step"] == "parse" and e["status"] == "error" for e in events))

    def test_lowercase_accepted(self):
        # R130Q in lowercase should still parse (normalised to upper)
        events = collect_events("r130q")
        parse_done = next((e for e in events if e["step"] == "parse" and e["status"] == "done"), None)
        self.assertIsNotNone(parse_done)
        self.assertEqual(parse_done["payload"]["variant"], "R130Q")

    def test_wt_mismatch_yields_parse_error(self):
        # Position 130 is R in PTEN; A130Q should fail WT check
        events = collect_events("A130Q")
        self.assertTrue(any(e["step"] == "parse" and e["status"] == "error" for e in events))

    def test_synonymous_yields_parse_error(self):
        events = collect_events("R130R")
        self.assertTrue(any(e["step"] == "parse" and e["status"] == "error" for e in events))

    def test_pipeline_stops_after_parse_error(self):
        events = self._run("INVALID")
        steps = {e["step"] for e in events}
        self.assertNotIn("score", steps)
        self.assertNotIn("interpret", steps)


class TestScoreNotFound(unittest.TestCase):

    def test_unknown_variant_without_esm_yields_score_error(self):
        """Variant not in lookup, torch/esm unavailable → score error."""
        import sys
        with patch("explorer.pipeline._score_lookup", None), \
             patch("explorer.pipeline._all_llrs", None), \
             patch("explorer.pipeline._hotspot_positions", None), \
             patch("explorer.pipeline._rag_index", None):
            empty_lookup = {}
            empty_llrs = []
            with patch("explorer.pipeline._load_score_lookup",
                       return_value=(empty_lookup, empty_llrs)):
                # Block torch so the ImportError branch fires.
                # patch.dict with None causes `import torch` to raise ImportError.
                with patch.dict(sys.modules, {"torch": None}):
                    from explorer.pipeline import run_pipeline
                    events = list(run_pipeline("A79T"))
        self.assertTrue(any(e["step"] == "score" and e["status"] == "error" for e in events))


class TestValidationFailuresPassThrough(unittest.TestCase):

    def test_validation_fail_does_not_block_gate(self):
        """Even with a validation failure, gate_ready still fires."""
        out = _make_output(direction="pathogenic", confidence="high")
        val = _make_validation_fail()

        tmp_dir = Path(tempfile.mkdtemp())
        try:
            from ledger.writer import LedgerWriter
            mock_ledger = LedgerWriter(tmp_dir / "ledger.jsonl")
            with patch("explorer.pipeline._ledger", mock_ledger), \
                 patch("explorer.pipeline._score_lookup", None), \
                 patch("explorer.pipeline._all_llrs", None), \
                 patch("explorer.pipeline._hotspot_positions", None), \
                 patch("explorer.pipeline._rag_index", None), \
                 patch("explorer.pipeline.call_llm", return_value=(out, val)), \
                 patch("explorer.pipeline._load_score_lookup",
                       return_value=({"R130Q": (-11.89, 32.9)}, [-11.89])):
                from explorer.pipeline import run_pipeline
                events = list(run_pipeline("R130Q"))
        finally:
            import shutil
            shutil.rmtree(tmp_dir, ignore_errors=True)

        gate = next((e for e in events if e["step"] == "gate" and e["status"] == "ready"), None)
        self.assertIsNotNone(gate, "gate_ready should still fire despite validation failure")

        validate_done = next(e for e in events if e["step"] == "validate" and e["status"] == "done")
        self.assertFalse(validate_done["payload"]["passed"])
        self.assertGreater(len(validate_done["payload"]["failures"]), 0)


class TestLedgerStateTransitions(unittest.TestCase):

    def setUp(self):
        # Use mkdtemp so the directory persists for the lifetime of each test.
        self._tmp_dir = Path(tempfile.mkdtemp())

    def tearDown(self):
        import shutil
        shutil.rmtree(self._tmp_dir, ignore_errors=True)

    def _get_ledger_id(self):
        ledger_path = self._tmp_dir / "ledger.jsonl"
        from ledger.writer import LedgerWriter
        mock_ledger = LedgerWriter(ledger_path)
        out = _make_output()
        val = _make_validation_pass()
        with patch("explorer.pipeline._ledger", mock_ledger), \
             patch("explorer.pipeline._score_lookup", None), \
             patch("explorer.pipeline._all_llrs", None), \
             patch("explorer.pipeline._hotspot_positions", None), \
             patch("explorer.pipeline._rag_index", None), \
             patch("explorer.pipeline.call_llm", return_value=(out, val)), \
             patch("explorer.pipeline._load_score_lookup",
                   return_value=({"R130Q": (-11.89, 32.9)}, [-11.89])):
            from explorer.pipeline import run_pipeline
            events = list(run_pipeline("R130Q"))
        gate = next(e for e in events if e["step"] == "gate" and e["status"] == "ready")
        return gate["payload"]["ledger_id"], mock_ledger

    def test_approve_transitions_to_approved(self):
        ledger_id, writer = self._get_ledger_id()
        from ledger.schema import ReviewState
        record = writer.change_state(ledger_id, to=ReviewState.APPROVED, reviewer="test")
        self.assertEqual(record.new_state, ReviewState.APPROVED)

    def test_reject_transitions_to_rejected(self):
        ledger_id, writer = self._get_ledger_id()
        from ledger.schema import ReviewState
        record = writer.change_state(ledger_id, to=ReviewState.REJECTED, reviewer="test")
        self.assertEqual(record.new_state, ReviewState.REJECTED)

    def test_apply_gate_approve(self):
        ledger_id, writer = self._get_ledger_id()
        with patch("explorer.pipeline._ledger", writer):
            from explorer.pipeline import apply_gate
            result = apply_gate(ledger_id, "approve")
        self.assertTrue(result["ok"])
        self.assertEqual(result["new_state"], "approved")

    def test_apply_gate_reject(self):
        ledger_id, writer = self._get_ledger_id()
        with patch("explorer.pipeline._ledger", writer):
            from explorer.pipeline import apply_gate
            result = apply_gate(ledger_id, "reject")
        self.assertTrue(result["ok"])
        self.assertEqual(result["new_state"], "rejected")

    def test_apply_gate_invalid_action_raises(self):
        ledger_id, writer = self._get_ledger_id()
        with patch("explorer.pipeline._ledger", writer):
            from explorer.pipeline import apply_gate
            with self.assertRaises(ValueError):
                apply_gate(ledger_id, "maybe")

    def test_ledger_draft_state_before_gate(self):
        ledger_id, writer = self._get_ledger_id()
        from ledger.schema import ReviewState
        state = writer.current_state(ledger_id)
        self.assertEqual(state, ReviewState.DRAFT)


class TestLLMMissingKey(unittest.TestCase):

    def test_missing_key_yields_interpret_error(self):
        from llm.caller import MissingKeyError

        with patch("explorer.pipeline._score_lookup", None), \
             patch("explorer.pipeline._all_llrs", None), \
             patch("explorer.pipeline._hotspot_positions", None), \
             patch("explorer.pipeline._rag_index", None), \
             patch("explorer.pipeline.call_llm", side_effect=MissingKeyError("no key")), \
             patch("explorer.pipeline._load_score_lookup",
                   return_value=({"R130Q": (-11.89, 32.9)}, [-11.89])):
            from explorer.pipeline import run_pipeline
            events = list(run_pipeline("R130Q"))

        self.assertTrue(any(e["step"] == "interpret" and e["status"] == "error" for e in events))
        gate_events = [e for e in events if e["step"] == "gate"]
        self.assertEqual(gate_events, [])


if __name__ == "__main__":
    unittest.main(verbosity=2)
