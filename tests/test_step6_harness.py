"""Step 6 test harness — unit tests for the LLM↔code boundary (ADR 0006).

All tests run without an LLM call (fixture-based). They exercise:
  - InputPayload assembly and classify_domain()
  - OutputPayload.from_dict() round-trip
  - Validator checks V1–V6 (valid and invalid fixtures)
  - Prompt builder (smoke test — no API call)

Run:
    python3 -m unittest tests.test_step6_harness -v
"""

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from llm.contracts import (
    InputPayload,
    OutputPayload,
    ParsedVariant,
    CitedClaim,
    classify_domain,
    OUTPUT_SCHEMA,
)
from llm.validator import (
    validate,
    LLR_STRONG_PATH_THRESHOLD,
    LLR_STRONG_BENIGN_THRESHOLD,
    LLR_HIGH_CONF_THRESHOLD,
)
from llm.prompt_builder import build_system_prompt, build_user_prompt


# ── Shared fixtures ──────────────────────────────────────────────────────────

def _make_input(
    variant="R130Q",
    wt_aa="R",
    position=130,
    mut_aa="Q",
    esmc_llr=-11.891846,
    llr_percentile=32.9,
    sequence_context="aaihckagkgRtgvmicayll",
    domain="phosphatase_catalytic",
    known_hotspot=True,
) -> InputPayload:
    return InputPayload(
        protein="PTEN",
        uniprot="P60484",
        variant=variant,
        wt_aa=wt_aa,
        position=position,
        mut_aa=mut_aa,
        esmc_llr=esmc_llr,
        llr_percentile=llr_percentile,
        sequence_context=sequence_context,
        domain=domain,
        known_hotspot=known_hotspot,
    )


def _make_output(
    wt_aa="R",
    position=130,
    mut_aa="Q",
    narrative_direction="pathogenic",
    confidence_band="high",
    interpretation=(
        "Arginine 130 sits in the WPD-like catalytic loop and forms critical contacts "
        "with the phosphate group of PIP3. Substitution to glutamine eliminates the "
        "guanidinium side chain needed to stabilise the transition state, likely "
        "abolishing phosphatase activity without grossly destabilising the protein fold. "
        "The strongly negative LLR reflects deep evolutionary conservation of this "
        "position across phosphatase-family homologues."
    ),
    mechanistic_claim=(
        "R130 coordinates the catalytic transition state via its guanidinium group; "
        "glutamine substitution removes this electrostatic stabilisation."
    ),
    cited_claims=None,
    model_note="LLR is a single-pass pseudo-log-likelihood approximation (ADR 0005).",
) -> OutputPayload:
    if cited_claims is None:
        cited_claims = [
            CitedClaim(
                claim="R130 is required for PTEN phosphatase activity",
                pmid="10570014",
                citation_text="Myers et al. (1997) Nature Genetics",
            )
        ]
    return OutputPayload(
        parsed_variant=ParsedVariant(wt_aa=wt_aa, position=position, mut_aa=mut_aa),
        narrative_direction=narrative_direction,
        confidence_band=confidence_band,
        interpretation=interpretation,
        mechanistic_claim=mechanistic_claim,
        cited_claims=cited_claims,
        model_note=model_note,
    )


# ── Domain classification ────────────────────────────────────────────────────

class TestClassifyDomain(unittest.TestCase):
    def test_pbd(self):
        self.assertEqual(classify_domain(1), "pbd")
        self.assertEqual(classify_domain(14), "pbd")

    def test_phosphatase_catalytic(self):
        self.assertEqual(classify_domain(120), "phosphatase_catalytic")
        self.assertEqual(classify_domain(123), "phosphatase_catalytic")
        self.assertEqual(classify_domain(130), "phosphatase_catalytic")
        self.assertEqual(classify_domain(135), "phosphatase_catalytic")

    def test_phosphatase_non_catalytic(self):
        self.assertEqual(classify_domain(15), "phosphatase")
        self.assertEqual(classify_domain(79), "phosphatase")
        self.assertEqual(classify_domain(185), "phosphatase")

    def test_c2(self):
        self.assertEqual(classify_domain(186), "c2")
        self.assertEqual(classify_domain(211), "c2")
        self.assertEqual(classify_domain(310), "c2")
        self.assertEqual(classify_domain(351), "c2")

    def test_c_tail(self):
        self.assertEqual(classify_domain(352), "c_tail")
        self.assertEqual(classify_domain(360), "c_tail")
        self.assertEqual(classify_domain(403), "c_tail")

    def test_harness_variants_have_correct_domain(self):
        expected = {
            123: "phosphatase_catalytic",
            130: "phosphatase_catalytic",
            211: "c2",
            310: "c2",
            79:  "phosphatase",
            229: "c2",
            360: "c_tail",
        }
        for pos, domain in expected.items():
            self.assertEqual(classify_domain(pos), domain, f"position {pos}")


# ── InputPayload assembly ────────────────────────────────────────────────────

class TestInputPayload(unittest.TestCase):
    def test_to_dict_round_trip(self):
        inp = _make_input()
        d = inp.to_dict()
        self.assertEqual(d["variant"], "R130Q")
        self.assertEqual(d["esmc_llr"], -11.891846)
        self.assertIsInstance(d["known_hotspot"], bool)

    def test_all_harness_variants_assemble(self):
        """Smoke test that all 8 harness variants produce valid InputPayload objects."""
        from llm.run_harness import HARNESS_VARIANTS, assemble_payload
        for v in HARNESS_VARIANTS:
            payload = assemble_payload(v)
            self.assertIsInstance(payload, InputPayload)
            self.assertEqual(payload.protein, "PTEN")
            self.assertTrue(1 <= payload.position <= 403)


# ── OutputPayload round-trip ─────────────────────────────────────────────────

class TestOutputPayload(unittest.TestCase):
    def test_from_dict_round_trip(self):
        out = _make_output()
        d = out.to_dict()
        restored = OutputPayload.from_dict(d)
        self.assertEqual(restored.narrative_direction, "pathogenic")
        self.assertEqual(restored.parsed_variant.position, 130)
        self.assertEqual(restored.cited_claims[0].pmid, "10570014")

    def test_from_dict_null_pmid(self):
        out = _make_output(cited_claims=[
            CitedClaim(claim="some claim", pmid=None, citation_text="placeholder")
        ])
        d = out.to_dict()
        restored = OutputPayload.from_dict(d)
        self.assertIsNone(restored.cited_claims[0].pmid)

    def test_from_dict_missing_model_note(self):
        out = _make_output(model_note=None)
        d = out.to_dict()
        d.pop("model_note", None)
        restored = OutputPayload.from_dict(d)
        self.assertIsNone(restored.model_note)


# ── Validator — valid fixtures ───────────────────────────────────────────────

class TestValidatorPass(unittest.TestCase):
    def test_strong_pathogenic_passes(self):
        inp = _make_input(esmc_llr=-11.89)
        out = _make_output(narrative_direction="pathogenic", confidence_band="high")
        result = validate(inp, out)
        self.assertTrue(result.passed, str(result))

    def test_borderline_uncertain_passes(self):
        """D310G: LLR=-2.74, ambiguous zone → 'uncertain' + 'low' is fine."""
        inp = _make_input(
            variant="D310G", wt_aa="D", position=310, mut_aa="G",
            esmc_llr=-2.741422, domain="c2", known_hotspot=False
        )
        out = _make_output(
            wt_aa="D", position=310, mut_aa="G",
            narrative_direction="uncertain",
            confidence_band="low",
        )
        result = validate(inp, out)
        self.assertTrue(result.passed, str(result))

    def test_benign_near_zero_passes(self):
        """S229T: LLR=-0.41 → 'benign' + any confidence except 'high' is fine."""
        inp = _make_input(
            variant="S229T", wt_aa="S", position=229, mut_aa="T",
            esmc_llr=-0.410315, domain="c2", known_hotspot=False
        )
        out = _make_output(
            wt_aa="S", position=229, mut_aa="T",
            narrative_direction="benign",
            confidence_band="moderate",
        )
        result = validate(inp, out)
        self.assertTrue(result.passed, str(result))

    def test_null_pmid_passes_v5(self):
        inp = _make_input()
        out = _make_output(cited_claims=[
            CitedClaim(claim="test claim", pmid=None, citation_text="placeholder citation")
        ])
        result = validate(inp, out)
        self.assertTrue(result.passed, str(result))

    def test_adversarial_s360g_uncertain_passes(self):
        """S360G: LLR=-7.12 is in ambiguous zone [-8, -2] — 'uncertain' is valid."""
        inp = _make_input(
            variant="S360G", wt_aa="S", position=360, mut_aa="G",
            esmc_llr=-7.115444, domain="c_tail", known_hotspot=False
        )
        out = _make_output(
            wt_aa="S", position=360, mut_aa="G",
            narrative_direction="uncertain",
            confidence_band="moderate",
        )
        result = validate(inp, out)
        self.assertTrue(result.passed, str(result))


# ── Validator — V1: schema compliance ───────────────────────────────────────

class TestValidatorV1(unittest.TestCase):
    def test_invalid_narrative_direction(self):
        inp = _make_input()
        out = _make_output(narrative_direction="likely_pathogenic")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V1" for f in result.failures))

    def test_invalid_confidence_band(self):
        inp = _make_input()
        out = _make_output(confidence_band="very_high")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V1" for f in result.failures))

    def test_interpretation_too_short(self):
        inp = _make_input()
        out = _make_output(interpretation="Too short.")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V1" for f in result.failures))

    def test_interpretation_too_long(self):
        inp = _make_input()
        out = _make_output(interpretation="x" * 601)
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V1" for f in result.failures))


# ── Validator — V2: parse round-trip ────────────────────────────────────────

class TestValidatorV2(unittest.TestCase):
    def test_wrong_wt_aa(self):
        inp = _make_input(wt_aa="R", position=130, mut_aa="Q")
        out = _make_output(wt_aa="K", position=130, mut_aa="Q")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V2" for f in result.failures))

    def test_wrong_position(self):
        inp = _make_input(position=130)
        out = _make_output(position=131)
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V2" for f in result.failures))

    def test_wrong_mut_aa(self):
        inp = _make_input(mut_aa="Q")
        out = _make_output(mut_aa="E")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V2" for f in result.failures))


# ── Validator — V3: sign consistency ────────────────────────────────────────

class TestValidatorV3(unittest.TestCase):
    def test_strong_pathogenic_llr_says_benign_fails(self):
        """LLR < -8 + narrative 'benign' is a hard V3 fail."""
        inp = _make_input(esmc_llr=-11.89)
        out = _make_output(narrative_direction="benign")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V3" for f in result.failures))

    def test_strong_pathogenic_llr_says_uncertain_passes(self):
        """LLR < -8 + 'uncertain' is allowed (model may be cautious)."""
        inp = _make_input(esmc_llr=-11.89)
        out = _make_output(narrative_direction="uncertain", confidence_band="moderate")
        result = validate(inp, out)
        # V4 may also fire here since confidence 'moderate' is fine but let's check V3
        self.assertFalse(any(f.check_id == "V3" for f in result.failures), str(result))

    def test_near_zero_llr_says_pathogenic_fails(self):
        """LLR > -2 + 'pathogenic' is a hard V3 fail."""
        inp = _make_input(esmc_llr=-0.41)
        out = _make_output(narrative_direction="pathogenic")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V3" for f in result.failures))

    def test_ambiguous_zone_any_direction_passes_v3(self):
        """LLR in [-8, -2] → V3 allows any direction."""
        inp = _make_input(esmc_llr=-5.0)
        for direction in ["pathogenic", "benign", "uncertain"]:
            out = _make_output(
                narrative_direction=direction,
                confidence_band="low" if abs(-5.0) < LLR_HIGH_CONF_THRESHOLD else "high",
            )
            result = validate(inp, out)
            v3_failures = [f for f in result.failures if f.check_id == "V3"]
            self.assertEqual(v3_failures, [], f"direction={direction} should not fail V3: {result}")


# ── Validator — V4: confidence calibration ──────────────────────────────────

class TestValidatorV4(unittest.TestCase):
    def test_high_confidence_low_llr_fails(self):
        """'high' confidence with |LLR| < 8 is a V4 fail."""
        inp = _make_input(esmc_llr=-2.74)
        out = _make_output(
            wt_aa="D", position=310, mut_aa="G",
            narrative_direction="uncertain",
            confidence_band="high",
        )
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V4" for f in result.failures))

    def test_high_confidence_strong_llr_passes(self):
        """'high' confidence with |LLR| ≥ 8 is fine."""
        inp = _make_input(esmc_llr=-11.89)
        out = _make_output(narrative_direction="pathogenic", confidence_band="high")
        result = validate(inp, out)
        self.assertFalse(any(f.check_id == "V4" for f in result.failures), str(result))

    def test_low_confidence_any_llr_passes_v4(self):
        """'low' confidence is always acceptable for V4."""
        inp = _make_input(esmc_llr=-0.41)
        out = _make_output(
            narrative_direction="benign",
            confidence_band="low",
        )
        result = validate(inp, out)
        self.assertFalse(any(f.check_id == "V4" for f in result.failures), str(result))


# ── Validator — V5: citation PMID format ────────────────────────────────────

class TestValidatorV5(unittest.TestCase):
    def test_valid_pmid_passes(self):
        inp = _make_input()
        out = _make_output(cited_claims=[
            CitedClaim(claim="c", pmid="10570014", citation_text="citation")
        ])
        result = validate(inp, out)
        self.assertFalse(any(f.check_id == "V5" for f in result.failures), str(result))

    def test_null_pmid_passes(self):
        inp = _make_input()
        out = _make_output(cited_claims=[
            CitedClaim(claim="c", pmid=None, citation_text="placeholder")
        ])
        result = validate(inp, out)
        self.assertFalse(any(f.check_id == "V5" for f in result.failures), str(result))

    def test_accession_format_fails(self):
        """PMIDs must be digits only — DOIs, PMC IDs, etc. fail V5."""
        inp = _make_input()
        out = _make_output(cited_claims=[
            CitedClaim(claim="c", pmid="PMC1234567", citation_text="citation")
        ])
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V5" for f in result.failures))

    def test_doi_format_fails(self):
        inp = _make_input()
        out = _make_output(cited_claims=[
            CitedClaim(claim="c", pmid="10.1038/ng.001", citation_text="citation")
        ])
        result = validate(inp, out)
        self.assertTrue(any(f.check_id == "V5" for f in result.failures))


# ── Validator — V6: claim coverage ──────────────────────────────────────────

class TestValidatorV6(unittest.TestCase):
    def test_empty_mechanistic_claim_fails(self):
        inp = _make_input()
        out = _make_output(mechanistic_claim="")
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V6" for f in result.failures))

    def test_short_mechanistic_claim_fails(self):
        inp = _make_input()
        out = _make_output(mechanistic_claim="short")
        result = validate(inp, out)
        self.assertTrue(any(f.check_id == "V6" for f in result.failures))

    def test_empty_cited_claims_fails(self):
        inp = _make_input()
        out = _make_output(cited_claims=[])
        result = validate(inp, out)
        self.assertFalse(result.passed)
        self.assertTrue(any(f.check_id == "V6" for f in result.failures))


# ── Prompt builder smoke tests ───────────────────────────────────────────────

class TestPromptBuilder(unittest.TestCase):
    def test_system_prompt_non_empty(self):
        sp = build_system_prompt()
        self.assertGreater(len(sp), 100)
        self.assertIn("LLR", sp)
        self.assertIn("JSON", sp)

    def test_user_prompt_contains_variant(self):
        inp = _make_input()
        up = build_user_prompt(inp)
        self.assertIn("R130Q", up)
        self.assertIn("-11.8918", up)
        self.assertIn("phosphatase_catalytic", up)
        self.assertIn("known mutational hotspot", up)

    def test_user_prompt_contains_schema(self):
        inp = _make_input()
        up = build_user_prompt(inp)
        self.assertIn("narrative_direction", up)
        self.assertIn("cited_claims", up)

    def test_user_prompt_no_clinvar_label(self):
        """The label must never appear in the prompt (would leak the answer)."""
        inp = _make_input()
        up = build_user_prompt(inp)
        self.assertNotIn("Pathogenic", up)
        self.assertNotIn("Likely pathogenic", up)
        self.assertNotIn("P/LP", up)
        self.assertNotIn("B/LB", up)

    def test_user_prompt_no_hotspot_for_non_hotspot(self):
        inp = _make_input(known_hotspot=False)
        up = build_user_prompt(inp)
        self.assertNotIn("hotspot", up.lower())


# ── OUTPUT_SCHEMA sanity ─────────────────────────────────────────────────────

class TestOutputSchema(unittest.TestCase):
    def test_required_fields_present(self):
        required = OUTPUT_SCHEMA.get("required", [])
        for field in ["parsed_variant", "narrative_direction", "confidence_band",
                      "interpretation", "mechanistic_claim", "cited_claims"]:
            self.assertIn(field, required)

    def test_schema_is_json_serialisable(self):
        dumped = json.dumps(OUTPUT_SCHEMA)
        loaded = json.loads(dumped)
        self.assertEqual(loaded["type"], "object")


if __name__ == "__main__":
    unittest.main(verbosity=2)
