"""Unit tests for Step 7 RAG components (retriever, judge, prompt extension).

All LLM/network calls are mocked — no API key or network required.
Run with:
    python3 -m unittest tests.test_step7_rag -v
"""

from __future__ import annotations

import json
import math
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import MagicMock, patch

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from rag.retriever import BM25Index, _tokenize, build_index, retrieve
from rag.judge import (
    JUDGE_MODEL,
    PASS_THRESHOLD,
    JudgeResult,
    _build_judge_prompt,
    judge_output,
)
from llm.prompt_builder import build_user_prompt
from llm.contracts import InputPayload


# ── Fixtures ─────────────────────────────────────────────────────────────────

SAMPLE_CORPUS = [
    {
        "pmid": "10555148",
        "title": "PTEN, a putative protein tyrosine phosphatase gene mutated in human brain, breast and prostate cancer",
        "abstract": "PTEN encodes a protein with sequence similarity to protein phosphatases. "
                    "Missense mutations at R130 abolish phosphatase activity. "
                    "PTEN regulates the PI3K/AKT pathway and tumor suppression.",
        "year": 1997,
    },
    {
        "pmid": "9256433",
        "title": "Germline mutations of the PTEN gene in Cowden disease",
        "abstract": "Cowden disease is characterized by multiple hamartomas. "
                    "Germline PTEN mutations cause Cowden syndrome. "
                    "Pathogenic variants in the catalytic domain are commonly pathogenic.",
        "year": 1997,
    },
    {
        "pmid": "11313972",
        "title": "A novel PTEN mutation at position C124 in the phosphatase domain",
        "abstract": "The catalytic cysteine C124 is essential for PTEN phosphatase function. "
                    "H123D substitution disrupts the active site geometry and abolishes PIP3 dephosphorylation. "
                    "ClinVar classifies H123D as pathogenic.",
        "year": 2001,
    },
    {
        "pmid": "22052344",
        "title": "Benign PTEN variants near position 79 and 229",
        "abstract": "Variants A79T and S229T in PTEN show normal protein function and stability. "
                    "These residues are not in the catalytic core. "
                    "Population databases show these as common variants with benign classification.",
        "year": 2011,
    },
    {
        "pmid": "17468772",
        "title": "PTEN C2 domain variants and membrane association",
        "abstract": "The C2 domain of PTEN mediates membrane association. "
                    "C211W substitution in the C2 domain interface disrupts lipid binding. "
                    "Pathogenic C2 domain mutations affect the CBR loops.",
        "year": 2007,
    },
]

SAMPLE_VARIANT_RECORD = {
    "variant": "R130Q",
    "clinvar_label": "P/LP",
    "review_stars": 3,
    "esmc_llr": -11.891846,
    "llr_percentile": 32.9,
    "domain": "phosphatase_catalytic",
    "known_hotspot": True,
    "rationale": "Spotlight variant; known hotspot",
    "input_payload": {
        "protein": "PTEN", "uniprot": "P60484", "variant": "R130Q",
        "wt_aa": "R", "position": 130, "mut_aa": "Q",
        "esmc_llr": -11.891846, "llr_percentile": 32.9,
        "sequence_context": "aaihckagkgRtgvmicayll",
        "domain": "phosphatase_catalytic", "known_hotspot": True,
    },
    "output": {
        "parsed_variant": {"wt_aa": "R", "position": 130, "mut_aa": "Q"},
        "narrative_direction": "pathogenic",
        "confidence_band": "high",
        "interpretation": "R130Q is in the catalytic loop of PTEN. "
                          "The ESMC LLR of −11.89 indicates strong evolutionary constraint. "
                          "This position coordinates the phosphate transition state.",
        "mechanistic_claim": "R130 coordinates the phosphate in the transition state; "
                             "Q substitution abolishes this interaction.",
        "cited_claims": [
            {"claim": "R130 is critical for phosphatase activity",
             "pmid": "10555148", "citation_text": "PTEN R130 mutations abolish phosphatase activity"},
            {"claim": "R130Q is a Cowden syndrome hotspot",
             "pmid": None, "citation_text": "[placeholder — PTEN hotspot literature]"},
        ],
        "model_note": None,
    },
}

_SAMPLE_PAYLOAD = InputPayload(
    protein="PTEN",
    uniprot="P60484",
    variant="R130Q",
    wt_aa="R",
    position=130,
    mut_aa="Q",
    esmc_llr=-11.891846,
    llr_percentile=32.9,
    sequence_context="aaihckagkgRtgvmicayll",
    domain="phosphatase_catalytic",
    known_hotspot=True,
)


# ── Tokeniser tests ───────────────────────────────────────────────────────────

class TestTokenise(unittest.TestCase):
    def test_basic_split(self):
        tokens = _tokenize("PTEN phosphatase activity")
        self.assertIn("pten", tokens)
        self.assertIn("phosphatase", tokens)
        self.assertIn("activity", tokens)

    def test_stopwords_removed(self):
        tokens = _tokenize("a the and in of")
        self.assertEqual(tokens, [])

    def test_punctuation_stripped(self):
        tokens = _tokenize("R130Q, pathogenic!")
        self.assertIn("r130q", tokens)
        self.assertIn("pathogenic", tokens)

    def test_short_tokens_removed(self):
        tokens = _tokenize("a i x phosphatase")
        self.assertNotIn("a", tokens)
        self.assertNotIn("i", tokens)
        self.assertIn("phosphatase", tokens)

    def test_numbers_kept(self):
        tokens = _tokenize("position 130 residue")
        self.assertIn("130", tokens)


# ── BM25 index tests ──────────────────────────────────────────────────────────

class TestBM25Index(unittest.TestCase):
    def setUp(self):
        self.index = build_index(SAMPLE_CORPUS)

    def test_index_has_correct_doc_count(self):
        self.assertEqual(len(self.index.records), len(SAMPLE_CORPUS))

    def test_tf_counts_nonempty(self):
        self.assertTrue(all(len(tf) > 0 for tf in self.index.tf))

    def test_idf_positive_for_rare_term(self):
        # "r130" appears in few docs — IDF should be relatively high
        idf = self.index.idf.get("r130", 0.0)
        self.assertGreater(idf, 0.0)

    def test_idf_lower_for_common_term(self):
        # "pten" appears in all docs — IDF should be low
        idf_pten = self.index.idf.get("pten", 0.0)
        idf_r130 = self.index.idf.get("r130", 0.0)
        # r130 is rarer so its IDF should be >= pten's IDF
        self.assertGreaterEqual(idf_r130, idf_pten)

    def test_avgdl_positive(self):
        self.assertGreater(self.index.avgdl, 0.0)


# ── Retrieval tests ───────────────────────────────────────────────────────────

class TestRetrieve(unittest.TestCase):
    def setUp(self):
        self.index = build_index(SAMPLE_CORPUS)

    def test_returns_k_results(self):
        hits = retrieve(self.index, "PTEN R130 phosphatase", k=3)
        self.assertEqual(len(hits), 3)

    def test_results_have_score_key(self):
        hits = retrieve(self.index, "PTEN phosphatase", k=2)
        for h in hits:
            self.assertIn("score", h)
            self.assertGreaterEqual(h["score"], 0.0)

    def test_results_sorted_descending(self):
        hits = retrieve(self.index, "PTEN R130 pathogenic catalytic", k=5)
        scores = [h["score"] for h in hits]
        self.assertEqual(scores, sorted(scores, reverse=True))

    def test_r130_query_returns_r130_paper(self):
        hits = retrieve(self.index, "PTEN R130 phosphatase missense catalytic", k=3)
        pmids = [h["pmid"] for h in hits]
        # PMID 10555148 mentions R130 directly
        self.assertIn("10555148", pmids)

    def test_benign_query_returns_benign_paper(self):
        hits = retrieve(self.index, "PTEN A79T S229T benign position 79", k=3)
        pmids = [h["pmid"] for h in hits]
        self.assertIn("22052344", pmids)

    def test_empty_query_returns_empty(self):
        hits = retrieve(self.index, "", k=5)
        self.assertEqual(hits, [])

    def test_k_larger_than_corpus(self):
        hits = retrieve(self.index, "PTEN", k=100)
        self.assertEqual(len(hits), len(SAMPLE_CORPUS))

    def test_original_record_fields_preserved(self):
        hits = retrieve(self.index, "PTEN", k=1)
        self.assertIn("pmid", hits[0])
        self.assertIn("title", hits[0])
        self.assertIn("abstract", hits[0])

    def test_does_not_mutate_original_records(self):
        original_keys = set(SAMPLE_CORPUS[0].keys())
        retrieve(self.index, "PTEN", k=5)
        self.assertEqual(set(SAMPLE_CORPUS[0].keys()), original_keys)


# ── Corpus cache tests ────────────────────────────────────────────────────────

class TestCorpusCache(unittest.TestCase):
    def test_load_corpus_reads_jsonl(self):
        from rag.corpus import load_corpus
        with tempfile.TemporaryDirectory() as tmpdir:
            cache = Path(tmpdir) / "corpus.jsonl"
            records = [
                {"pmid": "111", "title": "Test paper", "abstract": "Abstract text.", "year": 2020},
                {"pmid": "222", "title": "Second paper", "abstract": "More text.", "year": 2021},
            ]
            with cache.open("w") as f:
                for r in records:
                    f.write(json.dumps(r) + "\n")
            loaded = load_corpus(cache)
        self.assertEqual(len(loaded), 2)
        self.assertEqual(loaded[0]["pmid"], "111")
        self.assertEqual(loaded[1]["year"], 2021)

    def test_load_corpus_skips_blank_lines(self):
        from rag.corpus import load_corpus
        with tempfile.TemporaryDirectory() as tmpdir:
            cache = Path(tmpdir) / "corpus.jsonl"
            with cache.open("w") as f:
                f.write(json.dumps({"pmid": "333", "title": "X", "abstract": "Y", "year": 2022}) + "\n")
                f.write("\n")
                f.write(json.dumps({"pmid": "444", "title": "Z", "abstract": "W", "year": 2023}) + "\n")
            loaded = load_corpus(cache)
        self.assertEqual(len(loaded), 2)


# ── Prompt builder RAG extension tests ───────────────────────────────────────

class TestPromptBuilderRAG(unittest.TestCase):
    def test_no_rag_context_no_literature_section(self):
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=None)
        self.assertNotIn("Retrieved literature", prompt)

    def test_rag_context_injects_literature_section(self):
        ctx = [SAMPLE_CORPUS[0]]
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=ctx)
        self.assertIn("Retrieved literature", prompt)
        self.assertIn("10555148", prompt)

    def test_rag_context_shows_abstract_snippet(self):
        ctx = [SAMPLE_CORPUS[0]]
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=ctx)
        # First 200 chars of abstract should appear
        self.assertIn("PTEN encodes", prompt)

    def test_rag_context_multiple_papers(self):
        ctx = SAMPLE_CORPUS[:3]
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=ctx)
        self.assertIn("10555148", prompt)
        self.assertIn("9256433", prompt)
        self.assertIn("11313972", prompt)

    def test_schema_still_present_with_rag(self):
        ctx = [SAMPLE_CORPUS[0]]
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=ctx)
        self.assertIn("Required output schema", prompt)

    def test_empty_rag_context_list_no_section(self):
        prompt = build_user_prompt(_SAMPLE_PAYLOAD, retrieved_context=[])
        self.assertNotIn("Retrieved literature", prompt)


# ── Judge prompt tests ────────────────────────────────────────────────────────

class TestJudgePrompt(unittest.TestCase):
    def test_judge_prompt_contains_variant(self):
        prompt = _build_judge_prompt(SAMPLE_VARIANT_RECORD)
        self.assertIn("R130Q", prompt)

    def test_judge_prompt_contains_llr(self):
        prompt = _build_judge_prompt(SAMPLE_VARIANT_RECORD)
        self.assertIn("-11.89", prompt)

    def test_judge_prompt_contains_rubric_dimensions(self):
        prompt = _build_judge_prompt(SAMPLE_VARIANT_RECORD)
        self.assertIn("score_faithfulness", prompt)
        self.assertIn("citation_precision", prompt)
        self.assertIn("confidence_calibration", prompt)

    def test_judge_prompt_contains_output_schema(self):
        prompt = _build_judge_prompt(SAMPLE_VARIANT_RECORD)
        self.assertIn("faithfulness_rationale", prompt)

    def test_judge_prompt_with_rag_context(self):
        rec_with_rag = dict(SAMPLE_VARIANT_RECORD)
        rec_with_rag["rag_context"] = [
            {"pmid": "10555148", "title": "PTEN R130", "abstract": "R130 mutations are pathogenic."}
        ]
        prompt = _build_judge_prompt(rec_with_rag)
        self.assertIn("Retrieved literature context", prompt)
        self.assertIn("10555148", prompt)


# ── Helpers for mocking the anthropic SDK (not installed in this env) ─────────

def _make_anthropic_mock(response_text: str) -> MagicMock:
    """Return a mock `anthropic` module whose Anthropic().messages.create()
    returns a response with content[0].text == response_text."""
    mock_module = MagicMock()
    mock_client = MagicMock()
    mock_module.Anthropic.return_value = mock_client
    msg = MagicMock()
    msg.content = [MagicMock()]
    msg.content[0].text = response_text
    mock_client.messages.create.return_value = msg
    return mock_module


def _make_error_anthropic_mock(exc: Exception) -> MagicMock:
    mock_module = MagicMock()
    mock_client = MagicMock()
    mock_module.Anthropic.return_value = mock_client
    mock_client.messages.create.side_effect = exc
    return mock_module


# ── Judge mocked call tests ───────────────────────────────────────────────────

class TestJudgeMocked(unittest.TestCase):

    def _scores_json(self, sf=4.0, cp=4.0, cc=4.0) -> str:
        return json.dumps({
            "score_faithfulness": sf,
            "faithfulness_rationale": "Narrative consistent with LLR.",
            "citation_precision": cp,
            "citation_rationale": "Real and relevant PMIDs.",
            "confidence_calibration": cc,
            "calibration_rationale": "Band appropriate for |LLR|.",
        })

    def test_judge_returns_passing_result(self):
        mock_anthropic = _make_anthropic_mock(self._scores_json(sf=4.5, cp=4.0, cc=4.5))
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        self.assertIsInstance(result, JudgeResult)
        self.assertEqual(result.variant, "R130Q")
        self.assertAlmostEqual(result.score_faithfulness, 4.5)
        self.assertAlmostEqual(result.citation_precision, 4.0)
        self.assertTrue(result.passed)
        self.assertIsNone(result.error)

    def test_judge_returns_failing_result_below_threshold(self):
        mock_anthropic = _make_anthropic_mock(self._scores_json(sf=3.0, cp=2.0, cc=3.5))
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        self.assertFalse(result.passed)

    def test_judge_handles_fenced_json(self):
        fenced = f"```json\n{self._scores_json()}\n```"
        mock_anthropic = _make_anthropic_mock(fenced)
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        self.assertAlmostEqual(result.score_faithfulness, 4.0)
        self.assertIsNone(result.error)

    def test_judge_handles_malformed_json(self):
        mock_anthropic = _make_anthropic_mock("not valid json at all {{{")
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        self.assertFalse(result.passed)
        self.assertIsNotNone(result.error)

    def test_judge_handles_api_error(self):
        mock_anthropic = _make_error_anthropic_mock(Exception("rate limit exceeded"))
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        self.assertFalse(result.passed)
        self.assertIn("rate limit", result.error)

    def test_judge_raises_without_api_key(self):
        env = {k: v for k, v in os.environ.items() if k != "ANTHROPIC_API_KEY"}
        with patch.dict(os.environ, env, clear=True):
            with self.assertRaises(RuntimeError):
                judge_output(SAMPLE_VARIANT_RECORD)

    def test_run_judge_skips_records_without_output(self):
        from rag.judge import run_judge
        no_output = {"variant": "H123D", "esmc_llr": -13.2, "output": None}
        # No API key needed — skipped before any call
        results = run_judge([no_output])
        self.assertEqual(len(results), 0)

    def test_judge_result_to_dict(self):
        mock_anthropic = _make_anthropic_mock(self._scores_json())
        with patch.dict(os.environ, {"ANTHROPIC_API_KEY": "test-key"}), \
             patch.dict(sys.modules, {"anthropic": mock_anthropic}):
            result = judge_output(SAMPLE_VARIANT_RECORD)
        d = result.to_dict()
        self.assertIn("variant", d)
        self.assertIn("score_faithfulness", d)
        self.assertIn("passed", d)


# ── Pass threshold constant test ──────────────────────────────────────────────

class TestPassThreshold(unittest.TestCase):
    def test_threshold_is_3_5(self):
        """ADR 0004 locks the pass threshold at 3.5."""
        self.assertEqual(PASS_THRESHOLD, 3.5)


if __name__ == "__main__":
    unittest.main()
