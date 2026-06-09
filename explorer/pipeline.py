"""End-to-end pipeline for one PTEN missense variant (ADR 0008).

Yields structured SSE events for each step — no Flask imports here.

    {"step": str, "status": "running"|"done"|"error"|"ready", "payload": dict}

Steps: parse → score → retrieve → interpret → validate → ledger → gate
"""

from __future__ import annotations

import csv
import json
import os
import re
import sys
from pathlib import Path
from typing import Any, Generator, Optional

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

# Load .env into os.environ before importing project modules that need API keys.
_env_path = ROOT / ".env"
if _env_path.exists():
    for _line in _env_path.read_text().splitlines():
        _line = _line.strip()
        if _line and not _line.startswith("#") and "=" in _line:
            _k, _v = _line.split("=", 1)
            os.environ.setdefault(_k.strip(), _v.strip())

from llm.contracts import InputPayload, classify_domain
from llm.caller import call_llm, MissingKeyError, LLMCallError, PROD_MODEL
from rag.retriever import build_index, retrieve
from rag.corpus import load_corpus
from ledger.writer import LedgerWriter
from ledger.schema import ReviewState

Event = dict[str, Any]

_VARIANT_RE = re.compile(r"^([A-Z])([1-9][0-9]*)([A-Z])$")

# ── Module-level caches (loaded once per process) ────────────────────────────

_pten_sequence: Optional[str] = None
# variant_str → (esmc_llr, llr_percentile)
_score_lookup: Optional[dict[str, tuple[float, float]]] = None
# all LLR values (for live-ESMC percentile computation)
_all_llrs: Optional[list[float]] = None
# positions with ≥2 P/LP ClinVar train submissions
_hotspot_positions: Optional[set[int]] = None
_rag_index = None
_rag_hits_cache: dict[str, list[dict]] = {}

_ledger = LedgerWriter(ROOT / "data" / "ledger" / "behavior-ledger.jsonl")


def _load_pten_sequence() -> str:
    global _pten_sequence
    if _pten_sequence is not None:
        return _pten_sequence
    fasta = ROOT / "data" / "cache" / "P60484.fasta"
    seq = ""
    with open(fasta) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq += line.strip()
    _pten_sequence = seq.upper()
    return _pten_sequence


def _load_score_lookup() -> tuple[dict[str, tuple[float, float]], list[float]]:
    global _score_lookup, _all_llrs
    if _score_lookup is not None:
        return _score_lookup, _all_llrs  # type: ignore[return-value]

    step5 = ROOT / "data" / "step5"
    variant_to_llr: dict[str, float] = {}
    all_llrs: list[float] = []

    for fname in [
        "esmc_scores_clinvar_train.csv",
        "esmc_scores_clinvar_test.csv",
        "esmc_scores_matreyek.csv",
        "esmc_scores_mighell.csv",
    ]:
        path = step5 / fname
        if not path.exists():
            continue
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                if row.get("seq_mismatch") == "1":
                    continue
                llr_str = row.get("esmc_llr", "NA")
                if llr_str == "NA":
                    continue
                llr = float(llr_str)
                all_llrs.append(llr)
                var = row.get("variant") or row.get("mutant", "")
                if var:
                    variant_to_llr[var] = llr

    sorted_llrs = sorted(all_llrs)
    n = len(sorted_llrs)

    lookup: dict[str, tuple[float, float]] = {}
    for var, llr in variant_to_llr.items():
        # Percentile: fraction of variants with LLR ≤ this value × 100.
        # Higher percentile → higher (less negative) LLR → less constrained → more benign.
        rank = sum(1 for v in sorted_llrs if v <= llr)
        pct = round(rank / n * 100, 1) if n else 50.0
        lookup[var] = (llr, pct)

    _score_lookup = lookup
    _all_llrs = all_llrs
    return lookup, all_llrs


def _load_hotspot_positions() -> set[int]:
    global _hotspot_positions
    if _hotspot_positions is not None:
        return _hotspot_positions
    from collections import Counter
    path = ROOT / "golden" / "clinvar_pten_train.csv"
    pos_counter: Counter[int] = Counter()
    if path.exists():
        with open(path, newline="") as f:
            for row in csv.DictReader(f):
                if row.get("label_text", "").startswith("P"):
                    pos_counter[int(row["position"])] += 1
    _hotspot_positions = {pos for pos, cnt in pos_counter.items() if cnt >= 2}
    return _hotspot_positions


def _sequence_context(sequence: str, position: int, window: int = 10) -> str:
    """21-residue window centred on position (1-based). WT residue is upper-case, rest lower."""
    idx = position - 1
    start = max(0, idx - window)
    end = min(len(sequence), idx + window + 1)
    ctx = sequence[start:end].lower()
    pos_in_window = idx - start
    return ctx[:pos_in_window] + ctx[pos_in_window].upper() + ctx[pos_in_window + 1:]


def _load_rag_index():
    global _rag_index
    if _rag_index is not None:
        return _rag_index
    cache = ROOT / "data" / "rag" / "corpus.jsonl"
    records = load_corpus(cache)
    _rag_index = build_index(records)
    return _rag_index


# ── Main pipeline ─────────────────────────────────────────────────────────────

def run_pipeline(variant_str: str) -> Generator[Event, None, None]:
    """Yield SSE events for each pipeline step in order."""

    # ── 1. Parse ──────────────────────────────────────────────────────────────
    yield {"step": "parse", "status": "running", "payload": {}}

    norm = variant_str.strip().upper()
    m = _VARIANT_RE.match(norm)
    if not m:
        yield {
            "step": "parse", "status": "error",
            "payload": {"message": f"'{variant_str}' is not a valid variant. Expected format: R130Q"},
        }
        return

    wt_aa, position, mut_aa = m.group(1), int(m.group(2)), m.group(3)

    try:
        sequence = _load_pten_sequence()
    except Exception as exc:
        yield {"step": "parse", "status": "error", "payload": {"message": f"Cannot load PTEN sequence: {exc}"}}
        return

    if position > len(sequence):
        yield {
            "step": "parse", "status": "error",
            "payload": {"message": f"Position {position} exceeds PTEN length ({len(sequence)} aa)."},
        }
        return

    actual_wt = sequence[position - 1]
    if actual_wt != wt_aa:
        yield {
            "step": "parse", "status": "error",
            "payload": {
                "message": (
                    f"Wild-type mismatch: position {position} is {actual_wt} in PTEN P60484, "
                    f"not {wt_aa}. Did you mean {actual_wt}{position}{mut_aa}?"
                ),
            },
        }
        return

    if wt_aa == mut_aa:
        yield {"step": "parse", "status": "error", "payload": {"message": "Wild-type and mutant are identical — synonymous, not a missense."}}
        return

    domain = classify_domain(position)
    seq_ctx = _sequence_context(sequence, position)

    yield {"step": "parse", "status": "done", "payload": {
        "variant": norm, "wt_aa": wt_aa, "position": position,
        "mut_aa": mut_aa, "domain": domain, "sequence_context": seq_ctx,
    }}

    # ── 2. Score ──────────────────────────────────────────────────────────────
    yield {"step": "score", "status": "running", "payload": {}}

    lookup, all_llrs = _load_score_lookup()
    esmc_llr: Optional[float] = None
    llr_percentile: Optional[float] = None
    score_source = "pre-computed"

    if norm in lookup:
        esmc_llr, llr_percentile = lookup[norm]
    else:
        # Attempt live ESMC scoring — requires torch + esm SDK + BIOHUB_API_TOKEN.
        yield {"step": "score", "status": "running", "payload": {"message": "Not in pre-scored set — calling Biohub ESMC API…"}}
        try:
            import torch  # noqa: F401
            from scoring.probe_esmc import fetch_log_probs, compute_llr as _compute_llr

            api_token = os.environ.get("BIOHUB_API_TOKEN", "")
            if not api_token:
                raise RuntimeError("BIOHUB_API_TOKEN not set — add it to .env")

            log_probs = fetch_log_probs(sequence, api_token)
            llr = _compute_llr(log_probs, wt_aa, position, mut_aa, sequence)
            if llr is None:
                raise RuntimeError("ESMC returned None — position/residue mismatch")

            esmc_llr = llr
            if all_llrs:
                rank = sum(1 for v in all_llrs if v <= esmc_llr)
                llr_percentile = round(rank / len(all_llrs) * 100, 1)
            else:
                llr_percentile = 50.0
            score_source = "live-esmc"

        except ImportError:
            yield {
                "step": "score", "status": "error",
                "payload": {
                    "message": (
                        f"'{norm}' is not in the pre-scored dataset. "
                        "Run `python3 -m scoring.probe_esmc` to score all PTEN variants, then retry."
                    ),
                },
            }
            return
        except Exception as exc:
            yield {"step": "score", "status": "error", "payload": {"message": f"ESMC scoring failed: {exc}"}}
            return

    yield {"step": "score", "status": "done", "payload": {
        "esmc_llr": round(esmc_llr, 4),
        "llr_percentile": llr_percentile,
        "source": score_source,
    }}

    # ── 3. Retrieve ───────────────────────────────────────────────────────────
    yield {"step": "retrieve", "status": "running", "payload": {}}
    hits: list[dict] = []
    try:
        rag_index = _load_rag_index()
        query = f"PTEN {norm} position {position} {domain.replace('_', ' ')}"
        hits = retrieve(rag_index, query, k=5)
        yield {"step": "retrieve", "status": "done", "payload": {
            "count": len(hits),
            "papers": [{"pmid": h["pmid"], "title": h.get("title", ""), "score": h.get("score", 0)} for h in hits],
        }}
    except Exception as exc:
        yield {"step": "retrieve", "status": "done", "payload": {"count": 0, "papers": [], "warning": str(exc)}}

    # ── 4. Interpret ──────────────────────────────────────────────────────────
    yield {"step": "interpret", "status": "running", "payload": {}}

    hotspots = _load_hotspot_positions()
    known_hotspot = position in hotspots

    payload = InputPayload(
        protein="PTEN", uniprot="P60484",
        variant=norm, wt_aa=wt_aa, position=position, mut_aa=mut_aa,
        esmc_llr=esmc_llr,
        llr_percentile=llr_percentile if llr_percentile is not None else 50.0,
        sequence_context=seq_ctx, domain=domain,
        known_hotspot=known_hotspot,
    )

    try:
        out, validation = call_llm(payload, model=PROD_MODEL, retrieved_context=hits or None)
    except MissingKeyError as exc:
        yield {"step": "interpret", "status": "error", "payload": {"message": str(exc)}}
        return
    except LLMCallError as exc:
        yield {"step": "interpret", "status": "error", "payload": {"message": str(exc)}}
        return

    yield {"step": "interpret", "status": "done", "payload": {
        "narrative_direction": out.narrative_direction,
        "confidence_band": out.confidence_band,
        "interpretation": out.interpretation,
        "mechanistic_claim": out.mechanistic_claim,
        "cited_claims": [
            {"claim": c.claim, "pmid": c.pmid, "citation_text": c.citation_text}
            for c in out.cited_claims
        ],
        "model_note": out.model_note,
    }}

    # ── 5. Validate ───────────────────────────────────────────────────────────
    yield {"step": "validate", "status": "running", "payload": {}}
    yield {"step": "validate", "status": "done", "payload": {
        "passed": validation.passed,
        "summary": validation.summary,
        "failures": [{"check_id": f.check_id, "message": f.message} for f in validation.failures],
    }}

    # ── 6. Ledger stamp ───────────────────────────────────────────────────────
    yield {"step": "ledger", "status": "running", "payload": {}}
    try:
        record = _ledger.stamp_scored(
            variant=norm, protein="PTEN", uniprot_id="P60484",
            sequence=sequence,
            result={
                "esmc_llr": esmc_llr,
                "llr_percentile": llr_percentile,
                "narrative_direction": out.narrative_direction,
                "confidence_band": out.confidence_band,
                "interpretation": out.interpretation,
                "mechanistic_claim": out.mechanistic_claim,
                "cited_claims": [
                    {"claim": c.claim, "pmid": c.pmid, "citation_text": c.citation_text}
                    for c in out.cited_claims
                ],
                "validation_passed": validation.passed,
                "validation_summary": validation.summary,
            },
            generation={
                "prompt_version": "explain@0.1",
                "output_schema_version": "result@0.1",
                "explainer_model": PROD_MODEL,
            },
        )
    except Exception as exc:
        yield {"step": "ledger", "status": "error", "payload": {"message": str(exc)}}
        return

    yield {"step": "ledger", "status": "done", "payload": {"ledger_id": record.ledger_id}}

    # ── 7. Gate ───────────────────────────────────────────────────────────────
    yield {"step": "gate", "status": "ready", "payload": {
        "ledger_id": record.ledger_id,
        "validation_passed": validation.passed,
    }}


def apply_gate(ledger_id: str, action: str, reviewer: str = "user") -> dict[str, Any]:
    """Apply approve or reject to a ledger record. Returns {ok, ledger_id, new_state}."""
    if action not in ("approve", "reject"):
        raise ValueError(f"action must be 'approve' or 'reject', got '{action}'")
    to = ReviewState.APPROVED if action == "approve" else ReviewState.REJECTED
    _ledger.change_state(ledger_id, to=to, reviewer=reviewer)
    return {"ok": True, "ledger_id": ledger_id, "new_state": to.value}
