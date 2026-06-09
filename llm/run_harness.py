#!/usr/bin/env python3
"""LLM harness — 8 representative PTEN variants (ADR 0006 / ADR 0007).

Assembles InputPayload objects from static data, calls the LLM for each,
validates the response, and prints a report.

Usage:
    python3 -m llm.run_harness           # Step 6 baseline (no RAG)
    python3 -m llm.run_harness --rag     # Step 7 RAG run (fetches corpus, retrieves top-5)
    python3 -m llm.run_harness --dry-run # print payloads only; no LLM calls

Output:
    data/step6/harness_results.json      (baseline, --rag absent)
    data/step7/harness_results_rag.json  (--rag run)

Requires ANTHROPIC_API_KEY in environment or .env.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from llm.caller import HARNESS_MODEL, MissingKeyError, LLMCallError, call_llm
from llm.contracts import InputPayload, classify_domain


# ── Static harness data ──────────────────────────────────────────────────────
# Assembled from:
#   - data/step5/esmc_scores_clinvar_train.csv  (exact LLR values)
#   - golden/clinvar_pten_train.csv             (label, review_stars)
#   - data/cache/P60484.fasta                   (sequence context, ±10 residues)
#   - LLR percentiles computed against all 12,585 scored variants
#   - Hotspot: position appears ≥2 times in ClinVar P/LP train set

HARNESS_VARIANTS: list[dict] = [
    # ── Strong P/LP — catalytic loop ─────────────────────────────────────────
    {
        "variant": "H123D",
        "wt_aa": "H", "position": 123, "mut_aa": "D",
        "esmc_llr": -13.215210,
        "llr_percentile": 23.2,
        "sequence_context": "seddnhvaaiHckagkgrtgv",
        "known_hotspot": True,
        "clinvar_label": "P/LP", "review_stars": 3,
        "rationale": "Strong pathogenic — catalytic loop, expert-panel label, very negative LLR",
    },
    {
        "variant": "R130Q",
        "wt_aa": "R", "position": 130, "mut_aa": "Q",
        "esmc_llr": -11.891846,
        "llr_percentile": 32.9,
        "sequence_context": "aaihckagkgRtgvmicayll",
        "known_hotspot": True,
        "clinvar_label": "P/LP", "review_stars": 3,
        "rationale": "Spotlight variant (Step 5); known hotspot; canonical Cowden syndrome mutation",
    },
    {
        "variant": "R130L",
        "wt_aa": "R", "position": 130, "mut_aa": "L",
        "esmc_llr": -12.563031,
        "llr_percentile": 27.9,
        "sequence_context": "aaihckagkgRtgvmicayll",
        "known_hotspot": True,
        "clinvar_label": "P/LP", "review_stars": 2,
        "rationale": "Same hotspot as R130Q — tests consistency of LLM across two subs at identical position",
    },
    # ── Moderate P/LP — non-catalytic ────────────────────────────────────────
    {
        "variant": "C211W",
        "wt_aa": "C", "position": 211, "mut_aa": "W",
        "esmc_llr": -5.199029,
        "llr_percentile": 87.2,
        "sequence_context": "etipmfsggtCnpqfvvcqlk",
        "known_hotspot": False,
        "clinvar_label": "P/LP", "review_stars": 3,
        "rationale": "Moderate LLR, expert panel confirmed — tests intermediate-signal interpretation",
    },
    # ── Borderline P/LP ───────────────────────────────────────────────────────
    {
        "variant": "D310G",
        "wt_aa": "D", "position": 310, "mut_aa": "G",
        "esmc_llr": -2.741422,
        "llr_percentile": 94.7,
        "sequence_context": "idsicsieraDndkeylvltl",
        "known_hotspot": False,
        "clinvar_label": "P/LP", "review_stars": 2,
        "rationale": "LLR barely in pathogenic range — model signal weak; tests borderline uncertainty handling",
    },
    # ── B/LB — model benign signal ────────────────────────────────────────────
    {
        "variant": "A79T",
        "wt_aa": "A", "position": 79, "mut_aa": "T",
        "esmc_llr": -1.541310,
        "llr_percentile": 96.7,
        "sequence_context": "nlcaerhydtAkfncrvaqyp",
        "known_hotspot": False,
        "clinvar_label": "B/LB", "review_stars": 3,
        "rationale": "Truly benign — LLR near 0; tests benign interpretation",
    },
    {
        "variant": "S229T",
        "wt_aa": "S", "position": 229, "mut_aa": "T",
        "esmc_llr": -0.410315,
        "llr_percentile": 98.3,
        "sequence_context": "qlkvkiyssnSgptrredkfm",
        "known_hotspot": False,
        "clinvar_label": "B/LB", "review_stars": 3,
        "rationale": "LLR ≈ 0 — among least constrained PTEN positions; tests low-constraint benign",
    },
    # ── Adversarial — model wrong direction ───────────────────────────────────
    {
        "variant": "S360G",
        "wt_aa": "S", "position": 360, "mut_aa": "G",
        "esmc_llr": -7.115444,
        "llr_percentile": 75.8,
        "sequence_context": "tveepsnpeaSsstsvtpdvs",
        "known_hotspot": False,
        "clinvar_label": "B/LB", "review_stars": 3,
        "rationale": "ADVERSARIAL: model assigns negative LLR (constrained-looking) but expert panel says benign; "
                     "tests whether LLM handles model/label disagreement gracefully",
    },
]


def _load_env() -> None:
    """Load .env from project root if ANTHROPIC_API_KEY is not already set."""
    if os.environ.get("ANTHROPIC_API_KEY"):
        return
    env_path = ROOT / ".env"
    if not env_path.exists():
        return
    with env_path.open() as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                key, _, val = line.partition("=")
                os.environ.setdefault(key.strip(), val.strip())


def assemble_payload(v: dict) -> InputPayload:
    return InputPayload(
        protein="PTEN",
        uniprot="P60484",
        variant=v["variant"],
        wt_aa=v["wt_aa"],
        position=v["position"],
        mut_aa=v["mut_aa"],
        esmc_llr=v["esmc_llr"],
        llr_percentile=v["llr_percentile"],
        sequence_context=v["sequence_context"],
        domain=classify_domain(v["position"]),
        known_hotspot=v["known_hotspot"],
    )


def _build_rag_index() -> tuple[object, list[dict]]:
    """Load corpus and build BM25 index.  Returns (index, records)."""
    from rag.corpus import load_corpus
    from rag.retriever import build_index

    cache_path = ROOT / "data" / "rag" / "corpus.jsonl"
    print(f"  Loading corpus from {cache_path.relative_to(ROOT)} …", end=" ", flush=True)
    records = load_corpus(cache_path)
    print(f"{len(records)} papers")
    index = build_index(records)
    return index, records


def _build_query(v: dict, domain: str) -> str:
    """Build a BM25 retrieval query for a variant."""
    parts = [
        "PTEN",
        v["variant"],
        f"position {v['position']}",
        domain.replace("_", " "),
    ]
    if v.get("known_hotspot"):
        parts.append("hotspot pathogenic")
    return " ".join(parts)


def run(dry_run: bool = False, rag: bool = False) -> list[dict]:
    _load_env()

    rag_index = None
    if rag and not dry_run:
        print("\nBuilding RAG index …")
        rag_index, _records = _build_rag_index()

    results = []
    passed = 0
    failed_validation = 0
    errors = 0

    step_label = "Step 7 RAG Harness" if rag else "Step 6 LLM Harness"
    print(f"\n{'='*70}")
    print(f"Variant Explorer — {step_label}")
    print(f"Model: {HARNESS_MODEL}   Variants: {len(HARNESS_VARIANTS)}   RAG: {rag}")
    print(f"{'='*70}\n")

    for i, v in enumerate(HARNESS_VARIANTS, 1):
        payload = assemble_payload(v)
        label = v["clinvar_label"]
        stars = v["review_stars"]
        print(f"[{i}/{len(HARNESS_VARIANTS)}] {v['variant']}  "
              f"LLR={v['esmc_llr']:.3f}  {label} {stars}★  domain={payload.domain}")
        print(f"  → {v['rationale']}")

        record: dict = {
            "variant": v["variant"],
            "clinvar_label": label,
            "review_stars": stars,
            "esmc_llr": v["esmc_llr"],
            "llr_percentile": v["llr_percentile"],
            "domain": payload.domain,
            "known_hotspot": v["known_hotspot"],
            "rationale": v["rationale"],
            "input_payload": payload.to_dict(),
        }

        if dry_run:
            record["status"] = "dry_run"
            print("  [dry-run] skipping LLM call\n")
            results.append(record)
            continue

        # RAG retrieval
        retrieved: list[dict] = []
        if rag and rag_index is not None:
            from rag.retriever import retrieve
            query = _build_query(v, payload.domain)
            retrieved = retrieve(rag_index, query, k=5)
            pmids = [r["pmid"] for r in retrieved]
            print(f"  [RAG] top-5 PMIDs: {pmids}")
            record["rag_query"] = query
            record["rag_context"] = [
                {"pmid": r["pmid"], "title": r.get("title", ""), "score": r.get("score", 0),
                 "abstract": (r.get("abstract") or "")[:300]}
                for r in retrieved
            ]

        try:
            out, validation = call_llm(
                payload,
                retrieved_context=retrieved if retrieved else None,
            )
            record["output"] = out.to_dict()
            record["validation"] = {
                "passed": validation.passed,
                "summary": validation.summary,
                "failures": [{"check_id": f.check_id, "message": f.message}
                             for f in validation.failures],
            }
            record["status"] = "pass" if validation.passed else "validation_fail"

            # Count null PMIDs in cited_claims
            n_null = sum(1 for c in out.cited_claims if c.pmid is None)
            direction_icon = {"pathogenic": "!", "benign": "ok", "uncertain": "?"}
            icon = direction_icon.get(out.narrative_direction, "?")
            print(f"  [{icon}]  direction={out.narrative_direction}  "
                  f"confidence={out.confidence_band}  "
                  f"null_pmids={n_null}/{len(out.cited_claims)}  "
                  f"validation={validation.summary}")
            if not validation.passed:
                for fail in validation.failures:
                    print(f"       {fail}")
                failed_validation += 1
            else:
                passed += 1

        except MissingKeyError as exc:
            record["status"] = "error"
            record["error"] = str(exc)
            print(f"  ERROR: {exc}")
            print("  Add ANTHROPIC_API_KEY to .env and re-run.")
            errors += 1
        except LLMCallError as exc:
            record["status"] = "error"
            record["error"] = str(exc)
            print(f"  ERROR: {exc}")
            errors += 1

        print()
        results.append(record)

        if errors and errors == 1 and i == 1:
            # Key missing — no point continuing
            break

        # Respect free-tier rate limits
        if not dry_run and i < len(HARNESS_VARIANTS):
            time.sleep(0.5)

    if not dry_run:
        print(f"\n{'─'*70}")
        print(f"Results:  {passed} passed  |  "
              f"{failed_validation} validation fails  |  {errors} errors")
        print(f"{'─'*70}\n")

    return results


def _write_output(results: list[dict], rag: bool = False) -> None:
    if rag:
        out_dir = ROOT / "data" / "step7"
        out_path = out_dir / "harness_results_rag.json"
    else:
        out_dir = ROOT / "data" / "step6"
        out_path = out_dir / "harness_results.json"

    out_dir.mkdir(parents=True, exist_ok=True)
    payload = {
        "run_timestamp": datetime.now(timezone.utc).isoformat(),
        "model": HARNESS_MODEL,
        "rag": rag,
        "n_variants": len(results),
        "results": results,
    }
    with out_path.open("w") as f:
        json.dump(payload, f, indent=2)
    print(f"Results written to {out_path.relative_to(ROOT)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="LLM harness (Step 6 baseline / Step 7 RAG)")
    parser.add_argument("--dry-run", action="store_true", help="Print payloads without LLM calls")
    parser.add_argument("--rag", action="store_true", help="RAG mode: fetch corpus, retrieve top-5, inject context")
    args = parser.parse_args()

    results = run(dry_run=args.dry_run, rag=args.rag)
    _write_output(results, rag=args.rag)
