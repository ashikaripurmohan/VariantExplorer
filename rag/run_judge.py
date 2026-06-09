#!/usr/bin/env python3
"""Run the Tier-2 LLM-as-judge on Step 7 RAG harness outputs (ADR 0004, ADR 0007).

Usage:
    python3 -m rag.run_judge

Reads:   data/step7/harness_results_rag.json
Writes:  data/step7/judge_scores.json

Requires ANTHROPIC_API_KEY in environment or .env.
"""

from __future__ import annotations

import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from rag.judge import JUDGE_MODEL, PASS_THRESHOLD, run_judge


def _load_env() -> None:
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


def main() -> None:
    _load_env()

    harness_path = ROOT / "data" / "step7" / "harness_results_rag.json"
    if not harness_path.exists():
        print(f"ERROR: {harness_path.relative_to(ROOT)} not found.")
        print("Run the RAG harness first:  python3 -m llm.run_harness --rag")
        sys.exit(1)

    with harness_path.open() as f:
        harness_data = json.load(f)

    harness_results = harness_data["results"]
    runnable = [r for r in harness_results if r.get("output")]
    print(f"\n{'='*70}")
    print(f"Variant Explorer — Tier-2 LLM-as-Judge")
    print(f"Model: {JUDGE_MODEL}   Variants to judge: {len(runnable)}")
    print(f"Pass threshold: faithfulness ≥ {PASS_THRESHOLD}  AND  citation_precision ≥ {PASS_THRESHOLD}")
    print(f"{'='*70}\n")

    if not runnable:
        print("No completed harness results to judge (all dry-run or error).")
        print("Run:  python3 -m llm.run_harness --rag")
        sys.exit(0)

    judge_results = []
    for i, rec in enumerate(runnable, 1):
        print(f"[{i}/{len(runnable)}] Judging {rec['variant']} …", end=" ", flush=True)
        result = run_judge([rec], model=JUDGE_MODEL)
        if result:
            r = result[0]
            status = "PASS" if r.passed else "FAIL"
            if r.error:
                print(f"ERROR: {r.error[:80]}")
            else:
                print(
                    f"faith={r.score_faithfulness:.1f}  "
                    f"cite={r.citation_precision:.1f}  "
                    f"cal={r.confidence_calibration:.1f}  [{status}]"
                )
            judge_results.extend(result)
        else:
            print("skipped (no output)")

        if i < len(runnable):
            time.sleep(0.3)

    # Aggregate
    valid = [r for r in judge_results if not r.error]
    if valid:
        avg_faith = sum(r.score_faithfulness for r in valid) / len(valid)
        avg_cite  = sum(r.citation_precision  for r in valid) / len(valid)
        avg_cal   = sum(r.confidence_calibration for r in valid) / len(valid)
        overall_pass = (avg_faith >= PASS_THRESHOLD) and (avg_cite >= PASS_THRESHOLD)
        verdict = "PASS" if overall_pass else "FAIL"
    else:
        avg_faith = avg_cite = avg_cal = 0.0
        verdict = "FAIL"

    print(f"\n{'─'*70}")
    print(f"Averages:  faithfulness={avg_faith:.2f}  "
          f"citation={avg_cite:.2f}  calibration={avg_cal:.2f}")
    print(f"Tier-2 verdict: {verdict}  "
          f"(threshold: faith≥{PASS_THRESHOLD} AND cite≥{PASS_THRESHOLD})")
    print(f"{'─'*70}\n")

    # Write output
    out_dir = ROOT / "data" / "step7"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / "judge_scores.json"
    output = {
        "run_timestamp": datetime.now(timezone.utc).isoformat(),
        "judge_model": JUDGE_MODEL,
        "pass_threshold": PASS_THRESHOLD,
        "n_judged": len(valid),
        "averages": {
            "score_faithfulness": round(avg_faith, 3),
            "citation_precision": round(avg_cite, 3),
            "confidence_calibration": round(avg_cal, 3),
        },
        "overall_pass": verdict == "PASS",
        "scores": [r.to_dict() for r in judge_results],
    }
    with out_path.open("w") as f:
        json.dump(output, f, indent=2)
    print(f"Judge scores written to {out_path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
