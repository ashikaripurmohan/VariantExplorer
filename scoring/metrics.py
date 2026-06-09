"""Step 5 analysis — Spearman ρ, AUROC, and failure taxonomy.

Reads scored CSVs from data/step5/ and writes:
    data/step5/metrics.json          — all numbers
    data/step5/failure_taxonomy.json — where the model struggles
"""

from __future__ import annotations

import csv
import json
import random
import sys
from collections import defaultdict
from math import sqrt
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent
OUT = PROJECT / "data" / "step5"


# ── stdlib statistics ──────────────────────────────────────────────────────────
def _spearman(xs: list[float], ys: list[float]) -> float:
    """Spearman rank correlation (pure stdlib)."""
    n = len(xs)
    if n < 2:
        return float("nan")

    def _ranks(vals: list[float]) -> list[float]:
        indexed = sorted(enumerate(vals), key=lambda t: t[1])
        ranks = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j < n - 1 and indexed[j + 1][1] == indexed[j][1]:
                j += 1
            avg_rank = (i + j) / 2.0 + 1
            for k in range(i, j + 1):
                ranks[indexed[k][0]] = avg_rank
            i = j + 1
        return ranks

    rx = _ranks(xs)
    ry = _ranks(ys)
    mean_rx = sum(rx) / n
    mean_ry = sum(ry) / n
    num = sum((rx[i] - mean_rx) * (ry[i] - mean_ry) for i in range(n))
    den_x = sqrt(sum((rx[i] - mean_rx) ** 2 for i in range(n)))
    den_y = sqrt(sum((ry[i] - mean_ry) ** 2 for i in range(n)))
    if den_x == 0 or den_y == 0:
        return float("nan")
    return num / (den_x * den_y)


def _auroc(scores: list[float], labels: list[int]) -> float:
    """Area under the ROC curve (Mann-Whitney U formula).

    Labels: 1 = positive class (pathogenic in ClinVar; high-score in DMS).
    Scores: higher → more likely positive.
    """
    pos = [s for s, l in zip(scores, labels) if l == 1]
    neg = [s for s, l in zip(scores, labels) if l == 0]
    if not pos or not neg:
        return float("nan")
    n_pos, n_neg = len(pos), len(neg)
    # Count concordant pairs (pos score > neg score)
    concordant = sum(1 for p in pos for q in neg if p > q)
    tied = sum(0.5 for p in pos for q in neg if p == q)
    return (concordant + tied) / (n_pos * n_neg)


def _bootstrap_auroc(scores: list[float], labels: list[int], n: int = 1000, seed: int = 42) -> tuple[float, float]:
    """95% CI for AUROC via bootstrap (lower, upper)."""
    rng = random.Random(seed)
    paired = list(zip(scores, labels))
    k = len(paired)
    boot_aurocs = []
    for _ in range(n):
        sample = [rng.choice(paired) for _ in range(k)]
        s, l = zip(*sample)
        a = _auroc(list(s), list(l))
        if not (a != a):  # skip nan
            boot_aurocs.append(a)
    boot_aurocs.sort()
    lo = boot_aurocs[int(0.025 * len(boot_aurocs))]
    hi = boot_aurocs[int(0.975 * len(boot_aurocs))]
    return lo, hi


# ── I/O helpers ───────────────────────────────────────────────────────────────
def _read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _valid(row: dict) -> bool:
    return row.get("seq_mismatch") == "0" and row.get("esmc_llr") not in ("NA", "", None)


# ── Spearman ρ with DMS ───────────────────────────────────────────────────────
def spearman_vs_dms(scored_csv: Path) -> dict:
    rows = [r for r in _read_csv(scored_csv) if _valid(r)]
    llrs = [float(r["esmc_llr"]) for r in rows]
    dms = [float(r["dms_score"]) for r in rows]
    rho = _spearman(llrs, dms)
    return {"n": len(rows), "spearman_rho": round(rho, 4)}


# ── AUROC on ClinVar labels ───────────────────────────────────────────────────
def auroc_clinvar(train_csv: Path, test_csv: Path) -> dict:
    def _compute(path: Path, label: str) -> dict:
        rows = [r for r in _read_csv(path) if _valid(r)]
        # LLR as benign-signal: higher LLR → model considers mutation less surprising
        # → more benign. ClinVar labels: 1=P/LP, 0=B/LB.
        # For AUROC(P/LP detection): use −LLR as score for P/LP (lower LLR → more pathogenic)
        scores = [-float(r["esmc_llr"]) for r in rows]  # negate: lower LLR = more pathogenic
        labels = [int(r["label"]) for r in rows]
        auroc = _auroc(scores, labels)
        ci_lo, ci_hi = _bootstrap_auroc(scores, labels)
        n_pos = sum(labels)
        n_neg = len(labels) - n_pos
        return {
            "split": label,
            "n_total": len(rows),
            "n_pathogenic": n_pos,
            "n_benign": n_neg,
            "auroc": round(auroc, 4),
            "auroc_95ci": [round(ci_lo, 4), round(ci_hi, 4)],
        }

    return {
        "train": _compute(train_csv, "train"),
        "test": _compute(test_csv, "test"),
    }


# ── failure taxonomy ──────────────────────────────────────────────────────────
def failure_taxonomy(train_csv: Path, test_csv: Path, mat_csv: Path) -> dict:
    """Identify patterns where ESMC LLR disagrees with labels/DMS."""
    # 1. ClinVar: false signals (score direction wrong)
    clinvar_rows = [r for r in _read_csv(train_csv) + _read_csv(test_csv) if _valid(r)]
    #    Expectation: pathogenic variants → lower LLR (model more surprised by mutation)
    #                 benign variants → higher LLR
    false_direction = {
        "pathogenic_but_high_llr": [],   # P/LP but LLR > 0 (model not surprised)
        "benign_but_low_llr": [],         # B/LB but LLR < 0 (model surprised = seems pathogenic)
    }
    for r in clinvar_rows:
        llr = float(r["esmc_llr"])
        label = int(r["label"])
        if label == 1 and llr > 0:
            false_direction["pathogenic_but_high_llr"].append(r["variant"])
        elif label == 0 and llr < 0:
            false_direction["benign_but_low_llr"].append(r["variant"])

    # 2. Hotspot analysis: score by position region (N-terminal, PIP2-binding, C2, C-tail)
    # PTEN domain map (approximate, UniProt P60484):
    # PBD: 1–14; phosphatase: 15–185; C2: 186–351; C-tail: 352–403
    domain_map = {
        "PBD (1-14)": range(1, 15),
        "Phosphatase (15-185)": range(15, 186),
        "C2 (186-351)": range(186, 352),
        "C-tail (352-403)": range(352, 404),
    }

    def _domain(pos: int) -> str:
        for name, rng in domain_map.items():
            if pos in rng:
                return name
        return "unknown"

    domain_llr: dict[str, list[float]] = defaultdict(list)
    for r in clinvar_rows:
        d = _domain(int(r["position"]))
        domain_llr[d].append(float(r["esmc_llr"]))

    domain_stats = {}
    for d, vals in domain_llr.items():
        mean = sum(vals) / len(vals) if vals else 0.0
        domain_stats[d] = {"n": len(vals), "mean_llr": round(mean, 4)}

    # 3. Low-LLR synonymous sanity: is the LLR range sensible?
    mat_rows = [r for r in _read_csv(mat_csv) if _valid(r)]
    llrs_all = [float(r["esmc_llr"]) for r in mat_rows]
    llrs_all.sort()
    n = len(llrs_all)
    llr_stats = {
        "n": n,
        "min": round(llrs_all[0], 4),
        "p5": round(llrs_all[int(0.05 * n)], 4),
        "p25": round(llrs_all[int(0.25 * n)], 4),
        "median": round(llrs_all[n // 2], 4),
        "p75": round(llrs_all[int(0.75 * n)], 4),
        "p95": round(llrs_all[int(0.95 * n)], 4),
        "max": round(llrs_all[-1], 4),
    }

    # 4. Extreme outliers: variants with |LLR| > 3 (unusually high confidence)
    extreme = [
        {"variant": r["mutant"], "esmc_llr": float(r["esmc_llr"]), "dms_score": float(r["dms_score"])}
        for r in mat_rows if abs(float(r["esmc_llr"])) > 3.0
    ]
    extreme.sort(key=lambda x: abs(x["esmc_llr"]), reverse=True)

    return {
        "clinvar_direction_errors": {
            "pathogenic_but_high_llr_count": len(false_direction["pathogenic_but_high_llr"]),
            "pathogenic_but_high_llr_examples": false_direction["pathogenic_but_high_llr"][:10],
            "benign_but_low_llr_count": len(false_direction["benign_but_low_llr"]),
            "benign_but_low_llr_examples": false_direction["benign_but_low_llr"],
        },
        "domain_breakdown": domain_stats,
        "llr_distribution_matreyek": llr_stats,
        "extreme_outliers_abs_llr_gt3": {
            "count": len(extreme),
            "examples": extreme[:10],
        },
    }


# ── main ───────────────────────────────────────────────────────────────────────
def main() -> None:
    train_csv = OUT / "esmc_scores_clinvar_train.csv"
    test_csv = OUT / "esmc_scores_clinvar_test.csv"
    mat_csv = OUT / "esmc_scores_matreyek.csv"
    mig_csv = OUT / "esmc_scores_mighell.csv"

    for p in (train_csv, test_csv, mat_csv, mig_csv):
        if not p.exists():
            sys.exit(f"Missing scored file: {p}  — run probe_esmc.py first")

    print("Computing Spearman ρ vs ProteinGym Matreyek (primary)…")
    mat_rho = spearman_vs_dms(mat_csv)
    print(f"  ρ = {mat_rho['spearman_rho']:.4f}  (n={mat_rho['n']:,})")

    print("Computing Spearman ρ vs ProteinGym Mighell (secondary)…")
    mig_rho = spearman_vs_dms(mig_csv)
    print(f"  ρ = {mig_rho['spearman_rho']:.4f}  (n={mig_rho['n']:,})")

    print("Computing AUROC on ClinVar labels…")
    auroc = auroc_clinvar(train_csv, test_csv)
    for split, r in auroc.items():
        print(f"  {split}: AUROC={r['auroc']:.4f}  95%CI=[{r['auroc_95ci'][0]:.4f}, {r['auroc_95ci'][1]:.4f}]  "
              f"(n={r['n_total']}, P={r['n_pathogenic']}, B={r['n_benign']})")

    print("Building failure taxonomy…")
    tax = failure_taxonomy(train_csv, test_csv, mat_csv)

    # Contamination flag
    test_auroc = auroc["test"]["auroc"]
    contamination_flag = test_auroc > 0.90
    if contamination_flag:
        print(f"  *** CONTAMINATION FLAG: test AUROC={test_auroc:.4f} > 0.90 — scrutinise before proceeding ***")

    metrics = {
        "spearman_matreyek": mat_rho,
        "spearman_mighell": mig_rho,
        "auroc_clinvar": auroc,
        "contamination_flag": contamination_flag,
        "contamination_note": (
            "Test AUROC > 0.90: ESMC may have memorised PTEN ClinVar labels during pre-training. "
            "Cross-check with ProteinGym ρ to distinguish memorisation from genuine biology signal."
            if contamination_flag else
            "Test AUROC ≤ 0.90: no strong contamination signal."
        ),
    }

    metrics_path = OUT / "metrics.json"
    metrics_path.write_text(json.dumps(metrics, indent=2))
    print(f"  wrote → {metrics_path.relative_to(PROJECT)}")

    tax_path = OUT / "failure_taxonomy.json"
    tax_path.write_text(json.dumps(tax, indent=2))
    print(f"  wrote → {tax_path.relative_to(PROJECT)}")

    print("\n=== STEP 5 SUMMARY ===")
    print(f"Spearman ρ (Matreyek, n={mat_rho['n']:,}): {mat_rho['spearman_rho']:.4f}")
    print(f"Spearman ρ (Mighell,  n={mig_rho['n']:,}): {mig_rho['spearman_rho']:.4f}")
    print(f"AUROC train : {auroc['train']['auroc']:.4f}  95%CI {auroc['train']['auroc_95ci']}")
    print(f"AUROC test  : {auroc['test']['auroc']:.4f}  95%CI {auroc['test']['auroc_95ci']}")
    if contamination_flag:
        print("CONTAMINATION FLAG raised — see metrics.json")


if __name__ == "__main__":
    main()
