"""Step 5 capability probe — raw ESMC scoring.

Scoring strategy: single-pass pseudo-log-likelihood (1 API credit).
    Run ESMC once on the full canonical PTEN sequence. The forward-pass logits
    at each position give log P(aa_i | full context). LLR(wt→mut) is then:
        LLR = log P(mut | context) − log P(wt | context)
    This is a pseudo-log-likelihood approximation to the masked-marginal LLR.
    True masked marginals require one forward pass per position (403 credits,
    4+ days on the free tier). This approach costs 1 credit and covers all
    5 000+ ProteinGym variants and 242 ClinVar variants in a single run.
    The limitation is documented in ADR 0005.

Outputs written to data/step5/:
    esmc_scores_clinvar.csv    — LLR + ClinVar labels (train + test)
    esmc_scores_matreyek.csv   — LLR + Matreyek DMS scores (ProteinGym primary)
    esmc_scores_mighell.csv    — LLR + Mighell DMS scores (ProteinGym secondary)
    run_meta.json              — provenance: model, sequence checksum, timestamp
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT))

# ── load .env ──────────────────────────────────────────────────────────────────
_env = PROJECT / ".env"
if _env.exists():
    for _line in _env.read_text().splitlines():
        _line = _line.strip()
        if _line and not _line.startswith("#") and "=" in _line:
            _k, _v = _line.split("=", 1)
            os.environ.setdefault(_k, _v)

# ── imports ────────────────────────────────────────────────────────────────────
import torch
import torch.nn.functional as F
from esm.sdk.api import ESMProtein, LogitsConfig
from esm.sdk import client

# ── paths ──────────────────────────────────────────────────────────────────────
GOLDEN = PROJECT / "golden"
OUT = PROJECT / "data" / "step5"
OUT.mkdir(parents=True, exist_ok=True)

# ── ESMC token mapping (20 standard AAs) ──────────────────────────────────────
# Verified by probing model.encode for each single-AA sequence (probe_esmc.py dev run).
AA_TOKEN: dict[str, int] = {
    "A": 5,  "C": 23, "D": 13, "E": 9,  "F": 18,
    "G": 6,  "H": 21, "I": 12, "K": 15, "L": 4,
    "M": 20, "N": 17, "P": 14, "Q": 16, "R": 10,
    "S": 8,  "T": 11, "V": 7,  "W": 22, "Y": 19,
}


# ── helpers ────────────────────────────────────────────────────────────────────
def _load_json(path: Path) -> dict:
    with open(path) as f:
        return json.load(f)


def _read_csv(path: Path) -> list[dict]:
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _write_csv(path: Path, rows: list[dict], fieldnames: list[str]) -> None:
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {len(rows):,} rows → {path.relative_to(PROJECT)}")


def _seq_sha256(seq: str) -> str:
    return hashlib.sha256(seq.upper().encode()).hexdigest()


# ── core scoring ───────────────────────────────────────────────────────────────
def fetch_log_probs(sequence: str, api_token: str) -> torch.Tensor:
    """Return log-softmax probabilities, shape (L, vocab_size).

    Index convention: index i corresponds to sequence position i+1 (1-based),
    because the encoded tensor is [BOS, aa_1, aa_2, ..., aa_L, EOS] and the
    BOS token occupies index 0.
    """
    model = client("esmc-6b-2024-12", token=api_token, url="https://biohub.ai")
    prot = ESMProtein(sequence=sequence)
    prot_tensor = model.encode(prot)
    result = model.logits(prot_tensor, LogitsConfig(sequence=True, return_embeddings=False))
    # result.logits.sequence: Tensor[L+2, vocab_size]  (includes BOS and EOS)
    log_probs = F.log_softmax(result.logits.sequence.float(), dim=-1)
    # Drop BOS (index 0) and EOS (index -1); return [L, vocab_size]
    return log_probs[1:-1]


def compute_llr(
    log_probs: torch.Tensor,
    wt_aa: str,
    position: int,  # 1-based
    mut_aa: str,
    sequence: str,
) -> float | None:
    """Compute LLR for a single missense variant.

    Returns None if wt_aa does not match the sequence at position (seq_mismatch).
    Raises KeyError if an AA is not in the standard 20.
    """
    idx = position - 1  # convert to 0-based tensor index
    if idx < 0 or idx >= log_probs.shape[0]:
        return None
    # Sanity check: wt must match reference sequence
    if sequence[idx].upper() != wt_aa.upper():
        return None
    wt_tok = AA_TOKEN[wt_aa.upper()]
    mut_tok = AA_TOKEN[mut_aa.upper()]
    llr = (log_probs[idx, mut_tok] - log_probs[idx, wt_tok]).item()
    return llr


# ── dataset scoring ────────────────────────────────────────────────────────────
def score_clinvar(log_probs: torch.Tensor, sequence: str) -> tuple[list[dict], list[dict]]:
    """Score all ClinVar train + test variants. Returns (train_rows, test_rows)."""
    train = _read_csv(GOLDEN / "clinvar_pten_train.csv")
    test = _read_csv(GOLDEN / "clinvar_pten_test.csv")

    def _score(rows: list[dict]) -> list[dict]:
        out = []
        for r in rows:
            wt, pos, mut = r["wt_aa"], int(r["position"]), r["mut_aa"]
            llr = compute_llr(log_probs, wt, pos, mut, sequence)
            out.append({
                "variant": r["variant"],
                "wt_aa": wt,
                "position": pos,
                "mut_aa": mut,
                "label": int(r["label"]),
                "label_text": r["label_text"],
                "review_stars": r["review_stars"],
                "split": r["split"],
                "esmc_llr": f"{llr:.6f}" if llr is not None else "NA",
                "seq_mismatch": "0" if llr is not None else "1",
            })
        return out

    return _score(train), _score(test)


def score_proteingym(log_probs: torch.Tensor, sequence: str, csv_path: Path) -> list[dict]:
    """Score all variants in a ProteinGym DMS CSV."""
    rows = _read_csv(csv_path)
    out = []
    for r in rows:
        wt, pos, mut = r["wt_aa"], int(r["position"]), r["mut_aa"]
        llr = compute_llr(log_probs, wt, pos, mut, sequence)
        out.append({
            "mutant": r["mutant"],
            "wt_aa": wt,
            "position": pos,
            "mut_aa": mut,
            "dms_score": r["dms_score"],
            "dms_score_bin": r["dms_score_bin"],
            "esmc_llr": f"{llr:.6f}" if llr is not None else "NA",
            "seq_mismatch": "0" if llr is not None else "1",
        })
    return out


# ── main ───────────────────────────────────────────────────────────────────────
def main() -> None:
    api_token = os.environ.get("BIOHUB_API_TOKEN", "")
    if not api_token:
        sys.exit("BIOHUB_API_TOKEN not set")

    # Load reference sequence from cached FASTA (pten_sequence.json holds metadata only)
    fasta_path = PROJECT / "data" / "cache" / "P60484.fasta"
    sequence = ""
    with open(fasta_path) as fh:
        for line in fh:
            if not line.startswith(">"):
                sequence += line.strip()
    checksum = _seq_sha256(sequence)
    seq_meta = _load_json(GOLDEN / "pten_sequence.json")
    expected = seq_meta["checksum"]  # key is "checksum" (not "checksum_sha256")
    assert checksum == expected, f"sequence checksum mismatch: {checksum} != {expected}"
    print(f"PTEN P60484 loaded: {len(sequence)} aa, checksum OK")

    # Single ESMC forward pass
    print("Running ESMC forward pass (1 API credit)…")
    t0 = time.time()
    log_probs = fetch_log_probs(sequence, api_token)
    elapsed = time.time() - t0
    print(f"  done in {elapsed:.1f}s — logits shape: {list(log_probs.shape)}")

    # Score datasets
    print("Scoring ClinVar variants…")
    train_rows, test_rows = score_clinvar(log_probs, sequence)
    _write_csv(OUT / "esmc_scores_clinvar_train.csv", train_rows,
               ["variant", "wt_aa", "position", "mut_aa", "label", "label_text",
                "review_stars", "split", "esmc_llr", "seq_mismatch"])
    _write_csv(OUT / "esmc_scores_clinvar_test.csv", test_rows,
               ["variant", "wt_aa", "position", "mut_aa", "label", "label_text",
                "review_stars", "split", "esmc_llr", "seq_mismatch"])

    print("Scoring ProteinGym Matreyek (primary)…")
    mat_rows = score_proteingym(log_probs, sequence, GOLDEN / "proteingym_matreyek2021.csv")
    _write_csv(OUT / "esmc_scores_matreyek.csv", mat_rows,
               ["mutant", "wt_aa", "position", "mut_aa", "dms_score", "dms_score_bin",
                "esmc_llr", "seq_mismatch"])

    print("Scoring ProteinGym Mighell (secondary)…")
    mig_rows = score_proteingym(log_probs, sequence, GOLDEN / "proteingym_mighell2018.csv")
    _write_csv(OUT / "esmc_scores_mighell.csv", mig_rows,
               ["mutant", "wt_aa", "position", "mut_aa", "dms_score", "dms_score_bin",
                "esmc_llr", "seq_mismatch"])

    # Provenance record
    meta = {
        "step": 5,
        "timestamp": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "model": "esmc-6b-2024-12",
        "api_base": "https://biohub.ai",
        "scoring_method": "single-pass-pseudo-log-likelihood",
        "scoring_note": (
            "Single forward pass on the full unmasked sequence. "
            "LLR = log_softmax(logits)[mut_tok] − log_softmax(logits)[wt_tok] at each position. "
            "This is a pseudo-log-likelihood approximation to masked-marginal LLR. "
            "True masked marginals require 1 forward pass per position (403 credits, 4+ days "
            "on the free 100-credit/day tier); deferred to a future accuracy-improvement step."
        ),
        "sequence_accession": "P60484",
        "sequence_length": len(sequence),
        "sequence_checksum_sha256": checksum,
        "api_credits_used": 1,
        "elapsed_seconds": round(elapsed, 2),
        "counts": {
            "clinvar_train": len(train_rows),
            "clinvar_test": len(test_rows),
            "matreyek": len(mat_rows),
            "mighell": len(mig_rows),
        },
    }
    meta_path = OUT / "run_meta.json"
    meta_path.write_text(json.dumps(meta, indent=2))
    print(f"  wrote provenance → {meta_path.relative_to(PROJECT)}")
    print("Scoring complete.")


if __name__ == "__main__":
    main()
