#!/usr/bin/env python3
"""assemble_golden.py — Variant Explorer Step 4

Assembles the PTEN golden set (ADR 0004):
  - UniProt P60484 canonical sequence + SHA-256 checksum
  - ClinVar PTEN missense P/LP vs B/LB (≥1★), stratified 80/20 train/test split
  - ProteinGym DMS cross-check (Matreyek 2018 + Mighell 2018)

Run from project root:
    python3 data_prep/assemble_golden.py

Outputs to golden/:
    pten_sequence.json
    clinvar_pten_tier1.csv          — all filtered variants (both splits)
    clinvar_pten_train.csv          — 80% train
    clinvar_pten_test.csv           — 20% SEALED (Step 5 only; see ADR 0004)
    proteingym_matreyek2018.csv
    proteingym_mighell2018.csv
    manifest.json

All network calls cache to data/cache/ — re-runs are fast.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import random
import re
import ssl
import sys
import time
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

try:
    import certifi
    _SSL_CTX = ssl.create_default_context(cafile=certifi.where())
except ImportError:
    _SSL_CTX = None  # fall back to system certs

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
PROJECT_ROOT = Path(__file__).parent.parent
GOLDEN_DIR = PROJECT_ROOT / "golden"
CACHE_DIR = PROJECT_ROOT / "data" / "cache"

for d in (GOLDEN_DIR, CACHE_DIR):
    d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# Constants (ADR 0004)
# ---------------------------------------------------------------------------
UNIPROT_ID = "P60484"
SPLIT_SEED = 42
TEST_FRAC = 0.20
ASSEMBLY_DATE = datetime.now(timezone.utc).replace(microsecond=0).isoformat()

# ClinVar streaming source
CLINVAR_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
)
CLINVAR_CACHE = CACHE_DIR / "variant_summary.txt.gz"

# ProteinGym — Zenodo v1.3 bulk zip (43 MB); we extract only PTEN files in-memory.
# Assay IDs verified from reference_files/DMS_substitutions.csv:
#   Matreyek → PTEN_HUMAN_Matreyek_2021 (protein abundance, 5083 variants)
#   Mighell  → PTEN_HUMAN_Mighell_2018  (lipid phosphatase activity, 7260 variants)
_PG_ZIP_URL = (
    "https://zenodo.org/api/records/15293562/files/"
    "DMS_ProteinGym_substitutions.zip/content"
)
_PG_ZIP_CACHE = CACHE_DIR / "DMS_ProteinGym_substitutions.zip"
_PG_ASSAY_FILES = {
    "matreyek2021": "PTEN_HUMAN_Matreyek_2021.csv",
    "mighell2018": "PTEN_HUMAN_Mighell_2018.csv",
}

# ---------------------------------------------------------------------------
# Amino-acid helpers
# ---------------------------------------------------------------------------
_AA3TO1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
    "Ter": "*",
}

# Matches  (p.Arg130Gln)  —  HGVS 3-letter missense notation
_HGVS_RE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)")

# ClinVar review-status text → star count.
# "conflicting" entries are flagged separately and excluded even at ≥1★.
_STAR_MAP: dict[str, int] = {
    "no assertion provided": 0,
    "no assertion criteria provided": 0,
    "no classification provided": 0,
    "criteria provided, single submitter": 1,
    "criteria provided, conflicting classifications": 1,  # excluded by name
    "criteria provided, conflicting interpretations": 1,  # older label
    "criteria provided, multiple submitters, no conflicts": 2,
    "reviewed by expert panel": 3,
    "practice guideline": 4,
}
_CONFLICTING = frozenset({
    "criteria provided, conflicting classifications",
    "criteria provided, conflicting interpretations",
})


# ---------------------------------------------------------------------------
# Network helpers
# ---------------------------------------------------------------------------
def _fetch(url: str, *, retries: int = 3, timeout: int = 120) -> bytes:
    """GET url → bytes, with simple retry."""
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"User-Agent": "VariantExplorer/step4 (research; contact=github)"},
            )
            with urllib.request.urlopen(req, timeout=timeout, context=_SSL_CTX) as resp:
                return resp.read()
        except Exception as exc:
            last_exc = exc
            if attempt < retries - 1:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"Failed to fetch {url}: {last_exc}") from last_exc


def _fetch_cached(url: str, cache_path: Path) -> Path:
    """Download url to cache_path if not already present; return path."""
    if cache_path.exists():
        print(f"  [cache] {cache_path.name}")
        return cache_path
    print(f"  [fetch] {url}")
    print(f"         → {cache_path}  (this may take a few minutes for large files)")
    data = _fetch(url, timeout=600)
    cache_path.write_bytes(data)
    return cache_path


def _ensure_pg_zip() -> zipfile.ZipFile | None:
    """Download (and cache) the ProteinGym DMS substitutions zip; return ZipFile or None."""
    _fetch_cached(_PG_ZIP_URL, _PG_ZIP_CACHE)
    try:
        return zipfile.ZipFile(_PG_ZIP_CACHE)
    except zipfile.BadZipFile as exc:
        print(f"  [WARN] Bad zip: {exc}. Deleting cache; re-run to re-fetch.")
        _PG_ZIP_CACHE.unlink(missing_ok=True)
        return None


# ---------------------------------------------------------------------------
# Step 1 — UniProt P60484 canonical sequence
# ---------------------------------------------------------------------------
def fetch_uniprot_sequence() -> dict:
    """Return {'accession', 'sequence', 'length', 'checksum'}."""
    print("\n=== Step 1: UniProt P60484 canonical sequence ===")
    url = f"https://rest.uniprot.org/uniprotkb/{UNIPROT_ID}.fasta"
    cache = CACHE_DIR / f"{UNIPROT_ID}.fasta"
    _fetch_cached(url, cache)

    raw = cache.read_text()
    lines = raw.strip().splitlines()
    seq = "".join(l.strip() for l in lines if not l.startswith(">")).upper()
    checksum = hashlib.sha256(seq.encode()).hexdigest()
    print(f"  length={len(seq)} aa  sha256={checksum[:16]}…")
    return {
        "accession": UNIPROT_ID,
        "sequence": seq,
        "length": len(seq),
        "checksum": checksum,
    }


# ---------------------------------------------------------------------------
# Step 2 — ClinVar variant_summary streaming filter
# ---------------------------------------------------------------------------
def _parse_protein_change(name: str) -> str | None:
    """Extract compact wt-pos-mut from HGVS Name field.  Returns e.g. 'R130Q' or None."""
    m = _HGVS_RE.search(name)
    if not m:
        return None
    wt = _AA3TO1.get(m.group(1))
    mut = _AA3TO1.get(m.group(3))
    if not wt or not mut or wt == "*" or mut == "*":
        return None
    if wt == mut:
        return None  # synonymous — schema guard
    return f"{wt}{m.group(2)}{mut}"


def _classify_clinsig(sig: str) -> int | None:
    """1=P/LP, 0=B/LB, None=exclude."""
    s = sig.strip().lower()
    if "conflicting" in s or "uncertain" in s or "not provided" in s:
        return None
    has_p = "pathogenic" in s
    has_b = "benign" in s
    if has_p and has_b:
        return None  # mixed
    if has_p:
        return 1
    if has_b:
        return 0
    return None


def fetch_clinvar_pten(sequence: str) -> list[dict]:
    """Stream variant_summary.txt.gz and return filtered PTEN rows."""
    print("\n=== Step 2: ClinVar variant_summary ===")
    _fetch_cached(CLINVAR_URL, CLINVAR_CACHE)

    rows: list[dict] = []
    skipped: dict[str, int] = {}

    def _skip(reason: str) -> None:
        skipped[reason] = skipped.get(reason, 0) + 1

    print("  Streaming + filtering…")
    with gzip.open(CLINVAR_CACHE, "rt", encoding="utf-8", errors="replace") as gz:
        reader = csv.DictReader(gz, delimiter="\t")
        for raw in reader:
            # Normalise the header key that comes with a BOM / # prefix
            gene = raw.get("GeneSymbol") or raw.get("#GeneSymbol", "")
            if gene != "PTEN":
                continue
            if raw.get("Assembly", "") != "GRCh38":
                _skip("assembly")
                continue
            if raw.get("Type", "") != "single nucleotide variant":
                _skip("type")
                continue

            # Clinical significance
            label = _classify_clinsig(raw.get("ClinicalSignificance", ""))
            if label is None:
                _skip("clinsig")
                continue

            # Review status
            rs = raw.get("ReviewStatus", "").strip().lower()
            stars = _STAR_MAP.get(rs, 0)
            if stars < 1:
                _skip("stars<1")
                continue
            if rs in _CONFLICTING:
                _skip("conflicting")
                continue

            # Protein change
            variant = _parse_protein_change(raw.get("Name", ""))
            if variant is None:
                _skip("no_protein_change")
                continue

            # Sequence validation against P60484
            wt_aa = variant[0]
            pos = int(re.search(r"\d+", variant).group())
            if pos < 1 or pos > len(sequence):
                _skip("pos_out_of_range")
                continue
            if sequence[pos - 1] != wt_aa:
                _skip("seq_mismatch")
                continue

            rows.append({
                "variation_id": raw.get("VariationID", ""),
                "allele_id": raw.get("AlleleID", "").lstrip("#"),
                "variant": variant,
                "wt_aa": wt_aa,
                "position": pos,
                "mut_aa": variant[-1],
                "label": label,
                "label_text": "P/LP" if label == 1 else "B/LB",
                "clinical_significance": raw.get("ClinicalSignificance", ""),
                "review_status": raw.get("ReviewStatus", ""),
                "review_stars": stars,
                "rs_id": raw.get("RS# (dbSNP)", ""),
                "rcv": raw.get("RCVaccession", ""),
            })

    # Deduplicate by (variant, label) — keep highest-star entry
    seen: dict[tuple, dict] = {}
    for r in rows:
        key = (r["variant"], r["label"])
        if key not in seen or r["review_stars"] > seen[key]["review_stars"]:
            seen[key] = r
    deduped = list(seen.values())

    print(f"  kept={len(deduped)}  skipped={dict(sorted(skipped.items()))}")
    return deduped


# ---------------------------------------------------------------------------
# Step 3 — Stratified train/test split (ADR 0004 §5)
# ---------------------------------------------------------------------------
def stratified_split(
    rows: list[dict],
    label_key: str = "label",
    test_frac: float = TEST_FRAC,
    seed: int = SPLIT_SEED,
) -> tuple[list[dict], list[dict]]:
    """80/20 stratified split. Returns (train, test)."""
    rng = random.Random(seed)
    by_class: dict[int, list[dict]] = {}
    for r in rows:
        by_class.setdefault(r[label_key], []).append(r)

    train, test = [], []
    for c in sorted(by_class):
        cls = list(by_class[c])
        rng.shuffle(cls)
        n_test = max(1, round(len(cls) * test_frac))
        test.extend(cls[:n_test])
        train.extend(cls[n_test:])

    return train, test


# ---------------------------------------------------------------------------
# Step 4 — ProteinGym DMS data
# ---------------------------------------------------------------------------
def _parse_pg_csv(raw_bytes: bytes, sequence: str) -> tuple[list[dict], int]:
    """Parse a ProteinGym DMS CSV (bytes) and validate against P60484 sequence."""
    rows: list[dict] = []
    flagged = 0
    reader = csv.DictReader(
        io.TextIOWrapper(io.BytesIO(raw_bytes), encoding="utf-8", errors="replace")
    )
    for r in reader:
        # Column name varies: "mutant" (Mighell 2018) or "variant" (Matreyek 2021)
        mutant = (r.get("mutant") or r.get("variant") or "").strip()
        if not mutant or ":" in mutant:  # skip multi-site
            continue
        m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", mutant)
        if not m:
            continue
        wt, pos_s, mut_aa = m.group(1), m.group(2), m.group(3)
        pos = int(pos_s)
        if pos < 1 or pos > len(sequence) or sequence[pos - 1] != wt:
            flagged += 1
            continue
        rows.append({
            "mutant": mutant,
            "wt_aa": wt,
            "position": pos,
            "mut_aa": mut_aa,
            "dms_score": r.get("DMS_score", ""),
            "dms_score_bin": r.get("DMS_score_bin", ""),
        })
    return rows, flagged


def fetch_proteingym(assay_key: str, sequence: str, pg_zip: "zipfile.ZipFile | None") -> list[dict] | None:
    """Extract and validate a ProteinGym DMS assay for PTEN from the bulk zip."""
    print(f"\n=== Step 4: ProteinGym {assay_key} ===")
    filename = _PG_ASSAY_FILES[assay_key]
    cache = CACHE_DIR / f"proteingym_{assay_key}.csv"

    if cache.exists():
        print(f"  [cache] {cache.name}")
        raw = cache.read_bytes()
    elif pg_zip is not None:
        # Look for the file inside the zip (may be at root or in a subdirectory)
        matches = [n for n in pg_zip.namelist() if n.endswith(filename)]
        if not matches:
            print(f"  [WARN] {filename} not found in zip ({len(pg_zip.namelist())} entries). "
                  "Check ProteinGym assay ID.")
            return None
        print(f"  [zip]  {matches[0]}")
        raw = pg_zip.read(matches[0])
        cache.write_bytes(raw)
    else:
        print(f"  [WARN] No zip available for {assay_key}. Skip.")
        return None

    rows, flagged = _parse_pg_csv(raw, sequence)
    print(f"  variants={len(rows)}  seq_mismatch_flagged={flagged}")
    return rows if rows else None


# ---------------------------------------------------------------------------
# Output helpers
# ---------------------------------------------------------------------------
_CLINVAR_FIELDS = [
    "variant", "wt_aa", "position", "mut_aa",
    "label", "label_text", "review_stars",
    "clinical_significance", "review_status",
    "variation_id", "allele_id", "rs_id", "rcv",
    "split",
]

_DMS_FIELDS = ["mutant", "wt_aa", "position", "mut_aa", "dms_score", "dms_score_bin"]


def write_csv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with open(path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"  wrote {len(rows)} rows → {path.relative_to(PROJECT_ROOT)}")


def _count_stars(rows: list[dict], min_stars: int) -> dict[str, int]:
    sub = [r for r in rows if r["review_stars"] >= min_stars]
    return {
        "total": len(sub),
        "pathogenic": sum(1 for r in sub if r["label"] == 1),
        "benign": sum(1 for r in sub if r["label"] == 0),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    print("Variant Explorer — assemble_golden.py (Step 4 / ADR 0004)")
    print("=" * 60)

    # 1. UniProt sequence
    seq_info = fetch_uniprot_sequence()
    seq = seq_info["sequence"]

    # 2. ClinVar
    all_rows = fetch_clinvar_pten(seq)

    # 3. Split
    print("\n=== Step 3: Stratified split ===")
    train, test = stratified_split(all_rows, seed=SPLIT_SEED, test_frac=TEST_FRAC)
    for r in train:
        r["split"] = "train"
    for r in test:
        r["split"] = "test"
    combined = train + test

    p_train = sum(1 for r in train if r["label"] == 1)
    b_train = sum(1 for r in train if r["label"] == 0)
    p_test = sum(1 for r in test if r["label"] == 1)
    b_test = sum(1 for r in test if r["label"] == 0)
    print(f"  train: {len(train)} ({p_train} P/LP, {b_train} B/LB)")
    print(f"  test:  {len(test)} ({p_test} P/LP, {b_test} B/LB)  ← SEALED until Step 5")

    # 4. ProteinGym (download Zenodo bulk zip once, extract PTEN in-memory)
    print("\n=== Step 4: ProteinGym bulk zip ===")
    pg_zip = _ensure_pg_zip()
    dms_mat = fetch_proteingym("matreyek2021", seq, pg_zip)
    dms_mig = fetch_proteingym("mighell2018", seq, pg_zip)
    if pg_zip:
        pg_zip.close()

    # 5. Write outputs
    print("\n=== Writing golden set ===")

    # Sequence
    seq_out = {k: v for k, v in seq_info.items() if k != "sequence"}
    (GOLDEN_DIR / "pten_sequence.json").write_text(
        json.dumps(seq_out, indent=2), encoding="utf-8"
    )
    print(f"  wrote pten_sequence.json")

    write_csv(GOLDEN_DIR / "clinvar_pten_tier1.csv", combined, _CLINVAR_FIELDS)
    write_csv(GOLDEN_DIR / "clinvar_pten_train.csv", train, _CLINVAR_FIELDS)
    write_csv(GOLDEN_DIR / "clinvar_pten_test.csv", test, _CLINVAR_FIELDS)

    if dms_mat:
        write_csv(GOLDEN_DIR / "proteingym_matreyek2021.csv", dms_mat, _DMS_FIELDS)
    if dms_mig:
        write_csv(GOLDEN_DIR / "proteingym_mighell2018.csv", dms_mig, _DMS_FIELDS)

    # 6. Manifest
    manifest = {
        "assembled": ASSEMBLY_DATE,
        "split_seed": SPLIT_SEED,
        "test_frac": TEST_FRAC,
        "sealed_test_commitment": (
            "Test set must not be scored by ESMC until Step 5 (ADR 0004)"
        ),
        "uniprot": {
            "accession": seq_info["accession"],
            "length": seq_info["length"],
            "checksum_sha256": seq_info["checksum"],
        },
        "clinvar": {
            "source_url": CLINVAR_URL,
            "assembly": "GRCh38",
            "filters": {
                "gene": "PTEN",
                "type": "single nucleotide variant",
                "min_stars": 1,
                "exclude": ["conflicting", "VUS", "seq_mismatch"],
            },
            "counts_1star_plus": _count_stars(combined, 1),
            "counts_2star_plus": _count_stars(combined, 2),
            "train": {"total": len(train), "pathogenic": p_train, "benign": b_train},
            "test": {"total": len(test), "pathogenic": p_test, "benign": b_test},
        },
        "proteingym": {},
    }
    if dms_mat:
        scores = [float(r["dms_score"]) for r in dms_mat if r["dms_score"]]
        manifest["proteingym"]["matreyek2021"] = {
            "assay_id": "PTEN_HUMAN_Matreyek_2021",
            "measurement": "VAMP-seq protein abundance (primary)",
            "variants": len(dms_mat),
            "score_min": round(min(scores), 4) if scores else None,
            "score_max": round(max(scores), 4) if scores else None,
        }
    if dms_mig:
        scores = [float(r["dms_score"]) for r in dms_mig if r["dms_score"]]
        manifest["proteingym"]["mighell2018"] = {
            "assay_id": "PTEN_HUMAN_Mighell_2018",
            "measurement": "lipid-phosphatase activity (secondary)",
            "variants": len(dms_mig),
            "score_min": round(min(scores), 4) if scores else None,
            "score_max": round(max(scores), 4) if scores else None,
        }

    (GOLDEN_DIR / "manifest.json").write_text(
        json.dumps(manifest, indent=2), encoding="utf-8"
    )
    print("  wrote manifest.json")

    # 7. Summary
    print("\n" + "=" * 60)
    print("DONE — golden set summary")
    print(f"  UniProt P60484: {seq_info['length']} aa")
    c1 = manifest["clinvar"]["counts_1star_plus"]
    c2 = manifest["clinvar"]["counts_2star_plus"]
    print(f"  ClinVar ≥1★:  {c1['total']} total  ({c1['pathogenic']} P/LP, {c1['benign']} B/LB)")
    print(f"  ClinVar ≥2★:  {c2['total']} total  ({c2['pathogenic']} P/LP, {c2['benign']} B/LB)")
    print(f"  Train/test:   {len(train)} / {len(test)}")
    if dms_mat:
        print(f"  DMS Matreyek 2021: {len(dms_mat)} variants")
    if dms_mig:
        print(f"  DMS Mighell:  {len(dms_mig)} variants")
    print(f"\nSealed test set: golden/clinvar_pten_test.csv")
    print("  DO NOT score against ESMC until Step 5 (ADR 0004 §5).")


if __name__ == "__main__":
    main()
