# ADR 0004 — Evaluation spec

- **Status:** Accepted (Step 4)
- **Date:** 2026-06-03
- **Owner:** Avinash
- **Relates to:** ADR 0001 (models/licensing), ADR 0002 (wedge protein), ADR 0003 (TBD).
  Feeds Step 5 (capability probe) and Step 6 (LLM↔code boundary).
- **Review triggers:** revisit if (1) AUROC on the sealed test set is suspiciously perfect
  (contamination concern — see ADR 0002), (2) label counts at ≥2★ are too sparse for a
  meaningful split, or (3) the ProteinGym DMS assay identifiers change after a ProteinGym
  release update.

---

## Context

The evals are the load-bearing wall for this project. Before any model call goes out,
we need a concrete answer key and a named metric. Step 4 defines both. Two tiers:

- **Tier 1 (no LLM):** score-separation — do ESMC masked-marginal log-likelihood ratios
  separate clinically-labelled pathogenic from benign variants? This is the primary number
  every future change is measured against. A single-number metric (AUROC) makes it
  hard to fool ourselves.
- **Tier 2 (LLM-as-judge):** explanation quality — is the cited read-out faithful to the
  score, are the citations real, does the parser round-trip correctly? This is assessed
  in Step 5+ after the LLM layer exists.

The contamination risk is real (PTEN is well-studied, ESMC may have "seen" it). Mitigations
are documented under Consequences below.

---

## Decision

### 1. Tier-1 metric: AUROC

- **Signal:** ESMC masked-marginal log-likelihood ratio (LLR) for the variant position:
  `LLR = log P(mut | context) − log P(wt | context)`. Higher LLR → model considers the
  substitution less surprising → used as a "benign" signal.
- **Labels:** ClinVar missense P/LP = 1 (pathogenic), B/LB = 0 (benign).
- **Metric:** area under the ROC curve (AUROC). 0.5 = chance, 1.0 = perfect separation.
  Report as a single number; include 95% CI via bootstrap (n=1000, seed=42).
- **Threshold to proceed to Step 5:** AUROC > 0.60 on the train set (signal clearly
  above chance). Step 5 runs the sealed test set — that number is final.
- **DMS cross-check (continuous):** Spearman ρ between LLR and ProteinGym DMS score
  (Matreyek 2018 primary, Mighell 2018 secondary). A strong ρ provides evidence that the
  signal reflects real biology rather than memorised ClinVar labels.

### 2. Tier-2 rubrics (assessed in Step 5+)

| Criterion | Scale | Method |
|---|---|---|
| **Parsing accuracy** | Binary (pass/fail) | Does the LLM correctly round-trip `wt-pos-mut`? Checked deterministically in code. |
| **Score faithfulness** | 1–5 | Does the narrative direction match the LLR sign and magnitude? LLM-as-judge (Claude). |
| **Citation precision** | 1–5 | Are cited papers real and relevant to this variant? LLM-as-judge. |
| **Confidence calibration** | 1–5 | Is the stated confidence band consistent with the model's AUROC? LLM-as-judge. |

Pass threshold for Tier 2: score faithfulness ≥ 3.5 and citation precision ≥ 3.5 (both
averaged across the rated subset). Parsing accuracy must be 100% — a wrong parse is a
hard failure.

### 3. Label sources and filtering rules

**ClinVar (Tier-1 labels):**
- Gene: `PTEN`, assembly: GRCh38.
- Variant type: single nucleotide variant (SNV).
- Protein change: missense (parsed from HGVS `p.Xxx123Yyy`; stop codons excluded).
- Clinical significance: map `Pathogenic / Likely pathogenic → 1`,
  `Benign / Likely benign → 0`. Exclude VUS, conflicting interpretations, and mixed
  P+B entries.
- Review status: include only **≥ 1-star** entries. Also report the **≥ 2-star** subset
  as the higher-confidence cut in all summary statistics; do not exclude it — it is a
  strict subset of ≥1★.
- Exclude conflicting-classification entries (review status
  "criteria provided, conflicting classifications") even if ≥1★.

**ProteinGym (DMS cross-check):**
- Primary: Matreyek et al. 2018 (VAMP-seq protein abundance),
  assay ID `PTEN_HUMAN_Matreyek_2018_1`.
- Secondary: Mighell et al. 2018 (lipid-phosphatase activity),
  assay ID `PTEN_HUMAN_Mighell_2018_1`.
- Position alignment: confirmed against UniProt P60484 canonical sequence (403 aa).
  Any DMS row whose `wt` residue does not match P60484 at that position is flagged and
  excluded from cross-check analysis.

### 4. Sequence alignment check

Before finalising the golden set:
1. Fetch UniProt P60484 canonical FASTA; record length and SHA-256 checksum.
2. For each ClinVar variant's `wt_aa` and `position`, confirm the residue in P60484.
   Variants that fail this check are dropped with a reason code `seq_mismatch`.
3. For each DMS row, confirm the `wt` residue and position against P60484.
   Misaligned rows are flagged `dms_seq_mismatch` and excluded from analysis.

### 5. Train / test split

- **Split:** 80% train, 20% sealed test (stratified by label: same P/LP:B/LB ratio in both).
- **Seed:** 42 (fixed, recorded in manifest.json).
- **Sealed test commitment:** The test set is written to `golden/clinvar_pten_test.csv`
  at assembly time and is not scored against ESMC until Step 5 (capability probe).
  No ESMC calls, no score distribution inspection, no threshold tuning on the test set
  before that point. This commitment is recorded here as a dated ADR.
- **Sealed date:** 2026-06-03 (this document).
- **Train purpose:** understanding the score distribution (e.g., percentile placement),
  not training ESMC (we don't fine-tune).

### 6. Golden set files

All files live in `golden/` (versioned in git, separate from `data/` run output):

| File | Description |
|---|---|
| `pten_sequence.json` | UniProt P60484 canonical sequence + length + SHA-256 |
| `clinvar_pten_tier1.csv` | All filtered ClinVar variants (train + test combined) |
| `clinvar_pten_train.csv` | 80% train split |
| `clinvar_pten_test.csv` | 20% sealed test split |
| `proteingym_matreyek2018.csv` | ProteinGym Matreyek 2018 VAMP-seq |
| `proteingym_mighell2018.csv` | ProteinGym Mighell 2018 phosphatase |
| `manifest.json` | Counts, checksums, split params, assembly timestamp |

---

## Consequences

- **Positive:** explicit metrics and a fixed answer key mean every capability change in
  Steps 5–9 is objectively comparable. The sealed test prevents over-fitting on the test
  labels during development.
- **Contamination risk (PTEN is well-studied):** ESMC pre-training data almost certainly
  includes PTEN sequences and possibly curated variant data. Mitigations:
  (a) the DMS cross-check is a continuous, harder-to-memorise signal;
  (b) the sealed test split is created and fixed before any ESMC calls;
  (c) suspiciously high AUROC (> 0.90) on the sealed test will be flagged and scrutinised
  in the Step 5 write-up before proceeding.
- **Class imbalance:** PTEN has more P/LP than B/LB entries in ClinVar (tumor suppressor
  with many damaging variants). AUROC is robust to class imbalance; we still report raw
  counts to keep the picture honest.
- **Scope discipline:** Tier-2 rubrics are defined here but not evaluated until Step 5.
  The LLM layer doesn't exist yet — evaluating it now would be premature.

---

## Open items

- [x] Confirm final ClinVar counts (≥1★, ≥2★) and class ratio — see addendum below.
- [x] Verify ProteinGym DMS position alignment to P60484 — hotspots R130, H123, C124,
  G129, K267 all confirmed correct. Zero seq_mismatch rows across 5083 + 7260 variants.
- [ ] Decide bootstrap CI implementation for AUROC in Step 5 (scipy.stats or stdlib only).
- [ ] Consider supplementing the B/LB set with gnomAD common-variant proxies (AF > 0.1%)
  to address the severe class imbalance (see addendum).

---

## Addendum — 2026-06-03 (post-assembly)

Results from running `data_prep/assemble_golden.py` against ClinVar + ProteinGym:

### UniProt P60484
- Length: 403 aa. SHA-256: `2675a6cc946076d7…` (full hash in `golden/manifest.json`).
- All five known hotspot positions confirmed: R130, H123, C124, G129, K267 ✓.

### ClinVar counts (GRCh38, SNV, missense, no conflicting)

| Subset | Total | P/LP | B/LB |
|---|---|---|---|
| ≥1★ | 242 | 235 (97%) | 7 (3%) |
| ≥2★ | 167 | 161 (96%) | 6 (4%) |
| train (≥1★) | 194 | 188 | 6 |
| **test — SEALED** | **48** | **47** | **1** |

**Class imbalance is severe** (97:3). PTEN is a highly penetrant tumor suppressor:
benign variants are biologically rare, and even rarer to reach ClinVar. The test set has
only **1 B/LB variant**, which makes the binary AUROC metric nearly useless on its own.

Consequence: **the ProteinGym DMS cross-check is the primary evaluation signal**
(continuous, ~5k–7k variants, no class imbalance). The ClinVar binary AUROC is a
secondary check — interesting but has wide confidence intervals. Opening an item to
consider gnomAD common variants as additional benign controls before Step 5.

### ProteinGym DMS assays

| Assay | ProteinGym ID | Measurement | Variants | Score range |
|---|---|---|---|---|
| Primary | `PTEN_HUMAN_Matreyek_2021` | VAMP-seq protein abundance | 5,083 | [−0.28, 1.67] |
| Secondary | `PTEN_HUMAN_Mighell_2018` | Lipid-phosphatase activity | 7,260 | [−5.76, 2.82] |

Note: The two assays are intentionally orthogonal. R130Q illustrates this: Matreyek score
= +1.42 (protein folds and is stable), Mighell score = −2.04 (phosphatase activity
abolished). ESMC's surprise-score for R130Q will reveal whether it tracks abundance,
activity, or some mixture — one of the key questions Step 5 will answer.

> ADR 0002 open items resolved: (1) ClinVar counts recorded; (2) ProteinGym isoform
> alignment confirmed; (3) P60484 sequence confirmed as ESMC's input (same sequence used
> in ProteinGym reference file with zero DMS position mismatches).
