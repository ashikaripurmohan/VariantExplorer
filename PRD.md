# Variant Explorer — Product Requirements Document

**Version:** 1.0  
**Date:** 2026-06-04  
**Status:** Active — feeds Step 9 (thin-loop MVP)

---

## What this is

Variant Explorer is an application layer on top of Biohub's ESM protein language models.
It takes a single missense substitution (e.g. `PTEN R130Q`) and returns a scored,
cited, plain-language interpretation — with a human approval gate before anything is
considered final.

The value is interpretation and trust, not a better model. ESMC produces a number;
this product explains what that number means, grounds it in published literature, and
requires a human to sign off. Think Dropbox-on-S3: the storage (ESMC) is not the product.

Scope: single missense substitutions on PTEN (UniProt P60484, 403 aa). One canonical
isoform. No indels, splice variants, or nonsense mutations. No other proteins until the
PTEN loop is closed and graded.

---

## Who it's for

Researchers and structural biologists who want a fast, grounded first-read on a PTEN
missense variant — not a clinical diagnosis. The output is a draft interpretation
awaiting human approval, not a report to be acted on directly.

This is a hobby/portfolio project. It is not a clinical decision-support tool, not a
CE-marked device, and not a substitute for expert review.

---

## The thin loop

Every variant runs through this sequence, in this order, with no shortcuts:

```
1. Parse & validate      variant string → wt_aa / position / mut_aa (deterministic)
2. Score                 ESMC pseudo-LLR via Biohub API (single credit)
3. Retrieve              BM25 top-5 from PubMed corpus (~200 PTEN papers)
4. Interpret             Claude (LLM) writes cited plain-language read-out
5. Validate              6 deterministic checks on LLM output (V1–V6)
6. Gate                  Human sees result → approve / reject / edit
7. Log                   Ledger record written with full provenance
```

Steps 1, 5, and 7 are pure deterministic code. Steps 2 and 3 call external services.
Steps 4 and 6 involve models/humans. This boundary is locked in ADR 0006.

---

## What this is not

- **Not a clinical device.** Output is a research draft, not a diagnostic result.
- **Not a better model.** ESMC is Biohub's. We add interpretation, not new biology.
- **Not a research paper.** The evals tell us whether the interpretation layer is
  working; they do not constitute publishable findings.
- **Not a general-purpose variant classifier.** Scope is PTEN missense only.
- **Not a fine-tuning project.** We use the ESMC API only — no weight downloads,
  no gradient steps.

---

## Success criteria

These are locked. See the linked documents for full specification.

| Tier | Metric | Threshold | Source |
|---|---|---|---|
| 1 — model signal | Spearman ρ (LLR vs DMS) | > 0 (positive correlation) | ADR 0004, Step 5 results |
| 1 — model signal | AUROC (LLR vs ClinVar ≥1★) | > 0.60 | ADR 0004 |
| 2 — interpretation | Score faithfulness (LLM-judge, 1–5) | ≥ 3.5 avg | ADR 0004 |
| 2 — interpretation | Citation precision (LLM-judge, 1–5) | ≥ 3.5 avg | ADR 0004 |
| 2 — parsing | Variant round-trip accuracy | 100% (hard fail) | ADR 0006, V2 check |

Tier-1 results are in `data/step5/metrics.json`. Tier-2 results will be in
`data/step7/judge_scores.json` after Step 7 LLM runs complete.

---

## Key documents (source of truth — this file points, it does not duplicate)

| Document | What it defines |
|---|---|
| `docs/decisions/0004-eval-spec.md` | Tier-1 and Tier-2 eval spec; pass thresholds; label sources |
| `docs/decisions/0006-llm-boundary.md` | Hard boundary between LLM and deterministic code |
| `docs/decisions/0007-rag-citations.md` | RAG stack: corpus, BM25, prompt injection, judge |
| `llm/contracts.py` | `InputPayload` and `OutputPayload` — the data contract |
| `golden/manifest.json` | Golden set: 242 ClinVar variants, 5083 + 7260 DMS variants, split params |
| `ledger/schema.py` | Provenance log record shape; 7 required groups; review state lifecycle |
| `architecture.html` | Code flow diagram and user journey (two tabs) |
| `LICENSES.md` | ESMC license, Biohub AUP compliance, third-party attributions |

---

## Constraints

- **API budget:** Biohub free tier is 100 credits/day. One ESMC score = 1 credit.
  Step 9 MVP scores on demand; no batch jobs without credit check.
- **No weight downloads.** API only. Confirmed in ADR 0001.
- **No ClinVar label at inference time.** The LLM must reason from biology.
  Label is used only in evals, never passed to the model.
- **Ledger is append-only.** No mutation of existing records. State changes are
  separate events that reference the original ledger ID.
- **Test set is sealed.** `golden/clinvar_pten_test.csv` is not used for any
  threshold tuning or distribution inspection. Final numbers only.
