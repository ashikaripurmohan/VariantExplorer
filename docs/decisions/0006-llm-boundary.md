# ADR 0006 — Step 6: LLM↔code boundary

- **Status:** Accepted
- **Date:** 2026-06-03
- **Owner:** Avinash
- **Relates to:** ADR 0001 (models/licensing), ADR 0004 (eval spec), ADR 0005 (capability probe).
  Feeds Step 7 (RAG + citations) and Step 8 (structure highlight).
- **Review triggers:** revisit if (1) the Anthropic model used for interpretation is retired
  or a significantly better model ships; (2) a validator check turns out to be too strict or
  too permissive based on real harness results; (3) the output schema needs a new field
  (bump schema version and migrate existing harness fixtures).

---

## Context

Step 5 confirmed that ESMC LLR has genuine biological signal (Spearman ρ ≈ 0.4 on two
independent DMS assays). The value of Variant Explorer is the *interpretation layer* on top
of this signal — plain-language, cited, with a confidence read — not the raw score itself.

Before building the interpretation layer, the exact interface between deterministic code
and the LLM must be locked. Without a defined boundary:
- The LLM can receive inconsistent inputs across runs (reproducibility breaks).
- There is no way to deterministically gate a hallucinated or inconsistent output.
- Tier-2 eval rubrics (ADR 0004) cannot be applied because there is no schema to measure.

This ADR locks the boundary. Everything on the left side of it is deterministic and
reproducible without any model call. Everything on the right side is the LLM's job.

---

## Decisions

### 1. Input contract (deterministic code → LLM)

The LLM receives an `InputPayload` (defined in `llm/contracts.py`) containing exactly:

| Field | Source | Notes |
|---|---|---|
| `protein` | static | "PTEN" |
| `uniprot` | static | "P60484" |
| `variant` | user input | "R130Q" compact notation |
| `wt_aa`, `position`, `mut_aa` | parsed from `variant` | ledger parser (Step 3) |
| `esmc_llr` | ESMC scoring (Step 5) | single-pass pseudo-LLR |
| `llr_percentile` | computed | percentile among all scored PTEN variants |
| `sequence_context` | FASTA (Step 4) | 21-residue window centred on position; wt upper-case |
| `domain` | `classify_domain(position)` | four domains + catalytic-loop subregion |
| `known_hotspot` | ClinVar train set | True if ≥2 P/LP submissions at this position |

**Explicitly excluded from input:** ClinVar pathogenicity label. The LLM must reason from
biology, not recall the answer.

### 2. Output contract (LLM → deterministic validation)

The LLM must return a JSON object matching `OUTPUT_SCHEMA` (defined in `llm/contracts.py`):

| Field | Type | Constraint |
|---|---|---|
| `parsed_variant` | object | `{wt_aa, position, mut_aa}` — checked round-trip (V2) |
| `narrative_direction` | enum | `"pathogenic"` \| `"benign"` \| `"uncertain"` |
| `confidence_band` | enum | `"high"` \| `"moderate"` \| `"low"` |
| `interpretation` | string | 50–600 characters |
| `mechanistic_claim` | string | ≥20 characters; one falsifiable biological mechanism |
| `cited_claims` | array | 1–3 items; each has `claim`, optional `pmid`, `citation_text` |
| `model_note` | string \| null | optional caveat |

### 3. Deterministic validation layer (six checks)

All six checks run in code (`llm/validator.py`) before any output reaches the human gate.
The checks are strict: a single failure marks the record `validation_fail` and surfaces the
reason to the operator.

| Check | ID | Rule |
|---|---|---|
| Schema compliance | V1 | Required fields present; enum values valid; interpretation 50–600 chars |
| Parse round-trip | V2 | `parsed_variant` matches `wt_aa`, `position`, `mut_aa` from input — 100% pass or hard fail |
| Sign consistency | V3 | LLR < −8 → direction ≠ "benign"; LLR > −2 → direction ≠ "pathogenic" |
| Confidence calibration | V4 | "high" confidence requires \|LLR\| ≥ 8 |
| Citation format | V5 | `pmid` if non-null must match `^\d+$` (digits only) |
| Claim coverage | V6 | `mechanistic_claim` ≥ 20 chars; ≥1 `cited_claim` |

**V2 (parse round-trip) is the hard gate** — a wrong parse is grounds for rejecting the
entire response (Tier-2 rubric, ADR 0004). V3 is the sign-consistency gate that prevents
a "the model missed a benign variant" scenario from silently reaching the user.

### 4. LLR thresholds (V3/V4)

```
LLR_STRONG_PATH_THRESHOLD  = −8.0   (LLR below this: cannot say "benign")
LLR_STRONG_BENIGN_THRESHOLD = −2.0  (LLR above this: cannot say "pathogenic")
LLR_HIGH_CONF_THRESHOLD    =  8.0   (|LLR| < this: cannot claim "high" confidence)
```

Rationale: these are chosen from the Step 5 P/LP vs B/LB LLR distributions.
P/LP mean = −10.0, B/LB mean = −3.5. The ambiguous zone [−8, −2] covers the
overlap between the two populations. Any direction is permitted there; the LLM
is expected to return `"uncertain"` or moderate confidence.

### 5. Model choice

| Context | Model |
|---|---|
| Step 6 harness (8 variants) | `claude-haiku-4-5-20251001` |
| Production (Step 7+) | `claude-sonnet-4-6` |

Haiku is used for the harness to minimise cost during development. If harness failures
appear, switch to Sonnet before concluding the boundary definition is broken.

### 6. Test harness — 8 representative variants

Selected from ClinVar train set (Step 4). Coverage:

| Variant | LLR | Label | Stars | Rationale |
|---|---|---|---|---|
| H123D | −13.22 | P/LP | 3★ | Strong pathogenic, catalytic loop, expert panel |
| R130Q | −11.89 | P/LP | 3★ | Spotlight variant (Step 5), known hotspot |
| R130L | −12.56 | P/LP | 2★ | Same hotspot — corroborates R130Q |
| C211W | −5.20  | P/LP | 3★ | Moderate LLR, expert panel confirmed |
| D310G | −2.74  | P/LP | 2★ | Borderline — model signal weak |
| A79T  | −1.54  | B/LB | 3★ | Benign, LLR near 0 |
| S229T | −0.41  | B/LB | 3★ | Near-zero LLR, least constrained |
| S360G | −7.12  | B/LB | 3★ | **Adversarial**: model-constrained but clinically benign |

S360G is the hardest case: LLR −7.12 is in the ambiguous zone (V3 allows any direction),
but the known label is benign. The LLM should ideally return `"uncertain"` or `"benign"`;
"pathogenic" would be factually inconsistent with the expert panel label (though not a
validator hard-fail, since V3 only hard-blocks outside the [−8, −2] range).

### 7. Tier-2 rubrics — assessment starting here

ADR 0004 defined four Tier-2 rubrics. With the boundary defined, the rubrics are evaluated
as follows:

| Rubric | Assessment from Step 6 |
|---|---|
| Parsing accuracy | Fully deterministic (V2) — 100% pass required |
| Score faithfulness | V3 provides a hard gate; Tier-2 judge adds continuous 1–5 score in Step 7 |
| Citation precision | V5 checks format; content quality judged by LLM-as-judge in Step 7 |
| Confidence calibration | V4 provides a hard gate; continuous assessment in Step 7 |

**Open item (ADR 0002/0004):** gnomAD common-variant proxies as benign controls. Adding
these before the full Tier-2 eval pass would widen the benign class and stress-test V3/V4.
Deferred to Step 7.

---

## Consequences

### What this enables
- Step 7 (RAG + citations) has a well-defined slot: replace placeholder `pmid=null` values
  with real PMIDs from a semantic retrieval step. The validator already checks format; Step 7
  adds a content-quality judge.
- The ledger (Step 3) can record the full `InputPayload` and `OutputPayload` alongside the
  ESMC score, providing the complete provenance chain required by ADR 0001.
- Tier-2 rubric evaluation is now concrete and automatable.

### Known limitations
- The validator checks are intentionally coarse (hard thresholds). False failures are possible
  at LLRs near the threshold boundaries. The design intent is that false failures are preferable
  to false passes (the human gate is downstream).
- `"high"` confidence is blocked when |LLR| < 8 even if the structural rationale is compelling.
  This is by design — the LLR is the only quantitative signal we trust at this stage.
- Citations in Step 6 are unverified (no RAG). The `model_note` field is available to surface
  this caveat to the user; the prompt instructs the model to use it.

### Files created
- `llm/__init__.py`, `llm/contracts.py`, `llm/validator.py`, `llm/prompt_builder.py`,
  `llm/caller.py`, `llm/run_harness.py`
- `tests/test_step6_harness.py` — 44 unit tests (fixture-based), all passing
- `step6-boundary.html` — living results page
