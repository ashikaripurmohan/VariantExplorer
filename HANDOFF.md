# Variant Explorer — Project Handoff (resume at Step 10)

> Paste-and-go context for a fresh session. Open the new session in this folder and say:
> **"Read HANDOFF.md and let's execute Step 10."**

## What this is
A hobby/learning + portfolio project — **not commercial, not a clinical device, not serious research**.
"Variant Explorer" takes a protein + a single amino-acid change (e.g. `PTEN R130Q`) and returns: a
variant-effect score, the 3D structure with the residue highlighted, a plain-language **cited**
explanation, and a confidence read — with a **human approval gate** before anything is final.
Positioning: it is an **application layer on top of Biohub's ESM models, not a better model** — value
is interpretation + trust, not raw model power (think Dropbox-on-S3).

## Stack / models (decided & verified)
- Biohub ESM family, **MIT-licensed**, accessed via the hosted **Biohub API** (`biohub.ai`; token in
  `.env`; free tier **100 credits/day** — no payment needed for our scope).
- **Scoring:** ESMC 6B (`esmc-6b-2024-12`) via the `logits` endpoint (masked-marginal log-likelihood).
- **Structure:** ESM Atlas lookup; ESMFold2 fallback.
- **API only — we do NOT download model weights.**
- AUP reviewed & compliant. Guardrail: always frame our evals as *model-accuracy* benchmarking,
  never as probing Biohub's safety filters.

## Method (load-bearing)
- Evals lead, the doc follows; product breadth never exceeds what we can grade.
- **Tier 1** (no LLM): score-separation AUROC vs ClinVar/DMS labels — the wall.
- **Tier 2** (LLM-as-judge): explanation faithfulness, citation precision, parsing accuracy.
- Hard boundary: **LLM parses input & writes the cited read-out; deterministic code
  validates/assembles/gates; ESMC scores; structure is fetched, not invented.**
- Everything is logged to a behavior ledger for reproducibility.

## Decisions locked
- **Step 1 (done):** licensing + access + AUP recorded as dated ADRs with review triggers.
- **Step 2 (done):** wedge protein = **PTEN** (UniProt **P60484**, 403 aa, canonical isoform).
  - Tier-1 labels = ClinVar **missense** P/LP vs B/LB, filtered to review status ≥1★ (also report ≥2★).
  - Functional cross-check = ProteinGym PTEN DMS (Matreyek 2018 abundance primary, Mighell 2018 secondary).
  - **GFP** = demo/sanity protein only. Scope = **single missense substitutions only** (no
    indels/splice/nonsense). TP53-DBD parked for later.

## Repo (all files live in this folder)
`/Users/avinashshikaripurmohan/Claude/VariantExplorer/`
- `execution-plan.html` — living 9-step tracker (Steps / About / Changelog tabs). Saves status + notes
  to `plan.md` via the File System Access API (Chrome). Favicon 🦩.
- `architecture.html` — two tabs: **Code flow** (diagram) + **User journey** (plain language).
  Style intentionally mid-century-modern × Indian. Favicon 🐙.
- `plan.md` — the tracker's database (statuses + notes).
- `LICENSES.md` — licenses, attribution, AUP compliance read.
- `docs/decisions/0001-models-licensing-and-access.md`, `0002-wedge-protein-and-labels.md` — ADRs.
- `.env.example`, `.gitignore`, `THIRD_PARTY_LICENSES/` (with README).

## Conventions to keep
1. Living artifacts are **single data-driven HTML files** — all content in one object/array at the top,
   generic render below, version number + changelog; edits are cheap data changes.
2. **Always answer steps in two parts: the professional steps, then an "explain it like I'm 12"
   section** (this is in the global CLAUDE.md).
3. Every new HTML file gets a **unique emoji favicon**.
4. Work in PM-partner mode: recommend the frontier approach, push back on weak thinking, favor
   decisions over code-jumping.
5. **At the end of every step, update this file before closing the session.** Mark the completed
   step as DONE (with a concise summary of what was built and any key results), update the resume
   instruction at the top to the next step number, and write a full NEXT section for the incoming
   step — including prerequisite env vars, stack decisions locked, sequencing, and pointers to
   relevant ADRs. The goal: a cold session should be able to read this file and start executing
   immediately with no archaeology.

## Step 3 (DONE) — the model behavior ledger
Built as a stdlib-only Python package in `ledger/`:
- `ledger/schema.py` — record shape. Append-only JSONL, self-versioned (`LEDGER_SCHEMA_VERSION=1.0`).
  Two event kinds: `scored` (full provenance, `state=draft`) and `state_change` (the human gate —
  references the original `ledger_id`, never mutates it). All seven "written every run" provenance
  groups from `architecture.html` are dataclasses: model/checkpoint, sequence (with SHA-256 checksum),
  structure, corpus, generation (prompt/schema versions), result, timestamp. `ReviewState` lifecycle
  (draft→approved/rejected/superseded/error) with validated transitions. Missense-only variant parser
  (ADR 0002 scope). Per-line SHA-256 `record_hash` for tamper detection.
- `ledger/writer.py` — `LedgerWriter`: `stamp_scored(...)` builds+validates+appends a draft and
  returns the record; `change_state(id, to=...)` appends an approval/rejection; `read_all`,
  `current_state` (folds events), `verify` (re-hashes every line). Wild-type residue is checked
  against the supplied sequence — refuses to score a typo. fcntl line-locking on POSIX.
- `tests/test_ledger.py` — 11 unit tests, all green (`python3 -m unittest discover -s tests -v`).
- Run output goes to `data/` (gitignored); the schema/writer are versioned.

## Step 4 (DONE) — eval spec + golden set
- `docs/decisions/0004-eval-spec.md` — ADR locking two eval tiers: Tier 1 = AUROC on ClinVar
  binary labels; Tier 2 = LLM-as-judge rubrics (faithfulness, citation precision, parsing accuracy).
  Sealed test commitment dated 2026-06-03.
- `data_prep/assemble_golden.py` — reproducible assembly script (stdlib + certifi). Streams ClinVar
  via NCBI FTP, downloads ProteinGym via Zenodo zip, validates every variant against P60484, writes
  all output to `golden/`. Re-runs use `data/cache/` so network calls only happen once.
- `golden/` — six versioned files:
  - `pten_sequence.json` — P60484, 403 aa, SHA-256 = `2675a6cc946076d7…`
  - `clinvar_pten_tier1.csv` / `_train.csv` / `_test.csv` — 242 ClinVar variants (235 P/LP, 7 B/LB),
    stratified 80/20 split, seed=42. Test set SEALED — do not score against ESMC before Step 5.
  - `proteingym_matreyek2021.csv` — 5,083 DMS variants (VAMP-seq protein abundance)
  - `proteingym_mighell2018.csv` — 7,260 DMS variants (lipid-phosphatase activity)
  - `manifest.json` — counts, checksums, split params
- **Key finding:** ClinVar PTEN is 97% pathogenic (235:7 P/LP:B/LB). Binary AUROC on the test set
  (47 P/LP, 1 B/LB) is nearly meaningless. **ProteinGym DMS is the primary eval signal.** ADR 0004
  updated to reflect this. ADR 0002 open items resolved.
- **R130Q spot-check:** Matreyek +1.42 (protein stable), Mighell −2.04 (phosphatase dead) — the
  two assays are orthogonal and the biology is correct.

## Step 5 (DONE) — capability probe — raw ESMC
- `scoring/probe_esmc.py` — single-pass pseudo-log-likelihood (1 API credit). Loads PTEN from
  `data/cache/P60484.fasta` (SHA-256 verified). Scores all ClinVar (242) and ProteinGym
  (5,083 + 7,260) variants. Outputs to `data/step5/`.
- `scoring/metrics.py` — Spearman ρ, AUROC + bootstrap 95% CI, failure taxonomy (all stdlib).
- `docs/decisions/0005-capability-probe.md` — ADR with full findings.
- `step5-results.html` — living results page (favicon 🧬). Metric cards, histogram, scatter,
  R130Q spotlight, domain breakdown, percentile table.
- **Results:**
  - Spearman ρ (Matreyek, n=5,083): **0.396** · ρ (Mighell, n=7,260): **0.417**
  - AUROC train: **0.984** [0.951, 1.000] · AUROC test (sealed): **1.000** [1.000, 1.000]
  - Contamination flag resolved: test AUROC = 1.0 is a statistical artifact (47:1 imbalance,
    1 B/LB in test). ρ ≈ 0.4 with independent DMS confirms genuine biological knowledge.
  - Scoring method: single-pass pseudo-log-likelihood (approximation to masked marginal).
    True masked marginals = 403 calls (4+ days free tier); deferred to accuracy-improvement step.
  - P/LP mean LLR = −10.0 · B/LB mean = −3.5 · R130Q LLR = −11.89 (consistent with all R130 subs)
  - Domain: phosphatase core most constrained (mean −10.10) · C-tail least (−5.55)

## Step 6 (DONE) — LLM↔code boundary

- `llm/contracts.py` — `InputPayload` (11 fields, no ClinVar label) + `OutputPayload` (7 fields) + `OUTPUT_SCHEMA` JSON Schema.
- `llm/validator.py` — 6 deterministic checks (V1–V6): schema compliance, parse round-trip, sign consistency, confidence calibration, PMID format, claim coverage. LLR thresholds: strong-path < −8, strong-benign > −2, high-conf |LLR| ≥ 8.
- `llm/prompt_builder.py` — system + user prompt builders; domain context snippets; ClinVar label explicitly excluded.
- `llm/caller.py` — Anthropic SDK wrapper; `MissingKeyError` / `LLMCallError`; fence-stripping; returns `(OutputPayload, ValidationResult)`.
- `llm/run_harness.py` — 8-variant harness script (`python3 -m llm.run_harness`; `--dry-run` flag); writes `data/step6/harness_results.json`.
- `tests/test_step6_harness.py` — 44 unit tests (fixture-based), all passing (55 total across project).
- `docs/decisions/0006-llm-boundary.md` — ADR locking the boundary.
- `step6-boundary.html` — living results page (favicon 🔬). Harness / Validation checks / Output schema / ADR summary tabs.
- Updated `.env.example` with `ANTHROPIC_API_KEY`.

**To run the full LLM harness:** add `ANTHROPIC_API_KEY=...` to `.env`, then:
```
python3 -m llm.run_harness
```
Results write to `data/step6/harness_results.json`.

**8 harness variants (ClinVar train set):**

| Variant | LLR | Label | Stars | Coverage |
|---|---|---|---|---|
| H123D | −13.22 | P/LP | 3★ | Strong pathogenic, catalytic loop |
| R130Q | −11.89 | P/LP | 3★ | Spotlight, known hotspot |
| R130L | −12.56 | P/LP | 2★ | Same hotspot, corroborates R130Q |
| C211W | −5.20  | P/LP | 3★ | Moderate LLR, expert panel |
| D310G | −2.74  | P/LP | 2★ | Borderline, weak signal |
| A79T  | −1.54  | B/LB | 3★ | Benign near-zero |
| S229T | −0.41  | B/LB | 3★ | Least constrained |
| S360G | −7.12  | B/LB | 3★ | **Adversarial**: model-constrained but clinically benign |

## Step 7 (DONE) — RAG + citations

- `rag/__init__.py`, `rag/corpus.py` — NCBI Entrez fetcher (2 search terms × 100 results, de-duped
  ~200 papers). Cached to `data/rag/corpus.jsonl`; re-runs free. Record: `{pmid, title, abstract, year}`.
- `rag/retriever.py` — pure-Python BM25 (k1=1.5, b=0.75), ~80 lines, zero deps. Indexes title + abstract.
  Query = `PTEN {variant} position {pos} {domain}`. Returns top-5 per call.
- `rag/judge.py` — Tier-2 LLM-as-judge. One call per variant returning all 3 rubric scores as JSON.
  `PASS_THRESHOLD = 3.5`. `run_judge()` skips records without output.
- `rag/run_judge.py` — runner script: `python3 -m rag.run_judge` reads RAG harness results, runs judge,
  writes `data/step7/judge_scores.json`, prints aggregate verdict.
- `llm/prompt_builder.py` — extended `build_user_prompt()` with optional `retrieved_context: list[dict]`.
  When provided, appends `## Retrieved literature` block with PMID + abstract snippet per paper.
- `llm/caller.py` — `call_llm()` extended with `retrieved_context` parameter; threads through to prompt.
- `llm/run_harness.py` — added `--rag` flag; builds BM25 index, retrieves top-5 per variant, passes
  context to LLM; writes to `data/step7/harness_results_rag.json`. `--dry-run` still works.
- `tests/test_step7_rag.py` — 41 new tests (96 total, all passing). Tokeniser, BM25 index/retrieval,
  corpus JSONL cache, prompt RAG injection, judge prompt, mocked judge API calls.
- `docs/decisions/0007-rag-citations.md` — ADR locking RAG stack.
- `step7-rag.html` — living results page (favicon 📚). Tabs: RAG Harness / Judge Scores / Corpus / ADR.
  Status banners show "pending" until actual run results are pasted in.

**To run (requires ANTHROPIC_API_KEY in .env):**
```
# 1. Baseline (if not already done)
python3 -m llm.run_harness

# 2. RAG harness (fetches corpus on first run, then cached)
python3 -m llm.run_harness --rag

# 3. Tier-2 judge
python3 -m rag.run_judge
```
Results: `data/step7/harness_results_rag.json`, `data/step7/judge_scores.json`.

**Pass threshold (ADR 0004):** faithfulness ≥ 3.5 AND citation_precision ≥ 3.5 averaged across 8 variants.

## Step 8 (DONE) — PRD — thin front door

`PRD.md` at project root. Six sections: what this is, who it's for, the thin loop
(7-step sequence), what it is not, success criteria table (linked to ADR 0004 thresholds),
key document pointers. No new code. No duplication of existing docs.

## Step 9 (DONE) — Thin-loop MVP

**Built:** local Flask web UI (SSE streaming) — `python3 -m explorer.server` → `http://localhost:5000`

- `explorer/pipeline.py` — framework-agnostic orchestration. Yields 7 SSE events in order:
  parse → score → retrieve → interpret → validate → ledger → gate. Module-level caches for PTEN
  sequence, step5 score lookup, hotspot set, and BM25 index.
- `explorer/server.py` — Flask app. `GET /` serves UI; `POST /run` streams events;
  `POST /gate` records approve/reject.
- `explorer/templates/index.html` — Ivory design system UI. Two-column layout. Pipeline progress
  rows light up on each SSE event. Interpretation card, cited claims, human gate buttons, ledger
  confirmation. Favicon 🧭.
- `tests/test_step9_pipeline.py` — 25 new tests (119 total, all passing). Happy path, parse errors,
  score lookup miss (torch blocked), validation-fail passthrough, ledger state transitions.
- `docs/decisions/0008-thin-loop-mvp.md` — ADR locking local web delivery, SSE pattern,
  gate → ledger flow, model choice (claude-sonnet-4-6).
- `step9-mvp.html` — static results page (favicon 🖥️). Sample trace, eval summary, how-to-run.
- `requirements.txt` — `flask>=3.0`, `anthropic>=0.40`.

**Key decisions:**
- Scoring: lookup from pre-computed `data/step5/` CSVs first; live ESMC fallback if not found.
  Covers all ~12k ProteinGym + ClinVar variants, which is nearly all possible PTEN missense.
- Model: `PROD_MODEL = claude-sonnet-4-6` (harness used Haiku; product uses Sonnet for quality).
- `GenerationProvenance.explainer_model` (not `model`) — verified against schema.

**Prerequisite satisfied (2026-06-04):** `ANTHROPIC_API_KEY` is now set in `.env`.
$5 of Anthropic credits purchased — sufficient for the entire project (estimated ~$0.02 total).

## NEXT — Step 10: Real runs + eval close-out

### What Step 10 should do

With the MVP wired, tested, and the API key now live, this step closes out the eval loop:
run the actual LLM calls (Steps 6 + 7) for real, score the Tier-2 judge, update the living
result pages with real numbers, and do one live end-to-end run through `http://localhost:5000`
to confirm the full pipeline works.

### Prerequisites — all satisfied

- `ANTHROPIC_API_KEY` — **SET** in `.env` (verified 2026-06-04, $5 credits purchased)
- `BIOHUB_API_TOKEN` — already in `.env` from Step 5
- Flask installed: `flask 2.3.3`
- anthropic SDK: install if not already (`pip install anthropic`)

### Execution sequence

**Run immediately at session start — no further setup needed:**

```bash
# Step 6 baseline (no RAG) — ~8 API calls, ~$0.01
python3 -m llm.run_harness

# Step 7 RAG harness (fetches PubMed corpus on first run, ~30 sec; then ~8 calls)
python3 -m llm.run_harness --rag

# Step 7 Tier-2 judge (~8 calls)
python3 -m rag.run_judge
```

**Check judge results:**
```bash
python3 -c "
import json
d = json.load(open('data/step7/judge_scores.json'))
print('overall_pass:', d.get('overall_pass'))
print('faithfulness:', d.get('faithfulness_mean'))
print('citation_precision:', d.get('citation_precision_mean'))
"
```
**If `overall_pass` is `false`:** check which dimension failed. Citation precision below 3.5
on B/LB variants means the RAG corpus may be too pathogenic-biased (ADR 0007 open item).

**Live end-to-end run:**
```bash
python3 -m explorer.server
# Open http://localhost:5000, type R130Q, approve the result
```
Confirm the full 7-step pipeline completes and a record appears in `data/ledger/behavior-ledger.jsonl`.

### What to build in Step 10

1. **Update `step6-boundary.html` and `step7-rag.html`** with real (non-dry-run) results.
   Both have "pending" status banners that expect results to be pasted in.

2. **Update `step9-mvp.html`** — replace Tier-2 judge `pending` row with actual score.

3. **ADR 0009 (optional)** — if Step 7 judge reveals a systematic issue (e.g. low citation
   precision on benign variants), document the finding and any corpus fix as a dated ADR.

4. **Capture a real trace** from the live web UI run and replace the hardcoded sample in
   `step9-mvp.html`.

### Open items carried forward

- gnomAD benign proxies still parked (ADR 0002/0004). Revisit if B/LB citation precision
  is consistently below threshold after real runs.
- True masked marginals for ESMC (403 calls per variant) deferred to a future accuracy step
  (ADR 0005). Not needed for Step 10.
