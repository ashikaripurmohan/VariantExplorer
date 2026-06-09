# ADR 0008 — Thin-loop MVP: local web UI with SSE streaming

**Date:** 2026-06-04  
**Status:** Accepted  
**Review trigger:** After first real user session — if latency > 30 s end-to-end or SSE drops events in practice.

---

## Context

Steps 1–7 produced a scorer (ESMC), a RAG retriever (BM25 / PubMed), an LLM interpretation layer (ADR 0006), and a behavior ledger (ADR 0003). The remaining gap is a delivery surface: something a human can actually use to run and review a variant end-to-end without writing Python.

ADR 0006 locked the architecture as *application layer on top of Biohub's ESM models* — value comes from interpretation + trust, not raw model power. The delivery surface must make the trust signal visible: the human approval gate and the ledger record are first-class UI elements, not implementation details.

---

## Decision: local web UI, Flask + SSE, no JS framework

### Delivery: local Flask app instead of terminal CLI

A terminal CLI was the simplest alternative. It was rejected because:

- **Observability.** A CLI prints step results serially. The SSE stream gives the UI the *running* → *done* transition for each step, so the user sees the spinner during the LLM call (typically 2–8 s) rather than a frozen terminal.
- **Gate UX.** The human approval gate is a first-class design requirement (ADR 0001 §trust). A button + ledger confirmation row communicates finality more clearly than `y/n` prompts.
- **Portfolio signal.** This is a demo/learning project. A web UI is more communicable than a CLI.

No deployment is planned. `python3 -m explorer.server` on localhost is the entire operations model.

### Streaming: Server-Sent Events instead of WebSocket

Each pipeline run is one-way server→client for its lifetime: the server streams events, the client reads and renders them, then the client posts a single gate action at the end. There is no bidirectional real-time channel needed during a run.

SSE is the native HTTP mechanism for this pattern:
- `text/event-stream` with `data: <json>\n\n` lines
- Vanilla JS `fetch` + `ReadableStream` (not `EventSource`, which requires GET)
- No library, no protocol upgrade, no heartbeat management
- Works through nginx without additional config

WebSocket was rejected as over-engineered for one-way flow.

### No JS framework

The entire UI is ~300 lines of vanilla JS. EventSource/fetch, DOM manipulation, and a state machine per step row are all the frontend needs. Adding React/Vue/Svelte would have required a build step, a `node_modules` tree, and a dev server — none of which add value to a single-page local demo.

---

## Pipeline event schema

Each SSE message carries one JSON object:

```json
{"step": "<step_name>", "status": "<running|done|error|ready>", "payload": {...}}
```

Steps in order:

| # | Step | Done payload |
|---|------|-------------|
| 1 | `parse` | `{variant, wt_aa, position, mut_aa, domain, sequence_context}` |
| 2 | `score` | `{esmc_llr, llr_percentile, source}` |
| 3 | `retrieve` | `{count, papers: [{pmid, title, score}]}` |
| 4 | `interpret` | `{narrative_direction, confidence_band, interpretation, mechanistic_claim, cited_claims, model_note}` |
| 5 | `validate` | `{passed, summary, failures: [{check_id, message}]}` |
| 6 | `ledger` | `{ledger_id}` |
| 7 | `gate` | `{ledger_id, validation_passed}` (status = `ready`) |

A terminal `{"step":"done","status":"done","payload":{}}` event signals stream end.

---

## Scoring lookup

The pipeline first looks up the variant in the pre-computed `data/step5/` CSVs (~12 k PTEN missense variants scored in Step 5). If not found, it attempts a live ESMC call via the Biohub API (requires `torch` + `esm` SDK + `BIOHUB_API_TOKEN`). If ESMC is unavailable, it returns a `score/error` event with instructions to run `probe_esmc.py`.

The pre-computed lookup covers all ClinVar PTEN variants (242) and all ProteinGym DMS variants (12 343). Unknown variants at inference time are rare for PTEN (403 aa × 19 subs = 7 657 possible missense, most covered by DMS).

---

## Gate → ledger provenance flow

1. Pipeline calls `LedgerWriter.stamp_scored()` after validation, writing a `state = "draft"` record.
2. The `gate_ready` event carries the `ledger_id` to the frontend.
3. User clicks Approve or Reject → `POST /gate {ledger_id, action}` → `LedgerWriter.change_state()` appends a `state_change` event.
4. The ledger is append-only; no record is mutated in place.

This satisfies the reproducibility requirement in ADR 0001: every approved or rejected variant has an immutable audit trail from input → score → LLM output → human decision.

---

## LLM model choice

`PROD_MODEL = "claude-sonnet-4-6"` (defined in `llm/caller.py`). The harness used Haiku for cost; the product uses Sonnet for quality. One inference call per pipeline run at ~1,500 tokens ≈ $0.005.

---

## Alternatives considered

| Option | Rejected because |
|---|---|
| Terminal CLI | No spinner during LLM wait; gate UX is poor; harder to demo |
| Streamlit | Adds a framework dep; its re-run model fights SSE-style progressive disclosure |
| Gradio | Similar to Streamlit; opinionated layout conflicts with Ivory design system |
| FastAPI + React | Correct for a real product; overkill for a single-page local demo |

---

## Consequences

- Flask dev server (`debug=True`) is fine for local use. Do not expose publicly without disabling debug mode and adding auth.
- The pipeline is synchronous in the SSE generator. A slow LLM call blocks the Flask worker for that request — acceptable for single-user local use, not for production.
- If ANTHROPIC_API_KEY is not in `.env` or the environment, the `interpret` step will emit an error event; all prior steps complete normally.
