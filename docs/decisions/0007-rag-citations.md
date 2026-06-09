# ADR 0007 — RAG stack for citation grounding

**Date:** 2026-06-04  
**Status:** Accepted  
**Relates to:** ADR 0004 (eval spec), ADR 0006 (LLM boundary)

---

## Context

Step 6 established the LLM interpretation layer. In the Step 6 harness dry-run,
all `cited_claims` entries had `pmid: null` — the model produced placeholder
citations because it had no literature context to draw from. ADR 0004 requires
citation precision ≥ 3.5 (Tier-2 LLM-as-judge) to pass Step 7.

We need a retrieval layer that:
1. Supplies real, relevant PubMed abstracts for each variant at inference time.
2. Keeps dependencies to zero (the project uses stdlib-only for non-LLM code).
3. Is fast and transparent enough for a ~200-paper corpus.

---

## Decision

### Corpus

- Source: NCBI Entrez eutils (`eutils.ncbi.nlm.nih.gov`) — no API key required
  for ≤3 requests/second.
- Two search terms:
  - `PTEN phosphatase missense variant pathogenic`
  - `PTEN Cowden syndrome pathogenic mutation`
- 100 results per term, de-duplicated by PMID → ~200 records.
- Stored as `data/rag/corpus.jsonl`: `{pmid, title, abstract, year}` per line.
- Cache-on-disk: re-runs read the JSONL without hitting NCBI.

### Retrieval

- **Algorithm:** BM25 (Okapi BM25, k1=1.5, b=0.75). Pure Python, ~60 lines,
  no external deps.
- **Index text:** title + abstract concatenated.
- **Query construction:** `PTEN {variant} position {pos} {domain} [hotspot pathogenic?]`
- **Top-k:** 5 papers per variant call.
- **Why not embeddings:** the corpus is small (~200 papers), BM25 is transparent
  and fast, and keyword overlap between queries and PTEN variant papers is high.
  If recall proves insufficient (citation precision < 3.5 on B/LB variants),
  upgrade path is sentence-transformers + cosine — noted but not implemented.

### Prompt injection

- `build_user_prompt()` accepts an optional `retrieved_context: list[dict]`
  parameter.
- When provided, a `## Retrieved literature` section is appended to the user
  prompt (title + first 200 chars of abstract + PMID + year per paper).
- The model is explicitly instructed to prefer PMIDs from this list when writing
  `cited_claims`, and to cite only PMIDs whose abstracts genuinely support the claim.

### Tier-2 LLM-as-judge

- Model: `claude-haiku-4-5-20251001` (same as harness — cost efficiency).
- One API call per variant, returning all three rubric scores in a single JSON.
- Rubric dimensions (from ADR 0004):
  - **score_faithfulness** (1–5): narrative direction and confidence band vs LLR
  - **citation_precision** (1–5): PMIDs real, relevant, accurately described
  - **confidence_calibration** (1–5): confidence band vs |LLR| magnitude + context
- Pass threshold: faithfulness ≥ 3.5 AND citation precision ≥ 3.5, averaged
  across the 8 harness variants.
- Null PMIDs clearly labelled as placeholders are not penalised below 3 on
  citation_precision — only hallucinated or irrelevant PMIDs score low.

---

## Consequences

**Positive:**
- Citation null-rate should drop substantially with RAG context.
- BM25 is interpretable: we can inspect which papers ranked highest per variant.
- Corpus is stable and versioned (JSONL cache); network calls are one-time.
- Zero new production dependencies.

**Risks / mitigations:**
- NCBI rate limit (3/s without API key): mitigated by 400ms sleep between calls.
- BM25 recall may be low for variants in underrepresented domains (C-tail, PBD):
  the judge's citation_precision score will surface this. Upgrade path exists.
- The judge model (Haiku) may itself make errors: acceptable at this prototype stage;
  production would use Sonnet with human spot-check.

---

## Review triggers

- If Tier-2 citation precision average < 3.0 after RAG, revisit search terms and
  consider extending corpus to gnomAD / ClinVar review articles.
- If B/LB citation precision is consistently low, revisit ADR 0002's open item on
  gnomAD common-variant proxies as supplementary evidence.
- If model weights become available locally, revisit embedding-based retrieval.
