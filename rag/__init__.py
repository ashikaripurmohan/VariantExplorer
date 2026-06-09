"""RAG layer for Variant Explorer (Step 7 — ADR 0007).

Packages:
  corpus    — fetch and cache PubMed abstracts via NCBI Entrez
  retriever — BM25 index over the cached corpus
  judge     — Tier-2 LLM-as-judge rubric runner
"""
