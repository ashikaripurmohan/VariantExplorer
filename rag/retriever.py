"""BM25 retrieval index over the PTEN literature corpus (ADR 0007).

Pure-Python, no external dependencies.  Indexes title + abstract text.
Designed for a ~200-paper corpus — no persistence layer needed.

Usage:
    from rag.retriever import build_index, retrieve

    index = build_index(records)          # records = list[{pmid, title, abstract, year}]
    hits  = retrieve(index, query, k=5)   # returns list[{pmid, title, abstract, year, score}]
"""

from __future__ import annotations

import math
import re
from collections import Counter
from dataclasses import dataclass
from typing import List


# ── Tokeniser ────────────────────────────────────────────────────────────────

_TOKEN_RE = re.compile(r"[a-z0-9]+")

_STOP = frozenset(
    "a an the and or not in of to for with by at from as is are was were be been"
    " have has had this that these those which who what when where how its it"
    " on can also we our their".split()
)


def _tokenize(text: str) -> list[str]:
    tokens = _TOKEN_RE.findall(text.lower())
    return [t for t in tokens if t not in _STOP and len(t) > 1]


# ── BM25 index ───────────────────────────────────────────────────────────────

@dataclass
class BM25Index:
    records: list[dict]            # original corpus records (one per document)
    tf: list[Counter]              # term frequencies per doc
    idf: dict[str, float]          # inverse-document-frequency per term
    avgdl: float                   # average document length in tokens
    k1: float = 1.5
    b:  float = 0.75


def build_index(records: list[dict], k1: float = 1.5, b: float = 0.75) -> BM25Index:
    """Build a BM25 index from a list of corpus records."""
    tokenized: list[list[str]] = []
    for rec in records:
        text = f"{rec.get('title', '')} {rec.get('abstract', '')}"
        tokenized.append(_tokenize(text))

    N = len(tokenized)
    avgdl = sum(len(t) for t in tokenized) / max(1, N)

    tf_list = [Counter(t) for t in tokenized]

    all_terms: set[str] = set()
    for t in tokenized:
        all_terms.update(t)

    idf: dict[str, float] = {}
    for term in all_terms:
        df = sum(1 for t in tokenized if term in t)
        # Robertson-Jones IDF with smoothing
        idf[term] = math.log((N - df + 0.5) / (df + 0.5) + 1.0)

    return BM25Index(records=records, tf=tf_list, idf=idf, avgdl=avgdl, k1=k1, b=b)


def _score_doc(index: BM25Index, doc_idx: int, query_terms: list[str]) -> float:
    tf = index.tf[doc_idx]
    dl = sum(tf.values())
    k1, b = index.k1, index.b
    score = 0.0
    for term in query_terms:
        idf_val = index.idf.get(term, 0.0)
        if idf_val == 0.0:
            continue
        f = tf.get(term, 0)
        denom = f + k1 * (1.0 - b + b * dl / max(1.0, index.avgdl))
        score += idf_val * f * (k1 + 1.0) / denom
    return score


def retrieve(index: BM25Index, query: str, k: int = 5) -> List[dict]:
    """Return the top-k corpus records most relevant to `query`.

    Each returned dict is the original corpus record augmented with a `score` key.
    """
    query_terms = _tokenize(query)
    if not query_terms:
        return []

    scored = [
        (i, _score_doc(index, i, query_terms))
        for i in range(len(index.records))
    ]
    scored.sort(key=lambda x: -x[1])

    results = []
    for idx, sc in scored[:k]:
        rec = dict(index.records[idx])
        rec["score"] = round(sc, 4)
        results.append(rec)
    return results
