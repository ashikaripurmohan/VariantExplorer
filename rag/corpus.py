"""Fetch and cache PubMed abstracts for the RAG corpus (ADR 0007).

Fetches ~200 PTEN / phosphatase-biology abstracts from NCBI Entrez.
Results are cached to data/rag/corpus.jsonl; re-runs read from cache.

Public API:
  load_corpus(cache_path)      → list[dict]   (load from cache if present)
  fetch_corpus(cache_path)     → list[dict]   (force re-fetch from NCBI)

Record format:  {pmid: str, title: str, abstract: str, year: int | None}
"""

from __future__ import annotations

import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Optional


# ── Config ───────────────────────────────────────────────────────────────────

SEARCH_TERMS = [
    "PTEN phosphatase missense variant pathogenic",
    "PTEN Cowden syndrome pathogenic mutation",
]
MAX_PER_TERM = 100   # 2 × 100 → de-duped to ~200
BATCH_SIZE   = 50    # PMIDs per efetch call
_SLEEP       = 0.4   # seconds between NCBI requests (≤3/sec without API key)

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


# ── NCBI helpers ─────────────────────────────────────────────────────────────

def _esearch(term: str, retmax: int = 100) -> list[str]:
    """Return a list of PMIDs matching `term` from PubMed."""
    params = urllib.parse.urlencode({
        "db": "pubmed",
        "term": term,
        "retmax": retmax,
        "retmode": "json",
        "sort": "relevance",
    })
    url = f"{EUTILS_BASE}/esearch.fcgi?{params}"
    with urllib.request.urlopen(url, timeout=20) as resp:
        data = json.loads(resp.read())
    return data["esearchresult"]["idlist"]


def _efetch_batch(pmids: list[str]) -> list[dict]:
    """Fetch XML for a batch of PMIDs; parse into records."""
    params = urllib.parse.urlencode({
        "db": "pubmed",
        "id": ",".join(pmids),
        "rettype": "xml",
        "retmode": "xml",
    })
    url = f"{EUTILS_BASE}/efetch.fcgi?{params}"
    with urllib.request.urlopen(url, timeout=30) as resp:
        xml_bytes = resp.read()
    return _parse_pubmed_xml(xml_bytes)


def _parse_pubmed_xml(xml_bytes: bytes) -> list[dict]:
    root = ET.fromstring(xml_bytes)
    records = []
    for article in root.findall(".//PubmedArticle"):
        pmid_el = article.find(".//PMID")
        if pmid_el is None:
            continue
        pmid = pmid_el.text.strip()

        title_el = article.find(".//ArticleTitle")
        title = _strip_xml_text(title_el) if title_el is not None else ""

        abstract_parts = article.findall(".//AbstractText")
        abstract = " ".join(
            _strip_xml_text(p) for p in abstract_parts if _strip_xml_text(p)
        )

        year: Optional[int] = None
        year_el = article.find(".//PubDate/Year")
        if year_el is not None and year_el.text:
            try:
                year = int(year_el.text.strip())
            except ValueError:
                pass
        if year is None:
            med_year_el = article.find(".//MedlineDate")
            if med_year_el is not None and med_year_el.text:
                try:
                    year = int(med_year_el.text.strip()[:4])
                except ValueError:
                    pass

        if abstract:   # skip records with no abstract (letters, corrections, etc.)
            records.append({"pmid": pmid, "title": title, "abstract": abstract, "year": year})
    return records


def _strip_xml_text(el: ET.Element) -> str:
    """Flatten mixed-content XML element to plain text."""
    return "".join(el.itertext()).strip()


# ── Public API ───────────────────────────────────────────────────────────────

def fetch_corpus(cache_path: Path) -> list[dict]:
    """Fetch abstracts from NCBI Entrez and write to cache_path.

    Always performs live network calls. To skip network calls use load_corpus().
    """
    # 1. Collect PMIDs from all search terms
    all_pmids: list[str] = []
    seen: set[str] = set()
    for term in SEARCH_TERMS:
        pmids = _esearch(term, retmax=MAX_PER_TERM)
        for p in pmids:
            if p not in seen:
                all_pmids.append(p)
                seen.add(p)
        time.sleep(_SLEEP)

    # 2. Batch-fetch XML
    records: list[dict] = []
    for i in range(0, len(all_pmids), BATCH_SIZE):
        batch = all_pmids[i : i + BATCH_SIZE]
        records.extend(_efetch_batch(batch))
        if i + BATCH_SIZE < len(all_pmids):
            time.sleep(_SLEEP)

    # De-dup by PMID (shouldn't happen, but be safe)
    pmid_seen: set[str] = set()
    deduped = []
    for r in records:
        if r["pmid"] not in pmid_seen:
            deduped.append(r)
            pmid_seen.add(r["pmid"])

    # 3. Write cache
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with cache_path.open("w", encoding="utf-8") as f:
        for rec in deduped:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")

    return deduped


def load_corpus(cache_path: Path) -> list[dict]:
    """Return the cached corpus, fetching from NCBI if the cache is absent."""
    if cache_path.exists():
        records = []
        with cache_path.open(encoding="utf-8") as f:
            for line in f:
                line = line.strip()
                if line:
                    records.append(json.loads(line))
        return records
    return fetch_corpus(cache_path)
