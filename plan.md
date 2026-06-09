# Variant Explorer — Execution Plan
<!-- v0.2 · synced with execution-plan.html. Your statuses + notes live in this file. -->

## s1 · [doing] 1. Versioned decision record
> This is a test

## s2 · [todo] 2. Choose the wedge protein — eval-first
> I need to get this done

## s3 · [done] 3. Model behavior ledger — day one
> Built `ledger/` (stdlib-only Python): schema.py + writer.py. Append-only JSONL,
> two event kinds (`scored` draft + `state_change` for the human gate), all seven
> provenance groups from architecture.html stamped per run, SHA-256 integrity hash
> per line, sequence-checksum + wild-type validation (refuses typos), missense-only
> guard (ADR 0002). 11 unit tests in tests/test_ledger.py, all green. Run output → data/ (gitignored).

## s4 · [done] 4. Eval spec + golden set
> ADR 0004 locked. Golden set assembled: P60484 403 aa confirmed; 242 ClinVar PTEN
> missense at ≥1★ (235 P/LP, 7 B/LB); sealed 80/20 train/test (194/48); ProteinGym
> Matreyek 2021 (5,083 variants) + Mighell 2018 (7,260 variants), zero seq mismatches.
> Key finding: 97:3 P/LP:B/LB imbalance → DMS cross-check is the primary eval signal.
> R130Q: Matreyek +1.42 (stable), Mighell −2.04 (dead phosphatase). ADR 0002 open items
> resolved. Script: data_prep/assemble_golden.py. Files in golden/. Zenodo + ClinVar cached.


## s5 · [todo] 5. Capability probe — raw ESMC

## s6 · [todo] 6. LLM-vs-code boundary + output contract

## s7 · [todo] 7. Curated evidence layer (RAG)

## s8 · [todo] 8. PRD — thin front door

## s9 · [todo] 9. Thin-loop MVP, then grow

