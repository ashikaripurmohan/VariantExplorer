# ADR 0002 — Wedge protein & label sources

- **Status:** Accepted (v1 scope)
- **Date:** 2026-06-03
- **Owner:** Avinash
- **Relates to:** ADR 0001 (models/licensing). Feeds Step 4 (eval spec) & Step 5 (capability probe).
- **Review triggers:** revisit if (1) PTEN labels prove too sparse/noisy for a clean Tier-1 signal,
  (2) we expand to a second protein, or (3) a materially better DMS assay is published.

## Context

Step 2 is an **eval-first** choice: pick the protein with the cleanest answer key, clearest
sequence/structure, and least contamination baggage — *not* the most famous biology. The protein
must serve both eval tiers in ADR 0004-to-come: a discrete pathogenic/benign label set (Tier 1)
and, ideally, a continuous functional cross-check.

## Decision

1. **Primary wedge protein: PTEN** (UniProt **P60484**, canonical isoform, 403 aa).
   Chosen because it uniquely scores High on all four criteria — label quality, DMS coverage,
   isoform clarity, structure confidence — while carrying less clinical baggage than BRCA1/TP53.

2. **Label sources:**
   - **Tier-1 (discrete, load-bearing):** ClinVar **missense** variants for PTEN, class
     Pathogenic/Likely-pathogenic vs Benign/Likely-benign. Filter to **review status ≥ 1 star**;
     also report the **≥ 2-star** subset separately as the higher-confidence cut. Drop conflicting
     / VUS for the binary separation metric.
   - **Functional cross-check (continuous):** ProteinGym PTEN DMS — **Matreyek et al. 2018**
     (VAMP-seq abundance) as primary; **Mighell et al. 2018** (lipid-phosphatase activity) as
     secondary.

3. **Demo / sanity protein: GFP (avGFP)** via ProteinGym (**Sarkisyan et al. 2016**). No clinical
   labels — used only for visuals and as a smoke-test that the pipeline runs, never as proof.

4. **Input scope (v1):** single amino-acid **missense** substitutions on the canonical isoform.
   Exclude indels, splice, nonsense/frameshift, and non-coding for v1.

5. **Expansion candidate (parked): TP53 DNA-binding domain** (scope to the domain to dodge
   isoform mess), added only after the PTEN loop is graded and working.

## Consequences

- **Positive:** one protein satisfies both eval tiers; compact size keeps API cost trivial
  (~0.04 credits per full `logits` pass); clean structure makes the 3D view honest.
- **Contamination risk:** PTEN is well-studied, so ESMC may have "seen" it. Mitigations: lean on
  the **continuous DMS** cross-check (harder to fake than a memorized binary label) and keep a
  **sealed test split**; flag any suspiciously perfect performance for scrutiny in Step 5.
- **Scope discipline:** missense-only avoids criteria/representations we can't yet evaluate.

## Open items

- [x] Pull PTEN ClinVar missense set; record counts by review status (≥1★, ≥2★).
  See ADR 0004 addendum: 242 total at ≥1★ (235 P/LP, 7 B/LB); 167 at ≥2★.
- [x] Pull the PTEN ProteinGym assay(s); confirm sequence/isoform alignment to P60484.
  Assay IDs: `PTEN_HUMAN_Matreyek_2021` (5,083 variants, abundance) +
  `PTEN_HUMAN_Mighell_2018` (7,260 variants, phosphatase activity). Zero seq mismatches.
  Note: ADR 0002 cited "Matreyek 2018" but the ProteinGym assay is `Matreyek_2021`
  (a larger dataset, 2021 paper, same VAMP-seq methodology).
- [x] Confirm UniProt P60484 canonical sequence is the one ESMC will score.
  Confirmed: 403 aa, same sequence used in ProteinGym reference file.
- [ ] **New (2026-06-03):** Consider supplementing B/LB with gnomAD common-variant proxies
  to address 235:7 P/LP:B/LB class imbalance (see ADR 0004 addendum). Decide before Step 5.
