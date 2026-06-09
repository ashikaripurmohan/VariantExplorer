# ADR 0001 — Models, licensing, and access

- **Status:** Accepted (with open verification items)
- **Date:** 2026-06-03
- **Owner:** Avinash
- **Supersedes:** —
- **Review triggers:** re-open and re-verify this ADR when **any** of these occur:
  1. We change the model or checkpoint we depend on.
  2. Biohub updates the model card, Terms of Service, or AUP.
  3. Before any **public** deployment of the app.
  4. Routine cadence: every **90 days** while the project is active (next: **2026-09-01**).

---

## Context

Variant Explorer scores protein missense variants and visualizes them. The whole project rests on
a public, permissively licensed stack so it can be open-sourced as a portfolio piece without legal
friction. Licensing, model access, and acceptable-use terms are **living dependencies**, not a
one-time checkbox — hence this dated, review-triggered record rather than a buried note.

## Decision

1. **Models:** depend on the **MIT-licensed Biohub ESM release (May 2026)** — **ESMC 6B** for
   variant-effect scoring, **ESMFold2** for structure fallback, **ESM Atlas** for precomputed
   structures. MIT permits our use (and even commercial use, which we are not doing).

2. **Reject the lookalike:** do **not** use the earlier EvolutionaryScale **Cambrian
   Non-Commercial** "ESMC" checkpoints (e.g. `esmc-600m-2024-12`). Name collision is a known trap;
   verify each checkpoint's own `LICENSE` reads MIT before download.

3. **Access:** use the **hosted Biohub Platform API** with a personal **API token**; precompute and
   cache per-protein scans. Treat the token as a secret (`.env`, git-ignored). Operate within the
   platform **AUP** and rate limits.

4. **Honest claims:** publish only the approved wordings in `LICENSES.md` — "subject to API token +
   AUP," "hosted APIs with cached scans," "not a clinical device." No "runs on a laptop."

5. **Data:** eval labels and evidence come from ClinVar (public domain), UniProt (CC BY 4.0,
   attribution required), and ProteinGym (open). Recorded in `LICENSES.md`.

## Consequences

- **Positive:** zero licensing friction to open-source; credible, verifiable provenance; a clean
  reproducibility story for the portfolio.
- **Cost / risk:** dependent on Biohub platform availability, token, and rate limits; "no
  credentialing" is *false* — there is a token + AUP, which we now state honestly.
- **No moat from labels:** public labels make correctness *credible* but provide no data moat; the
  edge is the auditable pipeline + reproducibility (the behavior ledger, Step 3).

## Open verification items (tracked in LICENSES.md)

- [ ] Confirm exact checkpoint `LICENSE` = MIT; archive text in `THIRD_PARTY_LICENSES/`.
- [ ] Create Biohub account, generate token, **record AUP acceptance date here** once done.
- [ ] Confirm ESM Atlas dataset terms; UniProt attribution text; ProteinGym license.

## Verification log

| Date | Item | Result | Source |
|---|---|---|---|
| 2026-06-03 | Biohub release license | MIT (commercial + non-commercial), per announcement & coverage | Biohub announcement; PRNewswire; GEN |
| 2026-06-03 | Access model | API token + Developer Console + AUP | Biohub Platform docs |
| 2026-06-03 | Cost / credits | **Free tier: 100 credits/day** (1 credit = 10,000 tokens). `logits` = `seq_len` tokens (~0.03 cr per 300aa); `Fold` tool free. **No payment needed for our scope.** More credits available by application (case-by-case). | Developer Console → Credits |
| 2026-06-03 | Models available to key | `esmc-6b-2024-12` (our scoring target), `esmc-300m/600m-2024-12`, `esm3-open-2024-03`, `esmfold2-2026-05` / `esmfold2-fast-2026-05`. Rate limits: ESMC `logits` 500 RPM / 200k TPM; ESMFold2 `fold` 20 RPM / 100k TPM. | Developer Console → Rate Limits |
| _pending_ | Exact checkpoint LICENSE file (note: `esmc-6b` is name-stamped 2024-12 — confirm Biohub re-released it MIT) | — | — |
| 2026-06-03 | AUP acceptance + compliance read | Reviewed & compliant. AUP v. "Last Updated 2026-05-27". We design no sequences; use only public data; human-in-the-loop satisfies "validate outputs"; positioned non-clinical. Guardrail: frame evals as model-accuracy benchmarking, not safety-filter probing. | <https://biohub.org/acceptable-use-policy/> |
