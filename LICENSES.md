# Licenses & attribution — Variant Explorer

Variant Explorer is a **research / educational portfolio project**. It is **not a clinical
device** and produces no clinical recommendations. All data and models used here are public
and permissively licensed. This file is the canonical record of every third-party asset, its
license, the attribution it requires, and our verification status for each.

> **Verification status legend**
> - ✅ **Verified** — confirmed against a primary source on the date noted.
> - 🟡 **To confirm** — believed correct from secondary sources; must be confirmed against the
>   exact downloaded artifact / current terms before we rely on it.
> - 🔁 **Review trigger** — see `docs/decisions/0001-models-licensing-and-access.md`.

Last reviewed: **2026-06-03**

---

## Models — Biohub ESM family (May 2026 release)

| Asset | Use | License | Status |
|---|---|---|---|
| **ESMC 6B** (Evolutionary Scale Modeling, Cambrian) — protein language model | variant-effect scoring | **MIT** | 🟡 confirm on the exact checkpoint |
| **ESMFold2** — structure / complex prediction | structure fallback | **MIT** | 🟡 confirm on the exact checkpoint |
| **ESM Atlas** — ~6.8B sequences / ~1.1B predicted structures | precomputed structure source | **open** (released openly alongside the models) | 🟡 confirm dataset terms |

**What MIT requires of us:** retain the copyright + license notice (this file plus the upstream
`LICENSE` text in `THIRD_PARTY_LICENSES/`). MIT permits commercial and non-commercial use, so our
non-commercial portfolio use is well inside scope.

**Critical distinction — do not confuse releases.** An *earlier* EvolutionaryScale line also uses
the name "ESMC" (e.g. the `esmc-600m-2024-12` checkpoint) and ships under the **Cambrian
Non-Commercial License**, *not* MIT. We use the **MIT-licensed Biohub release only**. Before
downloading any checkpoint, open its own `LICENSE` file and confirm it reads MIT. 🔁

**Attribution notice (include in README / app footer):**
> Protein scoring and structure prediction use the Biohub ESM family (ESMC 6B, ESMFold2) and the
> ESM Atlas, released under the MIT License. Variant Explorer is not affiliated with or endorsed
> by Biohub.

**Citations:**
- Biohub. *A world model of protein biology* (release announcement, May 2026).
- ESM lineage: Lin et al., *Evolutionary-scale prediction of atomic-level protein structure with a
  language model*, Science (2023). _(Formal ESMC 6B / ESMFold2 citation: TBD — add the paper/DOI
  when published.)_ 🟡

---

## Platform access — Biohub API

- Access is via a **Biohub Platform API token** (Developer Console manages keys, credits, rate
  limits) and is subject to the platform **Acceptable Use Policy (AUP)**. ✅
- **Cost:** free tier of **100 credits/day** (1 credit = 10,000 tokens); `logits` scoring ≈ 0.03
  credits per 300aa; `Fold` tool free. No payment required for our scope. ✅
- The token is a **secret**: it lives in `.env` (git-ignored), never in committed code. See
  `.env.example`.

### AUP compliance read — reviewed 2026-06-03

Source: <https://biohub.org/acceptable-use-policy/> · **AUP version: Last Updated 2026-05-27**

**We comply, and the AUP reinforces our design.** The prohibited uses are about *biosecurity* —
identifying/reconstructing sequences of concern, bio/chemical-weapon work, circumventing safety
filters. We do **none** of these: we score *known* human disease variants from *public* data and
**design no sequences**. Three AUP user-requirements map directly onto choices we already made:

| AUP requirement | How we satisfy it |
|---|---|
| "Review and validate outputs for accuracy" | Mandatory **human-in-the-loop approval gate** before any output is final. |
| "Avoid unauthorized medical/legal/financial advice" | Positioned as **research/education, not a clinical device**; no patient-specific advice. |
| "Obtain informed consent before processing personal/health data" | We process **only public, non-personal** sequence/label data — no patient data, so N/A by design. |

**One guardrail to honor (🔁):** the AUP forbids "probe or benchmark safety mechanisms." Our evals
benchmark **model prediction accuracy** against public labels (ClinVar/DMS) — *not* Biohub's safety
filters. Keep that framing explicit so our eval work never reads as probing safety controls.
Report any violations to privacy@biohub.org.

---

## Data sources — eval labels & evidence corpus

| Source | Use | License | Attribution |
|---|---|---|---|
| **ClinVar** (NCBI) | pathogenic/benign labels | **US Government public domain** | Cite NCBI ClinVar; no restriction |
| **UniProt** | canonical sequences / isoforms | **CC BY 4.0** | Attribution required 🟡 |
| **ProteinGym** | deep-mutational-scanning labels | **open (MIT-style)** | Cite ProteinGym 🟡 |

**Citations:**
- Landrum et al., *ClinVar: improving access to variant interpretations and supporting evidence*,
  Nucleic Acids Research (2018).
- The UniProt Consortium, *UniProt: the Universal Protein Knowledgebase*, Nucleic Acids Research.
- Notin et al., *ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design*,
  NeurIPS (2023).

---

## Our public claims (approved wording)

Use these exact phrasings; they are honest about access and scale:

- ✅ "Open, permissively licensed scientific stack, **subject to platform API token and AUP**."
- ✅ "Interactive exploration via **hosted Biohub APIs with precomputed / cached scans**." (Not
  "runs on a laptop" — ESMC 6B is not casual local software.)
- ✅ "Research / educational project. **Not a clinical device.** Human approval before any output
  is treated as final."

---

## Open items before we depend on this (Step 1 exit checklist)

- [ ] Download target ESMC checkpoint; confirm its `LICENSE` reads **MIT**; drop the text into
      `THIRD_PARTY_LICENSES/`. 🟡→✅
- [ ] Create Biohub Platform account; generate API token; record AUP acceptance date in the ADR. 🟡→✅
- [ ] Confirm ESM Atlas dataset terms. 🟡→✅
- [ ] Confirm UniProt CC BY 4.0 attribution text and ProteinGym license. 🟡→✅
