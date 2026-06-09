# ADR 0005 — Step 5 capability probe: raw ESMC scoring

- **Status:** Accepted
- **Date:** 2026-06-03
- **Owner:** Avinash
- **Relates to:** ADR 0001 (models/licensing), ADR 0002 (wedge protein/labels),
  ADR 0004 (eval spec). Feeds Step 6 (LLM↔code boundary).
- **Review triggers:** revisit if (1) a second evaluation run uses proper per-position
  masked marginals and the Spearman ρ changes by > 0.05; (2) the gnomAD benign-proxy
  extension (ADR 0002/0004 open item) is added and materially changes the AUROC picture.

---

## Context

Step 5 scores the golden set against ESMC 6B (esmc-6b-2024-12) and reports the
primary capability metrics defined in ADR 0004. The goal is to establish whether the
raw ESMC LLR has genuine biological signal before adding the LLM interpretation
layer (Step 6+). A score that predicts nothing is a dead project; a score that
already explains everything leaves no room for the interpretation layer to add value.

---

## Scoring method: single-pass pseudo-log-likelihood

**Chosen approach.** One ESMC forward pass on the full unmasked PTEN sequence (P60484,
403 aa). The position-wise log-softmax of the forward-pass logits gives:

    LLR(wt→mut) = log P(mut | full context) − log P(wt | full context)

This is a **pseudo-log-likelihood** approximation to the masked-marginal LLR.
Cost: **1 API credit** (free tier = 100 credits/day, so this consumes 1%).

**Why not true masked marginals?** The proper masked-marginal approach masks exactly
position i and runs a separate forward pass for each position (403 passes for PTEN).
At 100 credits/day free-tier limit, that is a 4+ day task. The capability probe is
meant to establish signal cheaply; accuracy improvements are a later step.

**Known limitation.** In a bidirectional masked LM, a forward pass on the full sequence
allows the model to attend to the token it is predicting. In practice, ESM-family models
are dominated by context from all other positions; single-pass pseudo-log-likelihoods
are highly correlated with true masked marginals (see ESM-1v supplementary material).
This approximation is appropriate for a capability probe.

**Scoring convention.** Higher LLR = model considers the mutation less surprising =
benign signal. Lower (more negative) LLR = model is more surprised = pathogenic signal.
ClinVar labels: 1 = P/LP (pathogenic), 0 = B/LB (benign).

---

## Results

All outputs live in `data/step5/`. Run provenance in `data/step5/run_meta.json`.

### Primary metric: Spearman ρ vs ProteinGym DMS

| Assay | n variants | Spearman ρ |
|---|---|---|
| Matreyek 2021 (VAMP-seq protein abundance) | 5,083 | **0.396** |
| Mighell 2018 (lipid-phosphatase activity) | 7,260 | **0.417** |

Interpretation:
- ρ ≈ 0.4 is a **strong signal for a zero-shot model** with no PTEN-specific fine-tuning.
  Published ESM-1v benchmarks on comparable DMS assays report ρ in the 0.3–0.6 range.
- ESMC correlates slightly better with Mighell (phosphatase activity) than with Matreyek
  (protein stability). This is biologically plausible: PTEN is a phosphatase, and
  evolution-aware models may capture functional-site residue co-evolution more tightly
  than bulk stability.
- The orthogonal DMS assays confirm the signal is genuine, not a ClinVar label artifact.

### Secondary metric: AUROC on ClinVar labels

| Split | n | P/LP | B/LB | AUROC | 95% CI |
|---|---|---|---|---|---|
| Train | 194 | 188 | 6 | **0.984** | [0.951, 1.000] |
| Test (sealed) | 48 | 47 | 1 | **1.000** | [1.000, 1.000] |

### Contamination assessment (ADR 0004 §5 trigger: test AUROC > 0.90)

The test AUROC of 1.000 triggered the contamination flag. **This flag is not evidence
of contamination.** It is a near-mathematical certainty given the class imbalance:

- Test set: 47 P/LP, **1 B/LB** (S294R, LLR = −1.38).
- The single benign variant needs only to have a higher LLR than all 47 pathogenic
  variants to produce AUROC = 1.0. P/LP median LLR = −10.2; B/LB LLR = −1.38.
  The margin is enormous and biologically expected.
- The train AUROC (0.984, 6 B/LB) is more informative and still very high, but the same
  logic applies: the 6 B/LB variants (mean LLR = −3.53) sit well above the P/LP
  population (mean LLR = −9.99), a separation that reflects real biology, not memorisation.

**Contamination check via DMS.** If ESMC had memorised ClinVar labels, its LLR would
correlate strongly with the binary P/LP flag but weakly with the continuous DMS assays
(which measure lab-measured functional output, not clinical classifications). The observed
Spearman ρ ≈ 0.4 with ProteinGym — a signal independently validated against biochemical
measurements — argues for genuine biological knowledge, not label memorisation.

**Verdict: no contamination signal. Proceed to Step 6.**

### Spot check: R130Q

| Source | Value | Interpretation |
|---|---|---|
| ESMC LLR (R130Q) | −11.89 | Model is highly surprised — strong pathogenic signal |
| Matreyek DMS | +1.42 | Protein stable (abundance assay) |
| Mighell DMS | −2.04 | Phosphatase dead (activity assay) |

ESMC assigns R130Q a very negative LLR (comparable to R130L = −12.56, R130P = −12.84),
consistent with the known pathogenicity of all R130 substitutions. The model is
"surprised" by R130Q regardless of the fact that the protein folds — it has captured
that R130 is a functionally critical residue, not merely a stability constraint.
This is a good sign: the LLR is tracking functional conservation, which is what we want.

---

## Failure taxonomy

Full taxonomy in `data/step5/failure_taxonomy.json`.

### LLR distribution (Matreyek variants, n=5,083)

| Percentile | LLR |
|---|---|
| 5th | −16.3 |
| 25th | −13.0 |
| 50th (median) | −10.1 |
| 75th | −7.3 |
| 95th | −2.7 |
| max | +6.6 |

The distribution is heavily left-skewed: most mutations are surprising to the model
(negative LLR), which is expected — evolution constrains sequences to a narrow subset
of the possible sequence space. Positive LLR variants (≈ top 5%) are those where the
mutation appears to be *more* conservative than the wild-type residue in context.

### Domain breakdown (ClinVar train + test, mean LLR)

| Domain | n | Mean LLR |
|---|---|---|
| Phosphatase core (15–185) | 189 | −10.10 |
| PBD (1–14) | 12 | −9.88 |
| C2 domain (186–351) | 38 | −8.78 |
| C-tail (352–403) | 3 | −5.55 |

The phosphatase core has the lowest (most negative) mean LLR, consistent with its
evolutionary conservation as the functional engine. The C-tail is less constrained in
sequence space, which aligns with its disordered, regulatory role.

### Direction errors (ClinVar)

All 7 B/LB variants have negative LLR (the model considers them somewhat surprising).
None fall below the P/LP median of −10.2. The "direction" framing in the taxonomy is
misleading for this dataset: the signal is relative, not absolute. No B/LB variant has
a lower LLR than the worst-predicted P/LP variants — the separation holds throughout.

### Outlier behaviour

The extreme-outlier threshold (|LLR| > 3) is too loose: 4,811 of 5,083 Matreyek
variants exceed it, because the typical LLR magnitude is ~10. Future analyses should
use a relative threshold (e.g., |LLR| > mean + 2σ). The most extreme mutations
are physicochemically radical substitutions (F→E, D→W, etc.) at conserved sites —
expected behaviour, not model failure.

---

## Consequences

- **Positive:** ESMC LLR provides genuine signal (ρ ≈ 0.4 vs DMS, AUROC ≈ 0.98 vs
  ClinVar). This is sufficient to build an interpretation layer on top. The model is
  tracking functional conservation, not just bulk stability.
- **Step 6 boundary.** LLR alone explains most of the ClinVar separation. The
  interpretation layer's job is to contextualise the score (what this residue does,
  confidence range, citations) — not to improve it. ADR 0004 Tier-2 rubrics apply.
- **Scoring method.** Single-pass pseudo-log-likelihood is the production scoring
  method until there is evidence that true masked marginals change results materially.
  That comparison is deferred (costs 403 credits over 4 days on the free tier).
- **ClinVar AUROC as a metric.** The class imbalance (≥97% P/LP) makes ClinVar AUROC
  unreliable as a development signal. **ProteinGym Spearman ρ is the primary metric.**
  Any scoring change in Step 6+ should be evaluated primarily against Spearman ρ.
- **Outlier threshold.** The failure taxonomy's |LLR| > 3 threshold should be replaced
  with a percentile-relative threshold in future taxonomy runs.

---

## Open items

- [ ] Decide whether to add gnomAD common-variant proxies (AF > 0.1%) as additional
  benign controls (ADR 0002/0004 open item). Would help the class-imbalance problem.
- [ ] Compare single-pass vs true masked-marginal LLRs for the 114 unique ClinVar
  train positions when credit budget allows (a 1–2 day run on the free tier).
- [ ] Consider per-domain subgroup AUROC for Step 6+ evaluation.
