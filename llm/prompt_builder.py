"""Build the structured prompt sent to the LLM interpretation layer (ADR 0006).

The prompt:
  - provides all InputPayload fields plus domain-specific structural context;
  - explicitly excludes the ClinVar label (the LLM must reason from biology);
  - references OUTPUT_SCHEMA verbatim so the model knows exactly what JSON to return.

Two public functions:
  build_system_prompt()  → str   (static, no per-variant data)
  build_user_prompt(inp) → str   (per-variant)
"""

from __future__ import annotations

import json

from .contracts import InputPayload, OUTPUT_SCHEMA

# ── Domain context snippets ──────────────────────────────────────────────────

_DOMAIN_CONTEXT: dict[str, str] = {
    "phosphatase_catalytic": (
        "This residue is in the WPD-like catalytic loop (residues 120–135), "
        "the active-site core that dephosphorylates PIP3. C124 is the catalytic nucleophile; "
        "R130 and H123 coordinate the transition state. Substitutions here almost always "
        "abolish phosphatase activity without grossly destabilising the fold."
    ),
    "phosphatase": (
        "This residue is in the phosphatase domain (residues 15–185). "
        "Functional constraint depends on proximity to the active site (120–135) "
        "and the P-loop (residues 7–14 of the domain). Residues far from the active "
        "site may tolerate substitution; those near it typically do not."
    ),
    "pbd": (
        "This residue is in the N-terminal PBD (residues 1–14). "
        "Structural data are limited for this region; interpret the LLR with caution."
    ),
    "c2": (
        "This residue is in the C2 domain (residues 186–351), which coordinates "
        "membrane association. Most pathogenic C2 mutations disrupt the hydrophobic core "
        "or the membrane-contact surface (CBR1/CBR3 loops, ~residues 260–280 and 310–330). "
        "Constraint is moderate compared with the phosphatase catalytic loop."
    ),
    "c_tail": (
        "This residue is in the C-terminal regulatory tail (residues 352–403), "
        "which contains the PDZ-binding motif (400–403) and several phosphorylation sites "
        "(S370, S380, T382, T383, S385). Evolutionary constraint is lower here; "
        "pathogenic tail variants often affect regulatory phosphorylation or PDZ binding."
    ),
}

_HOTSPOT_NOTE = (
    "Position {pos} is a known mutational hotspot in PTEN "
    "(multiple independent pathogenic submissions in ClinVar)."
)


# ── Prompt builder ───────────────────────────────────────────────────────────

def build_system_prompt() -> str:
    return (
        "You are a structural biology assistant interpreting protein variants for "
        "Variant Explorer, a research tool that helps scientists understand the likely "
        "functional effect of a missense substitution in human proteins.\n\n"
        "Your task: given a structured variant record, return a cited plain-language "
        "interpretation grounded in the evolutionary signal from ESMC (a protein language "
        "model) and in published structural biology.\n\n"
        "Scoring convention: the ESMC log-likelihood ratio (LLR) measures how surprising "
        "a substitution is to a model trained on millions of evolutionary sequences. "
        "More negative LLR → the wild-type residue is more evolutionarily conserved → "
        "stronger evidence the substitution disrupts function. Less negative (closer to 0) "
        "→ weaker evidence of disruption.\n\n"
        "Rules:\n"
        "1. Reason from the LLR and structural biology. Do NOT guess or reveal a "
        "   ClinVar pathogenicity classification.\n"
        "2. 'high' confidence is only appropriate when |LLR| > 8 AND there is strong "
        "   structural rationale for the disruption.\n"
        "3. For cited_claims, cite real published papers when confident they exist. "
        "   If uncertain, set pmid to null and write a short placeholder in citation_text. "
        "   This is a research prototype — placeholder citations are acceptable here.\n"
        "4. Return valid JSON ONLY — no markdown fences, no preamble, no commentary.\n"
        "5. The JSON must exactly match the schema provided in the user message."
    )


def build_user_prompt(
    payload: InputPayload,
    retrieved_context: list[dict] | None = None,
) -> str:
    """Build the per-variant user prompt.

    Args:
        payload:            Assembled InputPayload for this variant.
        retrieved_context:  Optional list of BM25-retrieved corpus records
                            [{pmid, title, abstract, year, score}].
                            When provided, a '## Retrieved literature' block is
                            appended and the model is instructed to prefer those PMIDs.
    """
    domain_ctx = _DOMAIN_CONTEXT.get(payload.domain, "")
    hotspot_line = (
        _HOTSPOT_NOTE.format(pos=payload.position) if payload.known_hotspot else ""
    )

    parts = [
        "## Variant to interpret",
        f"- Protein:   {payload.protein} (UniProt {payload.uniprot})",
        f"- Variant:   {payload.variant}  "
        f"(wild-type {payload.wt_aa} → mutant {payload.mut_aa} at position {payload.position})",
        f"- Domain:    {payload.domain}",
    ]
    if domain_ctx:
        parts.append(f"  {domain_ctx}")
    parts.append(
        f"- Sequence context (±10 residues; wild-type residue shown upper-case): "
        f"{payload.sequence_context}"
    )
    if hotspot_line:
        parts.append(f"- Note: {hotspot_line}")

    parts += [
        "",
        "## ESMC evolutionary signal (ADR 0005 — single-pass pseudo-LLR approximation)",
        f"- LLR:        {payload.esmc_llr:.4f}",
        f"- Percentile: {payload.llr_percentile:.1f}th among all scored PTEN variants "
        f"(lower = more evolutionarily constrained)",
    ]

    if retrieved_context:
        parts += ["", "## Retrieved literature (top-5 BM25 hits from PubMed corpus)"]
        parts.append(
            "When writing cited_claims, prefer PMIDs from this list. "
            "Only cite a PMID if the abstract genuinely supports the claim."
        )
        for rec in retrieved_context:
            abstract_snippet = (rec.get("abstract") or "")[:200].replace("\n", " ")
            year_str = f" ({rec['year']})" if rec.get("year") else ""
            parts.append(
                f"- PMID {rec['pmid']}{year_str}: {rec.get('title', '')} — "
                f"{abstract_snippet}..."
            )

    parts += [
        "",
        "## Required output schema",
        json.dumps(OUTPUT_SCHEMA, indent=2),
        "",
        "Return a JSON object matching the schema above. No other text.",
    ]

    return "\n".join(parts)
