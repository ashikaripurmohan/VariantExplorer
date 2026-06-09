# Third-party licenses

This folder holds the **full license text** of every third-party asset we ship or depend on,
copied verbatim from the source. Keeping the original text here is the attribution that the MIT
License (and CC BY 4.0) require.

## What to add here, and when

When you download or first use each asset, drop its license text in this folder:

| File to add | Where to get it | When |
|---|---|---|
| `ESMC-MIT-LICENSE.txt` | the `LICENSE` file in the Biohub ESM repo / checkpoint | on first download — **confirm it reads MIT** |
| `ESMFold2-MIT-LICENSE.txt` | same Biohub repo | on first use |
| `ESM-Atlas-TERMS.txt` | ESM Atlas dataset page | on first use |
| `UniProt-CC-BY-4.0.txt` | https://creativecommons.org/licenses/by/4.0/legalcode | when wiring UniProt |
| `ProteinGym-LICENSE.txt` | the ProteinGym repo `LICENSE` | when wiring ProteinGym |

ClinVar is US-Government **public domain** — no license file needed; a citation in `LICENSES.md`
is enough.

Once a file is added, flip its status in `LICENSES.md` from 🟡 to ✅ and note the date in
`docs/decisions/0001-models-licensing-and-access.md`.
