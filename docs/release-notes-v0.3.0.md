# v0.3.0 release notes

Status: **release candidate, not yet published.** This file describes the candidate; the tag, the build
commit and the asset sizes and hashes are finalized at publication. Repository:
<https://github.com/zym137706-ops/reproducible-network-pharmacology>

## Software

- Version: **0.3.0**
- Build commit / tag target: recorded after publication
- Tag: `v0.3.0`, created only on the researcher's explicit decision
- Code license: **MIT**

### Assets

| Asset | Bytes | SHA-256 |
|---|---:|---|
| `reproducible_network_pharmacology-0.3.0-py3-none-any.whl` | recorded after the build | recorded after the build |
| `reproducible_network_pharmacology-0.3.0.tar.gz` | recorded after the build | recorded after the build |
| `SHA256SUMS.txt` | recorded after the build | recorded after the build |

No case package is attached to v0.3.0: the RA case package stays the v0.1.0 asset
`rnp-case-v0.1.0-2026-10-21.zip`. `SHA256SUMS.txt` covers the wheel and the sdist (UTF-8 without BOM, LF only).

### Install and verify (wheel)

Linux/macOS:

```bash
uv venv .venv
uv pip install --python .venv/bin/python ./reproducible_network_pharmacology-0.3.0-py3-none-any.whl
.venv/bin/rnp --version    # 0.3.0
.venv/bin/rnp --help
```

Windows:

```powershell
uv venv .venv
uv pip install --python .venv\Scripts\python.exe .\reproducible_network_pharmacology-0.3.0-py3-none-any.whl
.\.venv\Scripts\rnp.exe --version    # 0.3.0
.\.venv\Scripts\rnp.exe --help
```

Structure registration (`rnp ingest compounds` on a table with a `smiles` column) and structure resolution
(`rnp structures resolve`) need the optional extra `chem` (RDKit): install the wheel as
`"./reproducible_network_pharmacology-0.3.0-py3-none-any.whl[chem]"`. Without it those commands stop cleanly
with an error that names the extra (never pointing to a non-existent PyPI package name). The optional RCy3
network-figure scripts (`scripts/prepare_rcy3_manifest.py`, `scripts/check_rcy3_acceptance.py`,
`skills/rcy3-network-drafts/`) and `renv.rcy3.lock` are part of the repository, not of the wheel.

Verify the downloaded assets against `SHA256SUMS.txt` before use (`sha256sum --strict -c SHA256SUMS.txt`).

## What is new

v0.3.0 ships the **entry B** metabolomics-to-structure pipeline ([ADR-0006](adr/0006-pubchem-resolution-boundary.md),
[upstream](upstream.md) section 9) and an **optional RCy3 network-figure companion layer**
([network-figures](network-figures.md)). The v0.1/v0.2 core pipeline, the R enrichment bridge and core
`renv.lock` are unchanged, and existing configs remain valid. Minimal controlled docking is deferred to
**v0.4**.

- **Metabolomics identity & occurrence import (`rnp metabolites import`).** Registers metabolite identities
  (`MET0001`…) and occurrences from a processed feature table (`inputs.metabolites`): one identity per
  canonical name across sample groups, canonical neutral masses converted via `rules/adducts.yaml`
  (`mz = (neutral_mass + mass_delta) / abs(charge)`, packaged under `rnp/rules/`), MSI levels recorded and
  never promoted, and conflicting formula or neutral mass quarantined as `identity_conflict` (exit code 3).
- **Audited PubChem structure resolution (`rnp structures resolve`, ADR-0006).** Extends the ADR-0005 network
  whitelist with `pubchem.ncbi.nlm.nih.gov` as the fourth and only host resolution contacts (reusing
  `rnp.acquire.transport`). Explicit `pubchem_cid`/`inchikey` outrank name lookup; multiple candidates are
  kept as `ambiguous_structure` and never auto-picked; RDKit monoisotopic masses are reconciled per occurrence
  at a configurable tolerance (default 10 ppm); MSI-4 name-only rows stay untouched (`msi4_not_attempted`).
  Responses are frozen under `resolve.cache_dir` and `--verify DIR` re-checks offline.
- **Compound-registry bridge (`rnp ingest compounds --metabolites DIR`).** Bridges the researcher-filled
  `compounds_draft.tsv` back to `metabolite_id` via `metabolite_compound_map.tsv` (one-sided or ambiguous
  links fail with exit code 2), feeding directly into `rnp compounds select` and `rnp ingest stp`.
- **Public-identifier metabolomics fixtures.** `examples/metabolomics/fixtures/` with provenance in
  `docs/metabolite-fixture-provenance.md` and offline deterministic end-to-end tests.
- **Optional RCy3 network-figure presentation layer.** `scripts/prepare_rcy3_manifest.py` normalizes frozen
  `rnp network` tables (plus optional externally audited PPI tables) into a deterministic `manifest.tsv`
  (single source of truth for rendering); `skills/rcy3-network-drafts/` (`preflight.R`, `render_drafts.R`)
  renders editable `.cys`/PNG/SVG drafts via Cytoscape/CyREST and refuses cleanly (exit 2 / exit 5, no output
  directory created) when Cytoscape/CyREST or optional R packages are absent; `scripts/check_rcy3_acceptance.py`
  checks post-render integrity. `renv.rcy3.lock` stays separate from core `renv.lock`. This layer stays
  outside the default CLI/wheel/CI and does not re-implement topology/hub (`rnp hubs compute`) or module
  (`rnp mcode`) algorithms.

## Data licenses and attribution

- **Code:** MIT.
- **PubChem / NCBI:** `rnp structures resolve` retrieves records at run time into the user's git-ignored
  cache; public-identifier fixture provenance and NCBI terms/third-party-rights caveat are documented in
  `docs/metabolite-fixture-provenance.md` and `docs/data-licenses.md`.
- **RDKit** (BSD-3-Clause) remains an optional extra (`chem`), not vendored.
- **RCy3 / Cytoscape** are optional external presentation tools, not bundled in the wheel or core `renv.lock`.
- The v0.1.0 RA case package keeps its mixed-source terms and stays hosted on the v0.1.0 Release.

## Known limitations

The full list is in [limitations](limitations.md). Key points for v0.3.0:

- A resolved metabolite candidate is an identifier match whose RDKit monoisotopic mass agrees within
  tolerance; mass agreement never confirms an isomer, promotes MSI level, or claims activity/mechanism.
- Rendered RCy3 figures (`.cys`, `.png`, `.svg`) are **not byte-reproducible** across runs or environments;
  only the adapter-generated `manifest.tsv` and normalized tables are byte-reproducible.
- Minimal controlled docking is **deferred to v0.4**; `rnp compounds annotate`, `rnp hubs compute` and
  `rnp mcode` remain later extensions.
- Windows native R remains unverified (`0xC0000005` tracked separately); Linux is the verified R platform.

## Not claimed

- No DOI.
- Results are predicted associations, annotation overlap and identifier/mass matches, not experimental validation.
