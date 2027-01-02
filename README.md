# reproducible-network-pharmacology

[![ci](https://github.com/zym137706-ops/reproducible-network-pharmacology/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/zym137706-ops/reproducible-network-pharmacology/actions/workflows/ci.yml)

Latest stable release: **[v0.3.0](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.3.0)** (2026-12-02).

Pre-release: **[v0.4.0-alpha.1](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.4.0-alpha.1)** (2026-12-25) adds the M1–M2 review stages before docking and contains no docking. See the
[v0.4.0-alpha.1 release notes](docs/release-notes-v0.4.0-alpha.1.md).

Use the `rnp` CLI to turn a compound list or processed metabolomics feature table, SwissTargetPrediction exports, and a disease gene list
into compound–target networks, enrichment tables, and a report backed by a run manifest. An optional
agent skill guides review and runs the same CLI.

- **Try it** with the [synthetic quickstart](#quickstart). Use Python 3.10+ and Linux with R 4.5.2
  for enrichment. [Environment details](docs/environment.md)
- **Reproduce the RA case** using the [public dataset and guide](examples/demo/DATA-ACCESS.md).
- **Explore v0.3.0** for entry B (metabolomics import, audited PubChem structure resolution, compound-registry bridge) and the optional RCy3 network-figure presentation companion. [Commands](#commands) · [Changelog](CHANGELOG.md) · [Release notes](docs/release-notes-v0.3.0.md)
- **Try the pre-release** `v0.4.0-alpha.1` for candidate-pair review and G10 receptor review (M1–M2; no docking). [Release](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.4.0-alpha.1) · [Release notes](docs/release-notes-v0.4.0-alpha.1.md)

[中文说明](README.zh-CN.md)

## Why this exists

Network-pharmacology analyses are usually assembled by hand: click SwissTargetPrediction, download
a spreadsheet, copy gene symbols into Venn diagrams, run enrichment on a website. The result is
hard to reproduce because the things that decide the answer are never written down — the probability
threshold, the gene-symbol mapping, the database release, the exact input files.

This project makes those decisions explicit:

- **Deterministic core.** Parsing, gene-symbol normalization, set intersection, network tables and
  enrichment are code, not manual steps.
- **Provenance by default.** Each run writes `run_manifest.json`: tool version, git commit, input
  hashes, reference-data versions, parameters, timestamps.
- **Explicit failure.** Known data traps raise actionable errors instead of being silently skipped.
- **Agent layer on top, not inside.** The CLI is the source of truth; the skill only orchestrates,
  asks for human decisions and explains results. You can use the CLI without any agent.

## Pipeline

The diagram includes planned capabilities; the command table distinguishes current implementations.

```mermaid
flowchart LR
    A["Confirmed list / metabolomics annotations"] --> B["Structure registry and explicit selection"]
    B --> C["STP exports with submission provenance"]
    C --> D["Ingest and HGNC intersection"]
    E["Disease genes"] --> D
    D --> F["Network and enrichment"]
    D --> G["Optional STRING/PPI topology or modules"]
    F --> H["Reviewed compound-protein pairs"]
    G --> H
    H --> I["Prepared docking, redocking and pose QC"]
    F --> J["Report and provenance"]
    I --> J
```

## Quickstart

```bash
# Python 3.10+ and R 4.5.2 (R only needed for the enrichment step)
uv sync --locked --extra dev
# structure mode (`rnp ingest compounds` on a table with a `smiles` column, `scripts/case_run.py --log`)
# also needs RDKit: add `--extra chem`; without it those commands stop and name the extra

# restore the R lock and use the exact absolute library it prints
bash scripts/restore_r.sh
export R_LIBS="<the R_LIBS path printed above>"

# 1. check the quickstart config against the JSON Schema
uv run rnp validate --config examples/quickstart/run.yaml

# 2. bind compounds to exports and parse them into one audited table
#    (writes results/quickstart/ and results/registry/compound_registry.tsv)
uv run rnp ingest stp --config examples/quickstart/run.yaml --run-id quickstart

# 3. map genes, intersect with the disease set, and write Cytoscape tables
uv run rnp intersect --config examples/quickstart/run.yaml \
  --targets results/quickstart/targets.tsv
uv run rnp network --config examples/quickstart/run.yaml \
  --intersect results/quickstart/intersect

# 4. enrich with an explicit background (Rscript required)
uv run rnp enrich --config examples/quickstart/run.yaml \
  --intersect results/quickstart/intersect

# 5. render a Markdown report from the verified stage audits
uv run rnp report --config examples/quickstart/run.yaml \
  --run-dir results/quickstart

# 6. verify provenance
uv run rnp manifest --run-dir results/quickstart --check-inputs

# 7. offline synthetic demo: 5 scenarios with hand-computed expected tables
uv run python scripts/synthetic_demo.py --out .demo

# 8. tests
uv run pytest -q
```

Optional `dock` extra: the unreleased M3.3.1 dependency slice declares a separate `dock` extra
marked for `Python >=3.12` (`uv sync --locked --extra dev --extra dock`). It pins Meeko 0.9.0,
RDKit over the same `chem` range, SciPy 1.18.1, Gemmi 0.7.5 and tqdm 4.70.2. The formal target is
Linux/WSL2 x86_64 CPython 3.12; Windows is exploratory only. Vina is not included in the `dock`
extra. The development tree includes the synthetic-only `rnp dock prepare` command. Third-party packages are not bundled and keep their own licenses; see
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[docs/software-licenses.md](docs/software-licenses.md).

The self-contained fixture is used for the quickstart and by the test suite. Each command refuses to
overwrite an existing output directory unless `--force` is passed. Downstream commands refuse an
incomplete upstream stage unless `--allow-partial` is passed, and the override is recorded in the
audit. Ingest creates a persistent compound-ID registry; a re-run reuses the same IDs.

The public-data RA case (`examples/demo/`) is **locally computed, independently checked, and
reproduced from a clean clone**. STP's eight native tables are **CC BY 4.0-confirmed** with
attribution/no-modification requirements; CTD ticket **#8545** confirms the requested **public
non-profit research** use (including GitHub) with CTD citation and a data date-stamp. PubChem
source/terms/citation review is complete with a residual third-party-rights caveat. The complete
case package is published as the v0.1.0 release asset and is not duplicated in Git. Its data
access/reproduction guide is
[examples/demo/DATA-ACCESS.md](examples/demo/DATA-ACCESS.md); data/license checklist is in
[docs/public-case-checklist.md](docs/public-case-checklist.md); STP exports are produced by hand.
See the [case reproduction record](docs/public-candidate-reproduction-2026-10-28.md) and the
[source and permission records](docs/public-case-sources.md).
The synthetic demo is an engineering test, not a scientific result.

For a user-supplied real case, [`scripts/case_run.py`](scripts/case_run.py) verifies explicit
bindings/hashes when a log is supplied and has `rnp ingest compounds` register and check the exact
submitted structures (needs RDKit, extra `chem`), fixes both threshold configs, runs the full CLI
chain (`ingest compounds` and `ingest stp --compounds` when a log is supplied), invokes
[`scripts/case_check.py`](scripts/case_check.py) and records
`case_provenance.json`; the overall status is `complete` only after the analysis, both manifest checks
and the independent set/p-value/BH check succeed (with a log, that check also re-derives the
submission bindings from the raw inputs and compares them with the compounds stage). Source hashes
use the versioned `case-source-hash-v2` scope (case-relevant source + entrypoints + locks, not the
whole package).
See [docs/case-run.md](docs/case-run.md). This is an orchestrator only: business logic remains in `rnp`.

Windows note: make sure `python` resolves to Python 3. A common trap on workstations with
molecular-modeling tools installed is `python` resolving to **MGLTools' Python 2.7**; use `py -3.12`
or `uv run` explicitly. See [docs/limitations.md](docs/limitations.md).

## Commands

| Command | Status | What it does |
|---|---|---|
| `rnp validate` | ✅ | Validate a run config and every declared input path |
| `rnp ingest stp` | ✅ | Bind compounds to exports, parse xlsx/csv (merged title rows, multi-symbol targets, complexes) into `targets.tsv`; quarantine unbound exports; classify file status; stage status |
| `rnp ingest compounds` | ✅ v0.2.0 / v0.3.0 | Register compound identities and, when the compound table has a `smiles` column, structures (RDKit, optional extra `chem`) and the STP submission log; writes `compound_structures.tsv`, `compounds_audit.json` and a manifest into `<outputs.dir>/<run id>_compounds/`; rows without a registered structure or with a refused submission are quarantined (exit code 3); without a `smiles` column it runs in name-only mode and needs no RDKit; `rnp ingest stp --compounds DIR` applies its decisions; `--metabolites DIR` (v0.3.0) bridges an entry-B `structures resolve` stage via `metabolite_compound_map.tsv` ([docs/upstream.md](docs/upstream.md), sections 8–9) |
| `rnp manifest` | ✅ | Validate a run manifest and detect drift in recorded input hashes |
| `rnp intersect` | ✅ | HGNC-normalized intersection; refuses partial upstream by default; exclusions and conflicts in audit tables |
| `rnp pairs nominate` | ✅ v0.4.0-alpha.1 (pre-release, M1.2) | [Nominate compound–protein pairs](docs/docking.md#22-m12-候选对提名命令) with `--config run.yaml --intersect DIR`. Verifies upstream hashes and writes a fresh sibling `pairs/` with the table, audit and manifest. No admission or docking. |
| `rnp pairs review` | ✅ v0.4.0-alpha.1 (pre-release, M1.3) | [Review nominated pairs](docs/docking.md#23-m13-候选对评审命令) with `--config run.yaml --pairs DIR --decisions FILE` using the [decision template](examples/quickstart/pair_decisions.tsv). Rechecks the nomination and writes all rows to a fresh `pairs_review/`. Inclusion permits receptor assessment only. |
| `rnp receptors check` | ✅ v0.4.0-alpha.1 (pre-release, M2.2) | [Check frozen chains offline](docs/docking.md#32-m22-受体检查命令) with `--config run.yaml --review DIR --acquisition DIR --requests FILE` using the [request template](examples/quickstart/receptor_requests.tsv). Current rules are `v0.4.0-receptor-check.3`, including conservative anchored tail recovery after one obvious long deletion and construct-risk records. Writes receptor records and residue mapping for review. G10 remains pending. |
| `scripts/g10_case.py` | ✅ v0.4.0-alpha.1 helper (pre-release) | [Public case review guide (Chinese)](docs/g10-public-case.zh-CN.md). Generate blank forms, run one offline review stage at a time and replay the audit. |
| `rnp receptors review` | ✅ v0.4.0-alpha.1 (pre-release, M2.3.2) | [Record G10 decisions](docs/docking.md#33-m23-g10-受体评审命令) with `--config run.yaml --receptors DIR --decisions FILE` using the [decision template](examples/quickstart/receptor_decisions.tsv). Requires a `v0.4.0-receptor-check.3` check directory, replays both checked artifacts and, for inclusion, verifies a local JSON evidence file bound through `evidence_file`/`evidence_sha256`, non-placeholder assessments, a `control_role=native_reference` control outside the additive block list and `g10-local-3` same-chain contact geometry. A construct with `construct_review.conflict_count > 0` also needs a non-placeholder `sequence_conflict_assessment` in the evidence file. |
| `rnp network` | ✅ | Cytoscape node/edge/MOLlist tables + Venny data; optional R Venn plot (`--venn-plot`); valid empty network for zero hits |
| `rnp enrich` | ✅ | ORA via R `clusterProfiler` per group with an **explicit background**; complete tested-term table + significant view; distinct statuses for no-hit vs failure |
| `rnp mcode` | 🚧 later extension | Module enrichment from Cytoscape MCODE exports; independent of hub ranking |
| `rnp report` | ✅ | Markdown report from verified stage audits + tables; hash-checked; no claims beyond the evidence |
| `scripts/case_run.py` | ✅ local case entry | Portable preflight + full CLI chain for user-supplied inputs; records source/config/container provenance; with `--log` it registers and checks the structures through `rnp ingest compounds` (needs RDKit, extra `chem`); with `--selection` (needs `--log`) it also applies a decision table: `rnp compounds select` after every compounds stage and `ingest stp --compounds --selection` |
| `scripts/case_check.py` | ✅ independent check | Re-derives T_r/foreground and recomputes hypergeometric/BH from result tables; with a submission log it also re-derives every compound's submission status and export hash from the raw inputs and compares them with the compounds stage; with `--selection` it re-derives every compound's selection status and decision id from the decision table and compares them with the selection stage, the registered table, the ingest audit, `targets.tsv` and the intersection audit |
| `rnp metabolites import` | ✅ v0.3.0 | Register metabolite identities and occurrences from a processed feature table: one identity per canonical name across sample groups, canonical neutral masses from `rules/adducts.yaml`, MSI level recorded but never promoted; a conflicting identity is quarantined with all its rows (exit code 3) ([docs/upstream.md](docs/upstream.md), section 9) |
| `rnp structures resolve` | ✅ v0.3.0 ([ADR-0006](docs/adr/0006-pubchem-resolution-boundary.md)) | Resolve metabolite identities to structure candidates: explicit `pubchem_cid`/`inchikey` outrank the name; names are looked up on PubChem only; multiple candidates are kept as `ambiguous_structure`, never auto-picked; RDKit monoisotopic masses are reconciled per occurrence (default 10 ppm); MSI-4 name-only identities stay untouched; responses are frozen locally and `--verify DIR` re-checks offline ([docs/upstream.md](docs/upstream.md), section 9) |
| `rnp compounds select` | ✅ v0.2.0 | Record the researcher's selection decisions (`include` / `exclude` / `needs_review`, with reason codes, a rules version and the reviewer) on the candidate compounds of a compounds stage: reads `inputs.selection` and the stage directory of `rnp ingest compounds` and writes `selection_decisions.tsv` (every candidate), `selected_compounds.tsv`, `selection_audit.json` and a manifest into `<outputs.dir>/<run id>_selection/`; a candidate without a decision is held for review, not selected, and the stage is partial (exit code 3) while any candidate is unresolved; writes no registry; `rnp ingest stp --compounds DIR --selection DIR2` parses only the exports of the selected compounds and records the others as `not_selected` (audit schema 1.2, a `selection_status` column in `compounds_registered.tsv`), and `rnp intersect`, `rnp network` and `rnp report` then count only the selected compounds ([docs/upstream.md](docs/upstream.md), sections 8.11 and 8.12) |
| `rnp compounds annotate` | 🚧 later, not in v0.3.0 | Properties (Ro5, structural alerts, optional ADMET) kept apart from the decisions |
| `rnp hubs compute` | 🚧 later extension | Centrality/rank aggregation; not a replacement for MCODE |
| `rnp acquire` | ✅ v0.2.0 ([ADR-0005](docs/adr/0005-structure-acquisition-boundary.md)) | Freeze the RCSB/UniProt records of chosen receptor IDs (`PDB_ID:UNIPROT_ACCESSION`; four-character PDB IDs only) into a new directory together with an `acquisition_record.json` (retrieval times, HTTP status, sizes, SHA-256 hashes, version headers); `--verify DIR` re-checks a frozen directory offline; one of the two commands whose Python code uses the network (the other is `rnp structures resolve`) |
| `rnp dock prepare` | M3.6 development tree, unreleased | [Offline synthetic fixtures](docs/docking.md#321-m36-合成准备命令) `--config FILE --review DIR --protocol FILE --plan FILE --out NEW_DIR`. Requires the `dock` extra. Exit 0 for complete, 3 for any blocked task, 2 for invalid input without publication. |
| `rnp dock run/qc` | Planned | Execution and pose QC remain out of scope. |
| `scripts/prepare_rcy3_manifest.py` + `skills/rcy3-network-drafts/` | ✅ optional companion (v0.3.0) | Optional RCy3/Cytoscape presentation layer outside the default CLI/wheel/CI (`renv.rcy3.lock` separate from `renv.lock`): adapter-generated `manifest.tsv` is the single source of truth; rendered `.cys`/PNG/SVG drafts are **not byte-reproducible**; refuses cleanly without Cytoscape; consumes `rnp network` tables only without re-implementing topology/hubs/MCODE ([docs/network-figures.md](docs/network-figures.md)) |

For `rnp receptors review`, keep the decision TSV and its `evidence_file` JSON under one decisions directory; `evidence_file` is resolved relative to that directory. Historical rule audits are rejected before replay and remain unchanged. Re-run `rnp receptors check` into a new `--out` directory under `v0.4.0-receptor-check.3`, then review that new directory. Inclusion checks traceability only and does not establish that the cited evidence, sequence-conflict assessment or scientific conclusion is true. See [docs/docking.md](docs/docking.md#33-m23-g10-受体评审命令).

In `rnp`'s own Python code exactly two commands use the network (ADR-0005, ADR-0006): `rnp acquire`
contacts `files.rcsb.org`, `data.rcsb.org` and `rest.uniprot.org`, and `rnp structures resolve` contacts
`pubchem.ncbi.nlm.nih.gov` and nothing else; each `--verify` contacts nothing. The optional KEGG
enrichment of `rnp enrich` also reaches its service, from inside R; GO enrichment and every other command
are offline.

```bash
# freeze two receptor structures and their UniProt records (identifiers are case-insensitive)
uv run rnp acquire --out data/local/structures/demo-1 1M17:P00533 3ERT:P03372

# later, offline: do the frozen files still match their record?
uv run rnp acquire --verify data/local/structures/demo-1
```

The output directory must be new or empty. It receives one folder per PDB ID, `uniprot/<accession>.json`
and `acquisition_record.json`, which is written last: a directory without it is an interrupted run. Exit
code 0 means every item is complete, 3 means at least one item failed (the record lists every failure and
nothing is substituted for a failed request), 2 means invalid arguments. `--verify` checks integrity only;
read `status` in the record to see whether every item is complete. Frozen files stay in the git-ignored
`data/local/`; RCSB and UniProt keep their own terms (see [data licenses](docs/data-licenses.md) and
[citations](docs/citations.md)).

## Input contracts

| Input | Format | Required content | Notes |
|---|---|---|---|
| `inputs.compounds` | TSV/CSV | `name`; optional `compound_id`, `group`, `stp_file`, `submission_id`, `smiles`, `source` | Explicit `stp_file` is required unless `inputs.allow_filename_match: true` (a recorded compatibility mode); duplicate names/files are errors |
| `inputs.compound_registry` | TSV (optional) | persistent `compound_id` registry | Defaults to `<outputs.dir>/registry/compound_registry.tsv`; created on first run and reused afterwards |
| `inputs.selection` | TSV/CSV (optional) | `compound`, `decision` (`include` / `exclude` / `needs_review`), `reason_codes`, `rules_version`, `reviewer`; optional `group`, `evidence_refs` | Read by `rnp compounds select`, one row per candidate; write its path into the run config before the first `rnp ingest compounds` run (the stages are tied together by the hash of the config); `exclude` and `needs_review` need a reason code; a candidate without a row is held for review |
| `inputs.stp_dir` | directory of `.csv` / `.xlsx` | STP export header somewhere in the first 10 rows | Exports not bound to a compound are quarantined, never turned into edges |
| `inputs.disease_genes` | one symbol per line, or TSV with `gene` | Gene symbols | Unresolved symbols abort the run; source and retrieval date live in the config |
| `inputs.hgnc_map` | HGNC complete-set TSV | `hgnc_id,symbol,status,prev_symbol,alias_symbol,uniprot_ids,entrez_id,locus_group` | Only `Approved` records are indexed; aliases split on `|` |
| `inputs.mcode_dir` | directory of MCODE CSVs | `name` column + cluster/score columns | Column suffixes such as `MCODE::Clusters (1)` are tolerated |

## Known failure modes (and what the tool does)

| Symptom | Likely cause | Tool response |
|---|---|---|
| Header not found | xlsx merged title row / wrong export | Scans first 10 rows; raises `InputError` listing the columns it saw |
| `common name = N/A` | composite / multi-protein target | Kept as a warning; never split into individual genes |
| `common name = "CDK5R1 CDK5"` | multiple symbols in one cell | Flagged `multi_symbol_common_name`, excluded from single-gene main table |
| Probability not numeric / out of 0–1 | localized decimal comma, corrupted export | Row counted as `rows_invalid` (never as below-threshold); file status becomes `partial` or `invalid_rows` |
| Empty result table | structurally valid export with no rows | `no_predictions`; a valid empty result, not a success with edges |
| All valid predictions below threshold | threshold too strict / weak predictions | `below_threshold`; stage still complete, zero edges |
| Export not listed in the compound table | stale or extra file | Quarantined with a reason; excluded from `targets.tsv` |
| Compound bound to a missing export | deletion / rename | Stage `partial`, exit 3, `missing_exports` recorded |
| Downstream sees a partial stage | incomplete ingest | Refused with exit 2 unless `--allow-partial`; override recorded in audit |
| Output directory already exists | repeated run | Refused; pass `--force` to replace (recorded) |
| Gene symbol not in HGNC | retired symbol, alias, species mismatch | Listed in `gene_mapping_conflicts.tsv`; mapped only when unique |
| Symbol resolves to two genes (shared alias) | ambiguous alias | Left unmapped with `ambiguous_symbols` listed; never guessed |
| Compound name equals a gene symbol | node collision in Cytoscape | `rnp network` exits with code 2 instead of silently merging nodes |

## Human-review gates

Review gates are design requirements, not a claim that an interactive gate engine is implemented.
Use already recorded researcher decisions; request only missing or conflicting scientific choices.
Upstream identity/selection and docking controls extend the core gates. See [review-gates](docs/review-gates.md).

## Reproducibility

Implemented in this slice:

1. Compound↔export binding and quarantine, so an unbound file cannot silently become an edge.
2. Stage status (`complete` / `partial` / `empty` / `partial_override`) and parent audit/hash links;
   downstream stages refuse incomplete upstream runs unless an override is recorded.
3. Separate **code identity** (this repository's version/commit) and **config identity** (config path,
   SHA-256, and the config repository's state).
4. Stable `compound_id` via a persistent registry; explicit IDs are reserved before automatic
   assignment, persisted, and conflicting reassignment is refused.
5. Full-precision probabilities in machine-readable tables; presentation rounding is separate.
6. An offline synthetic demo with hand-computed expectations and failure scenarios.
7. `rnp report` re-verifies every artifact it reads (targets, compounds, edges, intersection,
   disease, exclusions, conflicts, Venn data, enrichment views, universe) and the parent-stage audit
   hashes before rendering; missing stages are "not run" and partial stages need an override.
8. Python dependencies are locked (`uv.lock`, `uv sync --locked`); R dependencies are locked by
   `renv.lock` and CI restores that lock (observed versions are also recorded per run).
9. A non-zero R process status is never masked by a plausible meta file; engine-effective
   foreground/background sets are written with hashes and counts.

v0.1.0 was published on 2026-11-02; the checklist that gated it is
[docs/public-case-checklist.md](docs/public-case-checklist.md). A tag and a release are created only on
the researcher's explicit decision; a green CI run is not a release.

See [architecture](docs/architecture.md) for current gaps and target contracts and the
[Skill acceptance record](docs/skill-acceptance.md) for the tested agent scenarios.

## Scope and limitations

This project analyzes **predicted** compound–target associations and **computes** enrichment. It
does not predict binding or claim mechanism or efficacy. Docking is a later module of v0.4 (design;
the `v0.4.0-alpha.1` pre-release publishes only the review stages before it). The development tree adds synthetic-only
`rnp dock prepare`. Planned support is limited to suitable co-crystal systems and ordinary noncovalent
small molecules. Redocking recovery, pose plausibility and screening discrimination are separate assessments.
A network edge means “this compound was predicted to hit this target, and this target is annotated
to this disease” — nothing more. See [docs/limitations.md](docs/limitations.md).

Restricted databases (GeneCards, OMIM, KEGG) are **never redistributed**. The tool ships download
instructions and an adapter; users obtain the data under their own license. See
[docs/data-licenses.md](docs/data-licenses.md).

## Roadmap

| Release | Scope | State |
|---|---|---|
| v0.0.1 | Scaffold: package, schemas, CLI, tests, CI, docs | ✅ done |
| **v0.1.0** | Core hardening; `enrich`; `report`; Skill; public case as release asset | **published 2026-11-02** |
| **v0.2.0** | Upstream, first slice (entry A): confirmed compound list → structure registry → STP submission bindings → explicit selection → case-entry recheck; receptor-side `rnp acquire` | [published 2026-11-18](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.2.0) |
| **v0.3.0** | Entry B complete slice: processed-metabolomics import → structure resolution (ADR-0006) → compound-registry bridge; optional RCy3 network-figure presentation companion (`renv.rcy3.lock` separate, outside default CLI/CI) | [published 2026-12-02](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.3.0) |
| **v0.4.0-alpha.1** | M1–M2: candidate-pair nomination and review, receptor construct check and G10 receptor review (pre-release; no docking) | [pre-release published 2026-12-25](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.4.0-alpha.1) |
| **v0.4.0** | Minimal docking (deferred from v0.3): preparation (M3), Vina execution (M4), redocking and pose QC (M5), report and public case (M6) | [M3.1 contracts and offline checks](docs/docking.md#34-m31-协议与准入复核), the [M3.2 ligand state and conformer library](docs/docking.md#35-m32-配体状态与构象库), the [M3.3.2 ligand PDBQT adapter](docs/docking.md#37-m332-配体-pdbqt-生成适配库), the [M3.3.3 dual index and atom mapping library](docs/docking.md#39-m333-双索引与原子映射), the [M3.3.4 independent rebuild library](docs/docking.md#310-m334-独立重建库), the [M3.3.5 seven-item cross-check library](docs/docking.md#311-m335-七项互证库), the [M3.3.6 ligand preparation record integration library](docs/docking.md#312-m336-配体准备记录整合库) and the receptor synthetic libraries (M3.4.1–M3.4.7, covering contracts, explicit assembly enumeration, component and residue decisions, replay, [in-memory receptor PDB/PDBQT outputs](docs/docking.md#317-m345-受体-pdbpdbqt-双输出与离线模板包), [receptor atom mapping and item-by-item cross-check](docs/docking.md#318-m346-受体原子映射与逐项互证), and [record integration and full replay](docs/docking.md#319-m347-受体记录整合与合成验收)) and [M3.5 synthetic search boxes](docs/docking.md#320-m35-合成搜索盒) and [M3.6 synthetic preparation](docs/docking.md#321-m36-合成准备命令) in development only (unreleased). See the [project plan](docs/project-plan.zh-CN.md#73-m3-受体与配体准备) |
| Later | Property annotation (`rnp compounds annotate`), PPI topology/RRA (`rnp hubs compute`), MCODE (`rnp mcode`), predicted receptors and historical batch migration | independently scoped |
| v1.0 | Stable contracts, declared compatibility and reproducible cases | evidence-gated |

Ship the verifiable core before extensions. Schema changes require explicit versioned migration;
a roadmap, video or DOI is not evidence that a capability works. Detailed designs:
[upstream](docs/upstream.md), [docking](docs/docking.md), [network figures](docs/network-figures.md), [ADR-0004](docs/adr/0004-staged-upstream-and-docking.md), [ADR-0005](docs/adr/0005-structure-acquisition-boundary.md), [ADR-0006](docs/adr/0006-pubchem-resolution-boundary.md).

## 中文摘要

本项目把网络药理学的「成分 → 靶点 → 疾病 → 通路」分析，从手工点网站变成可校验、可复现的
命令行工具 + Agent 技能层。核心设计：**CLI 是唯一事实来源**（不用 Agent 也能跑），每个子命令
校验输入、显式报错、写审计文件；每次运行生成带哈希与版本信息的 `run_manifest.json`；公开数据
案例按独立预期结果核查。公开 RA 案例数据随 v0.1.0 Release 分发。完整中文说明见 [README.zh-CN.md](README.zh-CN.md)。

## License

Code: MIT. Optional third-party dependencies are installed separately under their own licenses.
See [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) and
[docs/software-licenses.md](docs/software-licenses.md). Reference data keeps its own license:
see [docs/data-licenses.md](docs/data-licenses.md).
