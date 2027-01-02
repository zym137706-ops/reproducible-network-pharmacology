# Architecture

> Status: current implementation plus explicitly marked target contracts. Updated 2026-12-31.
> The accepted scope extension is [ADR-0004](adr/0004-staged-upstream-and-docking.md); the structure-acquisition boundary is [ADR-0005](adr/0005-structure-acquisition-boundary.md).
> See the [maintained plan](project-plan.zh-CN.md), [upstream design](upstream.md),
> and [docking design](docking.md).
> No new runtime capability is added by these documents.

## 1. Purpose

Make a network-pharmacology analysis **explainable and re-runnable**: given the same inputs,
reference-data versions and parameters, the same tables should come out, and every run should
record enough metadata to reconstruct what happened.

## 2. Non-goals

- No online prediction, no scraping of third-party services, no hidden-form replaying. The `rnp acquire` step ([ADR-0005](adr/0005-structure-acquisition-boundary.md)) only retrieves records from documented public endpoints and freezes them; it is none of these.
- v0.1 core remains post-prediction. v0.2.0 adds the first slice of the upstream side (confirmed-list
  identity, structure registration, submission bindings and explicit selection) and `rnp acquire`.
  v0.3.0 adds the processed-metabolomics entry (entry B: `rnp metabolites import`,
  `rnp structures resolve` per [ADR-0006](adr/0006-pubchem-resolution-boundary.md), and the
  `rnp ingest compounds --metabolites` bridge) plus an optional RCy3 network-figure presentation
  companion layer outside the default CLI/wheel/CI. v0.4.0 M1-M2 (pair nomination/review and
  receptor/G10 review) are published in the v0.4.0-alpha.1 pre-release (2026-12-25). The development
  tree adds the M3.1 contracts, the M3.2 ligand state and conformer library and the M3.3.2 ligand
  PDBQT adapter. No docking execution workflow is available yet.
- No raw LC-MS processing, ADMET model training, QSAR or broad receptor/chemistry support in these releases.
- No claims of biological validation; the output is *predicted association* and *annotation overlap*.

**Confirmed docking decisions (Q11-A through Q11-E, 2026-12-27).** The decisions are recorded in the
[maintained plan](project-plan.zh-CN.md#g11-事项已确认与未决) and
[review gates](review-gates.md#upstream-and-docking-decisions). Q11-A places the full M3 docking
dependency set in a separate optional extra `dock` marked for `Python >=3.12`: Meeko 0.9.0, RDKit,
SciPy 1.18.1, Gemmi 0.7.5 and tqdm 4.70.2, with the exact RDKit version taken from the locked
environment. Q11-B sets Linux/WSL2 x86_64 CPython 3.12 as the formal target and Windows as
exploratory only. Q11-C keeps project code MIT, installs third-party packages independently and
records terms and attribution in `THIRD_PARTY_NOTICES.md` and `docs/software-licenses.md`.
Q11-D makes Vina Python bindings the preferred M4 direction in principle, but `vina` is not
introduced here. Q11-E fixes the M3.3 technical route as Python API, forward and reverse
SDF/PDBQT indices, independent reconstruction, seven item-by-item cross-checks and six sub-slices.
Default installation and default CI do not acquire docking dependencies.

## 3. Layering

```
┌──────────────────────────────────────────────────────────────┐
│ Agent layer (skills/np-workflow/SKILL.md)                     │
│ Orchestrates commands, asks a human at review gates,          │
│ explains results and wording. Contains NO business logic.     │
└───────────────────────────┬──────────────────────────────────┘
                            │ subprocess: rnp <command>
┌───────────────────────────▼──────────────────────────────────┐
│ Deterministic core (src/rnp)                                  │
│ validate → ingest → normalize → intersect → network           │
│ → enrich → report → manifest; optional extensions            │
│ Each command: schema check, explicit exit code, audit file.   │
└───────────────────────────┬──────────────────────────────────┘
                            │ files
┌───────────────────────────▼──────────────────────────────────┐
│ Data layer                                                     │
│ schemas/ (contracts) · data/reference/ (downloaded, hashed)   │
│ examples/demo/ (public) · results/<run_id>/ (git-ignored)     │
└──────────────────────────────────────────────────────────────┘
```

**Rule:** if a capability is missing, it is added to `src/rnp` and exposed as a CLI command.
The skill may not re-implement it in prose or in a snippet.

## 4. Module map

| Module | Responsibility |
|---|---|
| `rnp.config` | load YAML/JSON, validate against `schemas/run.schema.json`, resolve paths relative to the config file; builds the JSON-Schema validators, whose `pattern` keyword requires a complete match |
| `rnp.errors` | exit-code contract (`0/2/3/1`), user-facing messages and `describe` safe diagnostic rendering |
| `rnp.provenance` | SHA-256, environment capture, `run_manifest.json` |
| `rnp.strict_json` | strict decoding of every JSON document rnp reads back (no duplicate keys, non-finite or inexact numbers, unpaired surrogates or non-object root), plus `number_problems` and `oversized_numbers` guards for Python mappings |
| `rnp.io.stp` | SwissTargetPrediction export parsing, file-status taxonomy and audit |
| `rnp.io.tables` | delimited-table readers/writers shared by pipeline commands |
| `rnp.normalize.hgnc` | HGNC symbol/alias/UniProt normalization with conflict reporting |
| `rnp.normalize.identities` | persistent `compound_id` registry and explicit export binding |
| `rnp.analysis.ingest` | binding, quarantine, stage status, `targets.tsv` + audit |
| `rnp.analysis.compounds` | the compounds stage (upstream entry A): identity registry, structure registry and submission log in one audited stage; `compound_structures.tsv` + audit + manifest |
| `rnp.analysis.compounds_link` | the link from `ingest stp --compounds` to the compounds stage: the currency checks of the stage directory |
| `rnp.analysis.intersect` | compound–target edges, disease intersection, exclusion audit, Venn data |
| `rnp.analysis.network` | Cytoscape node/edge/MOLlist tables and their invariants |
| `rnp.analysis.enrich` | explicit-background ORA via the R bridge; complete table + significant view |
| `rnp.analysis.report` | Markdown rendering from hash-verified stage audits; no re-computation |
| `rnp.analysis.parents` | parent-stage status/hash checks and refusal semantics; parent manifests and audits are decoded by `rnp.strict_json` |
| `rnp.output` | staged, atomic output directories; no silent overwrite |
| `rnp.resources` | packaged resource lookup (schemas/R scripts) in source tree and wheel |
| `rnp.acquire` | structure/sequence acquisition (ADR-0005, extended by ADR-0006): injectable HTTP transport (the only module that imports a networking library), one classified record per retrieval, frozen files plus `acquisition_record.json`, offline verification; exposed as the `rnp acquire` command in `rnp.cli` |
| `rnp.structures` | entry-A structure registration (docs/upstream.md, section 8): RDKit adapter (imported lazily; optional extra `chem`), persistent structure registry, submission-log binding, `compound_structures.tsv` rows and audit counts, cross-table checks; the same adapter carries the 16 M3.2 toolkit primitives, the M3.3.2 `smarts_atom_count` helper and the `quiet_toolkit()` logging context, the M3.3.2.1 `molecule_from_sdf`/`smiles_atom_count` primitives and the M3.3.3 `symmetry_ranks`/`canonical_ranks` primitives, and stays the only module that imports RDKit |
| `rnp.metabolites` | entry-B processed-metabolomics registration, adduct mass conversion (`rules/adducts.yaml`), PubChem structure resolution (ADR-0006, reusing `rnp.acquire.transport`), RDKit monoisotopic mass reconciliation, offline `--verify` and compound-registry bridge (`rnp metabolites import`, `rnp structures resolve`, `rnp ingest compounds --metabolites`) |
| `rnp.pairs` | In-memory compound–protein nomination, content-derived IDs, `trace_pair` and `check_nomination` ([docking.md](docking.md) §2.1) |
| `rnp.analysis.pairs` | M1.2 offline stage (v0.4.0-alpha.1 pre-release) for `rnp pairs nominate`. Follows the intersection and ingest parent chain, checks hashes and writes candidate_pairs.tsv, pairs_audit.json and run_manifest.json to a new directory. No review or receptor selection. |
| `rnp.analysis.pair_review` | M1.3 offline stage (v0.4.0-alpha.1 pre-release) for `rnp pairs review`. Replays the nomination, applies explicit decisions via `rnp.pairs.review` and writes reviewed_pairs.tsv, pairs_review_audit.json and run_manifest.json separately. |
| `rnp.receptors` | M2 library (v0.4.0-alpha.1 pre-release; writes nothing): after re-verifying a complete frozen acquisition, maps one protein chain residue by residue to the target UniProt sequence (author numbering, insertion codes, modified residues, observation) and compares derived facts with what the frozen files declare, producing receptor records and residue-map rows ([docking.md](docking.md) §3.1). The check produces no admission decision. The review library verifies explicit G10 choices. |
| `rnp.analysis.receptors` | M2.2 `rnp receptors check` (v0.4.0-alpha.1 pre-release) replays the review, checks explicit requests against included pairs and writes JSONL, TSV, audit and Manifest offline ([docking.md](docking.md) §3.2). |
| `rnp.analysis.receptor_review` | M2.3 `rnp receptors review` (v0.4.0-alpha.1 pre-release) verifies both check outputs by replay, records explicit decisions and stores site/control checks with their evidence ([docking.md](docking.md) §3.3). |
| `rnp.docking` | M3.1 and M3.2 library plus the M3.2.1 consistency hardening, the M3.3.2 ligand PDBQT adapter, the M3.3.3 dual index and atom mapping library, the M3.3.4 independent rebuild library, the M3.3.5 seven-item cross-check library, the M3.3.6 ligand preparation record integration library and the M3.4.1–M3.4.7 synthetic receptor libraries and M3.5 search boxes (all unreleased, through M3.4.7 on `main`, M3.5 on `feat/m35-search-box`). Validate an explicit protocol and derive its identity, replay a G10 directory to inspect eligible combinations, and check that preparation records agree with each other and with a protocol by re-deriving `conformer_id` from the recorded seed and parameters and comparing net charges. Ligand states are bound to their resolving protocol, with the state identity and the frozen control's crystal-reference fingerprint re-checked at preparation, before one conformer is prepared with exact SDF bytes returned in memory. Q11-E splits M3.3 into six slices and fixes its route as Python API, two-way SDF/PDBQT indices, independent reconstruction from PDBQT plus REMARK and seven item-by-item cross-checks. M3.3.1 is the dependency, licensing and schema-hardening slice; M3.3.2 adds `rnp.docking.pdbqt`, which imports Meeko lazily inside the ligand adapter (`DockUnavailable` names the optional extra): `write_ligand_pdbqt` turns one prepared conformer into exact PDBQT bytes in memory under the locked protocol, with structural and REMARK checks ([docking.md §3.7](docking.md#37-m332-配体-pdbqt-生成适配库)). M3.3.2.1 hardens the adapter after an independent review: the molecule handed to Meeko is read back from the recorded SD-file bytes, the preparation record is bound by a snapshot digest with `conformer_id`, `ligand_state_id` and `net_charge` re-derived before anything is written, and the text must match Meeko's exact record spacing, a full torsion-tree walk and a REMARK partition check ([docking.md §3.8](docking.md#38-m3321-配体-pdbqt-生成一致性加固)). M3.3.3 adds `rnp.docking.mapping`: `build_atom_mapping` binds the preparation and the written PDBQT, re-derives the Meeko setup facts through the new `rnp.docking.pdbqt.read_setup_facts` (the ligand adapter), cross-checks the REMARK facts per atom, and preserves original source positions through explicit fragment selection and hydrogen handling, building one row per SDF atom with the five roles, the counts and the forward and reverse indices; because the seven cross-checks are not built yet — the independent rebuild (M3.3.4) exists but is not yet compared with the SDF — the returned `record` is `None` until external reconstruction evidence is supplied via `AtomMapping.record_with` ([docking.md §3.9](docking.md#39-m333-双索引与原子映射)). M3.3.4 adds `rnp.docking.rebuild`: `rebuild_ligand_from_pdbqt` rebuilds one ligand molecule from the exact PDBQT bytes alone with its own reader, never reading the prepared SDF, the Meeko setup facts or an atom mapping, and keeps `rebuilt`, `failed` and `insufficient_information` apart in the new `dock_pdbqt_rebuild` schema ([docking.md §3.10](docking.md#310-m334-独立重建库)). M3.3.5 adds `rnp.docking.crosscheck`: `cross_check_ligand` binds the preparation, the recorded SDF bytes, the written PDBQT bytes, the re-derived atom mapping and the independent rebuild, and compares them under seven named checks (heavy-atom graph, bond orders, aromaticity, formal charges, partial charges, stereochemistry, atom counts) plus a coordinate comparison, each keeping its own verdict, reason codes, differences and evidence in the new `dock_cross_check` schema; `CrossCheck.reconstruction()` feeds `AtomMapping.record_with` ([docking.md §3.11](docking.md#311-m335-七项互证库)). M3.3.6 adds `rnp.docking.integration` (`integrate_ligand_preparation` and `replay_ligand_integration`): it re-hashes the recorded SDF and crystal-reference bytes, replays PDBQT writing, re-derives mapping, rebuild and cross-check, and assembles linked final ligand preparation and atom mapping records (`prepared` on cross-check `passed`, `blocked` with propagated reason codes on `failed`/`not_evaluable` while `cross_check_status` stays distinct) plus the rebuild and cross-check reports; `check_links` links those two report kinds through the seven-key `LINK_RECORD_SCHEMAS`. M3.4.1 adds the synthetic receptor preparation contract: `rnp.docking._receptor_decisions` guards one receptor record (retained-chain identity, component instances, two-way residue identity, selected alternate locations, output paths and reason-code order), `check_links` enforces the protocol chain policy, the `remove_all`/`retain_all` component policies and `blocked` for missing atoms and modified residues, and `rnp.docking.receptor.validate_receptor_contract` binds one synthetic record to the exact offline receptor rule bytes keyed by `(rule_id, rule_version)` ([docking.md §3.13](docking.md#313-m341-受体准备合成契约)). M3.4.4 replays residue decisions and M3.4.5 produces matched receptor PDB and PDBQT bytes in memory for synthetic fixtures. Task creation, box preparation and `rnp dock *` remain planned. See [docking.md §3.4](docking.md#34-m31-协议与准入复核), [§3.5](docking.md#35-m32-配体状态与构象库), [§3.7](docking.md#37-m332-配体-pdbqt-生成适配库), [§3.8](docking.md#38-m3321-配体-pdbqt-生成一致性加固), [§3.9](docking.md#39-m333-双索引与原子映射), [§3.10](docking.md#310-m334-独立重建库), [§3.11](docking.md#311-m335-七项互证库) and [§3.12](docking.md#312-m336-配体准备记录整合库) [§3.13](docking.md#313-m341-受体准备合成契约) [§3.14](docking.md#314-m342-冻结结构与显式组装体枚举) and [§3.15](docking.md#315-m343-逐实例组分决定与重放). M3.4.3 adds `rnp.docking.components` and `rnp.docking._component_decisions` for per-instance component decisions with bound rule references, native-control separation, critical-cofactor offline-template blocking and full replay from frozen originals and rule bytes (unreleased, independent `dock_component_decisions` schema, not linked by `check_links` yet, and `decided` is not `prepared`). M3.4.6 adds `rnp.docking.receptor_mapping` (independent `dock_receptor_atom_mapping` with chain_map, forward/reverse indices and hydrogen/merge-owner accounting) and `rnp.docking.receptor_crosscheck` (independent re-read and eight item-by-item `dock_receptor_cross_check` checks plus coordinates, with source-to-template pairing and locked Meeko AD4 types recomputed from the replayed input plan and hash-bound template bundle), tightens `parse_pdb_atoms` to `ATOM` rows + one final `END` (no `TER`), binds M3.4.5 source coordinate checks to Euclidean `tolerances.prepared_coordinate_angstrom`, and adds required `tolerances.receptor_output_coordinate_angstrom` (`0 < value < 0.001`); M3.4.7 integrates receptor evidence through `check_links` and provides full synthetic replay. M3.5 derives boxes and M3.6 publishes synthetic tasks |
| Future MCODE/topology modules | Design only; independent validation required when implemented |
| `R/ora.R` | over-representation analysis via `clusterProfiler`; writes its own version metadata |
| `R/venny.R` | two-set Venn figure from `intersect/venn.json` (optional) |

## 5. Run lifecycle

1. `rnp validate --config run.yaml` — schema + path checks; nothing is written.
2. `rnp ingest stp --config run.yaml` — per-file parse, audit, `targets.tsv`, manifest.
3. `rnp intersect --config run.yaml --targets results/<id>/targets.tsv` — HGNC mapping,
   compound–target edges, disease intersection, exclusions, `venn.json`, manifest.
4. `rnp network --config run.yaml --intersect results/<id>/intersect` — Cytoscape node/edge/
   MOLlist tables per group, invariant checks, manifest.
5. `rnp enrich --config run.yaml --intersect results/<id>/intersect` — per-group ORA with an
   explicit background; complete tested-term table, significant view, function-loss and R versions
   recorded. STRING/PPI import, topology and MCODE are optional downstream branches; PPI edges are
   not an input prerequisite for gene-set intersection.
6. `rnp report --config run.yaml --run-dir results/<id>` — verifies stage audits/hashes and renders
   Markdown; missing stages are "not run", partial stages need an explicit override.
7. `rnp manifest --run-dir results/<id> --check-inputs` — verify nothing drifted.

Optional, before step 2, for compound lists with structures (upstream entry A, `docs/upstream.md` section 8): `rnp ingest compounds --config run.yaml` registers the compound
identities and, when the compound table has a `smiles` column, the structures and the STP submission log. It writes `compound_structures.tsv`, `compounds_audit.json` and a manifest into its
own directory `results/<id>_compounds/`; `rnp ingest stp --compounds results/<id>_compounds` applies its decisions.

`run_id` = UTC timestamp + first 8 hex of the config SHA-256, e.g. `20261018T051500Z_6f037817`.
It is overridable (`--run-id`) so tests and re-runs are reproducible.

## 6. Output layout

```
results/<run_id>/
├── targets.tsv           # audited, thresholded target table
├── stp_audit.json        # what each export contained, what was warned/errored
├── run_manifest.json     # tool/commit/params/hashes/reference versions
├── intersect/
│   ├── edges.tsv         # mapped compound–target edges
│   ├── intersection_genes.tsv
│   ├── disease_genes.tsv
│   ├── target_exclusions.tsv     # every row that did not become an edge, with a reason
│   ├── gene_mapping_conflicts.tsv
│   ├── venn.json         # per-group set membership and counts
│   ├── venn_<group>.png/.pdf     # optional
│   ├── intersect_audit.json
│   └── run_manifest.json
├── network/<group>/
│   ├── edges.tsv         # Source, Target, Interaction
│   ├── nodes.tsv         # Node, Type, Label
│   ├── mol_list.tsv      # MOLID, moleculename
│   ├── node_attributes.tsv
│   └── network_audit.json + run_manifest.json (at network/ level)
├── enrichment/<group>/   # completed result table, significant view, metadata and effective sets from R
└── report/               # report.md, report_audit.json, run_manifest.json
```

## 7. Exit-code contract

| Code | Meaning | What the caller should do |
|---|---|---|
| 0 | success | continue |
| 2 | validation/config error; nothing written | fix the config/inputs, do not retry |
| 3 | partial: some inputs processed, at least one failed | read the audit; the run is incomplete |
| 1 | unexpected internal error (bug) | report it; do not paper over |

Implemented: a failed ingest writes no run directory; a partial ingest writes outputs with
`stage_status: partial` and exits 3; `intersect`/`network` refuse a non-complete parent stage unless
`--allow-partial` is passed, and record the override (`status_override`, `stage_status:
partial_override`). File existence alone is not treated as success evidence.

`rnp acquire` follows the same contract: 0 when every item is complete; 2 for invalid arguments or an
output directory that is not new or empty (nothing is requested or written); 3 when at least one item
failed or none completed (the record is still written and lists every failure), and when `--verify`
finds a problem; 1 for an internal error. Its `acquisition_record.json`, not a `run_manifest.json`, is
the provenance of the run, because there is no run config for a manifest to bind.

## 8. Determinism rules

- Tables are sorted by explicit keys before writing.
- Machine-readable probability columns keep up to 10 significant digits (`targets.tsv`, edges,
  intersection); presentation rounding is a separate display concern and never changes selection.
- Result tables contain no wall-clock values; timestamps live only in `run_manifest.json`.
- The R bridge orders by `p.adjust` then term ID, and reports its package versions.
- Manifests also contain timestamps, paths and environment details. Golden tests compare normalized
  scientific tables with declared numeric tolerance, not byte-identical directories.

## 9. Schemas

Every input and output artifact is described by a JSON Schema in `schemas/`. The schema is
validated on load and re-validated on write (`SchemaViolation`, exit 1, means a bug, not bad data).
This makes the R bridge and the Python side independently testable. Current schemas do not yet cover
all planned artifacts, and some runtime cross-table checks remain incomplete. A JSON Schema cannot
replace foreign-key, cardinality or scientific-consistency checks.

M3.3.1 is scoped to harden the M3.3 atom-mapping and PDBQT-related contracts before adding generation logic.
The target contract records forward and reverse SDF/PDBQT atom indices, identifies reconstructed
molecules independently from PDBQT plus REMARK, and preserves separate outcomes for the seven
cross-checks. Schema validity alone does not prove that files exist, that indices match the files,
or that reconstruction succeeded.

## 10. Provenance

Implemented: the manifest separates **code identity** (package version, commit, dirty flag, root)
from **config identity** (config path, SHA-256, config-repository state), lists every consumed input
with its hash, records parent-stage audit files with their SHA-256, and carries a `stage_status`.
`rnp manifest --check-inputs` re-hashes recorded inputs and reports drift.
R dependencies and the restore contract are encoded in `renv.lock` (121 core packages),
`renv.build.lock` (two build packages) and `renv.venn.lock` (`VennDiagram` 1.8.2). The Bash path
requires exactly R 4.5.2 and verifies the target main library; the Linux/WSL empty-library restore
is validated locally and runs in CI on the release commit. Remaining limitations: reference-data
*files* are not yet bound by hash (only user-supplied version strings), and Windows native R is
unsupported (the `0xC0000005` exit failure stays tracked).

## 11. Extension recipe

1. Add the artifact to `schemas/` (input and output).
2. Implement in `src/rnp/...` as a pure function that takes paths and returns a dict.
3. Add a CLI subcommand in `src/rnp/cli.py`; wire exit codes via `RnpError`.
4. Add fixtures: one good file, one real trap, one empty/invalid case.
5. Add the command to the README table and to the skill's command list.
6. Record any design trade-off as an ADR in `docs/adr/`.

## 12. Windows notes

The workstation this was developed on has MGLTools first on `PATH`, so bare `python` resolves to
Python 2.7. Use `py -3.12`, `uv run`, or the virtual environment interpreter explicitly. R lives at
`<R_HOME>\bin\Rscript.exe`; pass `RNP_RSCRIPT` to tests if it is not on `PATH`.

## 13. Accepted extension contracts and implementation status

- v0.2 / v0.3 (published): confirmed lists (entry A, v0.2.0) and processed metabolomics annotations
  (entry B, v0.3.0) converge on stable compound/structure identity, separate feature/group
  occurrences, auditable structure resolution and explicit selection. See
  [upstream.md](upstream.md) sections 8 and 9.
- v0.4.0 M1-M2 (published in the v0.4.0-alpha.1 pre-release, 2026-12-25): candidate-pair
  nomination and explicit review are implemented by `rnp.pairs`, `rnp pairs nominate` and
  `rnp pairs review`. Receptor construct and residue checks plus explicit G10 decisions are
  implemented by `rnp.receptors`, `rnp receptors check` and `rnp receptors review`. Inclusion at
  these review gates is not evidence
  of binding, activity or docking success.
- M3.1 (unreleased) adds `rnp.docking` for offline G10 replay, protocol validation and content
  identity. Seven schemas define the protocol and future preparation outputs. No preparation,
  task generation or `rnp dock *` command is implemented.
- M3.1.1 (unreleased) hardens those contracts after an independent consistency review: protocols
  bind every external rule they depend on, numbers are exact before they are hashed, candidates
  and the native control have distinct identities, oversized boxes record their effective budget,
  parent-stage records are decoded strictly, and a read-only link check compares preparation
  records with each other. It still creates no tasks and verifies no files on disk.
- M3.2 (unreleased) adds the ligand state and conformer library `rnp.docking.ligand`:
  content-derived `ligand_state_id`/`conformer_id`, protocol policies executed mechanically,
  explicit refusal of unimplemented policies, registered-candidate and frozen-control preparation,
  and SDF bytes returned in memory. The ligand preparation schema gains the frozen control's
  `crystal_reference` and `native_control` facts. No file is written, no PDBQT is produced and no
  G11 decision is made.
- M3.2.1 (unreleased) hardens that library after an independent consistency review: each
  `LigandState` binds the protocol it was resolved under, the state identity and the frozen
  control's crystal-reference fingerprint are re-checked from the actual molecule and frozen bytes
  before anything is embedded or recorded, and the link check re-derives `conformer_id` from the
  recorded seed and parameters and compares `net_charge` with the registered or native-control
  reference charge. The schema gains the required `native_control.component_net_charge`. These are
  defences against accidental in-place edits, not against adversarial code.
- Q11-A through Q11-E are confirmed (2026-12-27). Q11-A fixes the separate `dock` extra with a
  `Python >=3.12` marker and the full dependency stack above. Q11-B sets the formal target to
  Linux/WSL2 x86_64 CPython 3.12 with Windows exploratory only. Q11-C keeps project code MIT,
  installs third-party packages independently and records notices in `THIRD_PARTY_NOTICES.md` and
  `docs/software-licenses.md`. Q11-D prefers Vina Python bindings for M4 in principle without
  introducing `vina` now. Q11-E fixes the M3.3 route as Python API, forward and reverse
  SDF/PDBQT indices, independent reconstruction, seven item-by-item cross-checks and six
  sub-slices. M3.3.1 covers dependency and licensing protocol plus schema hardening. Other G11
  choices remain open.
- M3.3.2 (unreleased) adds the ligand PDBQT adapter `rnp.docking.pdbqt`, which imports
  Meeko lazily inside the function. `write_ligand_pdbqt` converts one
  prepared ligand conformer into exact PDBQT bytes in memory under the locked protocol (the 14
  `preparation.meeko` settings unchanged to `meeko.MoleculePreparation`, three fixed writer
  constants to `PDBQTWriterLegacy.write_string`), checks the written text structurally and against
  the required REMARKs, and regenerates with `repeat=2` to compare bytes. Blocked results carry the
  `dock_atom_mapping` reason codes; environment and input problems raise `InputError`
  (`DockUnavailable` names `uv sync --extra dock`). It produces and checks bytes only: no
  reconstruction from PDBQT, no atom mapping (M3.3.3-M3.3.5), no integration into the ligand or
  mapping records (M3.3.6). Nothing is written to disk, no command is added, and no G11 value is
  chosen.
- M3.3.2.1 (unreleased) hardens that adapter after an independent consistency review: retained
  hydrogens are every PDBQT atom whose AD4 type starts with `H`, so `REMARK H PARENT` plus
  `REMARK SMILES IDX` must partition the PDBQT atoms exactly; the written text is matched
  against Meeko's exact record spacing and a full torsion-tree walk instead of line prefixes;
  the molecule handed to Meeko is read back from the recorded SD-file bytes and must
  re-serialize to them; and the preparation record is bound by a snapshot digest with
  `conformer_id`, `ligand_state_id` and `net_charge` re-derived before anything is written.
  Two of the seven acceptance-sample hashes changed because their embedded coordinates sit on
  a rounding boundary. These stay byte-level checks: no reconstruction from PDBQT, no atom
  mapping and no record integration (M3.3.3-M3.3.6).
- M3.3.3 (unreleased) adds the dual index and atom mapping library `rnp.docking.mapping`.
  The `dock_atom_mapping` schema, revised before any code, moves to five atom roles (a
  retained hydrogen is a PDBQT atom with its own index, a merged hydrogen repeats its
  owner's index, polar means the AD4 type starts with `HD`/`HS`), adds the required
  per-row `ad4_atom_type`, three hydrogen counts, the four Meeko REMARK facts and the
  required forward and reverse indices; three defects in the first draft were found and
  fixed during implementation. `build_atom_mapping` binds the preparation and the
  written PDBQT, re-derives the Meeko setup facts through the new
  `rnp.docking.pdbqt.read_setup_facts` (the ligand adapter), cross-checks the
  REMARK facts per atom and replays the writer against the recorded SDF. M3.3.3.1
  checks bytes, hashes, protocol, state, conformer and metadata. The selected fragment
  preserves original positions, including separate hydrogen atoms. Symmetric heavy
  atoms keep input order. Frozen atom IDs and elements must match the component table.
  The returned record stays `None` until external reconstruction
  evidence is supplied via `AtomMapping.record_with`; the M3.3.4 rebuild and the M3.3.5
  seven-item cross-check are implemented and unreleased ([docking.md §3.10](docking.md#310-m334-独立重建库),
  [§3.11](docking.md#311-m335-七项互证库)) and `CrossCheck.reconstruction()` supplies that evidence,
  while the builder itself still does not compare the rebuilt molecule with the SDF. A
  built mapping is a derived, cross-checked correspondence, not binding evidence.
  Nothing is written to disk, no command is added, no Vina is introduced, and no G11
  value is chosen.
- v0.4 target scope: suitable co-crystal systems and ordinary noncovalent small molecules only;
  preparation, actual seeded executions, redocking and pose plausibility are recorded separately.
- No native reference means redocking is not applicable; predicted structures need separately
  validated protocols. pLDDT is not sufficient docking eligibility evidence.
- RRA consensus ranks nodes; MCODE identifies modules. Neither substitutes for the other.
- Structure acquisition ([ADR-0005](adr/0005-structure-acquisition-boundary.md)) is implemented in v0.2.0 (library in `rnp.acquire`, command `rnp acquire`). What stays a contract is the rule that receptor and sequence facts come only from records that command froze, so no other module, in particular `rnp dock *`, uses the network. Discovery tools stay optional, read-only and ID-only.

## 14. Release checks and current status

Closed:

- compound/export linkage is enforced; unmatched exports are quarantined, never formal edges;
- no-predictions, below-threshold, invalid-rows, failed and partial runs are separate states;
- zero-intersection runs produce valid empty outputs without invented edges;
- downstream stages refuse incomplete upstream state by default (override recorded);
- code/config identities are separated and parent audit hashes are chained;
- an offline synthetic demo with hand-computed expectations exists;
- R scripts are packaged and resolved from the wheel (`rnp.resources`, tested).

Current release gates and boundaries:

- The v0.1.0 baseline (core CLI, thin Skill, synthetic quickstart and public RA case), v0.2.0
  entry-A slice and v0.3.0 entry-B slice are published. `enrich` and `report` are released and
  covered by the synthetic quickstart.
- v0.4.0 M1-M2 are published as the v0.4.0-alpha.1 pre-release (2026-12-25), together with the
  three R lock files and the exact R 4.5.2 restore path. CI on the release commit, the release
  archives and their checksums are verified; R support is Linux/WSL with exact R 4.5.2 only.
- M3.5 merged via PR #7 (`8ec42ad`). M3.6 is synthetic-only in the development tree.
  M3.7 through M6 remain planned. M3.4.5 and M3.4.6 (including M3.4.6.2) merged
  via PR #4 (`f22d6d3`) and PR #5 (`ea2509e`). M3.4.7 merged via PR #6
  (`7de81e0`), unreleased. M3.3.1, M3.3.2, its M3.3.2.1
  hardening, M3.3.3, M3.3.4, M3.3.5 (and M3.3.5.1), M3.3.6, M3.4.1, M3.4.2, M3.4.3
  and M3.4.4 (synthetic only)
  are implemented and tested in the development tree, unreleased (M3.3.2 is the
  in-memory ligand PDBQT adapter; M3.3.3 is the dual index and atom mapping library;
  M3.3.4 is the independent PDBQT rebuild library; M3.3.5 is the seven-item cross-check library;
  M3.3.6 is the ligand preparation record integration library; M3.4.1 is the synthetic receptor
  preparation contract: `rnp.docking._receptor_decisions` guards one record, `check_links`
  enforces the chain, component, missing-atom and modified-residue policies, and
  `rnp.docking.receptor.validate_receptor_contract` binds one synthetic record to the exact
  offline receptor rule bytes; M3.4.2 is the frozen assembly enumeration library
  `rnp.docking.assembly`, which re-verifies a frozen acquisition directory and the exact
  structure bytes, enumerates the protein and non-protein chain instances named by one explicit
  assembly in mmCIF (`ASSEMBLY_WANTED`) under the protocol chain policy and `declared_chains`,
  validates `oper_expression` format and the single `id=1` `identity operation` row, validates
  entity and chain identifier syntax and rejects an unknown `entity.type` instead of classifying
  it as non-protein, rejects missing or malformed atom `label_asym_id` directly, requires
  explicit `label_entity_id`, `auth_asym_id` and `label_comp_id` without `?`/`.`, records
  coordinate-less instances without an identity conflict, and returns a
  `dock_assembly_enumeration` record that blocks symmetry expansion, multiple models,
  missing instances or identity drift). M3.4.2 does not expand symmetry, prepare a
  receptor or run the integration checks itself.
  M3.4.3 adds `rnp.docking.components` and `rnp.docking._component_decisions` with two independent
  schemas (`dock_component_rule` for offline `explicit_per_component` rule bytes and
  `dock_component_decisions` for the decision record): each non-protein occurrence
  `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)` of the enumerated assembly gets one row
  with `decision`, `policy`, `reason` and bound `rule` reference (null for self-describing
  `remove_all`/`retain_all`/`extract_separately`). Non-native category membership comes only from
  caller `component_classes` (unmapped non-native `comp_id` raises `InputError`, no hardcoded
  chemistry lists), native control comes from both `control_comp_id` and `control_label_asym_id`
  and is recorded `separated` (kept separately by locator, never kept in the receptor), and
  critical cofactors whose matched rule entry has `template: null` block. Rule bytes are checked
  for presence, bytes type, SHA-256, strict JSON, schema, internal `rule_id`/`rule_version`/
  `category` identity and duplicate rule keys; uncovered instances and failed rule bundles
  produce `blocked` rows and a `blocked` record rather than silent keep/remove. Its `decided`
  status is component-decision resolution only, not `dock_receptor_preparation.prepared`.
  `replay_component_decisions` re-derives everything from frozen originals, protocol and rule
  bytes and rejects any candidate mismatch (or non-`InputError`-guard issue) with `InputError`.
  Before extracting occurrences, the second acquisition read must match the
  enumeration's record SHA-256 and structure path and digest. The actual bytes
  are hashed again before parsing. Any drift raises `InputError`. The shared
  JSON reader rejects unpaired surrogates in keys and values and catches
  recursion errors during parsing and decimal conversion. Component rule
  decoding failures block the affected class. Replay bounds diagnostic
  rendering for malformed candidate status and problem values. Before validation,
  replay copies nested candidate mappings into dictionaries without coercing keys
  or numeric values. Cycles and recursion overflow raise `InputError`.
   All other entry arguments follow the same explicit-error rule: oversized or
   unprintable `pdb_id`, `accession`, `declared_chains` values or keys, and oversized
   or cyclic `protocol` values raise `InputError` (never a bare `ValueError` from
   `repr` or a schema error message). `validate_protocol`, `validate_document` and
   `load_config` share `oversized_numbers` / `describe` and report field paths.
  M3.4.4 adds `rnp.docking.residues` and `rnp.docking._residue_decisions` with two
  independent schemas (`dock_residue_rule`, `dock_residue_decisions`). It replays
  M3.4.3 component decisions, binds the second structure read to the same snapshot,
  supports `missing_atom_policy="block"` and `alternate_location_policy=
  "explicit_per_residue"` only, assigns offline protonation templates for HIS, CYS
  and observed chain termini (plus explicit rule matches), handles nonstandard
  residues under `block` or `explicit_template_only` with template heavy-atom
  coverage checks, and checks kept cofactor template names and coverage against
  the bound protonation bundle's template catalog without mixing conformers.
  Its four residue arrays mirror `dock_receptor_preparation` verbatim for M3.4.7;
  `decided` is not `prepared` and M3.4.4 itself produces no PDB/PDBQT output.
  M3.4.4.1 hardening keeps any matched-but-unusable protonation template on a
  non-required residue blocking (`protonation_template_unavailable` instead of a
  silent missing assignment row), raises `InputError` with file and 1-based
  `atom_site[i]` index on malformed non-protein atom rows instead of skipping
  them, rejects non-path `directory` arguments and non-canonical UniProt
  `accession` or non-UTF-8-encodable `assembly_id` strings with `InputError`, and
  escapes lone surrogate keys via `rnp.errors.safe_text` in numeric/schema error
  paths so `as_json_error` output always encodes as strict UTF-8.
  M3.4.7 links these stage records through `check_links`.
  M3.4.5 (merged to `main` unreleased via PR #4) adds `rnp.docking.receptor_outputs` and
  pure-stdlib `rnp.docking._receptor_io`, plus the `dock_receptor_template` schema and
  the 19th required `preparation.receptor.receptor_template_rule` protocol field
  (`nullable_rule_reference`; `null` required when no template bundle is bound).
  `prepare_receptor` replays M3.4.3/M3.4.4 candidates, loads a closed offline
  `ResidueChemTemplates` (`ambiguous={}`) with `set_template` covering every input
  residue so no CCD network fetch is reachable, runs `allow_bad_res=False` with no
  deletion options and bundle-bound `mk_prep`, and builds the PDB from the same
  non-ignored `molsetup` atom loop as Meeko's rigid `write_from_polymer` PDBQT.
  Explicit modification and protonation assignments must each resolve to the same
  template when both apply. Atom names must be unique within each template. Before
  and after writing, check template identity, atom indices, elements and hydrogen
  retention against the bound template and merge policy. Compare PDBQT types and
  signed three-decimal charges to the pre-write values. Re-read both byte streams
  to check fixed columns and row equality. The preparation library verifies
  every source heavy atom maps once and marks template-added hydrogens explicitly,
  projects rows into `dock_receptor_preparation` (7-field component rows, exact schema
  iff reason codes plus `preparation_failed` on prep failure, null outputs when
  `blocked`), self-checks with `receptor_decision_problems`, and supports full
  `replay_receptor_preparation`. Meeko/RDKit stay lazy and version-checked against
  `tool_versions`; outputs stay in memory (disk write M3.6) and only `prepared` means
  the offline dual-output contract held, never G11 validation.
  No docking,
  redocking or pose-QC commands are implemented. The optional
  `dock` extra stays isolated from default installation and CI, and `vina` is not introduced.
  Windows native R still has the separately tracked `0xC0000005` limitation.
  M3.4.6 (merged, unreleased) adds the independent
  `dock_receptor_atom_mapping` and `dock_receptor_cross_check` schemas (both in
  `LINK_RECORD_SCHEMAS` since M3.4.7), `rnp.docking.receptor_mapping`
  (`build_receptor_mapping`, `replay_receptor_mapping`, `mapping_snapshot_sha256`,
  `RECEPTOR_MAPPING_REASON_CODES`, `ReceptorAtomMapping`) and
  `rnp.docking.receptor_crosscheck` (`cross_check_receptor_outputs`,
  `RECEPTOR_CROSS_CHECK_REASON_CODES`, `CROSS_CHECK_NAMES`, `ReceptorCrossCheck`),
  tightening `parse_pdb_atoms` to `ATOM` rows + one final `END`, binding M3.4.5 source
  coordinate checks to Euclidean `tolerances.prepared_coordinate_angstrom`, and adding
  required `tolerances.receptor_output_coordinate_angstrom` (`0 < value < 0.001`,
  synthetic `0.0005`). Cross-check evaluates eight fixed item-by-item checks plus
  coordinates, recomputes source-to-template pairing and locked Meeko AD4 types from the
  replayed input plan and hash-bound template bundle (supporting template-renamed heavy
  atoms), verifies hydrogen mapping-row declarations, uses the canonical UTF-8
  `mapping_sha256`, and never promotes `not_evaluable` to `passed`; `mapped`/`passed` are
  not G11 approval, and neither module is linked by `check_links` or writes to disk.
  In M3.4.6.2 all three stages share decimal-coordinate distance arithmetic and
  verify the installed tool versions against the protocol before frozen input I/O.
  Mapping matches heavy atoms within each residue by element and position before
  considering a unique name for single-file drift. Hydrogen owners use output names
  so template permutations keep the correct source identities. Cross-checking guards
  integer index types before lookup and independently verifies template assignments.
- M3.4.7 (`rnp.docking.receptor_integration`) composes the six synthetic stages.
  `dock_receptor_integration` binds stage records, chain declarations, protocol,
  rule and template bytes and usable outputs. The record-only link checks group
  evidence by receptor and assembly, reuse the assembly by digest and preserve
  legacy preparation-only inputs. Complete replay rebuilds from frozen inputs
  and compares the result including both output byte strings and diagnostics.
  Any downstream failure blocks the final preparation and withholds both files.
  The link validator reconciles assembly inventories, entity IDs and per-residue
  templates. It shares upstream failure-code derivation with the preparation
  writer. Source coordinates still require independent frozen-input replay.
- M3.5 (`rnp.docking.search_box`) replays the synthetic receptor and integrates
  ligand inputs before deriving axis-aligned bounds from the frozen control
  or the selected mapped site residues. It checks each conformer's PDBQT
  extent with per-face clearance. `dock_box_evidence` binds the existing
  `dock_box`, receptor summary and ordered ligand records. The fourteenth
  link kind is required for boxes paired with integrated receptor evidence.
  Record checks compare the native heavy-atom inventory and recompute each
  ligand span from the matching PDBQT rebuild, including retained hydrogens.
  Selected source coordinates must round-trip their mmCIF decimal tokens.
  Record checks re-derive geometry and blocking decisions. Full replay also
  re-extracts the original coordinates and ligand spans. No task generation,
  file export, Vina execution or real-system preparation is included.
  See [the search box contract](docking.md#320-m35-合成搜索盒).
- M3.6 routes `dock prepare` lazily to `rnp.docking.prepare`. A strict
  [plan](../schemas/dock_prepare_plan.schema.json) pins G10, acquisition,
  protocol and rule bytes. Each task has a separate directory and link scope.
  Root JSONL files concatenate rows in task ID order. They may repeat shared
  evidence and are unsuitable as one global link scope. The audit counts rows.
  `_prepare_audit.finish` records tool versions, available binary hashes and
  output hashes. Recheck the manifest against its in-memory copy, bind each
  task to its requested source and seed, and verify shared receptor evidence.
  The receptor integration summary controls which files may be published.
  Linux uses an atomic no-replace rename and fails closed if unavailable.
  See [the synthetic CLI contract](docking.md#321-m36-合成准备命令).

Closed with enrichment: explicit background enforcement, mapped-vs-statistical background
recording, **engine-effective foreground/background sets with hashes and counts**, a distinct
`no_ontology_annotation` outcome, complete tested-term tables, no-hit vs failure separation,
mapping loss, and an independent synthetic hypergeometric/BH benchmark
([acceptance evidence](enrich-acceptance.md)).
Closed with report: hash-verified stage readings **and parent links**, hash-verified side artifacts
it actually reads (exclusions/conflicts/Venn/enrichment views), artifact list in the audit, "not
run" handling, partial override, and evidence-bound wording.
Closed with release hardening: explicit compound IDs are reserved before automatic allocation,
persisted, and conflicting IDs are refused; **every non-zero R process status is propagated** (a
normal-looking meta cannot turn a crash/kill into success); CI installs Python from `uv.lock`, R
from `renv.lock`, and README/CI share one quickstart config (`examples/quickstart/run.yaml`).
