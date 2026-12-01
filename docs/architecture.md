# Architecture

> Status: current implementation plus explicitly marked target contracts. Updated 2026-10-19.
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
  companion layer outside the default CLI/wheel/CI; minimal controlled noncovalent docking is
  deferred to v0.4.
- No raw LC-MS processing, ADMET model training, QSAR or broad receptor/chemistry support in these releases.
- No claims of biological validation; the output is *predicted association* and *annotation overlap*.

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
| `rnp.config` | load YAML/JSON, validate against `schemas/run.schema.json`, resolve paths relative to the config file |
| `rnp.errors` | exit-code contract (`0/2/3/1`) and user-facing messages |
| `rnp.provenance` | SHA-256, environment capture, `run_manifest.json` |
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
| `rnp.analysis.parents` | parent-stage status/hash checks and refusal semantics |
| `rnp.output` | staged, atomic output directories; no silent overwrite |
| `rnp.resources` | packaged resource lookup (schemas/R scripts) in source tree and wheel |
| `rnp.acquire` | structure/sequence acquisition (ADR-0005, extended by ADR-0006): injectable HTTP transport (the only module that imports a networking library), one classified record per retrieval, frozen files plus `acquisition_record.json`, offline verification; exposed as the `rnp acquire` command in `rnp.cli` |
| `rnp.structures` | entry-A structure registration (docs/upstream.md, section 8): RDKit adapter (imported lazily; optional extra `chem`), persistent structure registry, submission-log binding, `compound_structures.tsv` rows and audit counts, cross-table checks |
| `rnp.metabolites` | entry-B processed-metabolomics registration, adduct mass conversion (`rules/adducts.yaml`), PubChem structure resolution (ADR-0006, reusing `rnp.acquire.transport`), RDKit monoisotopic mass reconciliation, offline `--verify` and compound-registry bridge (`rnp metabolites import`, `rnp structures resolve`, `rnp ingest compounds --metabolites`) |
| `rnp.analysis.*` | report CLI (pending); MCODE/topology later, independently validated |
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
├── enrichment/           # (planned) result table + meta from R
└── report.md             # (planned)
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

## 10. Provenance

Implemented: the manifest separates **code identity** (package version, commit, dirty flag, root)
from **config identity** (config path, SHA-256, config-repository state), lists every consumed input
with its hash, records parent-stage audit files with their SHA-256, and carries a `stage_status`.
`rnp manifest --check-inputs` re-hashes recorded inputs and reports drift.
Remaining limitation: reference-data *files* are not yet bound by hash (only user-supplied version
strings), and the lock file / controlled R environment record is still pending.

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

## 13. Accepted extension contracts (partly implemented)

- v0.2 / v0.3: confirmed lists (entry A, v0.2.0) and processed metabolomics annotations (entry B,
  v0.3.0) converge on stable compound/structure identity, separate feature/group occurrences,
  auditable structure resolution and explicit selection. See [upstream.md](upstream.md) sections 8 and 9.
- A reviewed candidate-pair table binds target identity, evidence, suitable receptor/site and controls.
- v0.4 (deferred from v0.3): suitable co-crystal systems and ordinary noncovalent small molecules only; preparation,
  actual seeded executions, redocking and pose plausibility are recorded separately.
- No native reference means redocking is not applicable; predicted structures need separately
  validated protocols. pLDDT is not sufficient docking eligibility evidence.
- RRA consensus ranks nodes; MCODE identifies modules. Neither substitutes for the other.
- Structure acquisition ([ADR-0005](adr/0005-structure-acquisition-boundary.md)) is implemented in v0.2.0 (library in `rnp.acquire`, command `rnp acquire`). What stays a contract is the rule that receptor and sequence facts come only from records that command froze, so no other module, in particular `rnp dock *`, uses the network. Discovery tools stay optional, read-only and ID-only.

## 14. Release checks: closed in the 2026-10-19 slice, and still pending

Closed:

- compound/export linkage is enforced; unmatched exports are quarantined, never formal edges;
- no-predictions, below-threshold, invalid-rows, failed and partial runs are separate states;
- zero-intersection runs produce valid empty outputs without invented edges;
- downstream stages refuse incomplete upstream state by default (override recorded);
- code/config identities are separated and parent audit hashes are chained;
- an offline synthetic demo with hand-computed expectations exists;
- R scripts are packaged and resolved from the wheel (`rnp.resources`, tested).

Still pending (do not claim released):

- a validated Skill layer and a public scientific case with verified data terms
  ([checklist](public-case-checklist.md), [candidate sources](public-case-sources.md)); the thin
  `skills/np-workflow/SKILL.md` draft is not claimed validated;
- recorded CI evidence that `renv.lock` restores on a clean runner (the lock exists and was
  generated from a separately verified clean library);
- docking/upstream contracts (design only).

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
