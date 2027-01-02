# Changelog

All notable changes to this project are documented here.
Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versioning: [SemVer](https://semver.org/).

## [Unreleased]

- Harden synthetic preparation against task swaps, incorrect early blockers,
  changed input paths and staged output substitution. Preserve late receptor
  diagnostics and refuse concurrent destination creation on Linux.

- Add offline `rnp dock prepare` for synthetic fixtures (M3.6). Verify G10 and
  frozen inputs against a closed preparation plan, isolate each conformer,
  preserve blocked tasks and publish hashed evidence to a fresh directory.
  Uses the existing `dock` extra. G11 decisions and real preparation remain pending.

- Add M3.1 protocol validation, content-derived protocol IDs and offline G10 review replay.
  Seven JSON Schemas cover the protocol and planned preparation artifacts. This library
  introduces no scientific defaults, preparation commands or docking runs.
- Harden the M3.1 contracts (M3.1.1) after an independent consistency review. The protocol must
  bind the identity (id, version, SHA-256) of every external rule, model, template map or decision
  record its policies rely on, states the project's 30 Å box advisory and the multiplier rounding,
  and declares the box padding definition; the effective exhaustiveness of an oversized box is
  computed in exact decimal arithmetic. Candidate ligands and the frozen native control now carry a
  source-discriminated identity, receptor residue rows name their chain instance, frozen files are
  referenced relative to the acquisition directory, and boxes and tasks record the oversize
  advisory and the effective sampling budget. JSON that rnp reads back is decoded by one strict
  decoder that also refuses decimals which are not exactly a double, schema patterns must match
  the whole string, parent-stage manifests and audits are decoded as strictly as top-level ones,
  a drifted in-memory run config is refused, and a read-only cross-record link check replaces the
  earlier schema-only joint fixture. No new dependency, no scientific default, no command.
- Add the M3.2 ligand state and conformer library (`rnp.docking.ligand`, with 16 new toolkit
  primitives in `rnp.structures.chem`). It resolves a registered candidate or the frozen native
  control to a content-derived `ligand_state_id` and prepares one conformer with a content-derived
  `conformer_id`, returning the record and SD-file bytes without writing to disk. The ligand
  preparation schema adds the frozen control's `outputs.crystal_reference` and `native_control`
  facts, and two reason codes (`control_bonds_incomplete`, `stereo_unspecified`);
  `net_charge_change_declared` no longer forces an integer `net_charge` on a blocked record.
  Policies are executed mechanically from the locked protocol, unsupported policies are refused
  explicitly, and no G11 value is chosen. No new dependency, no command, no PDBQT generation.
- Harden the M3.2 ligand state and conformer library (M3.2.1) after an independent consistency
  review. `LigandState` now records the protocol it was resolved under, and `prepare_conformer`
  refuses a state resolved under any other protocol; before anything is embedded or recorded, the
  state identity (`ligand_state_id`) is re-derived from the actual molecule and the frozen
  control's crystal reference is re-fingerprinted, so an edited molecule, a moved reference or a
  hand-built state is refused; frozen-control mmCIF parsing requires the declared PDB ID and
  accepts only plain signed integer `_chem_comp_atom` charges; every record, including one blocked
  before embedding, now carries the embedding seed and the protocol embedding parameters, and
  `check_links` re-derives `conformer_id` from them and compares `net_charge` with the registered
  or native-control reference charge; when a protocol selects a fragment, the stereo policy judges
  the fragment's perceived stereo status. The ligand preparation schema adds the required
  `native_control.component_net_charge`. No new dependency, no command, no file written.
- Record the Q11-A through Q11-E decision for the M3.3.1 dependency and licensing slice. Add a
  separate optional `dock` extra gated by a `Python >=3.12` marker with Meeko 0.9.0, RDKit over
  the existing `chem` range, SciPy 1.18.1, Gemmi 0.7.5 and tqdm 4.70.2. The formal target is
  Linux/WSL2 x86_64 CPython 3.12, with Windows exploratory only. Add `THIRD_PARTY_NOTICES.md`
  and `docs/software-licenses.md` while keeping RNP code under MIT and third-party packages
  unbundled: Meeko is recorded as LGPL-2.1 with its upstream declaration difference preserved,
  and its wheel's ProDy v2.6.1-derived parser is recorded under ProDy's MIT notice. M4 should
  prefer Vina Python bindings in principle, but Vina is not introduced or pinned here. No
  `rnp dock *` command or real-system preparation is added. Q1-Q10 remain open.
- Require explicit `preparation.meeko` settings and Meeko 0.9.0 package provenance in unreleased
  docking protocols. Recompute `protocol_id` after supplying the new fields. Tighten atom origin,
  REMARK, reconstruction, native-control count and coordinate tolerance checks. Exercise the
  optional Python API on synthetic molecules only.
- Add the M3.3.2 ligand PDBQT adapter (`rnp.docking.pdbqt`, exported from `rnp.docking`; the only
  package module that imports Meeko, lazily inside the function). `write_ligand_pdbqt` converts one
  prepared ligand conformer into exact PDBQT bytes in memory under the locked protocol: the 14
  `preparation.meeko` settings pass unchanged to `meeko.MoleculePreparation`, three fixed writer
  constants pass to `PDBQTWriterLegacy.write_string`, and the written text is checked structurally
  (allowed record types, 79-column ATOM lines with documented column positions, serial equal to
  line position, finite coordinates/occupancy/temperature/charge matching their column text, a
  final `TORSDOF <integer>`) and against the required REMARKs (`SMILES`, `SMILES IDX`, `INDEX MAP`,
  plus `H PARENT` when polar hydrogens are retained), with `repeat=2` comparing regenerated bytes.
  Blocked results carry the `dock_atom_mapping` reason codes (`preparation_failed`,
  `multiple_molecule_setups`, `unsupported_pseudoatom`, `missing_pdbqt_remark`); environment and
  input problems raise `InputError`, including `DockUnavailable` when Meeko is missing. Pseudo
  atoms and out-of-range coordinates are blocked or refused, never silently produced.
  `rnp.structures.chem` (still the only RDKit adapter) gains `smarts_atom_count` and the
  `quiet_toolkit()` logging context. Nothing is written to disk; no receptor, box, task or command;
  no Vina; no G11 value chosen; atom mapping and record integration stay with M3.3.3-M3.3.6.
- Harden the M3.3.2 ligand PDBQT adapter (M3.3.2.1) after an independent consistency review.
  Retained hydrogens are now every PDBQT atom whose AD4 type starts with `H` (Meeko 0.9.0
  writes one `REMARK H PARENT` pair per retained hydrogen of any type, while `REMARK SMILES
  IDX` covers only the heavy atoms of the SMILES), the REMARK records are checked as a
  partition (`SMILES` once with a parseable value, `SMILES IDX` first column exactly 1..N,
  `INDEX MAP` unchanged, and the `H PARENT` children plus the SMILES IDX serials covering
  every PDBQT atom exactly once), and oversized REMARK and branch integers become blocked
  results instead of a raw `ValueError`. The written text must now match Meeko's exact record
  spacing and a full torsion-tree walk (`ROOT`/`ENDROOT` whole lines, `BRANCH`/`ENDBRANCH` in
  Meeko's `%3d %3d` spacing, a parent in the immediately enclosing rigid group, the next
  serial and its `ATOM`, and matching `ENDBRANCH` pairs). Pair REMARK keywords require a
  separator before their values, including on continuation lines. `TORSDOF` must equal the
  branch count unless the Meeko setup supplies `torsions_org`. In that case the count must
  match `torsions_org` and exactly one Flexibility Score must match the setup. The molecule
  handed to Meeko is read back from the recorded SD-file bytes (`preparation.files["ligand_sdf"]` must hash to
  `outputs.ligand_sdf.sha256`) with the new `chem.molecule_from_sdf` primitive and must
  re-serialize to the same bytes, so the PDBQT is a function of the recorded SD bytes and the
  protocol only. The preparation record is bound by a new `record_snapshot_sha256`, and the
  new public helpers `preparation_record_problems` and `conformer_identity_problems` re-derive
  `conformer_id`, `ligand_state_id` and `net_charge` before anything is written; every problem
  raises `InputError` naming the field. The seven acceptance samples become a replayable
  fixture (`tests/unit/dock_pdbqt_samples.py` with full synthetic inputs and SHA-256
  literals); two sample hashes changed because their embedded coordinates sit on a rounding
  boundary, and the other five are unchanged. `rnp.structures.chem` also gains
  `smiles_atom_count`. Nothing is written to disk; no Vina, no command; no G11 value chosen;
  atom mapping, record integration and disk writes stay with M3.3.3-M3.3.6 (planned).
- Add the M3.3.3 SDF↔PDBQT dual index and atom mapping library (`rnp.docking.mapping`,
  exported from `rnp.docking`). The `dock_atom_mapping` schema is revised before any code:
  five atom roles replace the earlier three (`polar_hydrogen` is retired) — a retained
  hydrogen is a PDBQT atom with its own `pdbqt_atom_index`, a merged hydrogen is not a
  PDBQT atom and repeats its owner's index, and polar means the AD4 type Meeko assigns
  starts with `HD`/`HS`; rows gain the required `ad4_atom_type`, `atom_counts` gains
  `pdbqt_polar_hydrogens`, `pdbqt_nonpolar_hydrogens` and `merged_hydrogens`,
  `pdbqt_remarks` records the four Meeko REMARK facts (`smiles`, `smiles_idx`,
  `index_map`, `h_parent`, 1-based exactly as Meeko writes them), and the required
  top-level `sdf_to_pdbqt` and `pdbqt_to_sdf` indices give one entry per SDF atom and
  one per PDBQT atom. The source-atom definition is confirmed by the researcher: a
  registered ligand's source atoms are the registered state SMILES as parsed (heavy
  atoms and the hydrogens the SMILES writes explicitly), a frozen control's are the
  mmCIF `_chem_comp_atom` rows of the control component. The schema stays at
  `schema_version` 1.0 and unreleased, so unreleased development fixtures move to the
  five-role vocabulary and nothing else is re-derived; three defects in the first draft
  (an unsatisfiable role, a `oneOf` misplaced inside `properties`, an unreachable
  reason-code branch) were found and fixed during implementation. `build_atom_mapping`
  binds the preparation and the `written` PDBQT, re-derives the Meeko setup facts
  through the new `rnp.docking.pdbqt.read_setup_facts` (the only Meeko call site),
  and cross-checks the REMARK facts per atom. M3.3.3.1 binds the written bytes to the
  preparation by exact replay, rejects conflicting paths and invalid coordinate evidence,
  and verifies REMARK pairs against mapping rows. Selected fragments preserve original
  indices, including explicit hydrogen atoms. Symmetric heavy atoms keep input order.
  Frozen-control atom IDs and elements must match the frozen ordered component table.
  Because the seven cross-checks (M3.3.5) were not built yet when this slice landed — the
  independent rebuild (M3.3.4) exists but is not compared with the SDF by the builder — the
  builder returns a mapping whose `record` is `None`; `AtomMapping.record_with` accepts
  externally produced reconstruction evidence and only then returns the `prepared`
  record, and the builder never fabricates evidence or emits a `blocked` record.
  `atom_count_problems` derives every count from the rows, and the cross-record link
  checks add the registered `idx:<source_atom_index>` rule and the frozen-control heavy
  and hydrogen bounds. The joint acceptance fixture fixes observed literals for the
  seven samples times four hydrogen merge settings = 28 cells (PDBQT hashes, eight
  counts, per-atom roles, indices, source ids and AD4 types), observed twice in two WSL
  processes. A built mapping is a derived and cross-checked correspondence, not binding
  evidence: nothing is written to disk, no command, no Vina, no G11 value chosen;
  the seven cross-checks and record integration stay with
  M3.3.5-M3.3.6 (then not started; the independent rebuild is the following entry and the
  seven cross-checks a later one).
- Harden independent PDBQT reconstruction (M3.3.4.1). The unreleased 1.0 report now
  requires a nullable flexibility score and, for successful rebuilds, the original one-based
  SMILES IDX and H PARENT pairs. Regenerate earlier development reports from the PDBQT bytes.
  Validation replays graph and stereo perception with RDKit and checks branch order and bonds.
  Reject damaged fixed columns, control characters and malformed score records. Malformed
  REMARK tokens take precedence over missing information.
- Add the M3.3.4 independent rebuild library (`rnp.docking.rebuild`, exported from `rnp.docking`:
  `LigandRebuild`, `rebuild_ligand_from_pdbqt`, `REBUILD_REASON_CODES`, `REBUILD_STATUSES`).
  `rebuild_ligand_from_pdbqt(pdbqt: bytes)` accepts only `bytes` and rebuilds one ligand molecule
  from the exact PDBQT bytes alone (ATOM records, the torsion tree, TORSDOF and the `REMARK SMILES`,
  `REMARK SMILES IDX` and `REMARK H PARENT` records) with its own reader, deliberately independent
  of the writer-side parser. It never reads the prepared SDF, the Meeko setup facts or an atom
  mapping; the SDF is reserved for the later comparison (M3.3.5) and appears in tests only as a test
  oracle.
  The new `schemas/dock_pdbqt_rebuild.schema.json` (1.0, unreleased) was written before any code and
  keeps three statuses apart: `rebuilt` (a molecule was built and every internal check passed),
  `failed` (the bytes were read but contradict themselves or cannot be parsed:
  `pdbqt_reconstruction_mismatch`, `stereo_conflict`, `unsupported_pseudoatom`) and
  `insufficient_information` (the structure records are intact but a needed REMARK is absent:
  exactly `missing_pdbqt_remark`), so an unexecuted or failed rebuild can never be recorded as
  rebuilt. The reason codes are a subset of the atom-mapping vocabulary (pinned by a cross-schema
  test), and the report was not then a `check_links` record kind (it later became one of the optional `LINK_RECORD_SCHEMAS` kinds in M3.3.6).
  Stages: structure records, atom types, REMARK records (a damaged keyword is a defect, never a
  present record), graph (REMARK indices validated before any atom is looked up, every PDBQT atom
  covered exactly once, element/AD4-type agreement, hydrogen typing, one connected component, every
  BRANCH a bond) and stereochemistry perceived from the coordinates against the REMARK declaration.
  Meeko 0.9.0 facts encoded include the second-column serial of `SMILES IDX` and the explicit `[H]`
  atoms Meeko keeps in `REMARK SMILES`. `rnp.structures.chem` gains six primitives
  (`kekulized_copy`, `molecule_from_graph`, `smiles_stereo_copy`, `stereo_from_3d_copy`,
  `molecule_from_smiles_with_hydrogens`, `component_count`); Meeko is never imported.
  Review before acceptance found eight defects in the first implementation (RDKit exceptions
  escaping for out-of-range REMARK indices, a legitimate explicit-`[H]` SMILES failing, a damaged
  keyword counted as present, duplicated SMILES indices accepted, branches recorded in closing
  order, hydrogen typing limited to H PARENT children, multi-fragment graphs accepted, an
  under-strict report check) and had them fixed inside this slice, each with a regression test.
  Tests: literal PDBQT texts, the 28 cells of the M3.3.3 sample grid, 28 frozen report literals
  observed in two WSL processes and replayed, fourteen synthetic molecule classes compared with the
  prepared SDF molecule as a test oracle, and two cross-schema tests; Meeko tests are skipped on
  Windows by design and run in the locked WSL environment. Nothing is written to disk, no command,
  no Vina, no G11 value chosen; the seven cross-checks (M3.3.5) are the following entry and record
  integration (M3.3.6) had not started yet at that slice (implemented in the M3.3.6 entry).
- Harden seven-item cross-checks (M3.3.5.1). Validate rebuild evidence and file digests
  before comparison. Check graph, stereo, charge, count and coordinate evidence against
  reported verdicts and reject oversized integers before arithmetic. The unreleased 1.0
  schema now constrains deviation and charge model numbers.
- Add the M3.3.5 seven-item cross-check library (`rnp.docking.crosscheck`, exported from
  `rnp.docking`: `CHECK_NAMES`, `CHECK_VERDICTS`, `CrossCheck`, `cross_check_ligand`,
  `cross_check_record_problems`; `evaluate_cross_check` is also importable from the module). It
  compares the source structure, the prepared SDF molecule, the written PDBQT, the re-derived
  atom mapping and the molecule independently rebuilt from the PDBQT under seven named checks
  that match the atom mapping record's reconstruction booleans (`stereo_match` is spelled
  `stereochemistry_match`): heavy-atom graph, bond orders, aromaticity, formal charges, partial
  charges, stereochemistry and atom counts, plus a separate coordinate comparison against the
  protocol's prepared-coordinate tolerance. Each check keeps its own verdict (`passed`, `failed`
  or `not_evaluable`), parties, reason codes, differences and evidence in the new
  `schemas/dock_cross_check.schema.json` (1.0, unreleased, written before the code); the overall
  status is `passed` only when all seven checks and the coordinate comparison pass. The partial
  charge check recomputes the protocol's charge model (toolkit Gasteiger or zero) on the SDF
  molecule without Meeko and accepts a written charge within half a unit of the last written
  decimal (0.0005 plus floating-point noise); a `gasteiger` molecule containing Mg, Ca, Mn, Fe, Zn
  or Se has no independently recomputable model and is not evaluable. `cross_check_ligand` binds
  its inputs first (atom mapping re-derived through `build_atom_mapping`, rebuild re-executed on
  the exact PDBQT bytes) and writes nothing to disk; `CrossCheck.reconstruction()` returns the
  nine-key comparison `AtomMapping.record_with` takes; `cross_check_record_problems` checks a
  report against its schema and its own arithmetic. `rnp.structures.chem` gains one primitive,
  `gasteiger_charges`; Meeko is never imported by the new module. Tests: a 28-cell acceptance
  fixture of canonical report digests and summaries observed twice in two WSL processes, fourteen
  extra molecule classes, real-cell tamper and rebuild-failure paths, synthetic parties and one
  mutation per check on Windows without Meeko, and four cross-schema agreement tests; the
  independent reference comparison of the 28 cells and the locked-environment regression are
  recorded in `docs/project-plan.zh-CN.md`. No command, no Vina, no G11 value chosen; `build_atom_mapping` itself keeps
  `AtomMapping.record` as `None` (the M3.3.6 integration library supplies the complete
  mapping record).
- Harden ligand record integration (M3.3.6.1). Bind blocked PDBQT outcomes to the original
  preparation and writer settings. Check the integration object's status, reasons and notes
  during replay. Compare mapping, rebuild and cross-check evidence across records and reject
  oversized integers before formatting errors. A mapping without a PDBQT file must be blocked
  and cannot claim a reconstruction.
- Add M3.3.6 ligand preparation record integration (`rnp.docking.integration`, exported
  from `rnp.docking`: `LigandIntegration`, `integrate_ligand_preparation`,
  `replay_ligand_integration`; `LINK_RECORD_SCHEMAS` also exported). It combines the final
  ligand preparation record (with `outputs.ligand_pdbqt` filled), the complete atom mapping
  record, the independent rebuild report and the seven-item cross-check report into a
  consistent `prepared`/`blocked` bundle without writing to disk. Input binding re-checks
  the preparation record snapshot and derived identifiers, re-hashes the exact SDF (and
  frozen-control crystal reference) bytes, replays `write_ligand_pdbqt` byte-for-byte and
  re-derives mapping, rebuild and cross-check. Status propagation never turns `not_evaluable`
  into a match: cross-check `passed` maps to `prepared` records; `failed` or `not_evaluable`
  maps both records to `blocked` with the cross-check reason codes while keeping
  `cross_check_status` distinct; a blocked PDBQT write blocks both records without rebuild
  or cross-check reports. The unreleased `dock_ligand_preparation` 1.0 reason-code enum
  widens from 9 to 19 codes (the union with the mapping/rebuild/cross-check vocabulary) so
  propagated codes survive intact; the other three schemas only update boundary
  descriptions. `replay_ligand_integration` re-runs the whole integration from the bound
  originals and compares every leaf in canonical JSON (capped at 50 differences per record
  with an exact remainder), catching record edits that pass their own self-checkers.
  `AtomMapping.blocked_record` is added; `build_atom_mapping` still returns `record=None`.
  `check_links` accepts the optional `dock_pdbqt_rebuild` and `dock_cross_check` keys via
  `LINK_RECORD_SCHEMAS` (seven keys; `RECORD_SCHEMAS` and five-kind behaviour unchanged),
  checking report self-consistency, protocol binding, file hashes/paths, rebuild pairing,
  nine-key reconstruction equality, status/reason-code propagation and cross-record atom
  counts; `check_links` still enforces M3.1's receptor link for frozen controls. Tests and
  acceptance: a 29-row self-contained literal fixture (28 passing grid cells plus a real
  `[Mg+2]` `gasteiger` `not_evaluable` -> `blocked` cell) observed in two WSL processes with
  identical output and an independent reference check (0 problems, byte-identical across
  processes), plus synthetic and real-chain unit, tamper, reason-code and downstream-task
  blocking tests. No command, no Vina, no G11 value chosen, no real system.
- Add the M3.4.1 synthetic receptor preparation contract (`rnp.docking.receptor`, exported
  from `rnp.docking`: `validate_receptor_contract`). `validate_protocol` checks every receptor
  and ligand rule reference: one `(rule_id, rule_version)` binds exactly one `content_sha256`,
  different rule IDs may share identical bytes and one rule ID may have several versions.
  `check_links` runs the new single-record semantic guards (`rnp.docking._receptor_decisions`):
  retained-chain duplicates and conflicting chain identities, component instances reused across
  categories or carrying conflicting decisions, residue chain membership, duplicate locators
  and two-way agreement between the `(label_asym_id, entity_seq_id)` and
  `(label_asym_id, auth_seq_num, ins_code)` identities, selected alternate-location membership,
  PDB/PDBQT output path collisions and reason-code order, with deterministic
  `receptor[receptor_id/assembly_id]` details. It also enforces the protocol chain policy
  (`declared_receptor_chain_only` keeps one chain), the `remove_all`/`retain_all` component
  policies and `blocked` for missing atoms and modified residues under `block` policies. The
  receptor schema allows only `retained` or `blocked` for a residue with missing heavy atoms
  (deletion is not representable), accepts only heavy-atom spellings in `missing_atoms`
  (hydrogen and metal spellings such as `HG` are refused: an ion is a separate component
  instance) and requires a non-blank nonstandard residue template. `validate_receptor_contract`
  additionally requires a `synthetic_fixture` source, the full-assembly chain policy, explicit
  per-component and per-residue decisions and `block` for missing atoms, verifies the exact
  offline rule bundle keyed by `(rule_id, rule_version)` against the bound hashes (missing,
  extra, empty, non-bytes or mismatched content is refused), refuses a `prepared` record whose
  PDB and PDBQT hashes are identical, and returns the bound protocol ID for a valid `prepared`
  or `blocked` record. The linked synthetic fixture keeps the declared-chain-only default
  protocol and its derived protocol ID; the two-chain mutation cases select
  `full_assembly_protocol()` explicitly. Hash agreement proves byte identity only, never rule
  meaning, assembly completeness or atom completeness. No command, no dependency, no Vina, no
  G11 value chosen, no real structure.
- Add the M3.4.2 frozen assembly enumeration library (`rnp.docking.assembly`,
  exported from `rnp.docking`: `ASSEMBLY_WANTED`, `ASSEMBLY_REASON_CODES`,
  `PROTEIN_ENTITY_TYPES`, `AssemblyEnumeration`, `enumerate_assembly` and
  `enumerate_admitted_assembly`). It declares the seven mmCIF categories and
  tags read through `rnp.receptors.mmcif.read_mmcf`, re-verifies a complete
  frozen acquisition directory and exact structure bytes, and enumerates one
  explicit assembly with `model_count`, symmetry, instance identity and
  coordinate checks. The protocol's two protein-chain policies and exact
  `declared_chains` matching determine retained rows; blocked results keep
  observed assembly facts while clearing chain arrays. The independent
  `dock_assembly_enumeration` 1.0 schema records 18 required fields and
  eight reason codes. Missing `oper_expression` columns or empty or
  whitespace-containing values record `assembly_drift` and stay out of
  `oper_expressions`; `oper_list` must contain exactly one `id=1`
  `identity operation` row. Atom rows require explicit `label_entity_id`,
  protein `ATOM` rows require one explicit `auth_asym_id`, and non-protein
  atom rows require explicit `label_comp_id`; coordinate-less instances do
  not record an identity conflict.
  Atom `label_asym_id` values that are missing or malformed are rejected
  directly as input errors. Entity, chain, component and author-chain fields
  are checked at the assembly layer for non-empty, non-blank values with
  valid syntax where applicable, and an unknown `entity.type` is never
  silently classified as non-protein.
  Schema self-checks and argument errors are
  raised as `InputError`. `enumerate_admitted_assembly` requires a verified
  `G10Admission` through `require_included`. Results stay in memory: no disk
  write, no symmetry expansion and no `check_links` integration until M3.4.7.
  No command, no dependency, no Vina, no G11 value chosen, no real structure.
- Accept read-only mappings throughout M3.4.3 replay candidates. Report cyclic
  or excessively nested records and unprintable component identifiers or
  classifications as `InputError`.
- Harden M3.4.3 against changes to the acquisition record or structure between
  assembly enumeration and component extraction. Shared strict JSON decoding
  now rejects unpaired surrogates and translates recursion failures during
  decimal conversion to `InputError`. Invalid rule documents block the affected
  class. Replay reports oversized candidate status and problem values safely.
- Extend M3.4.3 and shared schema/config diagnostics so oversized or
  unprintable integers, non-string keys and cyclic inputs never escape as bare
  `ValueError`, `TypeError` or `RecursionError` (exit code 1) from `repr` or YAML
  loading. `rnp.errors.describe` renders untrusted values safely;
  `oversized_numbers` lives in `rnp.strict_json` (re-exported from
  `rnp.docking._numbers`). `decide_components` / `replay_component_decisions`
  (`pdb_id`, `accession`, `assembly_id`, `declared_chains`, `protocol`),
  `enumerate_assembly`, `Acquisition.item` and `validate_protocol` now raise
  `InputError` with field paths, while `validate_document` and `load_config`
  raise `ConfigError`. Adds 36 regression cases (five component files: 383).
- Add the M3.4.4 per-residue missing-heavy-atom, alternate-location and offline
  template decision library (`rnp.docking.residues`, with semantic guards in
  `rnp.docking._residue_decisions`, exported from `rnp.docking`:
  `RESIDUE_REASON_CODES`, `RESIDUE_WANTED`, `ResidueDecisions`,
  `residue_decision_problems`, `decide_residues`, `decide_admitted_residues` and
  `replay_residue_decisions`) and two independent schemas, `dock_residue_rule`
  for offline `domain`-typed rule bundles with an embedded template catalog and
  `dock_residue_decisions` for the in-memory decision record (four residue arrays
  shaped identically to `dock_receptor_preparation`). The library fully replays
  M3.4.3 component decisions, re-binds the second structure read to the exact
  acquisition record and structure hashes, checks missing heavy atoms by element
  (`H`/`D` excluded, never deleted or completed, Q7 `block` only), resolves altloc
  only from explicit per-residue rules, assigns offline protonation templates for
  HIS/CYS/chain termini and explicit rule matches, handles nonstandard residues
  under `block` or `explicit_template_only`, verifies kept cofactor template names
  and heavy-atom coverage without mixing conformers, and replays candidates leaf
  by leaf. Unsupported policies raise `InputError` before I/O. Adds two schemas
  and 564 M3.4.4 tests across six files; no PDB/PDBQT output, no Meeko/RDKit
  import, no disk write, no `check_links` integration (M3.4.7), no command,
  no dependency, no Vina, no G11 freeze, no real-system preparation.
- Harden M3.4.4 (M3.4.4.1, unreleased) without changing schemas, reason-code
  vocabularies or supported policies. A non-required standard residue whose
  matched protonation rule points to a missing-catalog or `comp_id`-mismatched
  template (or a template lacking heavy atoms) now blocks with
  `protonation_template_unavailable` instead of silently emitting a `decided`
  record with no assignment row for that residue (only non-required residues
  with no rule match omit protonation without reporting that reason). Non-protein
  `atom_site` rows with malformed `label_atom_id`, `type_symbol`, `label_alt_id`,
  `auth_seq_id` or `pdbx_PDB_ins_code` now raise `InputError` naming the structure
  file and 1-based `atom_site[i].<field>` instead of being silently skipped.
  `open_acquisition` refuses non-path `directory` values and lone-surrogate paths
  with `InputError` (never a bare `TypeError` or non-UTF-8 error message), and
  `enumerate_assembly` checks canonical UniProt `accession` format and
  UTF-8-encodable `assembly_id` before I/O. `rnp.errors` adds `safe_text` for
  numeric- and schema-error path rendering so surrogate object keys in untrusted
  candidates or protocols still yield UTF-8-encodable `InputError`/`ConfigError`
  JSON details. Adds 62 regression tests; no new dependency or command.
- Add the M3.4.5 receptor dual-output library (`rnp.docking.receptor_outputs`, exported
  from `rnp.docking`: `RECEPTOR_PREPARATION_REASON_CODES`, `ReceptorPreparation`,
  `prepare_receptor`, `replay_receptor_preparation`) with pure-stdlib fixed-width
  PDB/PDBQT formatting and verification in `rnp.docking._receptor_io`, plus the
  independent closed `dock_receptor_template` schema for hash-bound offline Meeko
  template bundles (template_id/comp_id mappings, `residue_templates`, `padders` and
  explicit `mk_prep` settings). `docking_protocol` `preparation.receptor` gains the
  19th required field `receptor_template_rule` (`nullable_rule_reference`; explicit
  `null` required for protocols that do not bind a template bundle, since protocol
  schema objects stay closed with no defaults). Preparation replays upstream component
  and residue candidates, binds Meeko templates offline through a closed
  `ResidueChemTemplates` (`ambiguous={}`) and a `set_template` entry for every residue
  so CCD network fetches cannot trigger, runs with `allow_bad_res=False` and no residue
  deletion options, and generates the PDB from the same non-ignored molecule-setup atom
  table as Meeko's PDBQT writer, then independently re-parses both byte outputs for
  row-by-row equality and verifies a 1:1 source heavy-atom bijection with explicit
  template-added hydrogen roles. Failures block with `preparation_failed` and null
  outputs rather than emitting partial bytes; `replay_receptor_preparation` recomputes
  from frozen bytes. Meeko/RDKit are imported lazily and version-checked against
  `tool_versions`. No new dependency, command, Vina, G11 default or `check_links`
  kind integration. The library writes nothing to disk.
- Fix four M3.4.5 gaps in the unreleased synthetic receptor library. Require a common
  resolved key for explicit modification and protonation assignments. Reject duplicate
  template atom names and source element drift. Verify fixed columns, atom types and
  three-decimal charges against the writer input. Check template identity and retained
  hydrogen membership independently of output agreement. The five M3.4.5 test files
  now cover 361 cases (+362 including schema metadata).
- Harden unreleased M3.5 search boxes against incomplete native controls,
  coordinate precision loss and rehashed fit changes. Require `control_inventory`
  in `dock_box_evidence` and verify extents against PDBQT rebuild coordinates.
  Regenerate earlier development evidence from the original synthetic inputs.
- Add synthetic M3.5 search box construction and replay, including frozen
  control or mapped residue heavy-atom bounds, per-conformer fit, strict
  oversize handling and linked `dock_box_evidence`. No CLI or new dependency.
- Reject rehashed M3.4.7 evidence with inconsistent assembly inventories,
  mapped entity IDs, residue templates or upstream failure codes. Add replay
  regressions for modified source coordinates and frozen files.
- Add M3.4.7 synthetic receptor integration and full replay in `rnp.docking`.
  `dock_receptor_integration` binds the six stages, declared chains, supplied rules,
  template and usable outputs. Propagate failures to the final preparation, withhold
  blocked bytes and check linked evidence while retaining legacy record sets.
  Library only, with no new dependencies, CLI, G11 decision or real-system preparation.
- M3.4.6.2 (unreleased) fixes decimal tolerance boundaries across synthetic receptor
  preparation, mapping and cross-checking. Mapping and cross-checking verify installed
  tool versions before reading frozen inputs. Cross-checking rejects floating-point
  indices with field-specific input errors. Swapped and chained template atom names
  preserve the original heavy-atom and hydrogen-owner assignments. Ambiguous matches
  remain blocked. No schema, dependency or CLI change in this patch.
- Fix four M3.4.6 cross-check gaps on the unreleased development branch: recompute
  source-to-template atom pairing and locked Meeko AD4 types from the replayed input
  plan and hash-bound template bundle (so template-renamed heavy atoms and amine/nitrile/
  sulfoxide chemistry follow Meeko instead of a source-name/heuristic guess), unify the
  canonical UTF-8 `mapping_sha256` (`ensure_ascii=False`) between mapping and cross-check,
  verify template-added-hydrogen mapping-row declarations and fixed output paths, and
  require exact `bytes` inputs. Add 10 synthetic regression tests in
  `tests/unit/test_receptor_crosscheck_fixes.py`; no new dependency, command, Vina,
  G11 change, real-system preparation or disk write.
- Add the unreleased M3.4.6 synthetic receptor mapping and item-by-item cross-check
  libraries (`rnp.docking.receptor_mapping` and `rnp.docking.receptor_crosscheck`,
  exported from `rnp.docking`: `RECEPTOR_MAPPING_REASON_CODES`,
  `ReceptorAtomMapping`, `build_receptor_mapping`, `replay_receptor_mapping`,
  `mapping_snapshot_sha256`, `RECEPTOR_CROSS_CHECK_REASON_CODES`,
  `CROSS_CHECK_NAMES`, `ReceptorCrossCheck`, `cross_check_receptor_outputs`) with
  independent closed `dock_receptor_atom_mapping` and `dock_receptor_cross_check`
  schemas (neither added to `check_links` kinds). Mapping derives source heavy-atom,
  owner and hydrogen/merge accounting from frozen mmCIF and hash-bound template
  bytes without treating M3.4.5 correspondence or Meeko molsetup as truth; cross-check
  independently re-parses exact PDB/PDBQT bytes and evaluates eight item-level checks
  plus Euclidean coordinates without promoting `not_evaluable` to `passed`. Four P0
  prerequisites are closed: `parse_pdb_atoms` requires final `END` and rejects `TER`,
  M3.4.5 source coordinate deviation uses Euclidean
  `tolerances.prepared_coordinate_angstrom` validated before I/O, protocol tolerances
  gain required `receptor_output_coordinate_angstrom` (`0 < value < 0.001`, synthetic
  `0.0005`, a format property rather than a G11 value), and cross-check/integration
  acceptance literals were refreshed after masked-oracle comparison confirmed only
  `protocol_id`-derived hashes changed. No new dependency, command, Vina, G11 freeze,
  real-system preparation or disk write.
- Add the M3.4.3 per-instance component decision and replay library
  (`rnp.docking.components`, with semantic guards in
  `rnp.docking._component_decisions`, all exported from `rnp.docking`:
  `COMPONENT_CATEGORIES`, `NON_NATIVE_CATEGORIES`, `COMPONENT_REASON_CODES`,
  `COMPONENT_WANTED`, `ComponentDecisions`, `component_decision_problems`,
  `decide_components`, `decide_admitted_components` and
  `replay_component_decisions`) and two independent schemas, `dock_component_rule`
  for offline explicit-per-component rule bytes and `dock_component_decisions`
  for the decision record. The library re-verifies the frozen acquisition and
  structure bytes, enumerates the assembly and derives non-protein component
  occurrences keyed by `(label_asym_id, auth_asym_id, auth_seq_num, ins_code)`;
  classification never hardcodes chemical lists (native control comes from both
  `control_comp_id` and `control_label_asym_id`, other instances from the explicit
  caller `component_classes` mapping, and unclassified non-native `comp_id` values
  raise `InputError`). Self-describing `remove_all`/`retain_all` policies record
  `rule: null` and a protocol-derived basis; `explicit_per_component` rows carry
  the exact bound `rule_reference` and verify rule bytes for presence, byte type,
  SHA-256, strict JSON (no duplicate keys or NaN/Infinity), rule schema and
  `rule_id`/`rule_version`/`category` identity, rejecting duplicate comp_id or
  instance-locator rule entries; a rule load failure marks every instance of that
  class `blocked` with the bound reference (never a drifted hash). Instance rules
  override `comp_id` rules so instances of one `comp_id` can get different
  decisions; instances uncovered by any rule entry block with
  `component_rule_coverage_missing`. Native control is always recorded
  `separated` (`policy="extract_separately"`, `rule: null`), separated from the
  docking receptor and retained by locator (an absent target blocks with
  `native_control_absent`); a critical cofactor whose matched rule entry declares
  `template: null` is overridden to `blocked` with `critical_cofactor_unexpressed`
  and cannot reach a non-blocked record. The `decided` status is a component
  decision resolution, not `dock_receptor_preparation.prepared`. Full replay
  recomputes from frozen originals and rule bytes, checks strict numbers, schema,
  semantic guards and canonical JSON leaf differences, and raises `InputError` on
  any candidate mismatch (including objects mutated in place); the admission
  wrapper requires a verified included `G10Admission` entry. Independent
  `dock_component_rule` and `dock_component_decisions` schemas stay out of
  `RECORD_SCHEMAS`/`LINK_RECORD_SCHEMAS` until M3.4.7; nothing is written to disk.
  No command, no dependency, no Vina, no G11 value chosen, no real structure.

## [0.4.0-alpha.1] - 2026-12-25

Pre-release covering M1-M2 of v0.4.0: offline candidate compound–protein pair nomination and
review, the receptor construct check and the G10 receptor review, with schemas, audits, manifests
and regression tests. It adds review stages in front of molecular docking and contains no docking:
no `rnp dock *` command exists, and inclusion at these review gates is not evidence of binding,
activity or docking success. Code is MIT. The published v0.1.0 RA case package is not re-published,
and records fetched by `rnp acquire` stay on the user's machine. The slice entries below were
written while the work was on the candidate branch; the M3-M6 slices of v0.4.0 are designed and not
implemented. See `docs/release-notes-v0.4.0-alpha.1.md`.

### Publication and post-release verification — 2026-12-25

- Published as a GitHub pre-release on 2026-12-25 (11:36:21 UTC) from `main`. The annotated tag
  `v0.4.0-alpha.1` (object `caa165780174f33c1c9b267d15692a1f9975e228`) points to
  `0e589d11e24a7dad5eb87dcfc72a509e1ebf79a1`
  ([Release](https://github.com/zym137706-ops/reproducible-network-pharmacology/releases/tag/v0.4.0-alpha.1));
  the latest stable release remains v0.3.0. On that commit
  [CI run 51766969879](https://github.com/zym137706-ops/reproducible-network-pharmacology/actions/runs/51766969879)
  succeeded for all four jobs: Python 3.10, Python 3.11, Python 3.12 and R 4.5.2.
- Release assets, built in WSL (Python 3.12.16, uv 0.13.9, Hatchling 1.33.0) from the release
  commit:
  - `reproducible_network_pharmacology-0.4.0a1-py3-none-any.whl` (267,131 bytes):
    `95d6f9bb985f7f03c2d41032a07d9cf5dd7e5532633907da941300e9036a0523`.
  - `reproducible_network_pharmacology-0.4.0a1.tar.gz` (1,734,703 bytes):
    `234ae4f84bf88cb9578749993b26c8682bda3d1ae06ccd5b4d3ec3566d2b19e0`.
  - `SHA256SUMS` (240 bytes): `5fb80a58764ea2ba71bfb33b14cb0e803dc49bddf939d8d61f25395ad7370ed6`.
  Filenames use the PEP 440 normalized version `0.4.0a1`; the wheel `METADATA`, the sdist
  `PKG-INFO` and `rnp --version` report `0.4.0-alpha.1`.
- Post-release verification on 2026-12-25, all passing:
  - All three assets were downloaded again from their public download URLs with a credential-less
    HTTPS GET (HTTP 200). The downloaded bytes match the digests GitHub reports for the assets, the
    WSL build kept before publication and the SHA-256 values recorded before the upload.
  - A check independent of the build compared the tag, the release state, the published body, the
    download digests, the package version, the wheel CRC and `RECORD`, and the archive files with
    their permissions: all 359 Git files in the sdist match the release commit,
    `scripts/restore_r.sh` is `0755`, and the wheel has 111 members with 110 digests. The first
    comparison of the body read the local copy in the Windows default encoding and failed; read as
    UTF-8 it matches the published body.
  - In WSL (Python 3.12.16), `sha256sum --strict -c SHA256SUMS` passes, the downloaded files are
    byte-identical to the pre-publication build, and the wheel rebuilt from the downloaded sdist is
    byte-identical to the downloaded wheel. The downloaded wheel installed with the locked test
    dependencies matches all 115 installed hashes; the 910 focused M1-M2 and version-consistency
    tests pass against it, and `rnp --version` prints `rnp 0.4.0-alpha.1`.
  - Local evidence is kept in the git-ignored `results/alpha1-20261225-release-v1/`.
- The public RA case and G10 replay ran on `e173428baf1b9c29618cb194bb40b019b18e660d`.
  Only three documents changed before tagging, so the case evidence carries over and remains
  bound to that commit. The local R empty-library check predates the merge. CI exercised the
  restore scripts on both commits. The post-release verification repeated none of these runs.
- R support scope: exact R 4.5.2 on Linux/WSL only. Other R 4.5.x patch releases and native Windows
  R are not supported, and the tracked `0xC0000005` exit failure remains a known limitation. The
  M1-M2 commands do not call R.
- This entry and the release notes were updated on `main` after the tag. The tag keeps the
  pre-publication candidate documents with their historical hashes.

### Merge and verification before publication — 2026-12-25

- Merged `candidate/v0.4.0-alpha.1` into `main` as
  `e173428baf1b9c29618cb194bb40b019b18e660d` and unified the package version metadata to
  `0.4.0-alpha.1`. Main CI run
  [51760765424](https://github.com/zym137706-ops/reproducible-network-pharmacology/actions/runs/51760765424)
  succeeded for all four jobs on that commit: Python 3.10, Python 3.11, Python 3.12 and R 4.5.2.
- Recorded the local Linux/WSL verification completed with R 4.5.2. The target library started with
  zero packages, the restore chain placed all 124 locked R packages in the target main library, and
  the audit-hardened full regression of that round recorded 4,850 tests, 4,845 passed, 5 skipped
  and 0 failed. The earlier pre-version-unification snapshot of 4,803 tests and 4,798 passed is
  retained as historical evidence. The four version consistency tests, four added pair-review
  Manifest drift cases and 39 schema metadata tests pass. On commit
  `e173428baf1b9c29618cb194bb40b019b18e660d`, both public RA thresholds (0.10 and 0.05) and the
  complete G10 M1-to-M2 replay were revalidated successfully. Only M1-M2 are covered by this
  pre-release; M3-M6 remain unimplemented and are not claimed as completed.
- Built a candidate wheel and sdist from `e173428baf1b9c29618cb194bb40b019b18e660d`, installed the
  wheel in an isolated Python 3.12 environment and verified the packaged resources and M1-M2
  commands. Their checksums are kept for traceability and are not the release checksums above:
  - `reproducible_network_pharmacology-0.4.0a1-py3-none-any.whl`:
    `20676568a39c37e0c4d37bb99df1230df0f66d1b3d72823a451b16e46f4c623e`.
  - `reproducible_network_pharmacology-0.4.0a1.tar.gz`:
    `ec24e563ba37cd55454175a5393f647f9b409b6c4359f0b1d23e4a3099251d04`.
- Built the release wheel and sdist from the final commit `0e589d11e24a7dad5eb87dcfc72a509e1ebf79a1`
  in WSL from a Git tar snapshot. The sdist holds all 359 Git files plus `PKG-INFO`; rebuilding the
  wheel from the sdist reproduces it byte for byte; a clean core install without RDKit runs the
  version, command help, config validation and dependency checks; and a second clean environment
  imports the wheel from `site-packages` and passes the 910 M1-M2 and version-consistency tests
  with the 11 test files of the sdist. The Windows build of the same commit differs in the ZIP
  create-system field of the wheel members and in the `0644` mode of `scripts/restore_r.sh` in the
  sdist, so the two builds are not interchangeable and the WSL build was published.

### R locks, restore scripts and the G10 case script — 2026-12-25

- Split the Bash restore path into `scripts/restore_r.sh` and `scripts/restore_r.R`.
  The shell entry point requires exactly R 4.5.2, bootstraps `renv` when needed,
  resolves the target path, invokes `scripts/restore_r.R`, and validates the returned
  absolute `R_LIBRARY`. The standalone R file avoids platform argv limits after a Linux
  empty-library run exposed truncation of a long inline `Rscript -e` program.
  `scripts/restore_r.R` first restores, repairs, and verifies the two `renv.build.lock`
  pins (`BH` 1.87.0-1 and `cpp11` 0.5.5), then restores the unchanged 121-package
  `renv.lock`. Finally it checks all 123 packages across both locks in the target main
  library, repairs missing or mismatched packages with the exact locked version, and
  re-verifies them. Verification requires exact `DESCRIPTION` names and versions and a
  matching `find.package` path inside the target main library; same-name packages in
  other `.libPaths()` entries cannot satisfy it. The build lock prevents `BiocParallel`
  1.44.0 from compiling against incompatible newer `BH` headers. The first Linux
  empty-library restore attempt also exposed a `stringi` build where ICU 79.1 headers
  were found while runtime loaded ICU 78; source builds require matching ICU headers and
  libraries.
- Add a separate `renv.venn.lock` pinning only `VennDiagram` 1.8.2 while leaving the
  121-package core `renv.lock` unchanged. `scripts/restore_venn.R` requires R 4.5.2,
  checks the core logging dependencies, and installs and verifies `VennDiagram` in the
  same target main library. Pin CI to R 4.5.2, verify the exact R version and restored
  main library in direct and Python-launched R, and run the supplemental restore plus
  the Venn rendering test.
- Add staged G10 case forms, evidence drafts and offline CLI audit replay in
  `scripts/g10_case.py`. Compare edge probabilities as exact decimals so equivalent
  spellings such as 1 and 1.0 preserve the source record without rounding distinct values.

### v0.4.0 M2.3.2 - 2026-12-25

- Raise the receptor check rule version to `v0.4.0-receptor-check.3`. Add conservative
  recovery for an anchored tail after one obvious long deletion. Recovery is considered only
  when the baseline leaves at least 24 unpaired entity residues and a candidate begins after
  at least 40 unpaired reference residues. The candidate needs at least 80% identity over
  standard residues and an exact 8-residue anchor unique in both sequences. Only a unique
  best anchored candidate fills previously unpaired suffix positions and records `recovered`.
  Tied or unanchored candidates record `ambiguous` and keep the baseline. The baseline,
  classified differences, `sequence_conflict` count, functional-site substitutions and
  unresolved risks remain recorded in `construct_review`. Recovery is a heuristic, not proof,
  and unresolved risks or functional-site substitutions block inclusion.
- Require `rnp receptors review` to start from a current-rule check. Historical check audits
  are rejected before replay and left unchanged. Re-run `rnp receptors check` into a new
  `--out` directory before review. Bump the local verifier to `g10-local-3`. When
  `construct_review.conflict_count > 0`, inclusion requires a non-placeholder
  `sequence_conflict_assessment` in the bound evidence JSON, distinct from the site,
  local-quality and control assessments. No new dependency.

### v0.4.0 M2.3.1 — 2026-12-24

- Harden G10 receptor review under verification version `g10-local-2` while keeping
  `rnp.receptors.quality.verify_local`'s signature. Verification adds `geometry_status`
  (`not_run`/`inspected`), nullable atom counts when geometry is not run, and sorted unique
  integer `contact_seq_ids`/`omitted_seq_ids`. Same-chain contact checks cover all non-H atoms
  with positive occupancy and every alternate conformer; common additives such as EDO, AKR,
  B3P, GOL and SO4 are blocked as controls, and undeclared contacting residues block inclusion.
- Extend the decision TSV with `control_role`, `evidence_file` relative to the decisions
  directory and lowercase `evidence_sha256`. Inclusion requires a hash-verified local regular
  UTF-8 JSON evidence document (`receptor_evidence` schema) whose binding fields match the
  decision and which provides distinct non-placeholder site, local-quality and control
  assessments. Path traversal, symbolic links, duplicate JSON keys, non-UTF-8 content,
  hash mismatches and runtime drift are rejected explicitly. References, rationale and
  assessments reject obvious placeholders without arbitrary length gates. The check establishes traceability only, not scientific truth.
  Updated the synthetic positive fixture with meaningful explicitly fictional evidence.
  No new dependency.

### v0.4.0 M2.3 — 2026-12-24

- Added offline `rnp receptors review`, a G10 decision template and decision and audit schemas.
  Replays the receptor records and residue map, verifies local site atoms and a declared native
  control, and records decisions and provenance in a new directory. No new dependency.

### v0.4.0 M2.2 — 2026-12-24

- Added offline `rnp receptors check`, a request template and schemas for requests and stage audits.
  Replays pair review, checks frozen inputs, writes receptor records and residue maps to a fresh
  directory and tracks their provenance. G10 receptor decisions remain pending. No new dependency.

### v0.4.0 M2.1.1 — 2026-12-24

- Require positive finite occupancy and matching residue identities for coordinate evidence.
  Reject missing author numbering instead of extrapolating from the preceding residue.
- Check supplied UniProt taxonomy IDs, flag conflicting isoform declarations and require
  unambiguous isoform edits with matching original residues. Added offline regression cases
  for all six checks under rule version `v0.4.0-receptor-check.2`.

### v0.4.0 M2 first slice — 2026-12-24

- Added the receptor record and residue-map row schemas (`schemas/receptor_record.schema.json`,
  `schemas/residue_map_row.schema.json`) with good/bad contract tests. A receptor is one PDB chain
  assessed for one candidate pair; facts derived from the frozen sequences (`alignment`,
  `observation`) are kept apart from what mmCIF and RCSB declare (`declarations`) and compared in
  `checks`. Undecided records are `needs_review` or `not_applicable`; `included`/`excluded` need a
  recorded G10 decision.
- Added the `rnp.receptors` library (no command yet, nothing released, writes nothing). It reads
  only a complete `rnp acquire` directory after re-verifying its record and frozen files, finds the
  requested protein chain (refusing to substitute another), maps every entity residue to the target
  UniProt sequence (author numbering, insertion codes, modified residues, observation, forward and
  absent runs), and reports species, target or isoform, source organism, sequence, alignment,
  mutation count, numbering, unobserved list and declared site residues. A site residue missing from
  the chain is never added; declared facts that disagree with the sequences go to review.
- No new dependency.

### v0.4.0 M1.3 — 2026-12-24

- Added offline `rnp pairs review`, a decision template, input and audit schemas, and a
  separate review manifest. Review verifies the candidate hash and replays the nomination.
  Each explicit decision is tied to its candidate snapshot. Missing decisions stay pending.
  Receptor assessment and docking remain outside this command.

### v0.4.0 M1.2 — 2026-12-24

- Added offline `rnp pairs nominate`, its audit schema and input manifest. Verify upstream
  hashes and stage links before proposing candidates. Partial overrides are explicit and
  exit 3. Review and docking are still pending.
- Entry B now records the filled draft and proposal inputs in the compounds manifest and
  the map SHA-256 in the compounds audit. Older maps are checked by rebuilding the join.

### v0.4.0 M1.1 — 2026-12-24

- Reject duplicate prediction locations before classification and keep composite and
  multi-symbol exclusions out of pair evidence, even when the accession is shared.
- Recheck mapping fields and group-specific disease membership against upstream records.
  Verify export and submission bindings, including the log and declared digest for checked
  submissions. File-level verification remains planned for the CLI.

### v0.4.0 M1: candidate compound–protein pairs — 2026-12-18

- Added the `candidate_pairs.tsv` row schema (`schemas/candidate_pairs_row.schema.json`, 28
  columns) with good/bad contract tests: one compound–protein pair per row, a content-derived
  `pair_id`, the prediction rows it stands on, its gene mapping and network result, a closed
  `issue_codes` vocabulary, and the review-decision columns (`included` and `excluded` only with a
  recorded decision; no structure means `not_applicable`).
- Added the nomination library `rnp.pairs` (no command yet, nothing released): `nominate` derives
  the pairs from `targets.tsv`, `compounds_registered.tsv` and the intersection tables;
  `trace_pair` resolves compound → structure → submission → prediction rows (and, for entry B,
  metabolite → features) or names the broken link; `check_nomination` reports a table that
  disagrees with those tables.
- A gene carried by several protein records of one compound gives one pair per protein, each with
  its own evidence and a `network_result` that says whether it is the record the intersection kept;
  the intersection keeps its single highest-probability edge and its outputs are unchanged.
- `rnp.analysis.intersect.classify_target` is the former private `_classify`, made public so the
  nomination classifies prediction rows exactly as the intersection does.

## [0.3.0] - 2026-12-02

The complete entry B slice (processed metabolomics import, audited PubChem structure resolution per
ADR-0006, and the compound-registry bridge) plus an optional RCy3 network-figure presentation companion
layer. Code is MIT. The v0.1/v0.2 core pipeline, the R enrichment bridge and core `renv.lock` are
unchanged, and the published v0.1.0 RA case package stays on the v0.1.0 Release and is not re-published.
Minimal controlled docking is deferred to v0.4; property annotation (`rnp compounds annotate`),
centrality/RRA (`rnp hubs compute`) and module enrichment (`rnp mcode`) remain later extensions. A
resolved candidate is an identifier match whose RDKit monoisotopic mass agrees within tolerance; nothing
here claims activity, mechanism or efficacy. See `docs/release-notes-v0.3.0.md`.

### Entry B: metabolomics import, PubChem structure resolution and compound bridge — 2026-11-27

- Added `rnp metabolites import`, which registers metabolite identities (`MET0001`…) and occurrences
  from a processed feature table — one identity per canonical name across sample groups, canonical
  neutral masses from `rules/adducts.yaml` (`mz = (neutral_mass + mass_delta) / abs(charge)`, packaged
  under `rnp/rules/`), MSI level recorded but never promoted, and a conflicting formula or neutral mass
  quarantining the identity (`identity_conflict`, exit code 3).
- Added `rnp structures resolve` ([ADR-0006](docs/adr/0006-pubchem-resolution-boundary.md)), which
  resolves the metabolites stage against PubChem (`pubchem.ncbi.nlm.nih.gov`, the fourth allowed
  network host in `rnp.acquire.transport` and the only host resolution contacts): explicit
  `pubchem_cid`/`inchikey` outrank the name, multiple candidates are kept as `ambiguous_structure` and
  never auto-picked, RDKit monoisotopic masses are reconciled per occurrence at a configurable tolerance
  (default 10 ppm), MSI-4 name-only identities stay untouched (`msi4_not_attempted`), responses are
  frozen under `resolve.cache_dir` and `--verify` re-checks offline.
- Added `rnp ingest compounds --metabolites DIR`, which bridges the filled `compounds_draft.tsv` back
  to the metabolite identities (`metabolite_compound_map.tsv`; one-sided or ambiguous links exit 2).
- Added entry B JSON Schemas with good/bad contract tests, the optional `resolve` config block, and
  public-identifier fixtures under `examples/metabolomics/` with provenance in
  `docs/metabolite-fixture-provenance.md` and PubChem attribution in `docs/data-licenses.md`.

### Optional RCy3 network-figure presentation companion — 2026-11-28 / 2026-12-01

- Added the optional RCy3/Cytoscape companion layer (`scripts/prepare_rcy3_manifest.py`,
  `skills/rcy3-network-drafts/`, `scripts/check_rcy3_acceptance.py`, `examples/network-figures/`,
  `docs/network-figures.md`, `docs/network-figures-acceptance.md`) and the separate optional
  `renv.rcy3.lock` closure (RCy3 2.32.0, 44 package records, Bioconductor 3.23; separate from core
  `renv.lock` and not yet restore-validated in a clean R library).
- Keeps RCy3 strictly optional and outside the default `rnp` install, wheel and CI; consumes frozen
  `rnp network` tables (plus optional user-supplied externally audited PPI tables) without
  re-implementing topology/hub (`rnp hubs compute`) or module (`rnp mcode`) algorithms.
- The adapter-generated `manifest.tsv` (and normalized tables) is the single source of truth for
  rendering; rendered `.cys`, `.png` and `.svg` outputs are explicitly declared **not byte-reproducible**
  across runs or environments. Both `preflight.R` and `render_drafts.R` refuse cleanly without creating
  an output directory when Cytoscape/CyREST (exit 2) or optional R packages (exit 5) are unavailable.

## [0.2.0] - 2026-11-18

The first slice of the upstream side (entry A) and the receptor-side `rnp acquire`. Code is
MIT. The v0.1 core pipeline, the R bridge, `renv.lock` and the Skill are unchanged, and the published v0.1.0 case
package and its records are not re-frozen. Added: structure registration (`rnp ingest compounds`, optional extra
`chem` = RDKit), the STP submission log bound to the registered structures (`rnp ingest stp --compounds`),
explicit selection decisions kept apart from the full candidate list (`rnp compounds select`,
`rnp ingest stp --selection`, selected-only counts downstream), the case entry with `--log` / `--selection` and
the independent recheck in `scripts/case_check.py`, and `rnp acquire` for receptor-side records (ADR-0005). Not in
this release: the processed-metabolomics entry, name-to-structure resolution, property annotation and docking. A
"selected" compound is one that the researcher's recorded decision kept for analysis; nothing here claims
activity, mechanism or efficacy. See `docs/release-notes-v0.2.0.md`.

### Installation hint of the missing-RDKit error — 2026-11-18

- The error of the commands that register a structure (`rnp ingest compounds` on a table with a `smiles` column,
  and the case entry with `--log`) when the optional extra `chem` is missing no longer suggests
  `pip install 'reproducible-network-pharmacology[chem]'`. The project is distributed as release assets and is not
  on PyPI: that name does not exist there (and could one day belong to someone else), so the command fails today
  and could install a foreign package later. The hint now names `uv sync --extra chem` for a checkout and
  `pip install "<path to the wheel file>[chem]"` for an installed wheel. Behaviour and exit code (2) are
  unchanged. Found when the wheel of the release candidate was installed in a clean environment.

### v0.2.0 release candidate: documents, CI and the run record — 2026-11-17

- The status wording of both READMEs, `docs/upstream.md`, the architecture, review-gate, citation, docking,
  limitation, data-license, environment and planning documents and `data/SOURCES.yaml` now says what v0.2.0
  contains and what it does not (no metabolomics entry, name-to-structure resolution, property annotation or
  docking). Statements from before the v0.1.0 publication that contradicted the published state (for example that
  the publication of the case package was still pending) were corrected. The Chinese README gained the command
  rows and the input contract that only the English one had.
- ADR-0005 has two amendments: the scope of "the only command that uses the network" (the optional KEGG enrichment
  runs from R), and RCSB's extended 12-character PDB IDs, which `rnp acquire` does not accept (entries deposited
  from 2027-07-21 on have no four-character ID). `docs/limitations.md` lists the limits of v0.2.0.
- New documents: `docs/release-notes-v0.2.0.md` (candidate) and `docs/case-entry-selection-run-2026-11-17.md`, a
  local record of the case entry with `--log` and `--selection` on the published v0.1.0 case package with real
  RDKit and R. The decision tables in it are verification inputs, not scientific selections.
- CI: the job `r-contract` gained a step that runs `scripts/case_run.py --log --selection` on synthetic inputs
  (one included and one excluded compound; the excluded compound's two disease-gene targets must not be counted).
  Like the other steps of that job it runs on `main` and on manual dispatch.
- This file: the entries since v0.1.0 are now under `[0.2.0]` and the older entries under `[0.1.0]`;
  `[Unreleased]` is empty. No code and no dependency changed.

### `case_run.py --selection` and the independent recheck of the selection — 2026-11-17

- `scripts/case_run.py --selection FILE` (needs `--log`) applies a decision table to the
  structure-mode chain. Before anything is written the preflight runs `rnp compounds select` on a copy
  and holds the table to the case policy: every candidate is decided (include or exclude), every
  decision belongs to a compound and at least one compound is included; a candidate held for review,
  a missing decision, a decision for no compound or a selection of nobody stops the run. The run
  configs name the table (`inputs.selection`, written before the first `ingest compounds`), every
  threshold runs `rnp compounds select` after its compounds stage, `ingest stp` gets `--compounds` and
  `--selection`, and the selection stage is checked with `manifest --check-inputs`.
  `case_provenance.json` records the table (`inputs.selection`), the selection stage of every
  threshold (`inputs.selection_stage`) and the recheck.
- `scripts/case_check.py --selection FILE --selection-stage LABEL=DIR` (one for every `--run`,
  together with the binding options) re-derives the selection from the decision table and the compound
  table with the standard library only: the status and the id of every decision. It compares them with
  the selection stage (tables and audit), the registered table and the ingest audit of every
  threshold, `targets.tsv` (no row of a compound that was not selected) and the intersection audit
  (the compounds of every group). The result is under `selection` in `independent-check.json`.
- Without `--selection` nothing changes. The published case package and its records are not changed.

### `rnp ingest stp --selection` and selected-only counts — 2026-11-16

- `rnp ingest stp --config run.yaml --compounds DIR --selection DIR2 [--force]` reads the
  stage directory of `rnp compounds select` and parses only the exports of the compounds that the
  researcher selected. The export of an excluded compound is recorded as `not_selected` with the reason
  `compound_excluded`, that of a compound held for review as `not_selected` with
  `compound_needs_review`; neither is parsed, and a quarantined compound's export stays quarantined. The
  stage is `partial` (exit code 3) while a compound is held for review or quarantined; an excluded
  compound is decided, so it does not make the stage partial and a missing export of it is not an
  error. When no compound was selected there is no usable export (exit code 2). `--selection` needs
  `--compounds`, and a selection stage that is not current (changed audit, table, list or decision
  table, another run config, another compounds stage) is refused before anything is written. Without
  `--selection` the outputs are byte for byte what they were.
- With `--selection`, `stp_audit.json` is schema 1.2 (1.1 audits stay valid): the file status
  `not_selected`, `summary.files_not_selected` and a `selection_stage_applied` note.
  `compounds_registered.tsv` gets a last column `selection_status`, and the manifest names
  `compounds select` as a second parent.
- With that column `rnp intersect` and `rnp network` count and list only the selected compounds: an
  excluded compound is no longer a compound without edges, and a group without a selected compound is
  not listed. `rnp report` adds one line with the counts of selected, excluded and unresolved
  compounds. "Selected" only means kept by the recorded decision; it says nothing about activity or
  efficacy.
- CI: a step of the lint-and-test job runs `rnp ingest compounds`, `compounds select`,
  `ingest stp --selection`, `intersect`, `network`, `report` and `manifest` on synthetic inputs.

### `rnp compounds select` command and selection library — 2026-11-15

- New command `rnp compounds select --config run.yaml --compounds DIR [--force]` and library
  `rnp.selection`. The researcher writes a table of decisions (`inputs.selection`): one row
  per candidate compound with `decision` (`include`, `exclude` or `needs_review`), `reason_codes`,
  `rules_version`, `reviewer` and optional `group` and `evidence_refs`. The command reads that table and
  the stage directory of `rnp ingest compounds` (which must still describe the compound table and the
  run config) and writes `<outputs.dir>/<run_id>_selection/` with `selection_decisions.tsv` (every
  candidate, in the order of the compound table), `selected_compounds.tsv`, `selection_audit.json` and
  `run_manifest.json`. It writes no registry and does not touch the compounds stage, so changing a
  decision means running this stage again and nothing else.
- A candidate without a decision is held for review (`needs_review`), not selected. A compound that the
  compounds stage quarantined cannot be selected, but an explicit `exclude` resolves it. The stage is
  `partial` (exit code 3) while any candidate is `needs_review` or `quarantined`. Decision ids are
  derived from the content of the decision (`DEC-` and 12 hex digits). The command reads no compound
  properties and judges no compound: "selected" only means kept by the recorded decision.
- New schemas `selection_input_row`, `selection_decisions_row` and `selection_audit`, and the run-config
  key `inputs.selection` (checked by `rnp validate`). `rnp ingest stp` does not use the decisions yet.

### `scripts/case_check.py` rechecks the submission bindings — 2026-11-13

- With a submission log, the independent check also rechecks the compounds stage of every threshold.
  From the compound table, the log and the STP exports alone (standard library only: no RDKit and none
  of the structure code of `rnp`) it derives each compound's submission status, export kind and export
  hash, and compares them with `compound_structures.tsv`, `compounds_audit.json`,
  `compounds_registered.tsv` and `stp_audit.json`. It applies the case policy again: a compound without
  a checked submission, a missing or unused log row and an undeclared hash fail the run. Every problem
  is one line naming the threshold, the file, the compound and the field.
- New options of `scripts/case_check.py`, all or none: `--compound-table`, `--stp-dir`, `--log`,
  `--species` and `--stage LABEL=DIR` (one per `--run`). `scripts/case_run.py` passes them when `--log`
  is given and records `inputs.log.binding_recheck` once the check passed. Without `--log` nothing
  changes; `independent-check.json` gets the key `bindings` only when the recheck ran.

### `scripts/case_run.py` checks the submission log with `rnp ingest compounds` — 2026-11-13

- With `--log`, the case entry no longer compares structures, names, species and hashes itself. The
  preflight runs `rnp ingest compounds` on a copy of the inputs in a temporary directory and judges its
  audit with the case policy `case-log-policy-v2` (every submission must be checked; a missing log row,
  a log row without a compound and an undeclared hash are errors here, although the command only
  warns); the chain runs `rnp ingest compounds` and `rnp ingest stp --compounds` for each threshold and
  checks the compounds stage with `rnp manifest --check-inputs`. `case_provenance.json` records
  `inputs.structures` and `inputs.compounds_stage`; a failure of the stage is `failed_stage`
  `ingest_compounds`.
- **A case with `--log` needs RDKit** (extra `chem`); the CI job `r-contract` installs it. Without `--log`
  the case entry is unchanged and needs no RDKit.
- Stricter than before: a SMILES that RDKit cannot parse, a SMILES with a space inside and a log without
  the column `submitted_date` are refused.

### `rnp ingest stp --compounds` — 2026-11-12

- `rnp ingest stp` accepts `--compounds DIR`, the output directory of `rnp ingest compounds`. The export
  of a compound that the compounds stage quarantined is quarantined too (reason `compound_quarantined`,
  not in `targets.tsv`, stage `partial`); when the compounds stage ran in structure mode,
  `compounds_registered.tsv` gets the columns `structure_id` and `structure_status`; the manifest names
  the compounds stage as a parent. A compounds stage that is not current (changed audit, table,
  compound table, run config, compound identities or export files) is refused with exit code 2.
- Without `--compounds`, `rnp ingest stp` is unchanged; a regression test fixes its artifacts.
- `rnp ingest compounds`: a table whose `smiles` column is empty quarantines every row (exit code 3)
  instead of failing the audit check; structure mode always asks RDKit for its version (exit code 2
  when RDKit is missing) and records it; the manifest lists the verified exports in the order of the
  rows; the table-level error messages were made consistent.

### `rnp ingest compounds` command — 2026-11-11

- Added the command `rnp ingest compounds` (stage module `rnp.analysis.compounds`). It registers the
  compound identities and, when the compound table has a `smiles` column, the structures and the STP
  submission log, and writes `compound_structures.tsv`, `compounds_audit.json` and `run_manifest.json`
  into `<outputs.dir>/<run id>_compounds/`. Rows without a registered structure or with a refused
  submission are quarantined (exit code 3). Without a `smiles` column the stage runs in name-only mode
  and needs no RDKit.
- The run config accepts the optional inputs `inputs.submission_log` and `inputs.structure_registry`;
  `rnp validate` checks that a named submission log is a file.
- `rnp.structures`: `bind_submissions` raises `ValueError` for an `export_kind` the submission log schema
  does not allow, instead of rejecting the row without a reason; the registry code was tidied (no change
  in behaviour).
- `rnp ingest stp` is unchanged: it does not read the compounds stage yet.

### Structure registration library — 2026-11-10

- Added the library `rnp.structures` for upstream entry A (`docs/upstream.md`, section 8): an RDKit
  adapter that is imported lazily; the persistent structure registry with supersession and the
  `structure_*`, `shared_structure` and stereo/salt/charge warnings; binding of the submission log to the
  registered structures with statuses and stable issue codes; the rows of `compound_structures.tsv` and
  the audit counts; and the cross-table checks that the schemas cannot express (registry, table rows,
  issues against row statuses, summary counts).
- It is a library only: no command calls it yet and `schemas/run.schema.json` is unchanged. RDKit is
  needed only to describe a structure that is not yet in the registry; reading registries and binding
  submissions work without it. The tests replace the RDKit adapter by a fake, except for the adapter's own.

### Optional `chem` extra (RDKit) — 2026-11-10

- Added the optional extra `chem` (`rdkit>=2026.3.1,<2027`) and locked it in `uv.lock`; the core
  dependencies are unchanged and `import rnp` never imports RDKit. The extra is needed only to register a
  structure that is not yet in the structure registry (the library of the next entry-A step).
- CI installs the extra for the test job and sets `RNP_REQUIRE_CHEM=1`, so the RDKit tests cannot be
  skipped there; without the variable they are skipped when RDKit is missing.

### Entry A artifact schemas (contract only) — 2026-11-09

- Added four JSON Schemas for the structure-aware compound registration of upstream entry A
  (`docs/upstream.md`, section 8) and the contract tests that hold good and bad examples for every
  constraint: `submission_log_row` (one row of the researcher's submission log; a completed log with the
  12 template columns or the 22 columns of the RA case package stays valid and gains the optional
  `export_kind` and `result_rows`), `structure_registry_row` (the persistent structure registry),
  `compound_structures_row` (the planned `compound_structures.tsv`) and `compounds_audit` (the planned
  stage audit with a fixed vocabulary of issue codes).
- This is a contract only: no command reads or writes these files yet (`rnp ingest compounds` is planned),
  `schemas/run.schema.json` is unchanged and the v0.1 name-based behavior is untouched. No new dependency;
  the later implementation will need RDKit as an optional extra.

### `rnp acquire` command — 2026-11-08

- Added `rnp acquire` (ADR-0005): `rnp acquire --out DIR PDB_ID:UNIPROT_ACCESSION ...` freezes the RCSB and
  UniProt records of each pair into a new directory, writes `acquisition_record.json` and prints a JSON
  summary; `rnp acquire --verify DIR` re-checks a frozen directory against its record offline. Identifiers
  are case-insensitive; characters outside ASCII are refused, never mapped to another identifier.
- Exit codes follow the existing contract: 0 when every item is complete; 2 for invalid arguments or an
  output directory that is not new or empty; 3 when at least one item failed or `--verify` finds a
  problem; 1 for an internal error. The record, not a `run_manifest.json`, is the provenance of the run.
- It is the only command whose Python code uses the network (the opt-in KEGG enrichment of `rnp enrich`
  reaches its service from inside R); the import guard test covers `rnp/cli.py`. No new dependency; the
  tests replace the fetcher and the clock and never touch the network.
- Added the RCSB PDB / wwPDB and UniProt entries to `docs/citations.md` and marked the command as
  implemented (unreleased) in both READMEs, the architecture and docking designs and ADR-0005.

### Acquire library — 2026-11-08

- Added the `rnp.acquire` library (ADR-0005): an injectable HTTP transport that uses only the standard
  library and does not follow redirects; one classified and recorded retrieval per request, so unknown
  IDs, inactive or secondary UniProt accessions, non-2xx responses, empty bodies, errors inside HTTP 200
  responses and network failures are all explicit; freezing of the responses together with an
  acquisition record that validates against `schemas/acquisition_record.schema.json`; and offline
  verification of a frozen directory.
- A guard test keeps networking imports inside `rnp/acquire/transport.py`. There is no `rnp acquire`
  command yet and no new dependency; the tests use fake fetchers and never touch the network.
- Fixed the byte count of the partial example in the acquisition-record schema tests so that it matches
  the body whose hash it carries.

### Acquisition record schema (design) — 2026-11-07

- Added `schemas/acquisition_record.schema.json` and its tests: the record that the planned
  `rnp acquire` (ADR-0005) will write for every retrieval from the structure and sequence
  services, with good and bad examples. No command, network code or runtime behaviour was
  added; cross-record checks are left to the implementing code.

### ADR-0005: structure acquisition boundary — 2026-11-07

- Added ADR-0005 (design only): receptor and sequence facts come from records frozen by one explicit,
  networked acquisition step (planned `rnp acquire`); discovery tools stay optional, read-only and
  ID-only; `rnp dock *` stays offline. No command, schema or runtime behaviour was added.
- Added RCSB PDB and UniProt rows to `docs/data-licenses.md` and `data/SOURCES.yaml` after checking the
  official terms pages on 2026-11-07; nothing from either source is redistributed by this change.
- Linked ADR-0005 from the architecture and docking designs, the plan and both READMEs; listed the
  planned `rnp acquire` as a design-stage command.

## [0.1.0] - 2026-11-02

First formal v0.1.0 release of the audited network-pharmacology CLI and thin Skill. Code is MIT.
The complete RA case is distributed separately as `rnp-case-v0.1.0-2026-10-21.zip`; real case data
is not duplicated in the Git tree. Data terms remain source-specific: STP CC BY 4.0, CTD public
non-profit research permission (ticket #8545), HGNC CC0, and PubChem source/NCBI-policy caveat; the
mixed-source package is not MIT/CC BY as a whole. See `docs/release-notes-v0.1.0.md` /
the GitHub Release and `examples/demo/DATA-ACCESS.md`.

### Public-release hygiene — 2026-10-28

- Removed the internal historical task prompt `docs/next-steps-dsh.md` and the superseded
  `examples/demo/HANDOFF.md` and `examples/demo/inputs/STP-PENDING-SUBMISSIONS.tsv` from the repository
  (originals preserved outside Git). Added `examples/demo/DATA-ACCESS.md` and
  `docs/evidence-identifiers.md` as the public data-access/reproduction and evidence-label entries.
- Replaced machine-specific paths in public docs with `<repo>`, `<workspace>`, evidence identifiers or
  the case-package name; retained dates, scope, hashes, citations and historical error records. The two
  real-agent acceptance records keep their models, commits, versions, commands, exit codes and failure
  limitations, with a dated path-normalization note.
- Replaced the pending-submission test with a frozen-compounds/binding/log-consistency test; scientific
  decisions, counts and hashes in `CASE-FREEZE.yaml` are unchanged.
- No repository visibility, tag/release, real-data upload or email change.

### v0.1.0 release candidate — 2026-10-28

- Raised the software version to **0.1.0** (`pyproject.toml`, `uv.lock`, `src/rnp/__init__.py`,
  `CITATION.cff`) while keeping the release explicitly **unreleased**; no date-released, DOI, tag or
  release was invented.
- Corrected `CITATION.cff`: removed the unimplemented module-analysis claim, described only current
  CLI/report/provenance capabilities, and added software-separated upstream references (STP, CTD,
  HGNC, PubChem). Added `docs/citations.md` as the direct citation sheet.
- Corrected the publication-status text across README/README.zh-CN, case README, CASE-FREEZE,
  skill-acceptance (dated status note, original session result preserved) and the candidate
  permission summaries. Permission review, publication decision and actual release are now separate.
- Added optional provenance fields for image platform, platform-manifest digest and config digest;
  `case_provenance.json` and `run_manifest.json` now carry the host-observed values rather than
  conflating an index digest with a config digest.
- Prepared the final case package layout: 35 payload files + `SHA256SUMS.tsv` (36 total), renamed
  `PUBCHEM-SOURCE.md`, added `ATTRIBUTION.md`, and documented the versioned release-asset zip,
  verification counts, two-directory execution and exact checksum commands.
- Rebuilt wheel/sdist and installed the wheel into a fresh virtual environment; `rnp --version`
  reports `0.1.0`, and packaged `schemas/` and `R/` resources are present.
- No repository visibility, tag/release, real-data upload, email or CTD notification was performed.

### Candidate README, image provenance and PubChem review — 2026-10-27

- Replaced the candidate README's mixed-directory command with an explicit two-directory workflow:
  run from the repository clone and point `--compounds/--stp-dir/...` and
  `--config-template` at `$CANDIDATE`; verified the command from the repo against the candidate.
- Re-ran the candidate in Linux with explicit `RNP_CONTAINER_IMAGE*` values. New
  `case_provenance.json` records image tag/ID/digest (not null); the earlier image-null run is kept
  historical and was not backfilled.
- Completed PubChem source/field/terms/citation review for the eight CIDs: PUG REST
  `SMILES`/`ConnectivitySMILES` are computed descriptors; per-record OEChem/PubChem releases and
  raw-response hashes are recorded. NCBI states no restrictions by NCBI but submitters may retain
  rights; no CC license is asserted. Added per-CID provenance table and updated candidate/docs;
  publication remains a researcher decision.
- Candidate now has 34 files and refreshed `SHA256SUMS.tsv`; no private/local paths in candidate
  configs/docs, no EML/screenshot/private correspondence included.
- No tag/release/visibility change.

### CTD public non-profit permission and complete candidate — 2026-10-27

- Recorded CTD ticket **#8545** (2026-10-26): public non-profit research including GitHub is permitted
  for the requested 179-gene RA subset/derived outputs, with CTD citation and a data date-stamp;
  commercial use remains separate. Original EML archived locally (`d63991ff…`); full headers parsed,
  no independent cryptographic signature verification claimed; private EML/screenshot not committed.
- Updated source records, CASE-FREEZE, README, handoff/checklist/plan: CTD permission confirmed;
  publication decision and candidate review pending; PubChem structure terms still separately pending.
- Prepared a 33-file complete review candidate outside Git with relative-path configs, STP XLSX,
  actual submitted structures, de-identified log, CTD genes/evidence/query, HGNC, both universes and
  foregrounds, permission/citation files, expected counts and `SHA256SUMS.tsv`.
- Reproduced the candidate from clean commit `90f3178` in Linux: both thresholds complete, checker
  passed, supplied universe hashes matched, manifest no drift; counts match frozen expectations.
- No real data/private correspondence uploaded; no tag/release/visibility change.

### STP original EML archive and submission-date clarification — 2026-10-26

- Archived the original 2026-10-23 SwissDrugDesign reply EML outside Git in the local evidence
  directory; SHA-256 `4085f48a…`; original bytes preserved and removed from the candidate package.
- Parsed full headers: Date `Fri, 23 Oct 2026 11:40:44 +0200` (`2026-10-23T17:40:44+08:00`). The
  receiver headers report SPF pass / DKIM permerror / DMARC none; no independent cryptographic
  signature verification is claimed.
- Recorded the researcher's 2026-10-26 confirmation that the CTD and STP Contact requests were sent
  on the same day. No CTD submission screenshot exists; exact calendar date/time remains unverified.
  The EML Date is the reply date and the quoted 2026-10-21 is prediction generation, not Contact
  submission.
- Updated the de-identified permission summary and CASE-FREEZE evidence/submission-relation fields.
  CTD still awaits a reply; no redistribution permission is inferred from the EML metadata.
- The EML, headers, screenshot and private correspondence remain local-only; no Git/CI/release
  upload, no tag/release/visibility change.

### STP permission confirmation and local release candidate — 2026-10-26

- Recorded the 2026-10-23 SwissDrugDesign reply: the eight native XLSX tables are **CC BY 4.0**;
  attribution is required; the original tables must not be modified; derived analyses are permitted.
  Required citation includes the SwissTargetPrediction website, prediction date 2026-10-21 and
  Daina & Zoete, *Communications Chemistry* 7, 105 (2024).
- Archived the reply screenshot in the local ignored evidence directory (`2880a092…`); `.eml`/full
  headers were not supplied, so signature/header authenticity is not claimed. The screenshot/private
  correspondence is not committed.
- Added a de-identified permission summary, a byte-identical local STP candidate package with per-file
  SHA-256/`FILES.tsv`/README/ATTRIBUTION/DATA-LICENSE, and a release-candidate checklist. The
  candidate is outside Git and not published.
- Updated LICENSE/source records, CASE-FREEZE, HANDOFF, case README, public checklist/sources, README
  and plan: STP tables confirmed; CTD remains pending; the overall public case stays blocked.
- Added an unsent CTD follow-up draft outside Git (suggested 2026-10-28–30).
- No real XLSX, CTD data, private log or full correspondence was uploaded/committed; no tag, release or
  visibility change.

### v0.1 case-entry hardening — 2026-10-22

- `case_run.py` now strictly binds every submission-log row to `stp_file`, rejects duplicate/missing/
  unbound rows, checks CID/submission_id/species/hash, and compares `submitted_structure` to the
  compound's exact stripped SMILES before analysis. A missing/blank compound structure or log column
  fails with the file/entry/field; optional-log behavior remains.
- Source hashing is versioned as `case-source-hash-v2`: it covers `src/rnp`, `R`, `schemas`, the three
  case entrypoint scripts and `uv.lock`/`renv.lock`, excludes caches/venv/build/results/data, records
  core/entrypoint/lock/combined hashes separately, and is explicitly not a full repository/package
  hash. Missing caches no longer change the hash; controlled source edits do.
- The formal `case_run.py` entry now invokes `case_check.py` after both manifest checks. Overall
  `complete` requires analysis + manifests + independent check; child/checker failure exits non-zero
  and persists `status=failed`, `failed_stage`, `failed_command`, `child_exit_code` and prior commands.
- Linux CI R job now runs the synthetic case entry end-to-end (both thresholds + checker with expected
  counts) and a wrong-structure rejection path. Docs, schema, Skill boundary and tests updated.

### v0.1 portable case entry, provenance and final acceptance — 2026-10-21

- Fixed case-record consistency: actual `.xlsx` bindings, actual local submitted-structure evidence,
  no stale "missing disease/STP/background" text; split local-complete vs public-release-blocked
  status and replaced the fixed `blocked` assertion with evidence-based status checks.
- Added `scripts/case_run.py` (portable preflight, fixed 0.10/0.05 configs, full CLI chain, no
  overwrite, no downloads/submissions) and `scripts/case_check.py` (independent T_r/foreground and
  hypergeometric/BH checks). Added `docs/case-run.md`, schemas and tests.
- Added optional manifest `code.source_attestation` and `container` provenance plus a case
  `case_provenance.json` schema; source/container values are explicitly host-declared, never
  fabricated. Avoided backfilling old manifests.
- Clean-clone `e81f5bf` Linux run: source hash `f271…`, image digest `sha256:e341…`,
  R 4.5.2/clusterProfiler 4.18.4, both thresholds complete, manifest 10 inputs no drift, independent
  check passed; synthetic quickstart also complete.
- Final-revision Codex real-agent acceptance: normal/missing/partial/tamper/zero plus Linux
  enrichment/report via Docker; Skill hash `f2002b72…`. One PowerShell wrapper exit-display caveat
  and the fact that Codex ran on the host are recorded; no Codex-in-Linux claim.
- Public CTD/STP redistribution remains permission-pending; local inputs/results not committed or
  uploaded. No tag/release/visibility change.

### v0.1 RA case local Linux calculation — 2026-10-21

- Verified the Codex handoff: 8 XLSX files match `file-checks.json` (size/SHA-256), 8/8 explicit
  `stp_file` bindings match `compounds.tsv`, log hashes match; 800 rows, 0 invalid, 676 rows at 0.10
  and 740 at 0.05. Original XLSX files were not renamed or modified.
- Received local materials are not committed/uploaded: CTD disease extract, STP XLSX, submission log
  and result tables remain in `data/local`/the external handoff directory; CTD/STP redistribution
  permission is still unconfirmed.
- Generated and froze local conditional backgrounds by the approved rule: 0.10 T_r=239,
  foreground=15; 0.05 T_r=267, foreground=17 (multi/composite excluded, no mapping loss).
- Ran the full chain in Linux Docker (`bioconductor/bioconductor_docker:RELEASE_3_22`, R 4.5.2,
  clusterProfiler 4.18.4, DOSE 4.4.0): both thresholds complete; `manifest --check-inputs` 10 inputs,
  no drift.
  - 0.10: intersection 15, network 23 nodes/67 edges, effective background 234, 704 terms,
    0 significant (`completed_no_significant_terms`).
  - 0.05: intersection 17, network 26 nodes/74 edges, effective background 262, 747 terms,
    2 significant GO BP terms at p.adjust 0.0481979 (conditional within predicted targets).
- Independent check recomputed hypergeometric p-values and BH for all 704/747 result rows and
  rederived T_r/foreground from targets + HGNC + CTD genes; passed. Results remain local-only.
- Updated CASE-FREEZE to record `case_computed_in_linux: true`, local run paths/counts and
  `public_release_status: blocked`; no repository visibility/tag/release change.

### v0.1 case decisions: RA disease, background rule and STP pending list — 2026-10-21

- Applied the researcher's disease decision: **Arthritis, Rheumatoid**, exact MeSH `D001172`, no
  child expansion; CTD `genes_curated` query with `marker/mechanism` or `therapeutic` direct evidence,
  inferred-only excluded. Local extract: 179 unique genes, 179 rows; query/release/date/rules/evidence
  counts and hashes recorded in `examples/demo/inputs/CTD-QUERY.md`. CTD redistribution is not
  confirmed, so the disease data remains local-only and the case stays blocked.
- Applied the pre-declared conditional background rule: for each threshold r, T_r = HGNC-normalised
  unique targets before disease; background=T_r, foreground=T_r∩D; 0.10 and 0.05 generated
  separately. Added `scripts/build_case_background.py`, `run-0.05.yaml`, `BACKGROUND-RULE.md`, and a
  rule/foreground regression test. Actual universes remain blocked until STP exports exist.
- Added `STP-PENDING-SUBMISSIONS.tsv` (CID, species, expected filename, log row) and a local
  version with the actual PubChem SMILES; no STP submission is automated. The submission log remains
  outside the export scan directory.
- Fixed `test_case_freeze.py`: CSV/XLSX exports are now allowed in `inputs/stp/`, while the log is
  still checked not to be mixed into that directory; when exports exist, they must match the explicit
  bindings and the completed log evidence.
- Updated README/plan/HANDOFF/freeze checklist for HGNC frozen, RA decision, background rule and the
  remaining permission/STP gaps.

### v0.1 case data preparation fixes — 2026-10-20

- Fixed `scripts/fetch_pubchem_structures.py`: the current PUG REST endpoint returns `SMILES`
  (stereochemistry included where defined) and `ConnectivitySMILES` (connectivity only), not the old
  `CanonicalSMILES`/`IsomericSMILES` names. The parser now checks the returned CID, requires both
  structure fields non-empty, records field meanings/raw-response hashes/retrieval time, writes
  atomically, and fails instead of producing an empty-structure success table.
- Re-fetched the 8 local structures; new local table SHA-256
  `c43811542fe1ef1856c8e9aefd2c1805e400d0c87d6093117565c04e9ebc6d02`, 8/8 non-empty SMILES.
  Local-only (`data/local/`), not committed.
- Moved the STP submission log out of the export scan directory:
  `examples/demo/inputs/STP-SUBMISSION-LOG.tsv` (was inside `inputs/stp/`, where ingest would
  quarantine it as an unbound export). Updated the template references, HANDOFF, freeze and tests;
  the unbound-export isolation rule is unchanged.
- Corrected the Skill zero-result guidance: only intersection/network are zero; raw target, disease
  gene, linkage and mapping-loss counts keep their audited values.
- Added PubChem field/CID/empty-response regressions and a local metadata-vs-freeze consistency test.
- Frozen the HGNC normalisation input: downloaded the 2026-10-16 complete-set snapshot under CC0,
  derived a 45,277-row Approved `hgnc_map.tsv`, committed it with raw/derived SHA-256, snapshot date,
  source URL and attribution (`examples/demo/inputs/HGNC-SOURCE.md`); updated the `run.yaml`
  reference to the actual snapshot date and removed HGNC from the missing-input list.

### v0.1 restore entry, case handoff and real-agent Skill acceptance — 2026-10-20

- Fixed `scripts/restore_r.ps1`: every Rscript call now checks `$LASTEXITCODE`; bootstrap or restore
  failure stops with a non-zero status and no success hint. Both entry points resolve the **actual
  absolute library path** (explicit path absolutized; default path resolved by renv, never guessed)
  and print the exact `R_LIBS`/`RNP_RSCRIPT` to use.
- `scripts/restore_r.sh` is now executable in Git (100755); CI calls the project restore script
  instead of an inline `renv::restore`, checks the printed absolute path, and verifies that a
  Python-launched `Rscript` sees the restored library through `R_LIBS`.
- Added restore-script regressions for bootstrap failure, restore failure, explicit path and
  default path, using temporary substitute processes (no real R download).
- Case preparation: compounds now carry explicit `stp_file`/`submission_id` bindings; added the
  `SUBMISSION-LOG.tsv` template, a compact `HANDOFF.md`, and a reproducible local PubChem fetch
  script. The PubChem structures were fetched locally (8 rows, SHA-256 recorded) into the ignored
  `data/local/` only; disease/HGNC/universe/STP inputs and licence evidence remain missing. The
  case stays `blocked`; no source, date, structure or STP export was fabricated.
- Skill: instructions now reuse recorded/applicable decisions and ask only for missing, conflicting
  or changed decisions; the 8 compounds/CTD/0.10 thresholds are explicitly case configuration, not
  generic defaults. A **real-agent session** (DeepSeek Harness/`deepseek-flash`, Windows, commit
  `49f0996` + dirty worktree) executed normal/missing/partial/tamper/zero: 5/5 passed, enrichment
  skipped due the Windows R `0xC0000005`, no pytest used. Full report:
  `docs/skill-agent-acceptance-2026-10-20.md`.
- Linux CI run 39415883483: 4/4 jobs success; the R job called `scripts/restore_r.sh`, checked the
  absolute `R_LIBS` path, verified a Python-launched `Rscript` saw that library, and ran the full
  synthetic chain.

### v0.1 case freeze and Skill acceptance — 2026-10-20

- Environment status corrected: Linux CI (run 39393951056) restores `renv.lock` and passes the full
  synthetic chain; an independent Codex run on Windows reproduced R exit `0xC0000005`
  (3221225477) with a normal-looking meta and 11 failing R tests. Windows remains unverified; the
  non-zero exit guard is kept and no failures are hidden.
- Added explicit R bootstrap/restore/library scripts (`scripts/restore_r.sh`,
  `scripts/restore_r.ps1`) and documented library selection (`R_LIBS`, `renv::restore`) and system
  dependencies.
- Public case frozen as **BLOCKED** in `examples/demo/CASE-FREEZE.yaml`: recorded decisions
  (8 PubChem CIDs, 0.10/0.05 thresholds, GO BP/BH, manual STP) are reused; disease genes, eight
  manual STP exports, HGNC snapshot and licence evidence are listed as missing. No source, hash or
  scientific result was invented, and no STP submission was automated.
- Thin Skill behavior acceptance: `tests/skill/test_skill_scenarios.py` exercises normal, missing
  input, partial upstream, hash tampering and zero-result flows through the existing CLI; the Skill
  records the scientific decisions and failure handling. Not yet a real-agent validation claim.
- CI R job continues to restore the lock; Linux remains the verified case environment.

### Release hardening, R lock and clean-environment verification — 2026-10-20

- Wrapper layer: every non-zero `Rscript` status is now authoritative. Exit code 2 remains an
  input/background error; any other non-zero status (crash, kill, wrapper failure) raises an
  external-tool failure even when `enrichment_meta.json` says `ok`. Exit 0 without a meta file is
  rejected too. Added simulated regressions for rc=1/137 with a normal-looking meta and for the
  no-meta case.
- Enrichment engine sets: R now writes `effective_foreground.tsv` and `effective_background.tsv`
  (actual Entrez sets passed to the engine), records their counts/hashes in the audit, and uses
  them for ORA. Added a distinct `no_ontology_annotation` status for "mapping succeeded but no
  selected-ontology annotation" (e.g. XIST/H19 with GO BP); this is not reported as a mapping
  failure or a generic analysis failure. Report verifies the new files and shows effective counts.
- Clean R environment: a fresh isolated library was installed from CRAN + Bioconductor 3.22 with
  `pak` (clusterProfiler 4.18.4, DOSE 4.4.0, org.Hs.eg.db 3.22.0) and passed 25 R-dependent tests
  (bridge, synthetic hypergeometric/BH benchmark, enrichment, report). `renv.lock` (121 packages,
  R 4.5.2) was generated from that verified library, not from the host library.
- Clean project restore: a copy of the working tree with no `.venv`/results was installed with
  `uv sync --locked --extra dev`; the full suite passed 130 tests, including the hypergeometric/BH
  benchmark and the enrich→report chain. A separate clean-project quickstart with the isolated R
  library completed ingest→intersect→network→enrich→report→manifest with all stages `complete`.
- CI R job now restores `renv.lock` (`renv::restore`) and exposes it through `R_LIBS` instead of
  installing unpinned Bioconductor packages.
- Added a thin CLI-only Skill draft (`skills/np-workflow/SKILL.md`) with static tests, plus
  `docs/public-case-sources.md` (candidate data sources and license checks, no dataset committed).
  The Skill is **not** claimed validated, and no public case exists yet.

### Release hardening — 2026-10-19

- Compound identity: explicit IDs are reserved before automatic allocation, new explicit IDs are
  persisted to the registry, and reusing a registered ID for a different name/group is now a hard
  error instead of a note. Regression tests cover explicit/auto collision, persistence and conflict.
- Report: verifies every artifact it reads (targets, compounds, edges, intersection, disease,
  exclusions, conflicts, Venn data, enrichment result/meta/significant views, universe) and checks
  each stage's parent-audit hash/status/directory link. `report_audit.json` now lists verified
  artifacts; missing hashes are errors, not silent skips.
- Enrichment: `universe` now separates mapping input/mapped/unmapped from the **statistical
  background** actually passed to the engine; a full mapping failure records every input symbol as
  unmapped and `statistical: null`; foreground full failure likewise counts all genes as unmapped.
  The R bridge passes the statistical background to clusterProfiler and records it.
- Quickstart: one config `examples/quickstart/run.yaml` is used by both README and CI; the README
  paths (`results/quickstart/...`) are now real. Makefile installs with `uv sync --locked`.
- CI: installs from `uv.lock` via `uv sync --locked --extra dev`; the smoke job runs the same
  quickstart config, and the R job runs the full quickstart including enrichment and report.
- Added `docs/environment.md` recording the actual Windows/R/DOSE environment, the R exit-status
  behavior (DOSE stderr is not a failure), and CI versions; added R exit-status regression tests.
- Stale docs cleaned: public-case/demo notices, next-steps task marked historical, enrichment
  acceptance updated (mapped vs statistical background, CI evidence).

### Report command — 2026-10-19

- Added `rnp report`: renders Markdown from a run directory's audited stages after verifying the
  recorded hashes (targets, compounds, edges, intersection, disease, universe) and the config
  identity of every stage.
- Missing stages are rendered as "not run"; partial stages are refused by default and only included
  with `--allow-partial`, with the override recorded in the report and the manifest.
- Added `report.schema.json` and `report_audit.json` (stage statuses, audit hashes, report SHA-256),
  plus a per-report manifest chaining the stage audits.
- The report contains only evidence-bound numbers: per-group intersection/network counts, exclusion
  and mapping-conflict counts, enrichment mapping loss and top filtered terms, provenance and
  explicit limitations. It does not claim mechanism, direction, or efficacy.
- Added 9 report tests (ingest-only, full chain, enrichment, tampered hash, overwrite, partial
  override, zero result, CLI) and added report rendering to the CI smoke test.

### Enrichment CLI — 2026-10-19

- Added `rnp enrich`: per-group ORA through the R `clusterProfiler` bridge with an explicit
  background (`enrichment.universe_file`, required). An unmappable explicit background is a hard
  error and is never replaced by the default annotated genome.
- The complete tested-term table is always written (`enrichment_result.tsv`), plus a filtered
  `enrichment_significant.tsv`. "Completed with no significant term" is a distinct status from a
  failed R analysis and from an unmapped foreground.
- Added `enrichment.schema.json` (stage audit) and recorded per-group mapping loss, tested-term
  counts, result/meta hashes, R exit code and package versions.
- R bridge now computes the complete table with `pvalueCutoff = qvalueCutoff = 1`, reports the
  requested cutoffs and the explicit background counts, and supports frozen
  `synthetic_gene_sets` for an independent hypergeometric/BH benchmark.
- Added tests: background required, zero-foreground empty result, missing Rscript, overwrite guard,
  live GO contract, CLI, and a combinatorial hypergeometric/BH benchmark that computes expected
  values independently in Python.
- Updated README (quickstart, command table), architecture, enrichment acceptance notes and CI
  R job to include the new stage.
- CI: [run 39247312505](https://github.com/zym137706-ops/reproducible-network-pharmacology/actions/runs/39247312505)
  completed green for all four jobs (Python 3.10/3.11/3.12 lint+tests+demo+wheel, R 4.5 bridge tests).

### Hardening — 2026-10-19 (v0.1 slice)

- Ingest now requires an explicit compound↔export binding (`stp_file`) unless
  `inputs.allow_filename_match: true` is set as a recorded compatibility mode. Unbound exports are
  quarantined in `stp_audit.json` and never enter `targets.tsv`.
- File status is a taxonomy, not a boolean: `ok`, `partial`, `below_threshold`, `invalid_rows`,
  `no_predictions`, `error`, `quarantined`. `rows_invalid` is counted separately from
  `rows_below_threshold`; `rows_valid` and `rows_below_threshold` are both reported. Missing required
  columns raise a consistent error.
- Run-level `stage_status` (`complete` / `partial` / `failed`) is written to the audit; failed runs
  leave no output directory, partial runs exit 3.
- `rnp intersect` and `rnp network` verify the parent audit, stage status, parent hashes and config
  identity, and refuse incomplete upstream stages unless `--allow-partial` is passed; the override is
  recorded in the audit and manifest.
- Output directories are written through a temporary sibling and atomically moved; existing outputs
  are refused unless `--force` is passed.
- Stable compound identity: a persistent registry (`results/registry/compound_registry.tsv` by
  default, or `inputs.compound_registry`) assigns/reuses `compound_id`; explicit IDs, case-insensitive
  matches and renames matched by `stp_file` are recorded as such. This is a name-based migration, not
  a chemical-structure registration (v0.2).
- Manifest schema 2.0 separates **code identity** (package version/commit/root) from **config
  identity** (path, SHA-256, config-repository state), records parent-stage audit hashes and the
  stage status, and records whether an output was overwritten.
- Zero-intersection runs now produce a valid **empty** network audit and no fabricated group
  directory.
- Added `scripts/synthetic_demo.py`: one command runs five synthetic scenarios (normal, extra export,
  zero intersection, ambiguous mapping, partial upstream) and compares results with hand-computed
  expectations.
- Packaged `R/` scripts into the wheel and added `rnp.resources` so the Venn script is locatable after
  installation.
- 28 new/changed tests (88 total in this environment); schemas updated to `stp_audit` 1.1,
  `intersection` 1.1, `network` 1.1, `run_manifest` 2.0.
- Added `docs/public-case-checklist.md` and `docs/enrich-acceptance.md`; synchronized README,
  architecture and this changelog with implemented vs pending status.
- Still pending: enrichment CLI, report, Skill layer, public scientific case, generated Python lock
  and recorded CI/wheel-install evidence.

### Documentation / design — 2026-10-19

- Added the maintained Chinese v3 plan, upstream identity/selection contract, candidate-pair/docking
  contract and a bounded DSH implementation handoff.
- ADR 0004 stages the v0.1 core, v0.2 upstream and v0.3 minimal calibrated docking; topology/MCODE
  remain independent extensions. ADR 0003 scope is partially superseded.
- Corrected mass/identity, redocking/RMSD, pLDDT, failure-status and numeric-validation requirements;
  synchronized README, architecture, limitations and review decisions with pending implementation.
- These are documentation changes only: no CLI/Schema/runtime behavior or dependency was changed,
  no new test run/release is claimed, and prior staged work is preserved.

### Added (existing implementation)

- `rnp intersect`: HGNC normalization of target genes (approved/previous/alias/unique-UniProt,
  with ambiguity and symbol↔UniProt conflicts reported), best-probability deduplication per
  compound–gene pair, disease intersection, per-group set counts, `venn.json`, and an audit of every
  excluded row.
- `rnp network`: per-group Cytoscape node/edge/MOLlist tables with invariant checks (endpoint/node
  consistency, no duplicate edges, MOLID coverage, compound↔gene collision detection).
- `R/venny.R`: optional two-set Venn figure (PNG + PDF) rendered from `venn.json`.
- Schemas `intersection.schema.json` and `network.schema.json`; `inputs.hgnc_map` and `network.*`
  added to the run schema.
- 22 new tests (60 total): mapping rules, exclusions, collision handling, CLI chain, manifest
  contracts, optional R Venn rendering.

### Planned

- Public-data demo with golden files
- `rnp enrich` CLI, explicit background/status handling and independent numeric tests
- Upstream structure identity/selection (v0.2); limited calibrated docking (v0.3)
- Independent later topology/RRA and MCODE extensions
- `rnp report` and the agent skill layer

## [0.0.1] scaffold - 2026-10-18

Local package/scaffold milestone; this heading does not assert a published tag or GitHub release.
Historical test totals below are prior reports, not a fresh result from this documentation revision.

### Added

- Python package `reproducible-network-pharmacology` with the `rnp` CLI.
- JSON Schemas for the run config, STP audit, run manifest and the R enrichment bridge.
- `rnp validate`: schema validation plus existence checks for every declared input.
- `rnp ingest stp`: SwissTargetPrediction `.csv` / `.xlsx` parsing with merged-title-row
  detection, multi-symbol and composite-target handling, probability validation, per-file
  audit (`stp_audit.json`), deterministic `targets.tsv`, and a `run_manifest.json`.
- `rnp manifest`: schema validation plus input-hash drift detection.
- `R/ora.R`: GO/KEGG over-representation bridge via `clusterProfiler`, reporting its own
  package versions and writing a stable result table.
- Tests: 38 cases covering config validation, every known STP trap, CLI exit codes, manifest
  drift, and the R bridge contract (live run when `Rscript` is available).
- CI: lint + tests on Python 3.10–3.12, plus an R contract job on `main`.
- Documentation: architecture, review gates, limitations, data licenses, three ADRs.
