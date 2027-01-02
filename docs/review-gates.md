# Scientific review decisions and gates

Updated 2027-01-01 (M3.4.7 review). This is the target decision contract, not a claim that an interactive gate
engine or every decision artifact exists. Current CLI behavior must be checked in source/tests.
Keep decisions and their evidence separate from approval to perform ordinary engineering work.

## Core decisions

| Gate | Scientific decision | Existing evidence / target recording |
|---|---|---|
| G1 | Which compounds are in scope and why | Current compound list; explicit include/exclude/needs_review decisions with content-derived decision IDs in `selection_decisions.tsv` (`rnp compounds select`, implemented in v0.2.0; `rnp ingest stp --selection` and the stages after it use only the selected compounds) |
| G2 | Prediction threshold and rationale | Current run config; planned threshold/invalid/no-result states and sensitivity records |
| G3 | Resolve ambiguous/retired symbols and symbol–UniProt conflicts | Current gene_mapping_conflicts.tsv and exclusions; accepted resolutions need traceable decision references |
| G4 | Treatment of composite/multi-symbol targets | Current target_exclusions.tsv; no probability distributed to subunits |
| G5 | Disease source, query, inclusion criteria and retrieval version | Config/source records; actual file provenance required before calling the result reproducible |
| G6 | Pathway display filtering | Planned raw/filtered/excluded tables; correction family remains unchanged |
| G7 | Wording supported by actual evidence | Planned report linked to specific results; no claims of binding, effect direction or efficacy |

## Upstream and docking decisions

| Gate | Decision and stopping condition | Target recording |
|---|---|---|
| G8 | Structure identity, MSI evidence, salt/stereo/charge policy; unresolved identity cannot become a confirmed structure automatically | Structure registry, transformations and evidence references; see upstream.md |
| G9 | Explicit candidate inclusion/exclusion; property rules do not silently delete original records | Selection decisions, rules version, rationale and reviewer/method: `selection_decisions.tsv` of `rnp compounds select` (implemented in v0.2.0); a candidate without a decision is held for review, not selected; `rnp ingest stp --selection` parses only the exports of selected compounds and records the others as not selected |
| G10 | Which compound–protein pairs and receptor/site/control are suitable | M1.3 records pair decisions in `reviewed_pairs.tsv` via `rnp pairs review` (v0.4.0-alpha.1 pre-release). Inclusion advances a pair to M2 receptor assessment. M2.2 `rnp receptors check` (v0.4.0-alpha.1 pre-release; current rules `v0.4.0-receptor-check.3`) builds receptor records and residue maps and only reports for review. After one obvious long deletion, a baseline suffix of at least 24 unpaired entity residues is eligible for conservative anchored tail recovery only when it begins after at least 40 unpaired reference residues, reaches 80% identity over standard residues and contains an exact 8-residue anchor unique in both sequences. A unique best anchored candidate is recorded as `recovered` without changing the baseline prefix. Tied or unanchored candidates are `ambiguous` and keep the baseline. Recovery is a heuristic, not proof. M2.3.2 `rnp receptors review` records a researcher decision for each pair and receptor and replays only a current-rule check. Historical rule audits are rejected before replay and left unchanged; re-run `rnp receptors check` into a new `--out` directory before review. Verification uses `g10-local-3`. Inclusion requires a local regular UTF-8 JSON evidence file bound through `evidence_file` (relative to the decisions directory) and lowercase `evidence_sha256`; its schema `receptor_evidence` must match the decision's pair, receptor, both snapshot hashes, assembly, pocket, control component/label/role, references and rationale, and add distinct non-placeholder site, local-quality and control assessments. When `construct_review.conflict_count > 0`, the evidence file must also add a non-placeholder `sequence_conflict_assessment` distinct from those three assessments. Unresolved construct risks and substitutions at exact UniProt `Active site`, `Binding site` or `Site` coordinates block inclusion. Obvious placeholder text is rejected without arbitrary length gates. Inclusion also requires `control_role=native_reference`, a noncovalent non-additive control (common additives such as EDO, AKR, B3P, GOL and SO4 are blocked), and geometry inspection covering all same-chain non-H positive-occupancy contacts with all alternate conformers; undeclared contacts are reported in `omitted_seq_ids` and block inclusion. Verification reports `geometry_status` (`not_run`/`inspected`), nullable atom counts when `not_run`, and sorted unique integer `contact_seq_ids`/`omitted_seq_ids`. Local evidence checks establish traceability, not scientific truth. Unresolved records stay pending. See [docking.md](docking.md) §2.3 and §3.3. |
| G11 | Preparation, sampling budget, redocking/QC acceptance and reporting | Locked protocol, per-check outputs, actual commands/logs and acceptance decision. The M3 slices, acceptance criteria and G11 questions are listed in the [project plan](project-plan.zh-CN.md#73-m3-受体与配体准备). Use existing G10 decisions unchanged. M3.1 checks the [protocol and G10 evidence](docking.md#34-m31-协议与准入复核) offline. A protocol must bind the identity (id, version, SHA-256) of every external rule, model, template map or decision record its policies rely on. A bound rule is protocol content, so changing it changes `protocol_id`. M3.2 executes ligand policies mechanically from the locked protocol, refuses the policies it does not implement, and chooses no G11 value (see [docking.md §3.5](docking.md#35-m32-配体状态与构象库)). Q11-A confirms the separate `dock` extra with a `Python >=3.12` marker and the full dependency set of Meeko 0.9.0, RDKit, SciPy 1.18.1, Gemmi 0.7.5 and tqdm 4.70.2. Q11-B sets Linux/WSL2 x86_64 CPython 3.12 as the formal target and Windows as exploratory only. Q11-C keeps project code MIT, installs third-party packages independently and records notices in `THIRD_PARTY_NOTICES.md` and `docs/software-licenses.md`. Q11-D prefers Vina Python bindings for M4 in principle without introducing `vina` now. Q11-E fixes the technical route as Python API, two-way indices, independent reconstruction, seven item-by-item cross-checks and six M3.3 sub-slices. M3.3.1 is the dependency, licensing and schema-hardening slice. M3.3.2 generates ligand PDBQT bytes in memory under the locked protocol and blocks instead of returning text that lacks a required REMARK (see [docking.md §3.7](docking.md#37-m332-配体-pdbqt-生成适配库)); it writes nothing to disk, introduces no Vina and chooses no G11 value. M3.3.2.1 hardens it after an independent review (PDBQT generated from the recorded SD-file bytes, record snapshot, exact structure and REMARK checks; see [docking.md §3.8](docking.md#38-m3321-配体-pdbqt-生成一致性加固)); it still writes nothing to disk and chooses no G11 value. M3.3.3 covers the dual index and atom mapping built from the recorded SDF bytes and the written PDBQT, with the source atom definition confirmed by the researcher and no G11 value chosen (see [docking.md §3.9](docking.md#39-m333-双索引与原子映射)); it still writes nothing to disk and introduces no Vina. The M3.4 A-G contract decisions below are synchronized for synthetic contract development only. Q2-Q5 and Q8-Q10 remain candidate values, G11 stays open, and real-system preparation or M3.7 requires a complete researcher-confirmed G11 protocol. A valid protocol or synthetic fixture cannot authorize preparation. |

**G11 status (2026-12-29).** Confirming Q11-A through Q11-E and synchronizing the M3.4 A-G contract decisions does not close G11.

- Q11-A: separate optional extra `dock` with a `Python >=3.12` marker and the complete dependency set of Meeko 0.9.0, RDKit, SciPy 1.18.1, Gemmi 0.7.5 and tqdm 4.70.2. Default installation and default CI do not install docking tools. The exact RDKit version comes from the locked environment.
- Q11-B: Linux/WSL2 x86_64 CPython 3.12 is the formal target. Windows is exploratory only.
- Q11-C: project code remains MIT. Third-party packages are installed independently by users and are not vendored. Their terms and attribution are recorded in `THIRD_PARTY_NOTICES.md` and `docs/software-licenses.md`.
- Q11-D: M4 should prefer Vina Python bindings in principle. `vina` is not introduced now, has no new pinned dependency here, and does not create an execution capability.
- Q11-E: M3.3 follows the confirmed technical route of Python API, forward and reverse SDF/PDBQT indices, independent reconstruction, seven item-by-item cross-checks and six sub-slices. M3.3.1 covers dependency and licensing protocol plus schema hardening. M3.3.2 covers the in-memory ligand PDBQT generation adapter, hardened by M3.3.2.1 after an independent review. M3.3.3 covers the dual index and atom mapping. M3.3.4 covers the independent rebuild from the written PDBQT bytes and their REMARKs ([docking.md §3.10](docking.md#310-m334-独立重建库)). M3.3.5 covers the seven-item cross-check of source structure, SDF, PDBQT, atom mapping and independent rebuild ([docking.md §3.11](docking.md#311-m335-七项互证库)). M3.3.6 covers ligand preparation record integration with original-byte hash checks and full evidence replay ([docking.md §3.12](docking.md#312-m336-配体准备记录整合库)); it is implemented in the development tree (unreleased), and M3.3.5.1 hardened the cross-check before M3.3.6 started.

**M3.4 A-G contract decisions (2026-12-29).** These entries synchronize contract targets for synthetic M3.4 work. A second example still needs independent G10 review. Real-system execution remains outside this authorization.

- A (Q1): retain 5KIR (chain A; luteolin and apigenin, with RCX as native control) as a G10 inclusion example. Missing heavy atoms predict a Q7 block, so it cannot demonstrate successful preparation. Screen a second positive example separately, and that example must still pass G10.
- B (Q6): use the complete explicitly listed assembly. Record component decisions per chain/component instance for water, metal, cofactor, native control and other ligands. Use only frozen, offline, protocol-bound templates. A declared critical cofactor that cannot be expressed with those templates blocks preparation. In the development tree M3.4.3 (`rnp.docking.components`, unreleased) implements per-instance decisions with bound rule references and full replay from frozen inputs and rule bytes; native control is recorded `separated` and retained by locator outside receptor component decisions.
- C (Q7): a retained residue with any missing heavy atom blocks. Do not delete the residue, invent the atom, complete missing heavy atoms, or use a tool deletion option to skip it.
- D (Q2-Q5, candidate values only): `preserve_registered`, one ligand state and no pH-driven protonation/tautomer enumeration; block unspecified stereochemistry, salt/multi-fragment input and net-charge change; generate three conformers with embedding seeds `101`, `202`, `303`, optimize with MMFF94s and block on failure/non-convergence with no fallback; block when the frozen mmCIF control bond table is missing or incomplete, and independently generate the control starting conformer while keeping crystal coordinates only as reference.
- E (Q8-Q10, candidate values only): expand each bounding-box face by 6 Å with 2 Å ligand clearance; 30 Å is the advisory threshold, 40 Å is the candidate hard side limit, and a side over 30 Å blocks instead of increasing the sampling budget; candidate scoring is `vina` with exhaustiveness `32`, num_modes `9`, energy_range `3` kcal/mol, CPU `1` and seeds `11`, `23`, `37`; `qc.required_checks` uses the complete set with no subsetting and any failure blocks, top-1 is primary and top-5 auxiliary, 2 Å remains the reference criterion, and same-environment rerun score/pose tolerances remain unresolved.
- F (Q11): keep Q11-A through Q11-E unchanged. Split M3.4 into seven slices in this order: M3.4.1 synthetic records, rule-source hashes, protocol and cross-table validation; M3.4.2 frozen structure and complete explicit assembly (including mmCIF fixtures); M3.4.3 component-decision replay; M3.4.4 missing heavy atoms, altloc and offline templates; M3.4.5 receptor PDBQT plus PDB output; M3.4.6 receptor mapping cross-check; M3.4.7 record integration and acceptance. Output, mapping, cross-check and integration artifacts belong to their respective slices.
- G: authorize only M3.4 synthetic development. M3.4.1 is limited to synthetic records, rule-source hashes, protocol and cross-table validation (implemented and accepted in the development tree, unreleased). M3.4.2 is limited to the mmCIF reading contract, the synthetic mmCIF fixture, frozen acquisition hash re-verification and explicit assembly instance enumeration (`rnp.docking.assembly`, implemented in the development tree, unreleased; its `dock_assembly_enumeration` record is not yet linked by `check_links`). M3.4.3 is limited to per-instance component decisions, native-control separation, critical-cofactor offline expressibility blocking and full replay (`rnp.docking.components`, with independent `dock_component_rule` and `dock_component_decisions` schemas, implemented in the development tree and merged to `main` unreleased via PR #1 at `c657c06`, not yet linked by `check_links`, and `decided` is not `prepared`). M3.4.4 is limited to per-residue missing-heavy-atom (`block` only), explicit-per-residue altloc, offline protonation (`explicit_per_residue` and `locked_template_map`), nonstandard residue (`block` and `explicit_template_only`) and kept-cofactor template-catalog checks with full replay (`rnp.docking.residues`, with independent `dock_residue_rule` and `dock_residue_decisions` schemas, merged to `main` unreleased via PR #2 at `d3fedae` with M3.4.4.1 hardening merged at `12c54ba`, not yet linked by `check_links`, `decided` is not `prepared`, and no PDB/PDBQT output). M3.4.5 is limited to in-memory receptor PDBQT plus matched PDB dual outputs from replayed `decided` component and residue records using a protocol-hash-bound `dock_receptor_template` bundle (`receptor_template_rule` non-null) and `rnp.docking.receptor_outputs` (implemented in `main` unreleased via PR #4 at `f22d6d3`; the record schema `dock_receptor_preparation` is unchanged, template bundle schema is not in `check_links` kinds, disk writes to M3.6, and `prepared` is never G11 approval). M3.4.6 is limited to independent bidirectional mapping from frozen mmCIF instances to receptor PDB/PDBQT atoms (`rnp.docking.receptor_mapping`, schema `dock_receptor_atom_mapping`) and independent item-by-item cross-checking of re-read PDB/PDBQT bytes (`rnp.docking.receptor_crosscheck`, schema `dock_receptor_cross_check`), merged in PR #5 (unreleased). M3.4.7 merged via PR #6. M3.5 development covers synthetic boxes only. Real-system preparation and M3.7 still wait for a complete G11. Do not introduce Vina or freeze G11.

The 2026-12-30 review covers M3.4.3 and M3.4.4 synthetic contracts only. Reject changes between reads, block rules with invalid Unicode or excessive nesting, and reject oversized or unprintable candidate values, entry arguments (`pdb_id`, `accession`, `declared_chains`, `protocol`) and YAML/JSON config integers with `InputError` or `ConfigError` rather than bare `ValueError`. The 2026-12-31 M3.4.4.1 hardening extends this gate: non-path `directory` arguments raise `InputError` (never bare `TypeError`), `accession` must match the canonical UniProt accession schema pattern and `assembly_id` must be UTF-8-encodable before I/O, surrogate object keys in candidates or protocols are escaped via `safe_text` so `InputError`/`ConfigError` messages and `as_json_error` JSON always encode as UTF-8, a matched protonation rule with an unavailable template blocks even for non-required residues (only non-required residues with no rule hit omit protonation without `protonation_template_unavailable`), and malformed non-protein `atom_site` fields raise `InputError` naming file and `atom_site[i]` instead of being silently skipped. M3.4.4 remains synthetic and offline only (Q7 block, no deletion or completion). M3.4.5 synthetic gates: template bundle bytes must match the protocol-bound `receptor_template_rule` hash and `dock_receptor_template` schema; all Meeko template keys must be in the bundle and all input residues in `set_template` with `ambiguous={}` so CCD network fetches are unreachable; `allow_bad_res=False` and no residue deletion/radius-deletion or forgiveness options; `mk_prep` taken from the bound bundle; input contains only kept chains/components and selected altloc heavy atoms; PDB is built from the same non-ignored molecule-setup loop as Meeko's rigid PDBQT (never unfiltered `Polymer.to_pdb()`) and both byte streams must re-parse and match row by row with a 1:1 source heavy-atom bijection and explicit template-added hydrogen roles; any failure on the upstream-`decided` path blocks with `preparation_failed` and null outputs rather than `prepared` or partial bytes; every returned record passes `dock_receptor_preparation` schema and `receptor_decision_problems`. M3.4.6 merged via PR #5. M3.4.7 links the synthetic evidence in the development tree. G11 remains open.

**M3.4.5 regression checks (2026-12-31).** Require all explicit modification and
protonation references at a residue to resolve to one Meeko key. Missing or conflicting
references block even if a component fallback exists. Require unique atom names per
template and per selected source group, matching heavy elements, complete template
indices and exactly the hydrogens retained by the bound merge policy. Verify the
assigned template and atom properties before and after writing. Reject malformed
fixed columns or a PDBQT type or charge differing from the pre-write setup.
On failure return no bytes or correspondence. These checks cover synthetic
preparation only.

**M3.4.6 synthetic gates (merged, unreleased).**
Tighten `parse_pdb_atoms` to accept only fixed-width `ATOM  ` rows plus one final `END` and
refuse every `TER`-prefixed line or missing `END`. Bind source heavy-atom coordinate
checking in M3.4.5 preparation to `tolerances.prepared_coordinate_angstrom` using
Euclidean distance (`deviation <= tolerance`), validated as a finite positive non-bool
number before toolchain discovery and I/O. Require the new protocol tolerance
`tolerances.receptor_output_coordinate_angstrom` (`0 < value < 0.001`; synthetic
candidate `0.0005`, a format property of three-decimal outputs, not a G11 value). M3.4.6
mapping must build from exact PDB/PDBQT bytes, frozen mmCIF and hash-bound template bytes
without treating `atom_correspondence` or `molsetup` as truth; every retained source heavy
atom maps exactly once, owner fields and forward/reverse indices close, and merged
hydrogens are accounted separately. Cross-checking independently re-reads both byte streams and reports all eight fixed checks
plus coordinates individually (`passed`, `failed` or `not_evaluable`); `not_evaluable` is
never promoted to `passed`; reasons are non-empty and union-derived on non-`passed` records.
The cross-check recomputes source-to-template atom pairing and locked Meeko AD4 atom types
from the replayed input plan and the hash-bound template bundle (never from the supplied
output bytes or the mapping record), so template-renamed heavy atoms are supported and
non-amide/amine/sulfoxide template chemistry follows the locked Meeko AD4 rules; it also
verifies every template-added-hydrogen mapping-row declaration (`source_coord` against the
re-read PDB row, `source_atom_name`, null `source_atom_id`, empty `source_altloc_id`,
element), fixed output paths, non-empty exact `bytes` inputs, and the canonical UTF-8
(`ensure_ascii=False`) `mapping_sha256`. Mapping `mapping_sha256` or output-hash binding
tampering is rejected; when mapping is `blocked` (and bytes parse with upstream decided)
`index_closure` stays `not_evaluable` while file-vs-model checks still run independently.

**M3.4.6.2 regression gates.** Run these on synthetic inputs before record integration.

- Both directions of a decimal source displacement at the declared limit must pass.
  A one-tick difference between outputs must fail even at the largest binary64 tolerance
  below 0.001 Å. Report the measured distance in both coordinate evidence locations.
- Mapping, replay and cross-check must reject installed Meeko or RDKit versions that
  disagree with the protocol before reading frozen files.
- Reject integer-valued floats in row indices, serials, owner references and index
  tables with a field-specific `InputError`, including after digest recomputation.
- Verify swapped and chained template names against the source rows and hydrogen owners.
  Reject ambiguous matches regardless of row order. Detect forged owner references
  and renamed outputs even when the caller updates the digest or rebuilds the mapping.

Pure PDBQT partial-charge edits are outside PDB/PDBQT comparison (PDB has no charges);
`passed` never claims G11 approval. G11 remains open.

**M3.4.7 synthetic acceptance gates (unreleased).**

1. Bind every stage to the same frozen acquisition, receptor, assembly and protocol.
   With no prepared bytes, omit both mapping and report and require null digests.
2. Require all decisions, both output bindings, mapping, eight checks and coordinate
   comparison to pass. Keep all blocking codes and withhold both files on failure.
   Reject a prepared task referencing a blocked receptor.
3. Replay from the frozen directory, protocol, rule originals and template bytes.
   Reject changed output bytes, diagnostics, records and even changed unused rule
   bytes. A reproducible blocked result stays blocked.
4. Check digest and semantic links independently, including rehashed index,
   tolerance and count changes. Retain the historical M3.1–M3.3 record contracts.
   Passing `check_links` alone cannot authenticate the input or output bytes.

For rehashed evidence, reconcile the assembly inventory with component decisions,
check entity IDs even on non-protein chains, and require consistent residue templates
including explicit cofactor assignments. Derive blocked preparation reasons from
upstream decisions before checking their union. Test replay separately with changed
source coordinates and a modified frozen file.

**M3.5 synthetic box gates (development tree, unreleased).**

1. Require a replayed prepared synthetic receptor. Select the unique separated
   frozen control or declared residues on retained chains. Reject ambiguous
   identities, missing sites, duplicate residues and mixed sources.
2. Recompute each axis from the source heavy atoms and protocol padding.
   Require positive sides and deterministic, exact decimal boundary decisions.
3. Integrate each ligand and check the written conformer including retained H.
   Under the candidate protocol, reserve 2 Å on each face. Equality fits.
   Above 30 Å block, above 40 Å report the hard limit. Never increase sampling.
   Preserve a concurrent ligand fit failure.
4. Require linked box evidence, reject a prepared task using a blocked box,
   and replay all inputs even if reported hashes match. A consistent translation
   of control atoms and center can pass structural checks but must fail replay.

**Independent M3.5 review.** Compare native heavy atoms with the component
dictionary when it contains the control. In its absence only observed identity
is established. Reject lossy decimal conversion on both control and mapped site
coordinates. Recompute fit from rebuild atoms paired by PDBQT hash. Test deletion,
renaming, element substitution and coordinated edits of extent, clearance and
digest. Require original replay even when the inventory and basis agree.

M3.5 merged via PR #7. Its scope ends at synthetic box evidence.

**M3.6 synthetic CLI gates (development tree, unreleased).**

- Replay completed G10 and its parent evidence. Require exact included-pair and
  receptor coverage and locked acquisition, protocol, template and rule hashes.
- Require synthetic declarations in both the plan and protocol. Check every
  task independently. Preserve blockers even when no box can be built.
- Reconcile each seed, source, shared receptor and propagated blocker.
  Withhold receptor files after a failed cross-check while retaining diagnostics.
- Reject changed path bindings, altered manifests and linked staged files.
  Refuse overwrite even if an empty destination appears during publication.
  Verify input and staged output hashes before publication.
  Require exit 0 for complete, 3 for any blocked task, 2 for invalid inputs.
- Repeat in fresh directories and compare deterministic bytes. Verify run paths,
  timestamps and IDs separately. M3.7 and real preparation still require G11.
  No Vina execution or binding inference is authorized.

## Reuse recorded decisions

- A complete, applicable researcher decision already in config/records satisfies that gate.
  Do not ask again merely because the pipeline is re-run.
- Ask only for missing, conflicting or scientifically changed decisions; record the answer,
  relevant input/rules versions and evidence.
- Routine deterministic processing may continue for eligible records. Isolate unresolved records;
  do not label them included, validated or successfully processed.
- For missing scientific inputs, a synthetic engineering example may proceed if clearly labelled;
  it cannot substitute for a decision or evidence in the real scientific analysis.
- Do not change thresholds, boxes or states repeatedly until a desired conclusion appears.
- A skipped/not-applicable check is explicit in the report; it must not become a pass.
- Stage-state enforcement is implemented: partial/incomplete upstream runs are rejected by default
  (exit 2) unless `--allow-partial` records an explicit override; file existence alone is not success.

## Boundaries

No automatic STP submission in this project; no retrying around third-party restrictions.
Private/unpublished inputs are not published. Data redistribution requires source-specific terms,
not an inference from public accessibility.
Reports must distinguish predicted association, annotation enrichment, pose recovery, physical
plausibility and activity-discrimination evidence from experimental validation.
