# Scientific review decisions and gates

Updated 2026-12-25. This is the target decision contract, not a claim that an interactive gate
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
| G11 | Preparation, sampling budget, redocking/QC acceptance and reporting | Locked protocol, per-check outputs, actual commands/logs and acceptance decision. The M3 slices, acceptance criteria and the open G11 questions are listed in the [project plan](project-plan.zh-CN.md#73-m3-受体与配体准备). Use existing G10 decisions unchanged. Schema work and synthetic tests may proceed. Confirm applicable dependency and licensing choices before adding optional tools. Real-system preparation requires a researcher-confirmed G11 protocol. |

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
