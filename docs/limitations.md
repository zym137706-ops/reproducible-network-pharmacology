# Limitations

Updated 2026-12-01. Implemented behavior and planned safeguards are distinguished below.
The accepted extension scope is documented in [ADR-0004](adr/0004-staged-upstream-and-docking.md).

This project is deliberately narrow. The most important limitations are listed here and in the
report template, so that a result cannot be read as more than it is.

## What the output means

- A network edge means: *the compound was predicted to hit this target, and the target is
  annotated to this disease.* It does **not** mean binding, activation/inhibition, direction of
  effect, tissue exposure, or efficacy.
- Over-representation answers: *are these genes annotated to this term more often than expected
  given the background?* It does not establish causality or mechanism.
- No output is experimental validation. Every report must say so.

## Analytic choices that change the answer

- **Probability threshold** (default recorded per run). Changing it changes the target set, the
  intersection and every downstream term. A sensitivity run is recommended.
- **Species and identifier type.** Human-only analysis by default; cross-species mapping is a
  separate decision, not a silent default.
- **Background/universe.** Using the whole annotated genome, the disease gene set, or the detected
  gene list gives different p-values. The R bridge now requires an explicit universe and rejects an
  omitted/empty/unresolvable background instead of falling back to NULL or an implicit default.
  Mapping losses are reported; an enrichment error exits non-zero and is not recorded as a pass. The
  actual foreground/background sets, their counts and hashes are written with the enrichment audit.
  Those safeguards prevent silent fallback; they do not make the biological choice of background
  neutral.
- **Gene-set redundancy.** GO terms are nested; a "top 20" table often shows one biological theme
  twenty times. Collapse or annotate redundancy before interpreting.
- **Gene-symbol drift.** Retired symbols and aliases change results across database releases; the
  HGNC snapshot is recorded in the config.

## Data-source biases

- GeneCards, OMIM and CTD differ in coverage and in how literature is curated; a disease gene list
  built from one source is not a neutral truth.
- KEGG pathways carry their own curation bias and license restrictions; the repository does not
  redistribute KEGG data.
- Predicted targets from SwissTargetPrediction depend on the model version and on the submitted
  structure. A re-run months later may produce a different table; cache and date the export.

## Software limitations

- Enrichment depends on R and Bioconductor versions. The bridge records `clusterProfiler`,
  `DOSE`, OrgDb versions and the effective foreground/background sets with hashes. The test suite
  includes an independent synthetic hypergeometric/BH numerical baseline plus contract and live
  annotation checks; passing them still does not establish biological mechanism or truth.
- A failed R process or a mapping/background failure is propagated as a non-zero external-tool
  failure; a normal-looking metadata file is not accepted as success.
- KEGG enrichment needs network access; offline runs use GO.
- The parser accepts the export formats observed in practice, not every possible spreadsheet.
  Unrecognised structures fail loudly with the columns it saw.
- Windows workstations may resolve `python` to Python 2.7 (MGLTools); the error is confusing but
  environmental, not a bug in this package.

## What this repository does not do

- no online prediction or website automation;
- no docking in v0.1–v0.3; minimal docking (suitable co-crystal systems and ordinary
  noncovalent small molecules, with controls and pose QC) is deferred to v0.4 design;
- no ADMET modelling, QSAR, or generative design;
- no clinical or experimental claims;
- no redistribution of restricted reference databases.

## v0.2.0: upstream slice and `rnp acquire`

- **Structure mode needs RDKit.** `rnp ingest compounds` on a compound table with a `smiles` column, and
  `scripts/case_run.py --log`, need the optional extra `chem` (`rdkit>=2026.3.1,<2027`); without it they stop
  with an error that names the extra. Name-only mode and the v0.1 commands need no RDKit.
- **A registered structure is the structure that was submitted, not a verified identity.** The registry records
  what the researcher submitted to SwissTargetPrediction and flags ambiguity (shared structures, undefined or
  differing stereochemistry, several fragments, charge). It does not standardize, repair or choose a structure,
  and it does not show that the structure is the intended compound.
- **The submission log is the researcher's record.** The tool binds each STP export to a log row and its hash and
  re-derives the binding from the raw inputs; it cannot know what was actually entered in the web form. STP
  exports are still submitted by hand; nothing in this release automates a submission.
- **"Selected" means kept by a recorded decision.** It says nothing about activity, potency or relevance. Reason
  codes, rules version and reviewer are the researcher's; the tool records them and judges none of them.
- **The case entry is stricter than the core.** With `--selection`, every candidate must be decided (`include` or
  `exclude`) and at least one must be included; the core also accepts `needs_review` and then reports a partial
  stage.
- **`rnp acquire` uses the network and accepts four-character PDB IDs only.** RCSB says that entries deposited
  before 2027-07-21 additionally have a four-character ID, so entries deposited from that date on have only the
  extended 12-character ID (`pdb_00001abc`) and cannot be frozen until a later release accepts that form
  ([ADR-0005](adr/0005-structure-acquisition-boundary.md), Amendment 3). A hash identifies one retrieval, not one
  query, and a frozen record is not a validated structure.
- **Not in v0.2.0:** processed-metabolomics import, name → structure resolution, property annotation
  (`rnp compounds annotate`), candidate-pair tables, the construct check and docking. The Skill was not extended
  or re-accepted for the new commands ([skill acceptance](skill-acceptance.md)).

## v0.3.0: metabolomics entry (entry B) and optional RCy3 network-figure layer

- **Structure resolution needs RDKit and contacts PubChem only ([ADR-0006](adr/0006-pubchem-resolution-boundary.md)).**
  `rnp structures resolve` requires the optional extra `chem` (`rdkit>=2026.3.1,<2027`) and queries
  `pubchem.ncbi.nlm.nih.gov` only (reusing `rnp.acquire.transport`); responses are frozen locally and
  `--verify` re-checks offline.
- **Mass agreement never confirms an isomer or promotes MSI level.** `rnp metabolites import` and
  `rnp structures resolve` record MSI levels as supplied; MSI-4 name-only rows are recorded as
  `msi4_not_attempted` and never resolved; multiple PubChem candidates are retained as
  `ambiguous_structure` and never auto-picked. A resolved candidate is an identifier match whose
  RDKit monoisotopic mass agrees within tolerance, not biological or experimental validation.
- **Optional RCy3 network-figure layer is presentation-only and rendered figures are not byte-reproducible.**
  `scripts/prepare_rcy3_manifest.py`, `skills/rcy3-network-drafts/`, `scripts/check_rcy3_acceptance.py` and
  `renv.rcy3.lock` are optional, stay outside the default `rnp` install, wheel, `renv.lock` and CI, and do
  not re-implement topology/hub (`rnp hubs compute`) or module (`rnp mcode`) algorithms. Only the
  adapter-generated `manifest.tsv` and normalized tables are deterministic/byte-reproducible; rendered
  `.cys`, `.png` and `.svg` outputs are **not byte-reproducible** across runs or environments. Missing
  Cytoscape/CyREST or optional R packages cause `preflight.R` and `render_drafts.R` to refuse cleanly
  without creating an output directory.
- **Not in v0.3.0:** property annotation (`rnp compounds annotate`), candidate-pair tables, the construct
  check, minimal docking (deferred to v0.4), and `rnp hubs compute` / `rnp mcode` (independent later
  extensions).

## Upstream and docking interpretation (entry A in v0.2.0, entry B in v0.3.0, docking deferred to v0.4)

- Processed metabolomics annotations and confirmed compound lists have different identity evidence.
  Accurate mass/formula agreement does not resolve isomers; MSI levels require actual evidence.
- Standardization is a documented representation policy, not proof of biological protonation state.
  Unknown stereochemistry and candidate identities remain unresolved unless supported.
- Ro5/alerts and optional ADMET outputs are annotations; explicit, versioned selection preserves
  all original candidates and reasons. Differences/abundance alone do not establish activity.
- High pLDDT does not prove a suitable binding pocket; predicted structures need local confidence,
  PAE, receptor-state and site evidence. Do not delete low-scoring regions mechanically.
- Redocking recovery, physical plausibility and activity discrimination are different checks.
  Top-1 and best-sampled RMSD must not be conflated. No native reference means not applicable.
- Same-receptor scores are exploratory comparisons under a consistent protocol, not measured
  affinity. Different targets/chemistries/protocols are not directly rankable by raw score.
- Fixed seeds help controlled repeatability only with the other inputs/parameters held fixed.
  Cross-version/platform equivalence needs measured tolerances; repeated seeds are not biological replicates.
- Historical inventory counts and previous test reports are not current validation evidence.
  Recheck commands/scripts/logs before concluding a runtime parameter was absent.
