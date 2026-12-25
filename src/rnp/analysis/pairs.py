"""Offline candidate nomination from hash-checked stage records."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from ..config import RunConfig, validate_document
from ..errors import InputError
from ..io.tables import read_table, write_table
from ..metabolites.bridge import MAP_NAME, build_compound_map
from ..metabolites.resolve import COMPOUNDS_DRAFT_NAME, STP_INPUT_NAME
from ..normalize.hgnc import GeneMapper
from ..output import staged_output
from ..pairs import PAIR_COLUMNS, NominationInputs, check_nomination, nominate
from ..provenance import build_manifest, sha256_file, utc_now_iso, write_json
from ..structures.submissions import read_submission_log
from .compounds_link import CHECKED_SUBMISSIONS, load_compounds_stage
from .parents import check_config_identity, load_parent_audit, parent_record, require_file
from .selection_link import load_selection_stage

TABLE = "candidate_pairs.tsv"
AUDIT = "pairs_audit.json"


def _parent(manifest, stage, audit):
    matches = [p for p in manifest["parents"] if p["stage"] == stage and p["audit"] == audit]
    if len(matches) != 1:
        raise InputError(f"{manifest['command']}: expected one parent {stage} ({audit})")
    return matches[0]


def _require_inputs(manifest, paths):
    recorded = {Path(i["path"]).resolve() for i in manifest["inputs"]}
    missing = sorted(str(p) for p in paths if p.resolve() not in recorded)
    if missing:
        raise InputError(f"{manifest['command']} manifest lacks required inputs", details=missing)


class _Chain:
    """Collect exactly the files checked, including indirect inputs for manifest --check-inputs."""

    def __init__(self, config: RunConfig, allow_partial: bool):
        self.config = config
        self.allow_partial = allow_partial
        self.hashes: dict[Path, str] = {}
        self.parents: list[dict[str, Any]] = []
        self.bridge = "not_applicable"

    def file(self, path: Path, expected: str | None = None) -> Path:
        path = path.resolve()
        if path not in self.hashes:
            require_file(path, str(path))
            self.hashes[path] = sha256_file(path)
        if expected is not None and self.hashes[path] != expected:
            raise InputError(f"{path}: SHA-256 differs from upstream record")
        return path

    def stage(self, root, command, audit_name, schema, link=None, *, same_config=True):
        audit_path = self.file(root / audit_name, link["audit_sha256"] if link else None)
        audit, override = load_parent_audit(
            audit_path, schema, stage_name=command, allow_partial=self.allow_partial
        )
        manifest_path = self.file(root / "run_manifest.json")
        manifest, _ = load_parent_audit(
            manifest_path, "run_manifest", stage_name=command, allow_partial=self.allow_partial
        )
        status = audit["stage_status"]
        if status not in {"complete", "partial", "partial_override"}:
            raise InputError(f"{command}: unusable stage status {status!r}")
        if (
            audit["generated_by"] != f"rnp {command}"
            or manifest["command"] != command
            or manifest["stage_status"] != status
        ):
            raise InputError(f"{manifest_path}: command or stage status mismatch")
        if link and (Path(link["dir"]).resolve() != root or link["stage_status"] != status):
            raise InputError(f"{command}: stale parent directory or status")
        if same_config:
            check_config_identity(audit, self.config, command)
        if command != "structures resolve":
            _require_inputs(manifest, [Path(audit["config"]["path"])])
        if manifest["config"]["sha256"] != audit["config"]["sha256"]:
            raise InputError(f"{manifest_path}: config hash mismatch")
        for record in manifest["inputs"]:
            self.file(Path(record["path"]), record["sha256"])
        self.parents.append(
            parent_record(
                stage=command,
                directory=root,
                audit_path=audit_path,
                stage_status=status,
                override=override,
            )
        )
        return audit, manifest

    def entry_b(self, stage, manifest):
        info = stage.audit["metabolite_compound_map"]
        root = Path(info["directory"]).resolve()
        res, rm = self.stage(
            root,
            "structures resolve",
            "resolution_audit.json",
            "resolution_audit",
            _parent(manifest, "metabolites", "resolution_audit.json"),
            same_config=False,
        )
        link = _parent(rm, "metabolites", "metabolites_audit.json")
        source = Path(link["dir"]).resolve()
        imported, _ = self.stage(
            source,
            "metabolites import",
            "metabolites_audit.json",
            "metabolites_audit",
            link,
            same_config=False,
        )
        for record in res["inputs"].values():
            self.file(Path(record["path"]), record["sha256"])
        features = self.file(
            source / "metabolites_registered.tsv", imported["metabolites_registered_sha256"]
        )
        if features != Path(res["inputs"]["metabolites_registered"]["path"]).resolve():
            raise InputError("resolution audit references a different metabolites_registered.tsv")
        proposals = self.file(root / STP_INPUT_NAME, res["stp_input_sha256"])
        draft = self.file(root / COMPOUNDS_DRAFT_NAME)
        mapping = self.file(root / MAP_NAME, info.get("sha256"))
        if "sha256" in info:
            _require_inputs(manifest, [draft, proposals])
            self.bridge = "manifest_and_rebuild"
        else:
            self.bridge = "legacy_rebuild"
        rows = read_table(mapping)
        rebuilt = build_compound_map(read_table(draft), read_table(proposals), stage.rows)
        if rows != rebuilt or len(rows) != info["rows"]:
            raise InputError(f"{mapping}: bridge differs from the upstream tables")
        return rows, read_table(features)

    def load(self, root: Path) -> NominationInputs:
        cfg = self.config
        self.file(cfg.path, cfg.sha256)
        inter, im = self.stage(root, "intersect", "intersect_audit.json", "intersection")
        if inter["parents"] != im["parents"]:
            raise InputError("intersect audit and manifest disagree on parents")
        if Path(im["args"]["out"]).resolve() != root:
            raise InputError("intersect manifest records a different output directory")
        parent = _parent(im, "ingest", "stp_audit.json")
        stp_dir = Path(parent["dir"]).resolve()
        stp, sm = self.stage(stp_dir, "ingest stp", "stp_audit.json", "stp_audit", parent)
        inputs = inter["inputs"]
        targets = self.file(stp_dir / "targets.tsv", stp["targets_sha256"])
        if targets != Path(inputs["targets"]).resolve():
            raise InputError("intersect references a different targets.tsv")
        self.file(targets, inputs["targets_sha256"])
        registry = self.file(
            stp_dir / "compounds_registered.tsv", stp["compounds_registered_sha256"]
        )
        self.file(registry, inputs["compounds_sha256"])
        _require_inputs(
            im, [targets, registry, cfg.input_path("hgnc_map"), cfg.input_path("disease_genes")]
        )
        for key in ("hgnc_map", "disease_genes"):
            self.file(cfg.input_path(key), inputs[key + "_sha256"])
        for name, key in (
            ("edges", "edges"),
            ("intersection_genes", "intersection"),
            ("target_exclusions", "exclusions"),
            ("disease_genes", "disease"),
            ("gene_mapping_conflicts", "conflicts"),
        ):
            self.file(root / f"{name}.tsv", inter["outputs"][key + "_sha256"])
        exports = cfg.input_path("stp_dir")
        for entry in stp["files"]:
            name = entry["path"]
            if Path(name).name != name:
                raise InputError(f"invalid STP export name: {name}")
            self.file(exports / name, entry["sha256"])
        _require_inputs(
            sm, [cfg.input_path("compounds"), *(exports / e["path"] for e in stp["files"])]
        )

        compounds = read_table(registry)
        structures = log = mapping = features = None
        args = sm["args"]
        expected_parents = [
            stage
            for arg, stage in (("compounds", "ingest compounds"), ("selection", "compounds select"))
            if args.get(arg)
        ]
        if sorted(p["stage"] for p in sm["parents"]) != sorted(expected_parents):
            raise InputError("STP manifest parent stages disagree with its arguments")
        if args.get("compounds"):
            directory = Path(args["compounds"]).resolve()
            _, cm = self.stage(
                directory,
                "ingest compounds",
                "compounds_audit.json",
                "compounds_audit",
                _parent(sm, "ingest compounds", "compounds_audit.json"),
            )
            stage = load_compounds_stage(directory, cfg, cfg.input_path("compounds"))
            structures = stage.rows
            _require_inputs(sm, [stage.audit_path, stage.table_path])
            self.file(stage.table_path, stage.audit["compound_structures_sha256"])
            for row in structures:
                if row["submission_status"] in CHECKED_SUBMISSIONS:
                    self.file(exports / row["stp_file"], row["export_sha256"])
            record = stage.audit["inputs"]["submission_log"]
            if record:
                path = self.file(cfg.input_path("submission_log"), record["sha256"])
                log = [item.cells for item in read_submission_log(path)]
            if "metabolite_compound_map" in stage.audit:
                mapping, features = self.entry_b(stage, cm)
            if args.get("selection"):
                directory = Path(args["selection"]).resolve()
                _, selection_manifest = self.stage(
                    directory,
                    "compounds select",
                    "selection_audit.json",
                    "selection_audit",
                    _parent(sm, "compounds select", "selection_audit.json"),
                )
                if _parent(
                    selection_manifest, "ingest compounds", "compounds_audit.json"
                ) != _parent(sm, "ingest compounds", "compounds_audit.json"):
                    raise InputError("selection and ingest reference different compounds stages")
                selection = load_selection_stage(directory, cfg, stage)
                _require_inputs(
                    sm,
                    [
                        selection.audit_path,
                        selection.table_path,
                        selection.list_path,
                        selection.decisions_path,
                    ],
                )
                self.file(selection.table_path)
                self.file(selection.list_path)
                statuses = selection.statuses
                if any(
                    statuses.get(r["compound_id"]) != r.get("selection_status") for r in compounds
                ):
                    raise InputError("selection statuses disagree with compounds_registered.tsv")
        if any("selection_status" in r for r in compounds) != bool(args.get("selection")):
            raise InputError(
                "selection parent missing or inconsistent with compounds_registered.tsv"
            )
        if any("structure_id" in r for r in compounds) and structures is None:
            raise InputError("missing compounds stage for structure-backed predictions")
        return NominationInputs(
            targets=read_table(targets),
            compounds=compounds,
            species=cfg.data["species"],
            edges=read_table(root / "edges.tsv"),
            exclusions=read_table(root / "target_exclusions.tsv"),
            intersection_genes=read_table(root / "intersection_genes.tsv"),
            compound_structures=structures,
            submission_log=log,
            metabolite_map=mapping,
            metabolites_registered=features,
        )


def _derive(chain: _Chain, directory: Path):
    """Use the same upstream checks for nomination and independent review replay."""
    try:
        inputs = chain.load(directory)
    except (OSError, KeyError, ValueError, TypeError) as exc:
        raise InputError(f"invalid nomination input: {exc}") from exc
    mapper = GeneMapper(chain.config.input_path("hgnc_map"))
    result = nominate(inputs, mapper)
    problems = check_nomination(result.rows, inputs, mapper)
    if problems:
        raise InputError("inconsistent nomination", details=problems)
    return result


def run_nomination(config: RunConfig, directory: Path, out: Path, *, allow_partial: bool = False):
    """Write a fresh nomination directory only after upstream and cross-table checks."""
    started = utc_now_iso()
    if out.exists():
        raise InputError(f"output already exists: {out}; choose a new --out")
    chain = _Chain(config, allow_partial)
    result = _derive(chain, directory)
    partial = any(p["status_override"] for p in chain.parents)
    status = "partial_override" if partial else "complete"
    with staged_output(out) as work:
        write_table(work / TABLE, result.rows, PAIR_COLUMNS)
        manifest = build_manifest(
            run_id=out.name,
            command="pairs nominate",
            args={
                "config": str(config.path),
                "intersect": str(directory),
                "out": str(out),
                "allow_partial": allow_partial,
            },
            config=config,
            inputs=sorted(chain.hashes),
            parents=chain.parents,
            stage_status=status,
            exit_code=3 if partial else 0,
            started_at=started,
            finished_at=utc_now_iso(),
        )
        if {Path(i["path"]): i["sha256"] for i in manifest["inputs"]} != chain.hashes:
            raise InputError("nomination inputs changed during execution")
        audit = {
            "schema_version": "1.0",
            "generated_by": "rnp pairs nominate",
            "stage_status": status,
            "species": config.data["species"],
            "config": {"path": str(config.path), "sha256": config.sha256},
            "parents": chain.parents,
            "inputs": manifest["inputs"],
            "bridge_verification": chain.bridge,
            "summary": result.summary,
            "not_pairable": result.not_pairable,
            "candidate_pairs_sha256": sha256_file(work / TABLE),
        }
        validate_document(audit, "pairs_audit", "pairs audit")
        validate_document(manifest, "run_manifest", "run manifest")
        write_json(work / AUDIT, audit)
        write_json(work / "run_manifest.json", manifest)
    return {"stage_status": status, "run_dir": str(out), "summary": result.summary}
