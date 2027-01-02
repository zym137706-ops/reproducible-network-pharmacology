"""Command-line interface.

The CLI is the single source of truth for every analysis step. The agent skill in
``skills/`` only orchestrates these commands; it does not contain business logic.

Exit codes: 0 success, 2 validation/input error (nothing written), 3 partial run
(outputs written and marked partial), 1 unexpected internal error.

``rnp acquire`` and ``rnp structures resolve`` are the only commands whose Python code
uses the network (ADR-0005, ADR-0006)."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path
from typing import Any

from . import __version__
from .acquire import DEFAULT_TIMEOUT, RECORD_FILENAME, urllib_fetcher, verify_acquisition
from .acquire import acquire as run_acquire
from .analysis.compounds import run_compounds
from .analysis.enrich import run_enrich
from .analysis.ingest import run_ingest
from .analysis.intersect import run_intersect
from .analysis.network import run_network
from .analysis.pair_review import run_review
from .analysis.pairs import run_nomination
from .analysis.receptor_review import run_receptor_review
from .analysis.receptors import run_check as run_receptor_check
from .analysis.report import run_report
from .analysis.selection import run_selection
from .config import RunConfig, load_config, validate_document
from .errors import InputError, RnpError, exit_code_for
from .metabolites.pubchem import IntegrityError
from .metabolites.resolve_stage import run_structures_resolve, verify_resolution
from .metabolites.stage import run_metabolites_import
from .provenance import sha256_file, utc_now_iso


def _emit(payload: Any) -> None:
    print(json.dumps(payload, indent=2, ensure_ascii=False))


def _emit_ascii(payload: Any) -> None:
    """Print a summary that survives an old terminal code page.

    The summary quotes text from remote responses, so the record must not become unreadable when
    a non-ASCII character cannot be encoded after the record was already written.
    """
    print(json.dumps(payload, indent=2, ensure_ascii=True))


def _require_inputs(config: RunConfig) -> dict[str, str]:
    checks: dict[str, Path] = {
        "compounds": config.input_path("compounds"),
        "stp_dir": config.input_path("stp_dir"),
        "disease_genes": config.input_path("disease_genes"),
    }
    if "hgnc_map" in config.data["inputs"]:
        checks["hgnc_map"] = config.input_path("hgnc_map")
    if "submission_log" in config.data["inputs"]:
        checks["submission_log"] = config.input_path("submission_log")
    if "selection" in config.data["inputs"]:
        checks["selection"] = config.input_path("selection")
    problems = []
    for name, path in checks.items():
        expected = "dir" if name == "stp_dir" else "file"
        if expected == "dir" and not path.is_dir():
            problems.append(f"inputs.{name}: not a directory: {path}")
        elif expected == "file" and not path.is_file():
            problems.append(f"inputs.{name}: not a file: {path}")
    if problems:
        raise InputError("declared inputs are missing", details=problems)
    exports = sorted(
        path.name
        for path in checks["stp_dir"].iterdir()
        if path.suffix.lower() in {".csv", ".tsv", ".txt", ".xlsx"}
    )
    if not exports:
        raise InputError(f"inputs.stp_dir contains no export files: {checks['stp_dir']}")
    return {name: str(path) for name, path in checks.items()} | {
        "export_files": str(len(exports))
    }


def cmd_validate(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    summary = _require_inputs(config)
    _emit(
        {
            "status": "ok",
            "config": str(config.path),
            "config_sha256": config.sha256,
            "project": config.project,
            "species": config.species,
            "outputs": str(config.output_dir),
            **summary,
        }
    )
    return 0


def cmd_ingest_stp(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    summary = run_ingest(
        config,
        run_id=args.run_id,
        force=args.force,
        compounds=args.compounds,
        selection=args.selection,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_ingest_compounds(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    summary = run_compounds(
        config,
        run_id=args.run_id,
        force=args.force,
        metabolites_dir=Path(args.metabolites) if args.metabolites else None,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_metabolites_import(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    summary = run_metabolites_import(config, run_id=args.run_id, force=args.force)
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_compounds_select(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    summary = run_selection(
        config, compounds=args.compounds, run_id=args.run_id, force=args.force
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_intersect(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    targets = Path(args.targets).resolve()
    if not targets.is_file():
        raise InputError(f"target table not found: {targets}")
    out_dir = Path(args.out).resolve() if args.out else targets.parent / "intersect"
    summary = run_intersect(
        config,
        targets,
        out_dir,
        venn_plot=args.venn_plot,
        allow_partial=args.allow_partial,
        force=args.force,
    )
    _emit(summary)
    return 0


def cmd_pairs_nominate(args: argparse.Namespace) -> int:
    directory = Path(args.intersect).resolve()
    out = Path(args.out).resolve() if args.out else directory.parent / "pairs"
    summary = run_nomination(
        load_config(args.config), directory, out, allow_partial=args.allow_partial
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_pairs_review(args: argparse.Namespace) -> int:
    directory = Path(args.pairs).resolve()
    out = Path(args.out).resolve() if args.out else directory.parent / "pairs_review"
    summary = run_review(
        load_config(args.config), directory, Path(args.decisions).resolve(), out,
        allow_partial=args.allow_partial,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_receptors_check(args: argparse.Namespace) -> int:
    review = Path(args.review).resolve()
    out = Path(args.out).resolve() if args.out else review.parent / "receptors"
    summary = run_receptor_check(
        load_config(args.config),
        review,
        Path(args.requests).resolve(),
        Path(args.acquisition).resolve(),
        out,
        allow_partial=args.allow_partial,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_receptors_review(args: argparse.Namespace) -> int:
    root = Path(args.receptors).resolve()
    out = Path(args.out).resolve() if args.out else root.parent / "receptors_review"
    summary = run_receptor_review(
        load_config(args.config),
        root,
        Path(args.decisions).resolve(),
        out,
        allow_partial=args.allow_partial,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_network(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    intersect_dir = Path(args.intersect).resolve()
    if not (intersect_dir / "intersect_audit.json").is_file():
        raise InputError(
            f"no intersection outputs in {intersect_dir}",
            details=["run 'rnp intersect' first"],
        )
    out_dir = Path(args.out).resolve() if args.out else intersect_dir.parent / "network"
    summary = run_network(
        config,
        intersect_dir,
        out_dir,
        disease_label=args.disease_label,
        allow_partial=args.allow_partial,
        force=args.force,
    )
    _emit(summary)
    return 0


def cmd_enrich(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    intersect_dir = Path(args.intersect).resolve()
    if not (intersect_dir / "intersect_audit.json").is_file():
        raise InputError(
            f"no intersection outputs in {intersect_dir}",
            details=["run 'rnp intersect' first"],
        )
    out_dir = Path(args.out).resolve() if args.out else intersect_dir.parent / "enrichment"
    summary = run_enrich(
        config,
        intersect_dir,
        out_dir,
        allow_partial=args.allow_partial,
        force=args.force,
        rscript=args.rscript,
    )
    _emit(summary)
    return 0 if summary["stage_status"] in {"complete", "empty", "partial_override"} else 3


def cmd_report(args: argparse.Namespace) -> int:
    config = load_config(args.config)
    run_dir = Path(args.run_dir).resolve()
    if not (run_dir / "stp_audit.json").is_file():
        raise InputError(
            f"not an rnp run directory (missing stp_audit.json): {run_dir}",
            details=["pass the results/<run-id> directory produced by 'rnp ingest stp'"],
        )
    out_dir = Path(args.out).resolve() if args.out else run_dir / "report"
    summary = run_report(
        config,
        run_dir,
        out_dir,
        allow_partial=args.allow_partial,
        force=args.force,
    )
    _emit(summary)
    return 0


def cmd_manifest(args: argparse.Namespace) -> int:
    run_dir = Path(args.run_dir).resolve()
    manifest_path = run_dir / "run_manifest.json"
    if not manifest_path.is_file():
        raise InputError(f"manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    validate_document(manifest, "run_manifest", "run manifest")

    drift: list[dict[str, str]] = []
    if args.check_inputs:
        for record in manifest.get("inputs", []):
            path = Path(record["path"])
            if not path.is_file():
                drift.append({"path": str(path), "problem": "missing"})
                continue
            current = sha256_file(path)
            if current != record["sha256"]:
                drift.append({"path": str(path), "problem": "sha256 changed"})
    _emit(
        {
            "status": "ok" if not drift else "drift",
            "run_id": manifest["run_id"],
            "command": manifest["command"],
            "stage_status": manifest.get("stage_status"),
            "tool": manifest["tool"],
            "inputs_checked": len(manifest.get("inputs", [])) if args.check_inputs else 0,
            "drift": drift,
        }
    )
    return 0 if not drift else 3


def _upper_ascii(text: str) -> str:
    """Upper-case ASCII identifiers only.

    A non-ASCII character must reach the library unchanged: str.upper() maps some of them
    (for example the German sharp s) onto other valid-looking letters, silently turning one
    identifier into a different one.
    """
    return text.upper() if text.isascii() else text


def _acquire_pairs(raw_items: list[str]) -> tuple[list[tuple[str, str]], list[str]]:
    pairs: list[tuple[str, str]] = []
    problems: list[str] = []
    for number, raw in enumerate(raw_items, 1):
        parts = [part.strip() for part in raw.split(":")]
        if len(parts) != 2 or not all(parts):
            problems.append(f"item {number}: {raw!r} is not PDB_ID:UNIPROT_ACCESSION")
            continue
        pairs.append((_upper_ascii(parts[0]), _upper_ascii(parts[1])))
    return pairs, problems


def _record_status(path: Path) -> str | None:
    """Return the record status, or None when the file is not a JSON object with one."""
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, ValueError):
        return None
    if not isinstance(record, dict):
        return None
    status = record.get("status")
    return status if isinstance(status, str) else None


def _acquire_verify(args: argparse.Namespace) -> int:
    if args.out is not None or args.timeout is not None or args.items:
        raise InputError("--verify cannot be combined with --out, --timeout or items")
    directory = Path(args.verify).resolve()
    if not directory.is_dir():
        raise InputError(f"not a directory: {directory}")
    record_path = directory / RECORD_FILENAME
    if not record_path.is_file():
        raise InputError(
            f"not an acquisition directory (missing {RECORD_FILENAME}): {directory}",
            details=["a directory without the record is an interrupted run and cannot be used"],
        )
    problems = verify_acquisition(directory)
    _emit_ascii(
        {
            "status": "problems" if problems else "verified",
            "directory": str(directory),
            "record": str(record_path),
            "record_sha256": sha256_file(record_path),
            "acquisition_status": _record_status(record_path),
            "problems": problems,
        }
    )
    return 3 if problems else 0


def cmd_structures_resolve(args: argparse.Namespace) -> int:
    if args.verify is not None:
        if args.config is not None or args.metabolites is not None or args.force:
            raise InputError(
                "--verify cannot be combined with --config, --metabolites or --force"
            )
        directory = Path(args.verify).resolve()
        problems = verify_resolution(directory)
        _emit_ascii(
            {
                "status": "problems" if problems else "verified",
                "directory": str(directory),
                "problems": problems,
            }
        )
        if problems:
            raise IntegrityError(
                "the structures stage no longer matches its audit", details=problems
            )
        return 0

    missing: list[str] = []
    if args.config is None:
        missing.append("--config is required unless --verify is given")
    if args.metabolites is None:
        missing.append("--metabolites is required unless --verify is given")
    if missing:
        raise InputError("invalid arguments for 'rnp structures resolve'", details=missing)
    config = load_config(args.config)
    summary = run_structures_resolve(
        config,
        metabolites_dir=Path(args.metabolites).resolve(),
        run_id=args.run_id,
        force=args.force,
    )
    _emit(summary)
    return 0 if summary["stage_status"] == "complete" else 3


def cmd_acquire(args: argparse.Namespace) -> int:
    if args.verify is not None:
        return _acquire_verify(args)
    timeout = DEFAULT_TIMEOUT if args.timeout is None else args.timeout
    problems: list[str] = []
    if not args.out:
        problems.append("--out is required unless --verify is given")
    if not args.items:
        problems.append("no items given; pass one or more PDB_ID:UNIPROT_ACCESSION pairs")
    if not math.isfinite(timeout) or timeout <= 0:
        problems.append("--timeout must be a positive, finite number of seconds")
    pairs, item_problems = _acquire_pairs(args.items)
    problems.extend(item_problems)
    if problems:
        raise InputError("invalid arguments for 'rnp acquire'", details=problems)
    result = run_acquire(
        pairs,
        Path(args.out).resolve(),
        fetcher=urllib_fetcher,
        now=utc_now_iso,
        timeout=timeout,
    )
    record = result.record
    outcomes: dict[str, int] = {}
    for entry in record["requests"]:
        outcomes[entry["outcome"]] = outcomes.get(entry["outcome"], 0) + 1
    _emit_ascii(
        {
            "status": result.status,
            "acquisition_id": record["acquisition_id"],
            "out_dir": str(result.out_dir),
            "record": str(result.record_path),
            "record_sha256": sha256_file(result.record_path),
            "items": [
                {
                    "item_id": entry["item_id"],
                    "pdb_id": entry["pdb_id"],
                    "uniprot_accession": entry["uniprot_accession"],
                    "status": entry["status"],
                }
                for entry in record["items"]
            ],
            "outcomes": {name: outcomes[name] for name in sorted(outcomes)},
            "warnings": record["warnings"],
        }
    )
    return 0 if result.status == "complete" else 3


def cmd_dock_prepare(args: argparse.Namespace) -> int:
    from .docking.prepare import run_prepare

    result = run_prepare(
        config=args.config, review=args.review, protocol=args.protocol, plan=args.plan, out=args.out
    )
    _emit(result)
    return 0 if result["stage_status"] == "complete" else 3


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="rnp",
        description="Reproducible network-pharmacology workflows.",
    )
    parser.add_argument("--version", action="version", version=f"rnp {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    validate = sub.add_parser("validate", help="validate a run config and its inputs")
    validate.add_argument("--config", required=True, help="path to run.yaml")

    ingest = sub.add_parser("ingest", help="parse raw exports into audited tables")
    ingest_sub = ingest.add_subparsers(dest="ingest_command", required=True)
    ingest_compounds = ingest_sub.add_parser(
        "compounds",
        help="register compound identities, structures and STP submissions (upstream entry A)",
    )
    ingest_compounds.add_argument("--config", required=True, help="path to run.yaml")
    ingest_compounds.add_argument("--run-id", default=None, help=argparse.SUPPRESS)
    ingest_compounds.add_argument(
        "--force", action="store_true", help="replace an existing run directory"
    )
    ingest_compounds.add_argument(
        "--metabolites",
        default=None,
        metavar="DIR",
        help="also build metabolite_compound_map.tsv in the structures stage directory "
        "(output of 'rnp structures resolve') from the filled compounds_draft.tsv",
    )
    ingest_stp = ingest_sub.add_parser("stp", help="parse SwissTargetPrediction exports")
    ingest_stp.add_argument("--config", required=True, help="path to run.yaml")
    ingest_stp.add_argument("--run-id", default=None, help=argparse.SUPPRESS)
    ingest_stp.add_argument(
        "--force", action="store_true", help="replace an existing run directory"
    )
    ingest_stp.add_argument(
        "--compounds",
        default=None,
        metavar="DIR",
        help="apply the decisions of a compounds stage directory "
        "(output of 'rnp ingest compounds')",
    )
    ingest_stp.add_argument(
        "--selection",
        default=None,
        metavar="DIR",
        help="parse only the exports of the compounds selected in a selection stage directory "
        "(output of 'rnp compounds select'; needs --compounds)",
    )

    compounds = sub.add_parser("compounds", help="decide which candidate compounds are used")
    compounds_sub = compounds.add_subparsers(dest="compounds_command", required=True)
    compounds_select = compounds_sub.add_parser(
        "select",
        help="record the selection decisions on the candidate compounds (upstream entry A)",
    )
    compounds_select.add_argument("--config", required=True, help="path to run.yaml")
    compounds_select.add_argument(
        "--compounds",
        required=True,
        metavar="DIR",
        help="the stage directory written by 'rnp ingest compounds'",
    )
    compounds_select.add_argument("--run-id", default=None, help=argparse.SUPPRESS)
    compounds_select.add_argument(
        "--force", action="store_true", help="replace an existing run directory"
    )
    intersect = sub.add_parser(
        "intersect", help="map target genes and intersect them with the disease gene set"
    )
    intersect.add_argument("--config", required=True, help="path to run.yaml")
    intersect.add_argument("--targets", required=True, help="targets.tsv from 'rnp ingest stp'")
    intersect.add_argument("--out", default=None, help="output directory")
    intersect.add_argument(
        "--venn-plot",
        action="store_true",
        help="render a 2-set Venn diagram with R VennDiagram when available",
    )
    intersect.add_argument(
        "--allow-partial",
        action="store_true",
        help="explicitly continue when the ingest stage is partial (recorded in the audit)",
    )
    intersect.add_argument("--force", action="store_true", help="replace an existing output dir")

    pairs = sub.add_parser("pairs", help="trace candidate compound–protein pairs")
    pair_commands = pairs.add_subparsers(dest="pairs_command", required=True)
    nominate = pair_commands.add_parser(
        "nominate", help="nominate pairs for review from verified upstream records"
    )
    nominate.add_argument("--config", required=True, help="path to run.yaml")
    nominate.add_argument("--intersect", required=True, help="output directory of 'rnp intersect'")
    nominate.add_argument("--out", help="new output directory (default: sibling pairs/)")
    nominate.add_argument(
        "--allow-partial", action="store_true", help="record a partial upstream override"
    )
    review = pair_commands.add_parser("review", help="record decisions on a verified nomination")
    review.add_argument("--config", required=True, help="path to run.yaml")
    review.add_argument("--pairs", required=True, help="directory from 'rnp pairs nominate'")
    review.add_argument("--decisions", required=True, help="researcher decisions (TSV/CSV)")
    review.add_argument("--out", help="new output directory (default: sibling pairs_review/)")
    review.add_argument("--allow-partial", action="store_true", help="record upstream override")

    receptors = sub.add_parser("receptors", help="check receptors for reviewed pairs offline")
    receptor_commands = receptors.add_subparsers(dest="receptors_command", required=True)
    check = receptor_commands.add_parser("check", help="check frozen chains without G10 admission")
    check.add_argument("--config", required=True, help="path to run.yaml")
    check.add_argument("--review", required=True, help="directory from 'rnp pairs review'")
    check.add_argument("--requests", required=True, help="receptor requests (TSV/CSV)")
    check.add_argument("--acquisition", required=True, help="complete directory from 'rnp acquire'")
    check.add_argument("--out", help="new output directory (default: sibling receptors/)")
    check.add_argument("--allow-partial", action="store_true", help="audit partial override")

    g10 = receptor_commands.add_parser("review", help="verify and record G10 receptor decisions")
    g10.add_argument("--config", required=True, help="path to run.yaml")
    g10.add_argument("--receptors", required=True, help="directory from 'rnp receptors check'")
    g10.add_argument("--decisions", required=True, help="G10 receptor decisions (TSV/CSV)")
    g10.add_argument("--out", help="new directory (default: sibling receptors_review/)")
    g10.add_argument("--allow-partial", action="store_true", help="audit partial override")

    network = sub.add_parser(
        "network", help="write Cytoscape node/edge tables from an intersection run"
    )
    network.add_argument("--config", required=True, help="path to run.yaml")
    network.add_argument("--intersect", required=True, help="output directory of 'rnp intersect'")
    network.add_argument("--out", default=None, help="output directory")
    network.add_argument("--disease-label", default=None, help="node label for the disease")
    network.add_argument(
        "--allow-partial",
        action="store_true",
        help="explicitly continue when the intersection stage is partial",
    )
    network.add_argument("--force", action="store_true", help="replace an existing output dir")

    manifest = sub.add_parser("manifest", help="validate a run manifest and check for drift")
    manifest.add_argument("--run-dir", required=True, help="path to results/<run_id>")
    manifest.add_argument(
        "--check-inputs",
        action="store_true",
        help="re-hash every recorded input and report drift",
    )

    enrich = sub.add_parser(
        "enrich", help="run ORA on each intersection group with an explicit background"
    )
    enrich.add_argument("--config", required=True, help="path to run.yaml")
    enrich.add_argument("--intersect", required=True, help="output directory of 'rnp intersect'")
    enrich.add_argument("--out", default=None, help="output directory")
    enrich.add_argument(
        "--allow-partial",
        action="store_true",
        help="explicitly continue when the intersection stage is partial",
    )
    enrich.add_argument("--force", action="store_true", help="replace an existing output dir")
    enrich.add_argument(
        "--rscript", default=None, help="path to Rscript (default: RNP_RSCRIPT or PATH)"
    )

    report = sub.add_parser(
        "report", help="render a Markdown report from audited stage artifacts"
    )
    report.add_argument("--config", required=True, help="path to run.yaml")
    report.add_argument("--run-dir", required=True, help="results/<run-id> directory")
    report.add_argument("--out", default=None, help="output directory")
    report.add_argument(
        "--allow-partial",
        action="store_true",
        help="render a report that includes explicitly partial stages",
    )
    report.add_argument("--force", action="store_true", help="replace an existing output dir")
    acquire = sub.add_parser(
        "acquire",
        help="freeze RCSB and UniProt records for chosen receptor IDs (uses the network)",
        description=(
            "Retrieve the RCSB PDB and UniProt records of each PDB_ID:UNIPROT_ACCESSION "
            "pair, freeze them in a new directory and write acquisition_record.json there. "
            "Its Python code contacts files.rcsb.org, data.rcsb.org and rest.uniprot.org "
            "and nothing else, and --verify contacts nothing. The only other command that "
            "uses the network is 'rnp structures resolve' (PubChem, entry B). Identifiers "
            "are case-insensitive and recorded in upper case."
        ),
        epilog=(
            "Exit codes: 0 every item complete; 2 invalid arguments, nothing written; 3 at "
            "least one item failed (the record is written and lists every failure), or --verify "
            "found a problem; 1 internal error. An output directory without "
            "acquisition_record.json is an interrupted run: delete it and run again."
        ),
    )
    acquire.add_argument(
        "items",
        nargs="*",
        metavar="PDB_ID:UNIPROT_ACCESSION",
        help="a receptor structure and its target sequence, for example 1M17:P00533",
    )
    acquire.add_argument(
        "--out", default=None, help="new or empty directory for the frozen files and the record"
    )
    acquire.add_argument(
        "--timeout",
        type=float,
        default=None,
        help=f"seconds to wait for each response (default {DEFAULT_TIMEOUT:g})",
    )
    acquire.add_argument(
        "--verify",
        default=None,
        metavar="DIR",
        help="check a frozen directory against its record; offline, writes nothing",
    )

    metabolites = sub.add_parser(
        "metabolites",
        help="register metabolite identities and occurrences from a feature table (entry B)",
    )
    metabolites_sub = metabolites.add_subparsers(dest="metabolites_command", required=True)
    metabolites_import = metabolites_sub.add_parser(
        "import",
        help="register metabolite identities and occurrences (entry B, offline)",
    )
    metabolites_import.add_argument("--config", required=True, help="path to run.yaml")
    metabolites_import.add_argument("--run-id", default=None, help=argparse.SUPPRESS)
    metabolites_import.add_argument(
        "--force", action="store_true", help="replace an existing run directory"
    )
    structures = sub.add_parser(
        "structures",
        help="resolve registered metabolite identities to structures (entry B)",
    )
    structures_sub = structures.add_subparsers(dest="structures_command", required=True)
    structures_resolve = structures_sub.add_parser(
        "resolve",
        help=(
            "look up registered metabolite identities in PubChem and reconcile their "
            "masses (entry B, uses the network)"
        ),
        description=(
            "Look up every identity of a 'rnp metabolites import' stage in PubChem, "
            "compare each occurrence with the neutral monoisotopic mass RDKit computes "
            "from the candidate SMILES, and write resolution_candidates.tsv, "
            "resolution_audit.json, stp_input.tsv and compounds_draft.tsv. Its Python "
            "code contacts pubchem.ncbi.nlm.nih.gov and nothing else; --verify contacts "
            "nothing."
        ),
        epilog=(
            "Exit codes: 0 every identity was accepted or left untouched as MSI level 4 "
            "without an explicit identifier; 2 invalid input, nothing written; 3 at least "
            "one identity needs a researcher (the candidates and the audit are written); "
            "1 the PubChem lookup failed (nothing written), or --verify found that the "
            "stage no longer matches its audit."
        ),
    )
    structures_resolve.add_argument("--config", default=None, help="path to run.yaml")
    structures_resolve.add_argument(
        "--metabolites",
        default=None,
        metavar="DIR",
        help="the stage directory written by 'rnp metabolites import'",
    )
    structures_resolve.add_argument("--run-id", default=None, help=argparse.SUPPRESS)
    structures_resolve.add_argument(
        "--force", action="store_true", help="replace an existing run directory"
    )
    structures_resolve.add_argument(
        "--verify",
        default=None,
        metavar="DIR",
        help="check a stage directory against its audit; offline, writes nothing",
    )
    dock = sub.add_parser("dock", help="Offline synthetic docking records")
    prepare = dock.add_subparsers(dest="dock_command", required=True).add_parser(
        "prepare", help="Prepare synthetic tasks from a completed G10 review"
    )
    for flag, description in (
        ("config", "Project configuration"),
        ("review", "Completed receptors review directory"),
        ("protocol", "Locked synthetic protocol JSON"),
        ("plan", "Synthetic preparation plan JSON"),
        ("out", "New output directory"),
    ):
        prepare.add_argument("--" + flag, required=True, type=Path, help=description)
    return parser


_DISPATCH = {
    ("dock", "prepare"): cmd_dock_prepare,
    ("validate", None): cmd_validate,
    ("ingest", "stp"): cmd_ingest_stp,
    ("ingest", "compounds"): cmd_ingest_compounds,
    ("compounds", "select"): cmd_compounds_select,
    ("metabolites", "import"): cmd_metabolites_import,
    ("structures", "resolve"): cmd_structures_resolve,
    ("intersect", None): cmd_intersect,
    ("pairs", "nominate"): cmd_pairs_nominate,
    ("pairs", "review"): cmd_pairs_review,
    ("receptors", "check"): cmd_receptors_check,
    ("receptors", "review"): cmd_receptors_review,
    ("network", None): cmd_network,
    ("enrich", None): cmd_enrich,
    ("report", None): cmd_report,
    ("manifest", None): cmd_manifest,
    ("acquire", None): cmd_acquire,
}


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    key = (
        args.command,
        getattr(args, "ingest_command", None)
        or getattr(args, "pairs_command", None)
        or getattr(args, "dock_command", None)
        or getattr(args, "receptors_command", None)
        or getattr(args, "compounds_command", None)
        or getattr(args, "metabolites_command", None)
        or getattr(args, "structures_command", None),
    )
    handler = _DISPATCH.get(key)
    if handler is None:  # pragma: no cover - argparse prevents this
        parser.error(f"unknown command: {args.command}")
        return 2
    try:
        return handler(args)
    except RnpError as exc:
        print(f"error: {exc.render()}", file=sys.stderr)
        return exit_code_for(exc)
    except KeyboardInterrupt:  # pragma: no cover
        print("interrupted", file=sys.stderr)
        return 130
    except Exception as exc:  # noqa: BLE001 - last-resort guard, see exit-code contract
        print(f"unexpected error: {type(exc).__name__}: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
