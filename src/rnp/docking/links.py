"""Read-only cross-record link checks for docking preparation and evidence records.

The JSON Schemas in ``schemas/dock_*.schema.json`` describe each record independently. This
module checks that records which claim to describe the same ligand, receptor, box or protocol
are consistently linked. Beyond the five preparation record kinds (:data:`RECORD_SCHEMAS`) it
accepts the optional M3.3.4/M3.3.5 evidence records ``dock_pdbqt_rebuild`` and
``dock_cross_check`` (:data:`LINK_RECORD_SCHEMAS`): for those it additionally checks report
internal consistency, protocol binding (toolkit version, charge model, declared coordinate
tolerance), file-reference agreement with the ligand outputs, rebuild/cross-check pairing,
reconstruction agreement with the cross-check verdicts, and status/reason-code propagation
into the ligand and atom-mapping records. It reports structural agreement only: a passing
result means the records are consistently linked, not that any scientific condition, efficacy
or experimental confirmation follows. Nothing is written, no task is generated and no
preparation or docking is performed; the original bytes are never read and no chemistry is
re-derived -- replaying them is :mod:`rnp.docking.integration`'s job.

Receptor integration binds assembly, decisions, mapping and report to a summary.
Every problem is collected across all records and raised together in sorted order. A record
that fails its own schema is refused before any link rule is evaluated.
"""

from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from typing import Any

from ..config import validate_document
from ..errors import ConfigError, InputError
from ..strict_json import number_problems
from . import _integration_evidence, _integration_mapping
from ._atom_counts import atom_count_problems
from ._numbers import oversized_numbers
from ._receptor_decisions import receptor_decision_problems
from ._receptor_links import RECEPTOR_EVIDENCE_SCHEMAS, receptor_evidence_problems
from .ligand import conformer_identity_problems
from .protocol import oversize_budget, validate_protocol

RECORD_SCHEMAS = (
    "dock_receptor_preparation",
    "dock_ligand_preparation",
    "dock_atom_mapping",
    "dock_box",
    "dock_task",
)

#: Five preparation records, ligand reports, receptor evidence and search box evidence.
LINK_RECORD_SCHEMAS = (
    RECORD_SCHEMAS + ("dock_pdbqt_rebuild", "dock_cross_check") + RECEPTOR_EVIDENCE_SCHEMAS
    + ("dock_box_evidence",)
)

_MAPPING_COUNT_FIELDS = (
    "source_heavy_atoms",
    "sdf_atoms",
    "sdf_heavy_atoms",
    "pdbqt_atoms",
    "pdbqt_heavy_atoms",
    "pdbqt_polar_hydrogens",
    "pdbqt_nonpolar_hydrogens",
    "merged_hydrogens",
)

def _validate_record(record: Any, schema: str, what: str) -> None:
    numeric = oversized_numbers(record, what) or number_problems(record, (what,))
    if numeric:
        raise InputError(f"{what} is not strict JSON", details=numeric)
    try:
        validate_document(record, schema, what)
    except ConfigError as error:
        raise InputError(error.message, details=error.details) from error


def _source_key(source: Mapping[str, Any]) -> str:
    return json.dumps(
        dict(source),
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )


def _ligand_identity(source: Mapping[str, Any]) -> str:
    if source["kind"] == "registered_structure":
        return source["structure_id"]
    return (
        f"frozen_control:{source['pdb_id']}:{source['control_comp_id']}:"
        f"{source['control_label_asym_id']}"
    )


def _ligand_key(source: Mapping[str, Any], state: str, conformer: str) -> tuple[str, str, str]:
    return (_source_key(source), state, conformer)


def _record_key(record: Mapping[str, Any]) -> tuple[str, str, str]:
    return _ligand_key(
        record["ligand_source"],
        record["ligand_state_id"],
        record["conformer_id"],
    )


def _location(kind: str, record: Mapping[str, Any]) -> str:
    if kind == "dock_box_evidence":
        return f"box_evidence[{record['receptor_id']}/{record['pocket_id']}]"
    if kind in RECEPTOR_EVIDENCE_SCHEMAS:
        key = record.get("receptor_id", record.get("pdb_id"))
        return f"{kind}[{key}/{record['assembly_id']}]"
    if kind == "dock_receptor_preparation":
        return f"receptor[{record['receptor_id']}/{record['assembly_id']}]"
    if kind == "dock_ligand_preparation":
        identity = _ligand_identity(record["ligand_source"])
        return f"ligand[{identity}|{record['ligand_state_id']}|{record['conformer_id']}]"
    if kind == "dock_atom_mapping":
        identity = _ligand_identity(record["ligand_source"])
        return f"atom_mapping[{identity}|{record['ligand_state_id']}|{record['conformer_id']}]"
    if kind == "dock_box":
        return f"box[{record['receptor_id']}/{record['pocket_id']}]"
    if kind == "dock_pdbqt_rebuild":
        return f"pdbqt_rebuild[{record['pdbqt_sha256']}]"
    if kind == "dock_cross_check":
        identity = _ligand_identity(record["ligand_source"])
        return f"cross_check[{identity}|{record['ligand_state_id']}|{record['conformer_id']}]"
    return f"task[{record['task_id']}]"


def _checked_records(records: Any) -> dict[str, list[Mapping[str, Any]]]:
    if not isinstance(records, Mapping):
        raise InputError(
            "invalid docking preparation record set",
            details=[f"records: expected a mapping, got {type(records).__name__}"],
        )
    unknown = [key for key in records if key not in LINK_RECORD_SCHEMAS]
    if unknown:
        raise InputError(
            "invalid docking preparation record set",
            details=sorted(f"records: unknown record kind {key!r}" for key in unknown),
        )
    checked: dict[str, list[Mapping[str, Any]]] = {}
    for kind in LINK_RECORD_SCHEMAS:
        raw = records.get(kind, ())
        if isinstance(raw, (str, bytes, bytearray, Mapping)) or not isinstance(raw, Sequence):
            raise InputError(
                "invalid docking preparation record set",
                details=[
                    f"records.{kind}: expected a sequence of records, "
                    f"got {type(raw).__name__}"
                ],
            )
        rows = list(raw)
        for index, row in enumerate(rows):
            if not isinstance(row, Mapping):
                raise InputError(
                    "invalid docking preparation record set",
                    details=[
                        f"{kind}[{index}]: expected a JSON object, got {type(row).__name__}"
                    ],
                )
            _validate_record(row, kind, f"{kind}[{index}]")
        checked[kind] = rows
    return checked


def _protocol_problems(
    identity: str, checked: Mapping[str, list[Mapping[str, Any]]]
) -> list[str]:
    problems: list[str] = []
    for kind in LINK_RECORD_SCHEMAS:
        for record in checked.get(kind, ()):
            if "protocol_id" not in record:
                continue
            if record["protocol_id"] != identity:
                location = _location(kind, record)
                problems.append(
                    f"{location}: protocol_id: expected {identity!r}, "
                    f"got {record['protocol_id']!r}"
                )
    return problems


def _receptor_problems(
    receptors: list[Mapping[str, Any]], policy: Mapping[str, Any]
) -> list[str]:
    problems: list[str] = []
    seen_keys: set[tuple[str, str]] = set()
    for record in receptors:
        location = _location("dock_receptor_preparation", record)
        key = (record["receptor_id"], record["assembly_id"])
        if key in seen_keys:
            problems.append(
                f"{location}: receptor_id, assembly_id: duplicate receptor key "
                f"({key[0]!r}, {key[1]!r})"
            )
        seen_keys.add(key)

        problems.extend(receptor_decision_problems(record))
        if policy["protein_chain_policy"] == "declared_receptor_chain_only" and len(
            record["retained_protein_chains"]
        ) > 1:
            problems.append(f"{location}: retained_protein_chains violates protein_chain_policy")
        for kind, rows in record["component_decisions"].items():
            if kind == "native_control":
                continue
            expected = {"remove_all": "removed", "retain_all": "kept"}.get(policy[f"{kind}_policy"])
            for i, item in enumerate(rows):
                if expected and item["decision"] not in (expected, "blocked"):
                    problems.append(
                        f"{location}: component_decisions.{kind}[{i}] violates {kind}_policy"
                    )
        for field, option in (
            ("missing_atom_residues", "missing_atom_policy"),
            ("nonstandard_residue_decisions", "modified_residue_policy"),
        ):
            for i, item in enumerate(record[field]):
                if policy[option] == "block" and item["decision"] != "blocked":
                    problems.append(f"{location}: {field}[{i}].decision violates {option}")

    return problems


def _frozen_control_problems(
    location: str,
    record: Mapping[str, Any],
    receptors: list[Mapping[str, Any]],
) -> list[str]:
    problems: list[str] = []
    source = record["ligand_source"]
    sha = source["structure_file_sha256"]
    comp_id = source["control_comp_id"]
    label = source["control_label_asym_id"]
    rows: list[Mapping[str, Any]] = []
    for receptor in receptors:
        if receptor["source"]["structure_file"]["sha256"] != sha:
            continue
        for row in receptor["component_decisions"]["native_control"]:
            if row["comp_id"] == comp_id and row["label_asym_id"] == label:
                rows.append(row)
    if not rows:
        problems.append(
            f"{location}: ligand_source: frozen control does not match any receptor "
            "native_control row"
        )
    elif record["status"] == "prepared" and not any(
        row["decision"] == "separated" for row in rows
    ):
        problems.append(
            f"{location}: status: prepared frozen control requires a separated "
            "native_control row"
        )
    return problems


def _is_integer(value: Any) -> bool:
    return isinstance(value, int) and not isinstance(value, bool)


def _conformer_identity_problems(location: str, record: Mapping[str, Any]) -> list[str]:
    """Prefix the shared conformer-identity problems with the record's location.

    The derivation itself lives in :func:`rnp.docking.ligand.conformer_identity_problems`,
    so the link check and the PDBQT adapter cannot drift apart; every existing message
    text is that problem verbatim behind the ``location`` prefix.
    """
    return [
        f"{location}: {problem}" for problem in conformer_identity_problems(record)
    ]


def _net_charge_problems(
    location: str, record: Mapping[str, Any], policy: Any
) -> list[str]:
    """Check the recorded net charge against the charge of the ligand's reference source.

    A registered ligand is compared with ``source_structure.net_charge`` and a frozen
    control with ``native_control.component_net_charge``. Only a null charge on either side
    makes the comparison impossible. Non-null values are compared by value, so ``0.0``
    matches ``0`` while ``1.0`` does not; when the difference is declared the existing
    declared-vs-policy rule is the only rule.
    """
    if record["ligand_source"]["kind"] == "registered_structure":
        reference = record["source_structure"]["net_charge"]
        origin = "source_structure.net_charge"
    else:
        reference = record["native_control"]["component_net_charge"]
        origin = "native_control.component_net_charge"
    net_charge = record["net_charge"]
    if net_charge is None or reference is None:
        return []
    if net_charge == reference or record["net_charge_change_declared"]:
        return []
    if record["status"] == "blocked" and "net_charge_mismatch" in record["reason_codes"]:
        return []
    return [
        f"{location}: net_charge: {net_charge!r} differs from the reference net charge "
        f"{origin}={reference!r} while net_charge_change_declared is false under "
        f"charge_difference_policy {policy!r}; the record must be blocked with reason "
        "code net_charge_mismatch"
    ]


def _ligand_problems(
    ligands: list[Mapping[str, Any]],
    receptors: list[Mapping[str, Any]],
    protocol: Mapping[str, Any],
) -> list[str]:
    problems: list[str] = []
    rules = protocol["preparation"]["ligand"]
    seeds = rules["embedding_seeds"]
    expected_parameters = {
        "force_field_optimize": rules["force_field_optimize"],
        "force_field": rules["force_field"],
    }
    expected_declared = rules["charge_difference_policy"] == "allow_declared_difference"
    charge_policy = rules["charge_difference_policy"]
    seen: set[tuple[str, str, str]] = set()
    for record in ligands:
        location = _location("dock_ligand_preparation", record)
        key = _record_key(record)
        if key in seen:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: "
                "duplicate ligand key"
            )
        seen.add(key)
        seed = record["embedding_seed"]
        if seed is not None and _is_integer(seed) and seed not in seeds:
            problems.append(
                f"{location}: embedding_seed: {seed!r} is not one of the protocol "
                f"embedding seeds {list(seeds)!r}"
            )
        parameters = record["embedding_parameters"]
        if parameters is not None and parameters != expected_parameters:
            problems.append(
                f"{location}: embedding_parameters: expected {expected_parameters!r}, "
                f"got {parameters!r}"
            )
        declared = record["net_charge_change_declared"]
        if declared != expected_declared:
            problems.append(
                f"{location}: net_charge_change_declared: expected "
                f"{expected_declared!r}, got {declared!r}"
            )
        problems.extend(_conformer_identity_problems(location, record))
        problems.extend(_net_charge_problems(location, record, charge_policy))
        if record["ligand_source"]["kind"] == "frozen_control":
            problems.extend(_frozen_control_problems(location, record, receptors))
    return problems


def _registered_source_id_problems(
    location: str, record: Mapping[str, Any]
) -> list[str]:
    """Registered structures name each identified source atom 'idx:<source_atom_index>'."""
    problems: list[str] = []
    for index, row in enumerate(record["mappings"]):
        if row["source_atom_index"] is None:
            continue
        expected = f"idx:{row['source_atom_index']}"
        if row["source_atom_id"] != expected:
            problems.append(
                f"{location}: mappings[{index}].source_atom_id: registered structures "
                f"identify the source atom as {expected!r} from source_atom_index "
                f"{row['source_atom_index']!r}, got {row['source_atom_id']!r}"
            )
    return problems


def _mapping_problems(
    mappings: list[Mapping[str, Any]],
    ligands: list[Mapping[str, Any]],
    coordinate_tolerance: float,
) -> list[str]:
    problems: list[str] = []
    ligand_by_key: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for ligand in ligands:
        ligand_by_key.setdefault(_record_key(ligand), []).append(ligand)
    seen: set[tuple[str, str, str]] = set()
    for record in mappings:
        location = _location("dock_atom_mapping", record)
        problems.extend(atom_count_problems(record, location))
        reconstruction = record["reconstruction"]
        if reconstruction is not None:
            tolerance = reconstruction["declared_coordinate_tolerance_angstrom"]
            deviation = reconstruction["max_coordinate_deviation_angstrom"]
            if tolerance is not None and tolerance != coordinate_tolerance:
                problems.append(
                    f"{location}: reconstruction.declared_coordinate_tolerance_angstrom: "
                    f"expected protocol tolerances.prepared_coordinate_angstrom "
                    f"{coordinate_tolerance!r}, got {tolerance!r}"
                )
            if record["status"] == "prepared" and deviation > coordinate_tolerance:
                problems.append(
                    f"{location}: reconstruction.max_coordinate_deviation_angstrom: "
                    f"{deviation!r} exceeds protocol tolerance {coordinate_tolerance!r}"
                )
        key = _record_key(record)
        if key in seen:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: "
                "duplicate atom mapping key"
            )
        seen.add(key)
        matches = ligand_by_key.get(key, [])
        if len(matches) != 1:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: atom mapping "
                f"key must resolve to exactly one ligand preparation record; found {len(matches)}"
            )
            continue
        ligand = matches[0]
        if record["status"] == "prepared" and (
            ligand["ligand_source"]["kind"] == "registered_structure"
        ):
            problems.extend(_registered_source_id_problems(location, record))
        if record["status"] == "prepared" and ligand["status"] == "prepared":
            control = ligand["native_control"]
            if control is not None:
                expected = control["heavy_atom_count"]
                if record["atom_counts"]["source_heavy_atoms"] != expected:
                    problems.append(
                        f"{location}: atom_counts.source_heavy_atoms: "
                        f"expected native_control.heavy_atom_count {expected!r}"
                    )
                source_hydrogen_rows = sum(
                    1
                    for row in record["mappings"]
                    if row["mapping_origin"] in {"source_hydrogen", "equivalent_hydrogen"}
                )
                if source_hydrogen_rows > control["hydrogen_atom_count"]:
                    problems.append(
                        f"{location}: mappings: {source_hydrogen_rows} source-hydrogen "
                        "rows exceed native_control.hydrogen_atom_count "
                        f"{control['hydrogen_atom_count']!r}"
                    )
            # The PDBQT-side atom counts of the mapping are not compared against the
            # preparation record here; when a dock_cross_check record is supplied,
            # _rebuild_cross_check_problems cross-checks the mapping counts against the
            # cross-check evidence and the paired rebuild report.
            declared_hydrogens = ligand["explicit_hydrogen_count"]
            mapped_hydrogens = sum(
                1 for row in record["mappings"] if row["element"] == "H"
            )
            if declared_hydrogens != mapped_hydrogens:
                problems.append(
                    f"{location}: explicit_hydrogen_count: ligand preparation record "
                    f"declares {declared_hydrogens}, but mapping has "
                    f"{mapped_hydrogens} hydrogen rows"
                )
        for file_field in ("ligand_sdf", "ligand_pdbqt"):
            mapping_file = record["files"][file_field]
            if mapping_file is None:
                continue
            ligand_file = ligand["outputs"][file_field]
            if ligand_file is None:
                problems.append(
                    f"{location}: files.{file_field}: ligand preparation record has no "
                    f"{file_field} output"
                )
            elif (
                mapping_file["path"] != ligand_file["path"]
                or mapping_file["sha256"] != ligand_file["sha256"]
            ):
                problems.append(
                    f"{location}: files.{file_field}: path and sha256 must equal "
                    f"ligand outputs.{file_field}"
                )
    return problems


def _box_indexes(
    receptors: list[Mapping[str, Any]],
) -> tuple[set[str], dict[str, set[str]], dict[str, set[tuple[str, str]]]]:
    receptor_ids: set[str] = set()
    retained: dict[str, set[str]] = {}
    separated: dict[str, set[tuple[str, str]]] = {}
    for receptor in receptors:
        receptor_id = receptor["receptor_id"]
        receptor_ids.add(receptor_id)
        chains = retained.setdefault(receptor_id, set())
        chains.update(
            chain["label_asym_id"] for chain in receptor["retained_protein_chains"]
        )
        controls = separated.setdefault(receptor_id, set())
        for row in receptor["component_decisions"]["native_control"]:
            if row["decision"] == "separated":
                controls.add((row["comp_id"], row["label_asym_id"]))
    return receptor_ids, retained, separated


def _box_basis_problems(
    location: str,
    record: Mapping[str, Any],
    retained: Mapping[str, set[str]],
    separated: Mapping[str, set[tuple[str, str]]],
) -> list[str]:
    problems: list[str] = []
    receptor_id = record["receptor_id"]
    basis = record["basis"]
    if basis["kind"] == "control_atoms":
        pair = (basis["control_comp_id"], basis["control_label_asym_id"])
        if pair not in separated.get(receptor_id, set()):
            problems.append(
                f"{location}: basis.control_comp_id, basis.control_label_asym_id: "
                f"no separated native_control row for receptor {receptor_id!r}"
            )
        return problems
    chains = retained.get(receptor_id, set())
    for index, residue in enumerate(basis["residues"]):
        label = residue["label_asym_id"]
        if label not in chains:
            problems.append(
                f"{location}: basis.residues[{index}].label_asym_id: chain {label!r} "
                f"is not retained by receptor {receptor_id!r}"
            )
    for index, atom in enumerate(basis["atoms"]):
        label = atom["label_asym_id"]
        if label not in chains:
            problems.append(
                f"{location}: basis.atoms[{index}].label_asym_id: chain {label!r} "
                f"is not retained by receptor {receptor_id!r}"
            )
    return problems


def _box_problems(
    boxes: list[Mapping[str, Any]],
    receptors: list[Mapping[str, Any]],
    ligands: list[Mapping[str, Any]],
    protocol: Mapping[str, Any],
) -> list[str]:
    problems: list[str] = []
    box_rules = protocol["box"]
    rules = box_rules["by_site_evidence_type"]
    ligand_counts: dict[tuple[str, str, str], int] = {}
    for ligand in ligands:
        key = _record_key(ligand)
        ligand_counts[key] = ligand_counts.get(key, 0) + 1
    receptor_ids, retained, separated = _box_indexes(receptors)
    seen_keys: set[tuple[str, str]] = set()
    for record in boxes:
        location = _location("dock_box", record)
        key = (record["receptor_id"], record["pocket_id"])
        if key in seen_keys:
            problems.append(
                f"{location}: receptor_id, pocket_id: duplicate box key"
            )
        seen_keys.add(key)

        site_type = record["site_evidence_type"]
        if site_type not in rules:
            problems.append(
                f"{location}: site_evidence_type: {site_type!r} has no protocol box rule"
            )
        else:
            rule = rules[site_type]
            for field in (
                "algorithm",
                "padding_definition",
                "padding_angstrom",
                "ligand_clearance_angstrom",
            ):
                if record[field] != rule[field]:
                    problems.append(
                        f"{location}: {field}: expected {rule[field]!r} from protocol "
                        f"rule {site_type!r}, got {record[field]!r}"
                    )

        oversize = record["oversize"]
        advisory = box_rules["advisory_threshold_angstrom"]
        if oversize["advisory_threshold_angstrom"] != advisory:
            problems.append(
                f"{location}: oversize.advisory_threshold_angstrom: expected "
                f"{advisory!r}, got {oversize['advisory_threshold_angstrom']!r}"
            )
        max_side = box_rules["max_side_angstrom"]
        if oversize["max_side_angstrom"] != max_side:
            problems.append(
                f"{location}: oversize.max_side_angstrom: expected {max_side!r}, "
                f"got {oversize['max_side_angstrom']!r}"
            )
        largest = max(record["size_angstrom"][axis] for axis in ("x", "y", "z"))
        if oversize["largest_side_angstrom"] != largest:
            problems.append(
                f"{location}: oversize.largest_side_angstrom: expected {largest!r}, "
                f"got {oversize['largest_side_angstrom']!r}"
            )
        expected_exceeded = (
            oversize["largest_side_angstrom"] > oversize["advisory_threshold_angstrom"]
        )
        if oversize["advisory_exceeded"] != expected_exceeded:
            problems.append(
                f"{location}: oversize.advisory_exceeded: expected "
                f"{expected_exceeded!r}, got {oversize['advisory_exceeded']!r}"
            )

        receptor_id = record["receptor_id"]
        if receptor_id not in receptor_ids:
            problems.append(
                f"{location}: receptor_id: no receptor preparation record for "
                f"{receptor_id!r}"
            )
        problems.extend(_box_basis_problems(location, record, retained, separated))

        seen_checks: set[tuple[str, str, str]] = set()
        for index, check in enumerate(record["ligand_accommodation_checks"]):
            check_key = _ligand_key(
                check["ligand_source"],
                check["ligand_state_id"],
                check["conformer_id"],
            )
            if check_key in seen_checks:
                problems.append(
                    f"{location}: ligand_accommodation_checks[{index}].ligand_source: "
                    "duplicate ligand key within box"
                )
            seen_checks.add(check_key)
            count = ligand_counts.get(check_key, 0)
            if count != 1:
                problems.append(
                    f"{location}: ligand_accommodation_checks[{index}].ligand_source: "
                    "ligand key (ligand_state_id, conformer_id) must resolve to exactly "
                    f"one ligand preparation record; found {count}"
                )
    return problems


def _index_records(
    records: list[Mapping[str, Any]],
    key_fields: tuple[str, ...],
) -> dict[tuple[Any, ...], list[Mapping[str, Any]]]:
    indexed: dict[tuple[Any, ...], list[Mapping[str, Any]]] = {}
    for record in records:
        key = tuple(record[field] for field in key_fields)
        indexed.setdefault(key, []).append(record)
    return indexed


def _native_reference_problems(
    location: str,
    task: Mapping[str, Any],
    receptor: Mapping[str, Any] | None,
) -> list[str]:
    problems: list[str] = []
    if receptor is None:
        return problems
    source = task["ligand_source"]
    receptor_sha = receptor["source"]["structure_file"]["sha256"]
    if receptor_sha != source["structure_file_sha256"]:
        problems.append(
            f"{location}: ligand_source.structure_file_sha256: differs from receptor "
            "source.structure_file.sha256"
        )
    rows = [
        row
        for row in receptor["component_decisions"]["native_control"]
        if row["comp_id"] == source["control_comp_id"]
        and row["label_asym_id"] == source["control_label_asym_id"]
    ]
    if not rows:
        problems.append(
            f"{location}: ligand_source: no receptor native_control row matches "
            "control_comp_id and control_label_asym_id"
        )
    elif task["status"] == "prepared" and not any(
        row["decision"] == "separated" for row in rows
    ):
        problems.append(
            f"{location}: status: prepared native_reference requires a separated "
            "native_control row"
        )
    return problems


def _budget_problems(
    location: str,
    task: Mapping[str, Any],
    box: Mapping[str, Any],
    protocol: Mapping[str, Any],
) -> list[str]:
    problems: list[str] = []
    budget = task["sampling_budget"]
    base = protocol["sampling"]["exhaustiveness"]
    if budget["exhaustiveness"] != base:
        problems.append(
            f"{location}: sampling_budget.exhaustiveness: expected {base!r}, "
            f"got {budget['exhaustiveness']!r}"
        )
    expected = oversize_budget(protocol, box["oversize"]["largest_side_angstrom"])
    task_prepared = task["status"] == "prepared"
    if expected["status"] == "blocked" and task_prepared:
        problems.append(
            f"{location}: status: expected 'blocked' for a box beyond the protocol "
            f"limit; got {task['status']!r}"
        )
    oversize_applies = (
        expected["status"] == "prepared"
        and expected["advisory_exceeded"]
        and task_prepared
    )
    if oversize_applies:
        expected_multiplier = expected["oversize_multiplier"]
        expected_rounding = expected["rounding"]
        expected_effective = expected["effective_exhaustiveness"]
        expected_notices = ["box_side_over_advisory"]
    else:
        expected_multiplier = None
        expected_rounding = None
        expected_effective = base
        expected_notices = []
    for field, expected_value in (
        ("oversize_multiplier", expected_multiplier),
        ("rounding", expected_rounding),
        ("effective_exhaustiveness", expected_effective),
    ):
        got = budget[field]
        if got != expected_value:
            problems.append(
                f"{location}: sampling_budget.{field}: expected {expected_value!r}, "
                f"got {got!r}"
            )
    if task["notices"] != expected_notices:
        problems.append(
            f"{location}: notices: expected {expected_notices!r}, got {task['notices']!r}"
        )
    return problems


def _input_file_problems(
    location: str,
    task: Mapping[str, Any],
    receptor: Mapping[str, Any] | None,
    ligand: Mapping[str, Any] | None,
) -> list[str]:
    problems: list[str] = []
    input_files = task["input_files"]
    pairs = (
        ("receptor_pdbqt", receptor, "receptor_pdbqt", "receptor preparation record"),
        ("receptor_pdb", receptor, "receptor_pdb", "receptor preparation record"),
        ("ligand_sdf", ligand, "ligand_sdf", "ligand preparation record"),
        ("ligand_pdbqt", ligand, "ligand_pdbqt", "ligand preparation record"),
    )
    for role, record, output_role, label in pairs:
        reference = input_files.get(role)
        if reference is None or record is None:
            continue
        output = record["outputs"].get(output_role)
        if output is None:
            problems.append(
                f"{location}: input_files.{role}: {label} has no outputs.{output_role}"
            )
        elif (
            reference["path"] != output["path"]
            or reference["sha256"] != output["sha256"]
        ):
            problems.append(
                f"{location}: input_files.{role}: path and sha256 must equal "
                f"{label} outputs.{output_role}"
            )
    return problems


def _task_problems(
    tasks: list[Mapping[str, Any]],
    receptors: list[Mapping[str, Any]],
    ligands: list[Mapping[str, Any]],
    mappings: list[Mapping[str, Any]],
    boxes: list[Mapping[str, Any]],
    protocol: Mapping[str, Any],
) -> list[str]:
    problems: list[str] = []
    receptor_by_key = _index_records(receptors, ("receptor_id", "assembly_id"))
    ligand_by_key: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for ligand in ligands:
        ligand_by_key.setdefault(_record_key(ligand), []).append(ligand)
    mapping_by_key: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for mapping in mappings:
        mapping_by_key.setdefault(_record_key(mapping), []).append(mapping)
    box_by_key = _index_records(boxes, ("receptor_id", "pocket_id"))
    seen_task_ids: set[str] = set()
    for task in tasks:
        location = _location("dock_task", task)
        task_id = task["task_id"]
        if task_id in seen_task_ids:
            problems.append(f"{location}: task_id: duplicate task id {task_id!r}")
        seen_task_ids.add(task_id)

        receptor_key = (task["receptor_id"], task["assembly_id"])
        receptor_matches = receptor_by_key.get(receptor_key, [])
        if len(receptor_matches) != 1:
            problems.append(
                f"{location}: receptor_id, assembly_id: must resolve to exactly one "
                f"receptor preparation record; found {len(receptor_matches)}"
            )
        ligand_key = _ligand_key(
            task["ligand_source"],
            task["ligand_state_id"],
            task["conformer_id"],
        )
        ligand_matches = ligand_by_key.get(ligand_key, [])
        if len(ligand_matches) != 1:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: must "
                f"resolve to exactly one ligand preparation record; found {len(ligand_matches)}"
            )
        mapping_matches = mapping_by_key.get(ligand_key, [])
        if len(mapping_matches) != 1:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: must "
                f"resolve to exactly one atom mapping record; found {len(mapping_matches)}"
            )
        box_key = (task["receptor_id"], task["pocket_id"])
        box_matches = box_by_key.get(box_key, [])
        if len(box_matches) != 1:
            problems.append(
                f"{location}: receptor_id, pocket_id: must resolve to exactly one box "
                f"record; found {len(box_matches)}"
            )

        receptor = receptor_matches[0] if len(receptor_matches) == 1 else None
        ligand = ligand_matches[0] if len(ligand_matches) == 1 else None
        mapping = mapping_matches[0] if len(mapping_matches) == 1 else None
        box = box_matches[0] if len(box_matches) == 1 else None
        if task["role"] == "native_reference":
            problems.extend(_native_reference_problems(location, task, receptor))
        if box is not None:
            problems.extend(_budget_problems(location, task, box, protocol))
            if task["status"] == "prepared":
                matching_checks = [
                    check
                    for check in box["ligand_accommodation_checks"]
                    if _ligand_key(
                        check["ligand_source"],
                        check["ligand_state_id"],
                        check["conformer_id"],
                    )
                    == ligand_key
                    and check["status"] == "within_box"
                ]
                if len(matching_checks) != 1:
                    problems.append(
                        f"{location}: ligand_source, ligand_state_id, conformer_id: "
                        "prepared task requires exactly one within_box ligand "
                        f"accommodation check in box {box['pocket_id']!r}; "
                        f"found {len(matching_checks)}"
                    )
        if task["status"] == "prepared":
            resolved_records = (
                ("receptor preparation record", receptor),
                ("ligand preparation record", ligand),
                ("atom mapping record", mapping),
            )
            for label, resolved in resolved_records:
                if resolved is not None and resolved["status"] != "prepared":
                    problems.append(
                        f"{location}: status: prepared task requires a prepared "
                        f"{label}; got {resolved['status']!r}"
                    )
        problems.extend(_input_file_problems(location, task, receptor, ligand))
    return problems


def _rebuild_cross_check_problems(
    protocol: Mapping[str, Any],
    ligands: list[Mapping[str, Any]],
    mappings: list[Mapping[str, Any]],
    rebuilds: list[Mapping[str, Any]],
    cross_checks: list[Mapping[str, Any]],
) -> list[str]:
    """Cross-check the optional rebuild and cross-check reports against the other records.

    Each problem string names the offending record's location first. Structural agreement
    only: the toolkit version, charge model and declared tolerance are bound to the protocol,
    file references must equal the ligand outputs, every cross-check must pair with one
    rebuild report and one atom-mapping record, the mapping's ``reconstruction`` must repeat
    the cross-check verdicts, statuses and reason codes must propagate, and the recorded atom
    counts must agree with the cross-check evidence. No chemistry is re-derived and no bytes
    are read.
    """
    problems: list[str] = []
    rdkit_version = protocol["tool_versions"]["rdkit"]["version"]
    ligand_sha256s = {
        ligand["outputs"]["ligand_pdbqt"]["sha256"]
        for ligand in ligands
        if ligand["outputs"]["ligand_pdbqt"] is not None
    }
    rebuilds_by_sha256: dict[str, list[Mapping[str, Any]]] = {}
    seen_sha256: set[str] = set()
    for record in rebuilds:
        location = _location("dock_pdbqt_rebuild", record)
        if record["toolkit_version"] != rdkit_version:
            problems.append(
                f"{location}: toolkit_version: expected the protocol rdkit version "
                f"{rdkit_version!r}, got {record['toolkit_version']!r}"
            )
        sha256 = record["pdbqt_sha256"]
        if sha256 in seen_sha256:
            problems.append(
                f"{location}: pdbqt_sha256: duplicate rebuild report for {sha256!r}"
            )
        seen_sha256.add(sha256)
        if ligands and sha256 not in ligand_sha256s:
            problems.append(
                f"{location}: pdbqt_sha256: {sha256!r} matches no ligand preparation "
                "record outputs.ligand_pdbqt.sha256"
            )
        rebuilds_by_sha256.setdefault(sha256, []).append(record)

    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    charge_model = protocol["preparation"]["meeko"]["charge_model"]
    mapping_by_key: dict[tuple[str, str, str], list[Mapping[str, Any]]] = {}
    for mapping in mappings:
        mapping_by_key.setdefault(_record_key(mapping), []).append(mapping)
    seen_keys: set[tuple[str, str, str]] = set()
    for record in cross_checks:
        location = _location("dock_cross_check", record)
        key = _record_key(record)
        if record["charge_model"] != charge_model:
            problems.append(
                f"{location}: charge_model: expected the protocol charge model "
                f"{charge_model!r}, got {record['charge_model']!r}"
            )
        declared = record["coordinates"]["declared_coordinate_tolerance_angstrom"]
        if declared != tolerance:
            problems.append(
                f"{location}: coordinates.declared_coordinate_tolerance_angstrom: expected "
                f"the protocol tolerance {tolerance!r}, got {declared!r}"
            )
        if key in seen_keys:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: "
                "duplicate cross-check key"
            )
        seen_keys.add(key)
        ligand_matches = [ligand for ligand in ligands if _record_key(ligand) == key]
        if len(ligand_matches) != 1:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: cross-check "
                "key must resolve to exactly one ligand preparation record; found "
                f"{len(ligand_matches)}"
            )
            continue
        ligand = ligand_matches[0]
        for field in ("ligand_sdf", "ligand_pdbqt"):
            reference = record["files"][field]
            output = ligand["outputs"][field]
            if output is None:
                problems.append(
                    f"{location}: files.{field}: ligand preparation record has no "
                    f"{field} output"
                )
            elif (
                reference["path"] != output["path"] or reference["sha256"] != output["sha256"]
            ):
                problems.append(
                    f"{location}: files.{field}: path and sha256 must equal ligand "
                    f"outputs.{field}"
                )
        if record["rebuild"]["pdbqt_sha256"] != record["files"]["ligand_pdbqt"]["sha256"]:
            problems.append(
                f"{location}: rebuild.pdbqt_sha256: must equal files.ligand_pdbqt.sha256"
            )
        paired = rebuilds_by_sha256.get(record["rebuild"]["pdbqt_sha256"], [])
        if not paired:
            problems.append(
                f"{location}: rebuild.pdbqt_sha256: no dock_pdbqt_rebuild report carries "
                f"the paired digest {record['rebuild']['pdbqt_sha256']!r}"
            )
        for rebuild in paired:
            summary = record["rebuild"]
            expectations = (
                ("status", rebuild["status"], summary["status"]),
                ("reason_codes", rebuild["reason_codes"], summary["reason_codes"]),
                ("toolkit_version", rebuild["toolkit_version"], summary["toolkit_version"]),
                (
                    "molecule_present",
                    rebuild["molecule"] is not None,
                    summary["molecule_present"],
                ),
                (
                    "structure_present",
                    rebuild["structure"] is not None,
                    summary["structure_present"],
                ),
            )
            for field, expected, actual in expectations:
                if expected != actual:
                    problems.append(
                        f"{location}: rebuild.{field}: the paired dock_pdbqt_rebuild "
                        f"report gives {expected!r}, the summary declares {actual!r}"
                    )
        mapping_matches = mapping_by_key.get(key, [])
        if len(mapping_matches) != 1:
            problems.append(
                f"{location}: ligand_source, ligand_state_id, conformer_id: cross-check "
                "key must resolve to exactly one atom mapping record; found "
                f"{len(mapping_matches)}"
            )
            continue
        mapping = mapping_matches[0]
        if len(paired) == 1:
            problems.extend(_integration_mapping.problems(mapping, paired[0], record, location))
            problems.extend(_integration_evidence.problems(mapping, paired[0], record, location))
        checks = record["checks"]
        coordinates = record["coordinates"]
        expected_reconstruction: dict[str, Any] = {
            "heavy_atom_graph_match": checks["heavy_atom_graph_match"]["verdict"] == "passed",
            "bond_orders_match": checks["bond_orders_match"]["verdict"] == "passed",
            "aromaticity_match": checks["aromaticity_match"]["verdict"] == "passed",
            "formal_charges_match": checks["formal_charges_match"]["verdict"] == "passed",
            "partial_charges_valid": checks["partial_charges_valid"]["verdict"] == "passed",
            "stereo_match": checks["stereochemistry_match"]["verdict"] == "passed",
            "atom_counts_match": checks["atom_counts_match"]["verdict"] == "passed",
            "max_coordinate_deviation_angstrom": coordinates["max_deviation_angstrom"],
            "declared_coordinate_tolerance_angstrom": coordinates[
                "declared_coordinate_tolerance_angstrom"
            ],
        }
        reconstruction = mapping["reconstruction"]
        if not isinstance(reconstruction, Mapping):
            problems.append(
                f"{location}: reconstruction: expected the nine-key comparison derived from "
                "the cross-check, got "
                f"{'null' if reconstruction is None else type(reconstruction).__name__}"
            )
        else:
            for field, expected in expected_reconstruction.items():
                actual = reconstruction[field]
                mismatched = actual is not expected if type(expected) is bool else (
                    actual != expected
                )
                if mismatched:
                    problems.append(
                        f"{location}: reconstruction.{field}: expected {expected!r} from "
                        f"the cross-check evidence, got {actual!r}"
                    )
        expected_status = "prepared" if record["status"] == "passed" else "blocked"
        if mapping["status"] != expected_status:
            problems.append(
                f"{location}: atom mapping status: a cross-check that is {record['status']!r} "
                f"requires a {expected_status!r} atom mapping record; got "
                f"{mapping['status']!r}"
            )
        if ligand["status"] != expected_status:
            problems.append(
                f"{location}: ligand preparation status: a cross-check that is "
                f"{record['status']!r} requires a {expected_status!r} ligand preparation "
                f"record; got {ligand['status']!r}"
            )
        if record["status"] in ("failed", "not_evaluable"):
            declared_codes = set(record["reason_codes"])
            missing_mapping = sorted(declared_codes - set(mapping["reason_codes"]))
            if missing_mapping:
                problems.append(
                    f"{location}: atom mapping reason_codes: missing reason code(s) "
                    f"{missing_mapping} declared by the cross-check"
                )
            missing_ligand = sorted(declared_codes - set(ligand["reason_codes"]))
            if missing_ligand:
                problems.append(
                    f"{location}: ligand preparation reason_codes: missing reason code(s) "
                    f"{missing_ligand} declared by the cross-check"
                )
        counts = mapping["atom_counts"]
        if not isinstance(counts, Mapping):
            problems.append(
                f"{location}: atom_counts: expected the mapping count object to compare "
                "against the cross-check evidence"
            )
            continue
        evidence = record["checks"]["atom_counts_match"]["evidence"]
        mapping_evidence = evidence.get("mapping")
        if isinstance(mapping_evidence, Mapping):
            for field in _MAPPING_COUNT_FIELDS:
                if mapping_evidence.get(field) != counts[field]:
                    problems.append(
                        f"{location}: atom_counts.{field}: expected "
                        f"{mapping_evidence.get(field)!r} from the cross-check evidence, "
                        f"got {counts[field]!r}"
                    )
            if mapping_evidence.get("rows") != len(mapping["mappings"]):
                problems.append(
                    f"{location}: atom_counts.rows: expected "
                    f"{mapping_evidence.get('rows')!r} from the cross-check evidence, got "
                    f"{len(mapping['mappings'])}"
                )
        if record["rebuild"]["structure_present"] is True:
            compared = coordinates["compared_atoms"]
            if compared != counts["pdbqt_atoms"]:
                problems.append(
                    f"{location}: coordinates.compared_atoms: expected the mapping "
                    f"pdbqt_atoms {counts['pdbqt_atoms']!r}, got {compared!r}"
                )
        record_evidence = evidence.get("record")
        evidence_hydrogens = (
            record_evidence.get("explicit_hydrogen_count")
            if isinstance(record_evidence, Mapping)
            else None
        )
        declared_hydrogens = ligand["explicit_hydrogen_count"]
        if (
            evidence_hydrogens is not None
            and declared_hydrogens is not None
            and declared_hydrogens != evidence_hydrogens
        ):
            problems.append(
                f"{location}: explicit_hydrogen_count: expected "
                f"{evidence_hydrogens!r} from the cross-check evidence, got "
                f"{declared_hydrogens!r}"
            )
    return problems


def _ligand_evidence_problems(
    identity: str,
    protocol: Mapping[str, Any],
    ligands: list[Mapping[str, Any]],
    mappings: list[Mapping[str, Any]],
    rebuilds: list[Mapping[str, Any]],
    cross_checks: list[Mapping[str, Any]],
) -> list[str]:
    """Receptor-independent ligand-side cross-record rules, shared with check_links.

    Runs protocol binding, atom-mapping rules, report-internal consistency and the
    rebuild/cross-check cross-record rules, but not receptor, box or task rules (in
    particular not the M3.1 rule that matches a frozen control against a receptor
    native_control row). M3.3.6 integration runs this exact helper for its internal
    self-check so no check is silenced by string matching; callers checking a complete
    record set should use :func:`check_links`.
    """
    from .crosscheck import cross_check_record_problems
    from .rebuild import rebuild_record_problems

    problems = _protocol_problems(
        identity,
        {
            "dock_ligand_preparation": ligands,
            "dock_atom_mapping": mappings,
            "dock_cross_check": cross_checks,
        },
    )
    problems.extend(
        _mapping_problems(mappings, ligands, protocol["tolerances"]["prepared_coordinate_angstrom"])
    )
    for record in rebuilds:
        problems.extend(rebuild_record_problems(record, _location("dock_pdbqt_rebuild", record)))
    for record in cross_checks:
        problems.extend(cross_check_record_problems(record, _location("dock_cross_check", record)))
    problems.extend(
        _rebuild_cross_check_problems(protocol, ligands, mappings, rebuilds, cross_checks)
    )
    return problems


def check_links(
    protocol: Any,
    records: Mapping[str, Sequence[Mapping[str, Any]]],
) -> None:
    """Validate the protocol and records, then verify every cross-record link.

    The protocol is validated first and must not carry a supplied ``protocol_id``. The record
    mapping may contain any subset of :data:`LINK_RECORD_SCHEMAS`: the five preparation record
    kinds plus the optional ``dock_pdbqt_rebuild`` and ``dock_cross_check`` evidence reports
    and complete receptor and search box evidence sets. Boxes paired with integrated
    receptors require box evidence. Legacy preparation-only sets remain valid.
    Records are validated against
    their own schemas before link rules run, and each supplied rebuild or cross-check report
    is additionally checked for internal consistency together with its links: protocol
    binding, file-reference agreement with the ligand outputs, rebuild and atom-mapping
    pairing, reconstruction agreement with the cross-check verdicts, status and reason-code
    propagation, and atom-count agreement with the cross-check evidence. Every problem is
    collected and raised together as an :class:`InputError` with sorted field-addressed
    details. This function is read-only and makes no scientific claim: a passing call means
    the records are consistently linked, nothing more. It does not read disk, re-derive
    chemistry or prove byte contents -- replaying the original bytes is
    :mod:`rnp.docking.integration`'s job.
    """
    # Imported lazily inside _ligand_evidence_problems: crosscheck imports mapping, which
    # imports this module, so top-level imports of rebuild/crosscheck would be circular.
    identity = validate_protocol(protocol)
    checked = _checked_records(records)
    receptors = checked["dock_receptor_preparation"]
    ligands = checked["dock_ligand_preparation"]
    mappings = checked["dock_atom_mapping"]
    boxes = checked["dock_box"]
    tasks = checked["dock_task"]
    rebuilds = checked["dock_pdbqt_rebuild"]
    cross_checks = checked["dock_cross_check"]

    problems: list[str] = []
    problems.extend(_protocol_problems(identity, checked))
    problems.extend(_receptor_problems(receptors, protocol["preparation"]["receptor"]))
    problems.extend(receptor_evidence_problems(protocol, checked))
    problems.extend(_ligand_problems(ligands, receptors, protocol))
    from .search_box import box_evidence_problems

    problems.extend(box_evidence_problems(protocol, checked))
    problems.extend(_box_problems(boxes, receptors, ligands, protocol))
    problems.extend(_task_problems(tasks, receptors, ligands, mappings, boxes, protocol))
    problems.extend(
        _ligand_evidence_problems(
            identity, protocol, ligands, mappings, rebuilds, cross_checks
        )
    )
    if problems:
        raise InputError(
            "docking preparation records are not consistently linked",
            details=sorted(set(problems)),
        )


__all__ = ["LINK_RECORD_SCHEMAS", "RECORD_SCHEMAS", "check_links"]
