"""Offline synthetic search boxes. Only replay authenticates the original bytes."""

from __future__ import annotations

import copy
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from fractions import Fraction
from typing import Any

from ..errors import InputError
from ._receptor_links import ASSEMBLY, MAPPING, PREPARATION, SUMMARY, digest
from .integration import integrate_ligand_preparation
from .links import _record_key, check_links
from .protocol import validate_protocol
from .receptor_integration import replay_receptor_integration
from .receptor_outputs import _read_atom_rows, _structure_block
from .residues import _clean_alt, _clean_ins

_AXES = "xyz"
_EVIDENCE = "dock_box_evidence"
_LIGAND = "dock_ligand_preparation"


@dataclass(frozen=True)
class SearchBox:
    """An auditable box and its evidence, including diagnostic blocked results."""

    record: dict
    evidence: dict
    upstream: dict

    @property
    def status(self):
        return self.evidence["status"]

    @property
    def reason_codes(self):
        return tuple(self.evidence["reason_codes"])

    def link_records(self):
        return copy.deepcopy(
            {**self.upstream, "dock_box": [self.record], _EVIDENCE: [self.evidence]}
        )


def _q(value):
    if type(value) not in (int, float):
        raise InputError("expected a numeric coordinate or distance")
    try:
        return Fraction(str(value))
    except ValueError as exc:
        raise InputError("invalid coordinate or distance") from exc


def _number(value):
    try:
        number = float(value)
    except OverflowError as exc:
        raise InputError("search box number out of range") from exc
    if _q(number) != value:
        raise InputError("search box number loses decimal precision")
    return number


def _bounds(points):
    if not points:
        raise InputError("empty atom selection")
    columns = list(zip(*points, strict=True))
    if len(columns) != 3:
        raise InputError("expected three coordinates")
    return [(min(col), max(col)) for col in columns]


def _geometry(atoms, padding):
    bounds = _bounds([tuple(_q(atom[a + "_angstrom"]) for a in _AXES) for atom in atoms])
    center = {a: _number((lo + hi) / 2) for a, (lo, hi) in zip(_AXES, bounds, strict=True)}
    size = {
        a: _number(hi - lo + 2 * _q(padding)) for a, (lo, hi) in zip(_AXES, bounds, strict=True)
    }
    if min(size.values()) <= 0:
        raise InputError("box must have three positive sides")
    return center, size


def _fit(ligand, size, extent, clearance):
    remaining = {a: _number((_q(size[a]) - _q(extent[a])) / 2 - _q(clearance)) for a in _AXES}
    axes = [a for a in _AXES if remaining[a] < 0]
    return {
        **{k: ligand[k] for k in ("ligand_source", "ligand_state_id", "conformer_id")},
        "extent_angstrom": extent,
        "remaining_clearance_angstrom": remaining,
        "status": "exceeds_box" if axes else "within_box",
        "exceeding_axes": axes,
    }


def _extent(raw):
    # The M3.3 integration has verified the complete PDBQT and its atom identities.
    points = [
        tuple(Fraction(line[i : i + 8].decode("ascii").strip()) for i in (30, 38, 46))
        for line in raw.splitlines()
        if line.startswith((b"ATOM  ", b"HETATM"))
    ]
    return {a: _number(hi - lo) for a, (lo, hi) in zip(_AXES, _bounds(points), strict=True)}


def _atom(name, element, coords):
    return dict(
        atom_id=name,
        element=element.capitalize(),
        **{a + "_angstrom": x for a, x in zip(_AXES, coords, strict=True)},
    )


def _check_precision(index, row, coords):
    # Check before a rounded float can move a basis atom across an inclusive boundary.
    for axis, value in zip(_AXES, coords, strict=True):
        field = "cartn_" + axis
        try:
            if Decimal(row[field]) == Decimal(str(value)):
                continue
        except InvalidOperation:
            pass
        raise InputError(f"atom_site[{index}].{field}: loses decimal precision")


def _control_table(block, comp_id, atoms):
    declared = {}
    for index, row in enumerate(block.rows("chem_comp_atom"), 1):
        if row.get("comp_id") != comp_id:
            continue
        name, symbol = row.get("atom_id"), row.get("type_symbol")
        if not name or name in ("?", ".") or name in declared or not symbol:
            raise InputError(f"chem_comp_atom[{index}]: incomplete or duplicate control atom")
        declared[name] = symbol.capitalize()
    if declared:
        heavy = {k: v for k, v in declared.items() if v not in ("H", "D", "T")}
        if heavy != {k: v["element"] for k, v in atoms.items()}:
            raise InputError(f"chem_comp_atom: heavy atom inventory differs for {comp_id}")


def _native(directory, stages):
    a, prep = stages[ASSEMBLY], stages[PREPARATION]
    controls = prep["component_decisions"]["native_control"]
    if len(controls) != 1 or controls[0]["decision"] != "separated":
        raise InputError("expected one separated native control")
    target = controls[0]
    block = _structure_block(
        directory, a["pdb_id"], a["accession"], prep["source"], control_table=True
    )
    atoms = {}
    for index, row, xyz in _read_atom_rows(block, prep["source"]["structure_file"]["file"]):
        if (
            row["label_asym_id"] != target["label_asym_id"]
            or row["label_comp_id"] != target["comp_id"]
        ):
            continue
        if (
            row["auth_asym_id"] != target["auth_asym_id"]
            or int(row["auth_seq_id"]) != target["auth_seq_num"]
            or _clean_ins(row.get("pdbx_pdb_ins_code")) != target["ins_code"]
        ):
            raise InputError(f"atom_site[{index}]: conflicting control instance")
        if row["type_symbol"].upper() in ("H", "D", "T"):
            continue
        name = row.get("label_atom_id")
        if (
            not name
            or name in (".", "?")
            or name in atoms
            or _clean_alt(row.get("label_alt_id")) != ""
        ):
            raise InputError(f"atom_site[{index}]: ambiguous control heavy atom")
        _check_precision(index, row, xyz)
        atoms[name] = _atom(name, row["type_symbol"], xyz)
    _control_table(block, target["comp_id"], atoms)
    return dict(
        kind="control_atoms",
        control_comp_id=target["comp_id"],
        control_label_asym_id=target["label_asym_id"],
        atoms=[atoms[k] for k in sorted(atoms)],
    )


def _locator(row):
    return row["label_asym_id"], row["auth_seq_num"], row["ins_code"]


def _site(mapping, residues, *, source_rows=None):
    selected = {}
    if not isinstance(residues, (list, tuple)) or not residues:
        raise InputError("explicit site residues required")
    for row in residues:
        if (
            not isinstance(row, dict)
            or set(row) != {"label_asym_id", "auth_seq_num", "ins_code", "residue"}
            or type(row["auth_seq_num"]) is not int
            or any(type(row[k]) is not str for k in ("label_asym_id", "ins_code", "residue"))
        ):
            raise InputError("invalid site residue identity")
        key = _locator(row)
        if key in selected:
            raise InputError("duplicate site residue")
        selected[key] = row
    atoms = {}
    found = {}
    for row in mapping["mappings"]:
        key = _locator(row)
        if (
            key not in selected
            or row["role"] != "source_heavy_atom"
            or row["residue_kind"] != "protein"
        ):
            continue
        if (
            row["comp_id"] != selected[key]["residue"]
            or found.setdefault(key, row["entity_seq_id"]) != row["entity_seq_id"]
        ):
            raise InputError("ambiguous or inconsistent mapped site residue")
        if source_rows is not None:
            index = row["source_row_index"]
            if not 1 <= index <= len(source_rows):
                raise InputError(f"invalid mapped atom_site index {index}")
            _check_precision(index, source_rows[index - 1], [row["source_coord"][a] for a in _AXES])
        name = row["source_atom_name"]
        if (key, name) in atoms:
            raise InputError("duplicate mapped site atom")
        atoms[key, name] = {
            **{k: row[k] for k in ("label_asym_id", "auth_seq_num", "ins_code")},
            **_atom(name, row["element"], [row["source_coord"][a] for a in _AXES]),
        }
    if selected.keys() != found.keys():
        raise InputError("site residue missing from retained heavy atoms")
    return dict(
        kind="site_residue_atoms",
        residues=[selected[k] for k in sorted(selected)],
        atoms=[atoms[k] for k in sorted(atoms)],
    )


def _make(protocol, summary, pocket, kind, basis, ligands, extents):
    policy = protocol["box"]
    if policy["oversize_policy"] != "block_over_threshold":
        raise InputError("synthetic search boxes require block_over_threshold")
    rule = policy["by_site_evidence_type"][kind]
    center, size = _geometry(basis["atoms"], rule["padding_angstrom"])
    largest = max(size.values())
    hard = policy["max_side_angstrom"]
    threshold = policy["advisory_threshold_angstrom"]
    checks = [
        _fit(lig, size, extent, rule["ligand_clearance_angstrom"])
        for lig, extent in zip(ligands, extents, strict=True)
    ]
    codes = []
    if largest > hard:
        codes.append("box_exceeds_max_side")
    elif largest > threshold:
        codes.append("box_oversize_blocked")
    if any(check["exceeding_axes"] for check in checks):
        codes.append("ligand_exceeds_box")
    common = dict(
        schema_version="1.0",
        protocol_id=summary["protocol_id"],
        receptor_id=summary["receptor_id"],
        pocket_id=pocket,
    )
    box = dict(
        **common,
        site_evidence_type=kind,
        units="angstrom",
        center_angstrom=center,
        size_angstrom=size,
        **rule,
        basis=basis,
        ligand_accommodation_checks=checks,
        oversize=dict(
            advisory_threshold_angstrom=threshold,
            max_side_angstrom=hard,
            largest_side_angstrom=largest,
            advisory_exceeded=largest > threshold,
        ),
    )
    evidence = dict(
        **common,
        assembly_id=summary["assembly_id"],
        box_sha256=digest(box),
        control_inventory=[{k: atom[k] for k in ("atom_id", "element")} for atom in basis["atoms"]]
        if basis["kind"] == "control_atoms"
        else None,
        receptor_sha256=digest(summary),
        ligands_sha256=digest(ligands),
        status="blocked" if codes else "prepared",
        reason_codes=codes,
    )
    return box, evidence


def build_search_box(
    directory,
    *,
    receptor,
    receptor_inputs: Mapping[str, Any],
    pocket_id: str,
    site_evidence_type: str,
    ligands: Sequence[Mapping],
    residues=(),
) -> SearchBox:
    """Replay the receptor and integrate every supplied M3.3 ligand input package."""
    if not isinstance(receptor_inputs, Mapping) or "protocol" not in receptor_inputs:
        raise InputError("receptor_inputs must include a protocol")
    protocol = receptor_inputs["protocol"]
    validate_protocol(protocol)
    if protocol["confirmation_source"]["source_type"] != "synthetic_fixture":
        raise InputError("search boxes require synthetic_fixture")
    if protocol["box"]["oversize_policy"] != "block_over_threshold":
        raise InputError("synthetic search boxes require block_over_threshold")
    if not isinstance(pocket_id, str) or not pocket_id.strip() or pocket_id != pocket_id.strip():
        raise InputError("invalid pocket_id")
    if (
        not isinstance(site_evidence_type, str)
        or site_evidence_type not in protocol["box"]["by_site_evidence_type"]
    ):
        raise InputError("unknown site evidence type")
    if not isinstance(ligands, (list, tuple)) or not ligands:
        raise InputError("at least one ligand required")
    try:
        verified = replay_receptor_integration(directory, candidate=receptor, **receptor_inputs)
    except TypeError as exc:
        raise InputError("invalid receptor_inputs for replay") from exc
    if verified.status != "prepared":
        raise InputError("blocked receptor cannot supply a search box")
    if site_evidence_type == "native_ligand":
        if residues not in ((), []):
            raise InputError("native control cannot take a residue selection")
        basis = _native(directory, verified.stages)
    else:
        assembly = verified.stages[ASSEMBLY]
        block = _structure_block(
            directory,
            assembly["pdb_id"],
            assembly["accession"],
            verified.stages[PREPARATION]["source"],
        )
        basis = _site(verified.stages[MAPPING], residues, source_rows=list(block.rows("atom_site")))
    upstream = verified.link_records()
    packages = {}
    for item in ligands:
        if (
            not isinstance(item, Mapping)
            or not {"preparation", "pdbqt"} <= item.keys()
            or item.keys() - {"preparation", "pdbqt", "source_atoms", "directory", "pdbqt_path"}
        ):
            raise InputError("invalid ligand input package")
        integrated = integrate_ligand_preparation(protocol, **item)
        key = _record_key(integrated.ligand_record)
        if integrated.status != "prepared" or key in packages:
            raise InputError("blocked or duplicate ligand")
        packages[key] = integrated, _extent(item["pdbqt"].pdbqt)
    extents = []
    for key in sorted(packages):
        integration, extent = packages[key]
        extents.append(extent)
        for name, rows in integration.link_records().items():
            upstream.setdefault(name, []).extend(rows)
    box, evidence = _make(
        protocol, verified.record, pocket_id, site_evidence_type, basis, upstream[_LIGAND], extents
    )
    result = copy.deepcopy(SearchBox(box, evidence, upstream))
    check_links(protocol, result.link_records())
    return result


def replay_search_box(directory, *, candidate: SearchBox, **inputs) -> SearchBox:
    """Recompute from original inputs, including blocked diagnostics and upstream evidence."""
    if type(candidate) is not SearchBox or type(candidate.upstream) is not dict:
        raise InputError("invalid search box candidate")
    expected = build_search_box(directory, **inputs)
    if set(candidate.upstream) != set(expected.upstream):
        raise InputError("search box upstream set differs from replay")
    check_links(inputs["receptor_inputs"]["protocol"], candidate.link_records())
    if digest(candidate.link_records()) != digest(expected.link_records()):
        raise InputError("search box differs from replay")
    return expected


def _rebuild_extents(ligands, rebuilds):
    """Derive fit independently from every retained output atom, including hydrogens."""
    reports = {row["pdbqt_sha256"]: row for row in rebuilds}
    extents = []
    for ligand in ligands:
        ref = ligand["outputs"]["ligand_pdbqt"]
        report = reports.get(ref["sha256"]) if ref else None
        if not report or report["status"] != "rebuilt" or not report["structure"]:
            raise InputError("missing rebuilt ligand coordinates")
        atoms = report["structure"]["atoms"]
        bounds = _bounds([tuple(_q(atom[a]) for a in _AXES) for atom in atoms])
        extents.append({a: _number(hi - lo) for a, (lo, hi) in zip(_AXES, bounds, strict=True)})
    return extents


def box_evidence_problems(protocol, checked):
    """Re-derive geometry and verdicts without making any file-content claims."""
    evidence = checked[_EVIDENCE]
    boxes = checked["dock_box"]
    if not evidence and not (boxes and checked[SUMMARY]):
        return []

    def key(row):
        return row["receptor_id"], row["pocket_id"]

    by_key = {key(row): row for row in evidence}
    if len(by_key) != len(evidence) or by_key.keys() != {key(row) for row in boxes}:
        return ["dock_box_evidence: missing, duplicate or orphan record"]
    issues = []
    ligands = sorted(checked[_LIGAND], key=_record_key)
    if not ligands or any(lig["status"] != "prepared" for lig in ligands):
        issues.append("dock_box_evidence: expected prepared ligands")
    identities = sorted(_record_key(row) for row in ligands)
    for kind in ("dock_atom_mapping", "dock_cross_check"):
        if sorted(_record_key(row) for row in checked[kind]) != identities:
            issues.append(f"dock_box_evidence: incomplete {kind} coverage")
    if len(checked["dock_pdbqt_rebuild"]) != len(ligands):
        issues.append("dock_box_evidence: incomplete rebuild coverage")
    try:
        extents = _rebuild_extents(ligands, checked["dock_pdbqt_rebuild"])
    except InputError as exc:
        return [*issues, f"dock_box_evidence: {exc}"]
    for box in boxes:
        ev = by_key[key(box)]

        def matches(row, ev=ev):
            return (
                row["receptor_id"] == ev["receptor_id"] and row["assembly_id"] == ev["assembly_id"]
            )

        summary = next((row for row in checked[SUMMARY] if matches(row)), None)
        mapping = next((row for row in checked[MAPPING] if matches(row)), None)
        if not summary or summary["status"] != "prepared" or not mapping:
            issues.append("dock_box_evidence: missing prepared receptor")
            continue
        basis = box["basis"]
        try:
            if basis["kind"] == "site_residue_atoms":
                basis = _site(mapping, basis["residues"])
            else:
                names = [atom["atom_id"] for atom in basis["atoms"]]
                if names != sorted(set(names)):
                    issues.append("dock_box.basis: unordered or duplicate control atoms")
                prep = next((row for row in checked[PREPARATION] if matches(row)), None)
                controls = prep["component_decisions"]["native_control"] if prep else []
                if len(controls) != 1 or any(
                    controls[0][k] != basis["control_" + k] for k in ("label_asym_id", "comp_id")
                ):
                    issues.append("dock_box.basis: wrong native control")
            if len(box["ligand_accommodation_checks"]) != len(ligands):
                issues.append("dock_box: incomplete ligand coverage")
                continue
            expected, expected_ev = _make(
                protocol,
                summary,
                box["pocket_id"],
                box["site_evidence_type"],
                basis,
                ligands,
                extents,
            )
            if digest(box) != digest(expected) or ev != expected_ev:
                issues.append("dock_box_evidence: inconsistent geometry, fit, digest or status")
            for task in checked["dock_task"]:
                if (
                    key(task) == key(box)
                    and task["status"] == "prepared"
                    and (
                        not matches(task)
                        or expected_ev["status"] != "prepared"
                        or task["box_sha256"] != expected_ev["box_sha256"]
                    )
                ):
                    issues.append("prepared task requires the same usable box and assembly")
        except InputError as exc:
            issues.append(f"dock_box_evidence: {exc}")
    return issues
