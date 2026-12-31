"""M3.4.5 receptor dual-output tests: PDBQT + PDB from one frozen synthetic fixture.

Every structure and template bundle here is synthetic.  These tests assert the engineering
contract (deterministic dual outputs, explicit correspondence, offline templates only,
explicit failure instead of silent residue deletion) and make no scientific or validation
claim.  The module-level ``importorskip`` keeps the file out of environments without the
optional ``dock`` extra (Windows development without Meeko); the locked dock environment
(WSL) runs it.
"""

from __future__ import annotations

import copy
import hashlib
import math
from pathlib import Path
from types import MappingProxyType

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking._receptor_decisions import receptor_decision_problems
from rnp.docking._receptor_io import (
    PdbAtom,
    PdbqtAtom,
    dual_output_differences,
    format_pdb_atom_line,
    parse_pdb_atoms,
    parse_rigid_pdbqt_atoms,
)
from rnp.docking.links import check_links
from rnp.docking.protocol import validate_protocol
from rnp.docking.receptor_outputs import (
    RECEPTOR_PREPARATION_REASON_CODES,
    ReceptorPreparation,
    prepare_receptor,
    replay_receptor_preparation,
)
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

REASON_CODES_8 = (
    "component_decision_blocked",
    "missing_atom_residue_blocked",
    "multiple_models",
    "no_retained_protein_chain",
    "nonstandard_residue_blocked",
    "preparation_failed",
    "symmetry_expansion_required",
    "unresolved_alternate_conformer",
)
CORRESPONDENCE_KEYS = frozenset(
    {
        "serial",
        "atom_name",
        "resname",
        "chain",
        "resnum",
        "icode",
        "element",
        "label_asym_id",
        "auth_asym_id",
        "auth_seq_num",
        "ins_code",
        "entity_seq_id",
        "comp_id",
        "source_atom_name",
        "role",
    }
)
COMPONENT_KEYS = (
    "comp_id",
    "label_asym_id",
    "auth_asym_id",
    "auth_seq_num",
    "ins_code",
    "decision",
    "reason",
)
VALID_LINE_KWARGS = {
    "serial": 1,
    "atom_name": "CA",
    "resname": "ALA",
    "chain": "A",
    "resnum": 1,
    "icode": "",
    "x": 0.0,
    "y": 0.0,
    "z": 0.0,
    "element": "C",
}


# --- Helpers ---------------------------------------------------------------------------


def bound_protocol_and_template(bundle: dict | None = None):
    document = rx.receptor_bundle_document() if bundle is None else bundle
    raw = rx.bundle_bytes(document)
    return rx.bind_template_protocol(fx.residue_protocol(), document, raw)


def inputs_for_bundle(directory: Path, document: dict, *, ref_overrides: dict | None = None):
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(fx.residue_protocol(), document, raw)
    if ref_overrides:
        protocol["preparation"]["receptor"]["receptor_template_rule"].update(ref_overrides)
    inputs, comp, res = rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), template_bytes)
    assert comp.status == "decided", comp.problems
    assert res.status == "decided", res.problems
    return inputs


def inputs_with_raw_template(directory: Path, raw_bytes: bytes):
    protocol, _template_bytes = bound_protocol_and_template()
    protocol["preparation"]["receptor"]["receptor_template_rule"]["content_sha256"] = (
        hashlib.sha256(raw_bytes).hexdigest()
    )
    inputs, comp, res = rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), raw_bytes)
    assert comp.status == "decided", comp.problems
    assert res.status == "decided", res.problems
    return inputs


def assert_blocked(result: ReceptorPreparation, *, reasons: tuple[str, ...] | None = None):
    assert isinstance(result, ReceptorPreparation)
    assert result.status == "blocked"
    assert result.pdb is None
    assert result.pdbqt is None
    assert result.atom_correspondence == ()
    assert result.record["outputs"] == {"receptor_pdbqt": None, "receptor_pdb": None}
    assert result.record["reason_codes"] == sorted(result.record["reason_codes"])
    assert result.record["reason_codes"]
    if reasons is not None:
        for reason in reasons:
            assert reason in result.record["reason_codes"]
    assert result.problems
    for problem in result.problems:
        assert problem == problem.strip()
        assert problem
        assert "\n" not in problem and "\r" not in problem
    validate_document(result.record, "dock_receptor_preparation", "test")
    assert receptor_decision_problems(result.record) == []


def snapshot_tree(root: Path) -> dict[str, tuple[int, str]]:
    snapshot: dict[str, tuple[int, str]] = {}
    for path in sorted(root.rglob("*")):
        if path.is_file():
            raw = path.read_bytes()
            digest = hashlib.sha256(raw).hexdigest()
            snapshot[path.relative_to(root).as_posix()] = (len(raw), digest)
    return snapshot


def expected_source_heavy_atoms() -> set[tuple[str, str, str, str]]:
    """Independently derive the expected kept source heavy atoms from the mmCIF text."""
    lines = fx.mmcif_text(fx.BASE_SPEC).splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("_atom_site."))
    tags: list[str] = []
    cursor = header
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    idx = {tag: tags.index(tag) for tag in tags}
    expected: set[tuple[str, str, str, str]] = set()
    while cursor < len(lines) and not lines[cursor].startswith("#"):
        parts = lines[cursor].split(" ")
        cursor += 1
        label_asym = parts[idx["_atom_site.label_asym_id"]]
        if label_asym not in {"A", "B", "K"}:
            continue
        element = parts[idx["_atom_site.type_symbol"]]
        if element.upper() in {"H", "D"}:
            continue
        alt = parts[idx["_atom_site.label_alt_id"]]
        if alt not in (".", "A"):
            continue
        expected.add(
            (
                label_asym,
                parts[idx["_atom_site.auth_seq_id"]],
                parts[idx["_atom_site.label_comp_id"]],
                parts[idx["_atom_site.label_atom_id"]],
            )
        )
    return expected


def frozen_atom_positions(
    directory: Path,
) -> dict[tuple[str, str, str, str], tuple[float, float, float]]:
    """Map (label_asym_id, label_seq_id, atom_name, alt_id) -> coordinates from mmCIF."""
    lines = fx.structure_path(directory).read_text(encoding="utf-8").splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("_atom_site."))
    tags: list[str] = []
    cursor = header
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    idx = {tag: tags.index(tag) for tag in tags}
    positions: dict[tuple[str, str, str, str], tuple[float, float, float]] = {}
    while cursor < len(lines) and not lines[cursor].startswith("#"):
        parts = lines[cursor].split(" ")
        cursor += 1
        key = (
            parts[idx["_atom_site.label_asym_id"]],
            parts[idx["_atom_site.label_seq_id"]],
            parts[idx["_atom_site.label_atom_id"]],
            parts[idx["_atom_site.label_alt_id"]],
        )
        positions[key] = (
            float(parts[idx["_atom_site.Cartn_x"]]),
            float(parts[idx["_atom_site.Cartn_y"]]),
            float(parts[idx["_atom_site.Cartn_z"]]),
        )
    return positions


def deep_freeze(value):
    if isinstance(value, dict):
        return MappingProxyType({key: deep_freeze(item) for key, item in value.items()})
    if isinstance(value, list):
        return [deep_freeze(item) for item in value]
    return value


def set_path(record: dict, path: tuple, value) -> dict:
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return out


def drop_path(record: dict, path: tuple) -> dict:
    out = copy.deepcopy(record)
    node = out
    for key in path[:-1]:
        node = node[key]
    del node[path[-1]]
    return out


# --- Module-scoped default fixture ------------------------------------------------------


@pytest.fixture(scope="module")
def default_directory(tmp_path_factory):
    return rx.realistic_frozen_directory(tmp_path_factory.mktemp("receptor_default"))


@pytest.fixture(scope="module")
def default_kwargs(default_directory):
    return rx.default_inputs(default_directory)


@pytest.fixture(scope="module")
def prepared(default_directory, default_kwargs):
    result = prepare_receptor(default_directory, **default_kwargs)
    assert result.status == "prepared", (result.record.get("reason_codes"), result.problems)
    return result


# --- Happy path -------------------------------------------------------------------------


def test_reason_codes_constant_matches_schema_vocabulary():
    assert RECEPTOR_PREPARATION_REASON_CODES == REASON_CODES_8
    assert RECEPTOR_PREPARATION_REASON_CODES == tuple(sorted(RECEPTOR_PREPARATION_REASON_CODES))


def test_default_fixture_prepares_successfully(prepared, default_kwargs):
    assert prepared.status == "prepared"
    assert prepared.problems == ()
    assert isinstance(prepared.pdb, bytes)
    assert isinstance(prepared.pdbqt, bytes)
    assert prepared.pdb
    assert prepared.pdbqt
    assert prepared.record["status"] == "prepared"
    assert prepared.record["reason_codes"] == []
    assert prepared.record["protocol_id"] == validate_protocol(default_kwargs["protocol"])
    assert prepared.record["receptor_id"] == fx.RECEPTOR_ID
    assert prepared.record["assembly_id"] == fx.ASSEMBLY_ID
    assert prepared.record["schema_version"] == "1.0"
    assert isinstance(prepared.atom_correspondence, tuple)
    assert prepared.atom_correspondence


def test_prepared_record_validates_and_has_no_semantic_problems(prepared, default_kwargs):
    validate_document(prepared.record, "dock_receptor_preparation", "test")
    assert receptor_decision_problems(prepared.record) == []
    check_links(default_kwargs["protocol"], {"dock_receptor_preparation": [prepared.record]})


def test_prepared_outputs_hashes_paths_and_distinctness(prepared):
    outputs = prepared.record["outputs"]
    pdb_ref = outputs["receptor_pdb"]
    pdbqt_ref = outputs["receptor_pdbqt"]
    assert pdb_ref["path"] == "receptor/receptor.pdb"
    assert pdbqt_ref["path"] == "receptor/receptor.pdbqt"
    assert pdb_ref["path"] != pdbqt_ref["path"]
    assert pdb_ref["sha256"] == hashlib.sha256(prepared.pdb).hexdigest()
    assert pdbqt_ref["sha256"] == hashlib.sha256(prepared.pdbqt).hexdigest()
    assert pdb_ref["sha256"] != pdbqt_ref["sha256"]


def test_prepared_record_copies_upstream_fields(prepared, default_kwargs):
    record = prepared.record
    residue = default_kwargs["residue_candidate"]
    assert record["source"] == residue["source"]
    assert record["retained_protein_chains"] == residue["retained_protein_chains"]
    for field in (
        "alternate_conformer_decisions",
        "missing_atom_residues",
        "nonstandard_residue_decisions",
        "protonation_assignments",
    ):
        assert record[field] == residue[field]
    for category in ("water", "metal", "cofactor", "native_control", "other_ligand"):
        expected = [
            {key: row[key] for key in COMPONENT_KEYS}
            for row in residue["component_decisions"][category]
        ]
        assert record["component_decisions"][category] == expected
        assert all(
            set(row) == set(COMPONENT_KEYS)
            for row in record["component_decisions"][category]
        )
    native = record["component_decisions"]["native_control"]
    assert native and all(row["decision"] == "separated" for row in native)


def test_pdb_and_pdbqt_parse_and_agree(prepared):
    pdb_text = prepared.pdb.decode("ascii")
    pdbqt_text = prepared.pdbqt.decode("ascii")
    assert "\r" not in pdb_text and "\r" not in pdbqt_text
    pdb_rows = parse_pdb_atoms(pdb_text)
    pdbqt_rows = parse_rigid_pdbqt_atoms(pdbqt_text)
    assert len(pdb_rows) == len(pdbqt_rows) == len(prepared.atom_correspondence)
    assert dual_output_differences(pdb_rows, pdbqt_rows) == []
    for line in pdb_text.splitlines():
        if line == "END":
            continue
        assert line.startswith("ATOM  ")
        assert line[16] == " "
    for line in pdbqt_text.splitlines():
        assert line.startswith("ATOM  ")
        assert line[16] == " "
        for marker in ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF", "REMARK"):
            assert marker not in line
    for row in pdb_rows:
        assert row.element
        assert math.isfinite(row.x) and math.isfinite(row.y) and math.isfinite(row.z)
    for row in pdbqt_rows:
        assert row.atom_type
        assert math.isfinite(row.charge)


def test_output_contains_only_expected_residues_and_chains(prepared):
    pdb_rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    assert {row.resname for row in pdb_rows} == {
        "ALA",
        "TYR",
        "HIS",
        "CYS",
        "SER",
        "GLY",
        "VAL",
        "MET",
        "COF",
    }
    chains_by_label = {}
    for entry in prepared.atom_correspondence:
        chains_by_label.setdefault(entry["label_asym_id"], set()).add(entry["chain"])
    assert chains_by_label == {"A": {"A"}, "B": {"B"}, "K": {"K"}}
    assert {row.chain for row in pdb_rows} == {"A", "B", "K"}
    locators = {
        (entry["label_asym_id"], entry["auth_seq_num"], entry["comp_id"])
        for entry in prepared.atom_correspondence
    }
    assert locators == {
        ("A", 1, "ALA"),
        ("A", 2, "TYR"),
        ("A", 3, "HIS"),
        ("A", 4, "CYS"),
        ("A", 5, "SER"),
        ("A", 6, "GLY"),
        ("B", 11, "ALA"),
        ("B", 12, "VAL"),
        ("B", 13, "MET"),
        ("K", 301, "COF"),
    }


def test_removed_components_and_native_control_are_absent(prepared):
    pdb_rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prepared.pdbqt.decode("ascii"))
    for rows in (pdb_rows, pdbqt_rows):
        resnames = {row.resname for row in rows}
        assert "LIG" not in resnames
        assert "HOH" not in resnames
        assert "ZN" not in resnames
        assert all(row.chain in {"A", "B", "K"} for row in rows)
    corr = prepared.atom_correspondence
    assert not any(entry["comp_id"] in {"LIG", "HOH", "ZN"} for entry in corr)
    assert not any(entry["label_asym_id"] in {"L", "L2", "W", "M"} for entry in corr)


def test_serine_selected_altloc_only(prepared, default_directory):
    rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    ser_og = [
        row for row in rows if row.chain == "A" and row.resnum == 5 and row.atom_name == "OG"
    ]
    assert len(ser_og) == 1
    assert ser_og[0].resname == "SER"
    assert sum(1 for row in rows if row.atom_name == "OG") == 1
    positions = frozen_atom_positions(default_directory)
    selected = positions[("A", "5", "OG", "A")]
    unselected = positions[("A", "5", "OG", "B")]
    assert abs(unselected[0] - selected[0]) > 0.5
    row = ser_og[0]
    assert (row.x, row.y, row.z) == pytest.approx(selected, abs=1e-3)
    assert (row.x, row.y, row.z) != pytest.approx(unselected, abs=0.1)


def test_histidine_uses_hie_template_not_hid(prepared):
    rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    his_rows = [row for row in rows if row.chain == "A" and row.resnum == 3]
    assert his_rows
    assert {row.resname for row in his_rows} == {"HIS"}
    names = {row.atom_name for row in his_rows}
    assert {"ND1", "NE2", "CE1", "CD2", "CG", "HE2"} <= names
    assert "HD1" not in names
    he2 = next(row for row in his_rows if row.atom_name == "HE2")
    assert he2.element == "H"


def test_cofactor_atoms_present_in_both_outputs_with_identical_names(prepared):
    pdb_rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prepared.pdbqt.decode("ascii"))
    pdb_cof = [row for row in pdb_rows if row.resname == "COF"]
    pdbqt_cof = [row for row in pdbqt_rows if row.resname == "COF"]
    assert pdb_cof and pdbqt_cof
    assert [row.atom_name for row in pdb_cof] == [row.atom_name for row in pdbqt_cof]
    names = {row.atom_name for row in pdb_cof}
    assert {"C1", "O1", "HO1"} <= names
    for row in pdb_cof:
        assert row.chain == "K" and row.resnum == 301 and row.icode == ""
    for row in pdbqt_cof:
        assert row.chain == "K" and row.resnum == 301 and row.icode == ""


def test_atom_correspondence_shape_and_serial_order(prepared):
    correspondence = prepared.atom_correspondence
    pdb_rows = parse_pdb_atoms(prepared.pdb.decode("ascii"))
    pdbqt_rows = parse_rigid_pdbqt_atoms(prepared.pdbqt.decode("ascii"))
    assert len(correspondence) == len(pdb_rows) == len(pdbqt_rows)
    assert [entry["serial"] for entry in correspondence] == list(range(1, len(pdb_rows) + 1))
    for index, entry in enumerate(correspondence):
        assert set(entry) == CORRESPONDENCE_KEYS
        assert entry["role"] in {"source_atom", "template_added_hydrogen"}
        pdb_row = pdb_rows[index]
        pdbqt_row = pdbqt_rows[index]
        for field in ("serial", "atom_name", "resname", "chain", "resnum", "icode"):
            assert entry[field] == getattr(pdb_row, field)
            assert entry[field] == getattr(pdbqt_row, field)
        assert entry["element"] == pdb_row.element
        assert entry["ins_code"] == entry["icode"]
        assert isinstance(entry["auth_seq_num"], int)
        assert isinstance(entry["auth_asym_id"], str)
        assert isinstance(entry["label_asym_id"], str)
        assert isinstance(entry["comp_id"], str)
        if entry["label_asym_id"] == "K":
            assert entry["entity_seq_id"] is None
        else:
            assert isinstance(entry["entity_seq_id"], int)


def test_source_atom_correspondence_is_complete_bijection(prepared):
    source_entries = [
        entry for entry in prepared.atom_correspondence if entry["role"] == "source_atom"
    ]
    expected = expected_source_heavy_atoms()
    assert len(expected) == 65
    assert len(source_entries) == len(expected) == 65
    got = {
        (
            entry["label_asym_id"],
            str(entry["auth_seq_num"]),
            entry["comp_id"],
            entry["source_atom_name"],
        )
        for entry in source_entries
    }
    assert got == expected
    assert len(got) == len(source_entries)
    for entry in source_entries:
        assert isinstance(entry["source_atom_name"], str)
        assert entry["source_atom_name"]
        assert entry["atom_name"] == entry["source_atom_name"]


def test_template_added_hydrogens_are_hydrogens_without_source(prepared):
    template_entries = [
        entry
        for entry in prepared.atom_correspondence
        if entry["role"] == "template_added_hydrogen"
    ]
    assert template_entries
    for entry in template_entries:
        assert entry["source_atom_name"] is None
        assert entry["element"] in {"H", "D"}
    assert all(
        entry["source_atom_name"] is not None
        for entry in prepared.atom_correspondence
        if entry["role"] == "source_atom"
    )
    assert len(template_entries) == len(prepared.atom_correspondence) - 65
    ho1 = [
        entry
        for entry in template_entries
        if entry["comp_id"] == "COF" and entry["atom_name"] == "HO1"
    ]
    assert len(ho1) == 1
    assert ho1[0]["entity_seq_id"] is None


def test_prepare_is_deterministic_across_calls(default_directory, default_kwargs, prepared):
    again = prepare_receptor(default_directory, **default_kwargs)
    assert again.record == prepared.record
    assert again.pdb == prepared.pdb
    assert again.pdbqt == prepared.pdbqt
    assert again.atom_correspondence == prepared.atom_correspondence
    assert again.problems == prepared.problems == ()


def test_prepare_and_replay_write_nothing_to_disk(default_directory, default_kwargs, prepared):
    root = default_directory.parent
    before = snapshot_tree(root)
    direct = prepare_receptor(default_directory, **default_kwargs)
    replayed = replay_receptor_preparation(default_directory, **default_kwargs, candidate=prepared)
    assert direct.status == replayed.status == "prepared"
    assert snapshot_tree(root) == before


def test_replay_round_trip_with_result_object(default_directory, default_kwargs, prepared):
    replayed = replay_receptor_preparation(
        default_directory, **default_kwargs, candidate=prepared
    )
    assert isinstance(replayed, ReceptorPreparation)
    assert replayed.record == prepared.record
    assert replayed.problems == prepared.problems
    assert replayed.pdb == prepared.pdb
    assert replayed.pdbqt == prepared.pdbqt
    assert replayed.atom_correspondence == prepared.atom_correspondence


def test_replay_accepts_record_mapping(default_directory, default_kwargs, prepared):
    candidate = copy.deepcopy(prepared.record)
    replayed = replay_receptor_preparation(
        default_directory, **default_kwargs, candidate=candidate
    )
    assert replayed.record == prepared.record
    assert replayed.pdb == prepared.pdb
    assert replayed.pdbqt == prepared.pdbqt
    assert candidate == prepared.record


def test_replay_accepts_read_only_mapping(default_directory, default_kwargs, prepared):
    frozen = deep_freeze(prepared.record)
    replayed = replay_receptor_preparation(
        default_directory, **default_kwargs, candidate=frozen
    )
    assert replayed.record == prepared.record
    assert replayed.pdb == prepared.pdb


def test_replay_does_not_mutate_candidate_inputs(default_directory, default_kwargs, prepared):
    candidate = copy.deepcopy(prepared.record)
    before_record = copy.deepcopy(candidate)
    before_component = copy.deepcopy(default_kwargs["component_candidate"])
    before_residue = copy.deepcopy(default_kwargs["residue_candidate"])
    replay_receptor_preparation(default_directory, **default_kwargs, candidate=candidate)
    assert candidate == before_record
    assert default_kwargs["component_candidate"] == before_component
    assert default_kwargs["residue_candidate"] == before_residue


# --- Upstream blocked propagation -------------------------------------------------------


def test_blocked_upstream_missing_atom_propagates(tmp_path):
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 2, omit_atoms=("CB",))
    directory = rx.realistic_frozen_directory(tmp_path, spec=spec)
    protocol, template_bytes = bound_protocol_and_template()
    kwargs, comp, res = rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), template_bytes)
    assert comp.status == "decided"
    assert res.status == "blocked"
    assert res.record["reason_codes"] == ["missing_atom_residue_blocked"]
    result = prepare_receptor(directory, **kwargs)
    assert_blocked(result, reasons=("missing_atom_residue_blocked",))
    assert result.record["reason_codes"] == ["missing_atom_residue_blocked"]
    assert result.record["missing_atom_residues"] == res.record["missing_atom_residues"]
    check_links(kwargs["protocol"], {"dock_receptor_preparation": [result.record]})


def test_blocked_upstream_unresolved_alternate_conformer(default_directory):
    docs = fx.residue_rule_documents()
    docs["alternate_location"]["instance_rules"] = []
    alt_raw = fx.canonical_json_bytes(docs["alternate_location"])
    protocol, rules = fx.with_bound_rule(
        fx.residue_protocol(), fx.rule_bytes(), "alternate_location", alt_raw
    )
    document = rx.receptor_bundle_document()
    protocol, template_bytes = rx.bind_template_protocol(
        protocol, document, rx.bundle_bytes(document)
    )
    kwargs, comp, res = rx.recomputed_inputs(default_directory, protocol, rules, template_bytes)
    assert comp.status == "decided"
    assert res.status == "blocked"
    assert res.record["reason_codes"] == ["unresolved_alternate_conformer"]
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("unresolved_alternate_conformer",))
    assert result.record["reason_codes"] == ["unresolved_alternate_conformer"]
    check_links(kwargs["protocol"], {"dock_receptor_preparation": [result.record]})


def test_blocked_upstream_protonation_unavailable_maps_to_preparation_failed(default_directory):
    docs = fx.residue_rule_documents()
    docs["protonation"]["templates"] = [
        template
        for template in docs["protonation"]["templates"]
        if template["template_id"] != "HIE-T"
    ]
    prot_raw = fx.canonical_json_bytes(docs["protonation"])
    protocol, rules = fx.with_bound_rule(
        fx.residue_protocol(), fx.rule_bytes(), "protonation", prot_raw
    )
    document = rx.receptor_bundle_document()
    protocol, template_bytes = rx.bind_template_protocol(
        protocol, document, rx.bundle_bytes(document)
    )
    kwargs, comp, res = rx.recomputed_inputs(default_directory, protocol, rules, template_bytes)
    assert comp.status == "decided"
    assert res.status == "blocked"
    assert res.record["reason_codes"] == ["protonation_template_unavailable"]
    assert "protonation_template_unavailable" not in REASON_CODES_8
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


# --- Template bundle failure modes ------------------------------------------------------


def test_template_bytes_hash_mismatch_is_blocked(default_directory, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["template_bytes"] = kwargs["template_bytes"] + b"\n"
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


@pytest.mark.parametrize(
    "name, override",
    [
        ("rule-id-mismatch", {"rule_id": "synthetic-receptor-template-other"}),
        ("rule-version-mismatch", {"rule_version": "2000.2-synthetic"}),
    ],
    ids=["rule-id-mismatch", "rule-version-mismatch"],
)
def test_template_bundle_identity_mismatch_is_blocked(default_directory, name, override):
    document = rx.receptor_bundle_document()
    kwargs = inputs_for_bundle(default_directory, document, ref_overrides=override)
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


RAW_TEMPLATE_FAILURES = [
    ("empty-bytes", b""),
    ("invalid-utf8", b"\xff\xfe"),
    ("non-object-json-array", b"[1]"),
    ("non-object-json-null", b"null"),
    ("malformed-json", b"{"),
    ("empty-object", b"{}"),
    ("duplicate-json-key", b'{"rule_id":"a","rule_id":"b"}'),
    ("trailing-json-garbage", b"{} trailing"),
]


@pytest.mark.parametrize(
    "name, raw_bytes",
    RAW_TEMPLATE_FAILURES,
    ids=[name for name, _ in RAW_TEMPLATE_FAILURES],
)
def test_invalid_raw_template_bytes_are_blocked(default_directory, name, raw_bytes):
    kwargs = inputs_with_raw_template(default_directory, raw_bytes)
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


@pytest.mark.parametrize(
    "name, value_factory",
    [
        ("str-instead-of-bytes", lambda raw: "not bytes"),
        ("bytearray-instead-of-bytes", lambda raw: bytearray(raw)),
    ],
    ids=["str-instead-of-bytes", "bytearray-instead-of-bytes"],
)
def test_non_bytes_template_bytes_are_blocked(
    default_directory, default_kwargs, name, value_factory
):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["template_bytes"] = value_factory(kwargs["template_bytes"])
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


def bundle_mutations():
    def duplicate_template_id():
        doc = rx.receptor_bundle_document()
        doc["template_map"].append({"template_id": "ALA-T", "meeko_key": "CYS"})
        return doc, "ALA-T"

    def duplicate_comp_id():
        doc = rx.receptor_bundle_document()
        doc["comp_id_templates"].append({"comp_id": "ALA", "meeko_key": "CYS"})
        return doc, "ALA"

    def template_map_missing_key():
        doc = rx.receptor_bundle_document()
        for row in doc["template_map"]:
            if row["template_id"] == "COF-T":
                row["meeko_key"] = "NO_SUCH_KEY"
        return doc, "NO_SUCH_KEY"

    def residue_templates_missing_ala():
        doc = rx.receptor_bundle_document()
        del doc["residue_templates"]["ALA"]
        return doc, "ALA"

    def residue_template_invalid_smiles():
        doc = rx.receptor_bundle_document()
        doc["residue_templates"]["ALA"]["smiles"] = "not-a-smiles((("
        return doc, None

    def residue_template_short_atom_names():
        doc = rx.receptor_bundle_document()
        doc["residue_templates"]["ALA"]["atom_name"] = ["C", "O"]
        return doc, None

    def template_map_missing_hie_t():
        doc = rx.receptor_bundle_document()
        doc["template_map"] = [
            row for row in doc["template_map"] if row["template_id"] != "HIE-T"
        ]
        return doc, "HIE-T"

    def template_map_missing_cof_t():
        doc = rx.receptor_bundle_document()
        doc["template_map"] = [
            row for row in doc["template_map"] if row["template_id"] != "COF-T"
        ]
        return doc, "COF-T"

    def comp_id_templates_missing_tyr():
        doc = rx.receptor_bundle_document()
        doc["comp_id_templates"] = [
            row for row in doc["comp_id_templates"] if row["comp_id"] != "TYR"
        ]
        return doc, "TYR"

    def comp_id_templates_bad_meeko_key():
        doc = rx.receptor_bundle_document()
        for row in doc["comp_id_templates"]:
            if row["comp_id"] == "TYR":
                row["meeko_key"] = "NOPE"
        return doc, "NOPE"

    def padders_empty():
        doc = rx.receptor_bundle_document()
        doc["padders"] = {}
        return doc, None

    def residue_template_missing_link_labels():
        doc = rx.receptor_bundle_document()
        del doc["residue_templates"]["ALA"]["link_labels"]
        return doc, None

    return [
        ("duplicate-template-id", duplicate_template_id, "ALA-T"),
        ("duplicate-comp-id", duplicate_comp_id, "ALA"),
        ("template-map-missing-key", template_map_missing_key, "NO_SUCH_KEY"),
        ("residue-templates-missing-ala", residue_templates_missing_ala, "ALA"),
        ("residue-template-invalid-smiles", residue_template_invalid_smiles, None),
        ("residue-template-short-atom-names", residue_template_short_atom_names, None),
        ("template-map-missing-hie-t", template_map_missing_hie_t, "HIE-T"),
        ("template-map-missing-cof-t", template_map_missing_cof_t, "COF-T"),
        ("comp-id-templates-missing-tyr", comp_id_templates_missing_tyr, "TYR"),
        ("comp-id-templates-bad-meeko-key", comp_id_templates_bad_meeko_key, "NOPE"),
        ("padders-empty", padders_empty, None),
        ("residue-template-missing-link-labels", residue_template_missing_link_labels, None),
    ]


BUNDLE_MUTATION_CASES = bundle_mutations()


@pytest.mark.parametrize(
    "name, builder, expected",
    BUNDLE_MUTATION_CASES,
    ids=[name for name, _, _ in BUNDLE_MUTATION_CASES],
)
def test_bundle_content_failures_block_with_preparation_failed(
    default_directory, name, builder, expected
):
    document, expected_substring = builder()
    kwargs = inputs_for_bundle(default_directory, document)
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]
    if expected_substring is not None:
        assert expected_substring in "\n".join(result.problems)


# --- Engineering contracts --------------------------------------------------------------


def test_contract1_offline_templates_never_fetch_ccd_or_network(
    monkeypatch, default_directory, default_kwargs
):
    import socket

    import meeko.polymer

    def ccd_fetch(*args, **kwargs):
        raise AssertionError("CCD network fetch attempted")

    def network_attempt(*args, **kwargs):
        raise AssertionError("network attempted")

    monkeypatch.setattr(meeko.polymer, "build_noncovalent_CC", ccd_fetch)
    monkeypatch.setattr(meeko.polymer, "build_linked_CCs", ccd_fetch)
    monkeypatch.setattr(socket, "socket", network_attempt)
    result = prepare_receptor(default_directory, **default_kwargs)
    assert result.status == "prepared", (result.record.get("reason_codes"), result.problems)


def test_contract2_wrong_template_mapping_blocks_never_deletes(default_directory):
    document = rx.receptor_bundle_document()
    for row in document["template_map"]:
        if row["template_id"] == "HIE-T":
            row["meeko_key"] = "ALA"
    kwargs = inputs_for_bundle(default_directory, document)
    result = prepare_receptor(default_directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


def test_contract2_extra_source_atom_blocks_never_silently_drops(tmp_path):
    spec = fx.with_residue_changes(fx.BASE_SPEC, "A", 1, extra_atoms=(("Q", "C"),))
    directory = rx.realistic_frozen_directory(tmp_path, spec=spec)
    protocol, template_bytes = bound_protocol_and_template()
    kwargs, comp, res = rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), template_bytes)
    assert comp.status == "decided"
    assert res.status == "decided", res.problems
    result = prepare_receptor(directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))


def test_contract3_format_pdb_atom_line_valid_boundaries_roundtrip():
    line = format_pdb_atom_line(**VALID_LINE_KWARGS)
    assert not line.endswith("\n")
    assert len(line) in (79, 80)
    assert line[0:6] == "ATOM  "
    assert line[12:16].strip() == "CA"
    assert line[16] == " "
    assert line[17:20].strip() == "ALA"
    assert line[21] == "A"
    assert line[22:26].strip() == "1"
    assert line[30:38].strip() == "0.000"
    assert line[76:78].strip() == "C"
    boundary = format_pdb_atom_line(
        serial=99999,
        atom_name="O2'",
        resname="MET",
        chain="1",
        resnum=9999,
        icode="A",
        x=-999.999,
        y=999.999,
        z=0.0,
        element="Zn",
    )
    assert len(boundary) in (79, 80)
    assert boundary[6:11].strip() == "99999"
    assert boundary[12:16].strip() == "O2'"
    assert boundary[21] == "1"
    assert boundary[22:26].strip() == "9999"
    assert boundary[26] == "A"
    assert boundary[30:38].strip() == "-999.999"
    assert boundary[38:46].strip() == "999.999"
    assert boundary[76:78].strip() == "Zn"
    parsed = parse_pdb_atoms(line + "\nEND\n")
    assert parsed == [
        PdbAtom(1, "CA", "ALA", "A", 1, "", 0.0, 0.0, 0.0, "C")
    ]
    negative = format_pdb_atom_line(
        serial=1,
        atom_name="N",
        resname="GLY",
        chain="B",
        resnum=-999,
        icode="",
        x=-100.0,
        y=0.0,
        z=0.0,
        element="N",
    )
    assert parse_pdb_atoms(negative + "\nEND\n") == [
        PdbAtom(1, "N", "GLY", "B", -999, "", -100.0, 0.0, 0.0, "N")
    ]


FORMAT_LINE_FAILURES = [
    ("serial-zero", {"serial": 0}),
    ("serial-negative", {"serial": -1}),
    ("serial-too-large", {"serial": 100000}),
    ("serial-bool", {"serial": True}),
    ("serial-string", {"serial": "1"}),
    ("atom-name-empty", {"atom_name": ""}),
    ("atom-name-too-long", {"atom_name": "TOOLONG"}),
    ("atom-name-space", {"atom_name": "C A"}),
    ("atom-name-non-string", {"atom_name": 1}),
    ("resname-empty", {"resname": ""}),
    ("resname-too-long", {"resname": "TOOL"}),
    ("resname-space", {"resname": "A B"}),
    ("resname-non-string", {"resname": None}),
    ("chain-empty", {"chain": ""}),
    ("chain-two-chars", {"chain": "AB"}),
    ("chain-space", {"chain": " "}),
    ("chain-non-string", {"chain": 1}),
    ("resnum-too-large", {"resnum": 10000}),
    ("resnum-too-small", {"resnum": -1000}),
    ("resnum-bool", {"resnum": True}),
    ("resnum-string", {"resnum": "1"}),
    ("icode-two-chars", {"icode": "AB"}),
    ("icode-digit", {"icode": "1"}),
    ("icode-non-string", {"icode": 2}),
    ("x-overflow", {"x": 10000.0}),
    ("x-negative-overflow", {"x": -10000.0}),
    ("x-nan", {"x": float("nan")}),
    ("x-inf", {"x": float("inf")}),
    ("y-negative-inf", {"y": float("-inf")}),
    ("z-non-numeric", {"z": "0.0"}),
    ("element-empty", {"element": ""}),
    ("element-digit", {"element": "C1"}),
    ("element-too-long", {"element": "TOOL"}),
    ("element-non-string", {"element": 6}),
]


@pytest.mark.parametrize(
    "name, overrides",
    FORMAT_LINE_FAILURES,
    ids=[name for name, _ in FORMAT_LINE_FAILURES],
)
def test_contract3_format_pdb_atom_line_rejects_invalid_fields(name, overrides):
    kwargs = dict(VALID_LINE_KWARGS)
    kwargs.update(overrides)
    with pytest.raises(ValueError):
        format_pdb_atom_line(**kwargs)


def test_contract3_parse_pdb_atoms_partial_batch_roundtrip():
    # The prepared-receptor contract is ATOM rows plus one final END; TER records and
    # a missing END are refused (see test_receptor_io_pdb_strict.py).
    first = format_pdb_atom_line(**VALID_LINE_KWARGS)
    second = format_pdb_atom_line(**{**VALID_LINE_KWARGS, "serial": 2, "resname": "GLY"})
    text = f"{first}\n{second}\nEND\n"
    parsed = parse_pdb_atoms(text)
    assert [row.serial for row in parsed] == [1, 2]
    assert [row.resname for row in parsed] == ["ALA", "GLY"]


def test_contract3_parse_pdb_atoms_rejects_malformed():
    line = format_pdb_atom_line(**VALID_LINE_KWARGS)
    second = format_pdb_atom_line(**{**VALID_LINE_KWARGS, "serial": 2})
    bad_altloc = line[:16] + "A" + line[17:]
    bad_record = "HETATM" + line[6:]
    bad_element = line[:76] + "  " + line[78:]
    bad_coord = line[:30] + "     bad" + line[38:]
    bad_serial = format_pdb_atom_line(**{**VALID_LINE_KWARGS, "serial": 3})
    cases = {
        "empty": "",
        "non-string": 123,
        "carriage-return": line + "\r\n",
        "non-ascii": line + "\n\u00e9\n",
        "wrong-record": bad_record + "\n",
        "blank-interior": line + "\n\n" + second + "\n",
        "non-blank-altloc": bad_altloc + "\n",
        "blank-element": bad_element + "\n",
        "bad-coordinate-token": bad_coord + "\n",
        "non-sequential-serial": bad_serial + "\n",
        "truncated-line": line[:40] + "\n",
        "text-after-end": line + "\nEND\n" + second + "\n",
        "unknown-line": line + "\nREMARK hi\n",
        "missing-end": line + "\n",
        "ter-between-atoms": line + "\nTER\n" + second + "\nEND\n",
        "ter-garbage": line + "\nTER NOT A REAL RECORD\n" + second + "\nEND\n",
        "ter-instead-of-end": line + "\nTER\n",
    }
    for text in cases.values():
        with pytest.raises(ValueError):
            parse_pdb_atoms(text)


def test_contract3_parse_rigid_pdbqt_rejects_malformed(prepared):
    base = prepared.pdbqt.decode("ascii").splitlines()[0]
    bad_altloc = base[:16] + "A" + base[17:]
    bad_charge = base[:68] + "  xx.xxx" + base[76:]
    bad_atom_type = base[:77] + "  " + base[79:] if len(base) >= 79 else base[:77] + "  "
    bad_coord = base[:30] + "     bad" + base[38:]
    cases = {
        "empty": "",
        "non-string": 123,
        "carriage-return": base + "\r\n",
        "non-ascii": base + "\n\u00e9\n",
        "root-line": "ROOT\n",
        "branch-line": "BRANCH 1 2\n",
        "torsdof-line": "TORSDOF 0\n",
        "remark-line": "REMARK hi\n",
        "end-line": base + "\nEND\n",
        "truncated-line": base[:50] + "\n",
        "non-blank-altloc": bad_altloc + "\n",
        "duplicate-serial": base + "\n" + base + "\n",
        "bad-charge-token": bad_charge + "\n",
        "bad-coordinate-token": bad_coord + "\n",
    }
    for text in cases.values():
        with pytest.raises(ValueError):
            parse_rigid_pdbqt_atoms(text)
    if len(bad_atom_type) == len(base):
        with pytest.raises(ValueError):
            parse_rigid_pdbqt_atoms(bad_atom_type + "\n")


def test_contract3_dual_output_differences_unit():
    pdb_rows = [PdbAtom(1, "CA", "ALA", "A", 1, "", 1.0, 2.0, 3.0, "C")]
    same = [PdbqtAtom(1, "CA", "ALA", "A", 1, "", 1.0, 2.0, 3.0, 0.0, "C")]
    assert dual_output_differences(pdb_rows, same) == []
    shifted = [PdbqtAtom(1, "CA", "ALA", "A", 1, "", 1.1, 2.0, 3.0, 0.0, "C")]
    assert dual_output_differences(pdb_rows, shifted)
    renamed = [PdbqtAtom(1, "CB", "ALA", "A", 1, "", 1.0, 2.0, 3.0, 0.0, "C")]
    assert dual_output_differences(pdb_rows, renamed)
    assert dual_output_differences(pdb_rows, [])
    assert dual_output_differences([], same)


def test_contract3_five_digit_auth_seq_blocks_end_to_end(tmp_path):
    directory = rx.realistic_frozen_directory(tmp_path)
    lines = fx.structure_path(directory).read_text(encoding="utf-8").splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith("_atom_site."))
    tags: list[str] = []
    cursor = header
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    i_auth = tags.index("_atom_site.auth_seq_id")
    i_asym = tags.index("_atom_site.label_asym_id")
    i_seq = tags.index("_atom_site.label_seq_id")
    changed = 0
    while cursor < len(lines) and not lines[cursor].startswith("#"):
        parts = lines[cursor].split(" ")
        if parts[i_asym] == "A" and parts[i_seq] == "1":
            parts[i_auth] = "10000"
            lines[cursor] = " ".join(parts)
            changed += 1
        cursor += 1
    assert changed > 0
    fx.sync_structure_bytes(directory, ("\n".join(lines) + "\n").encode("utf-8"))
    protocol, template_bytes = bound_protocol_and_template()
    kwargs, comp, res = rx.recomputed_inputs(directory, protocol, fx.rule_bytes(), template_bytes)
    assert comp.status == "decided"
    assert res.status == "decided", res.problems
    result = prepare_receptor(directory, **kwargs)
    assert_blocked(result, reasons=("preparation_failed",))
    assert result.record["reason_codes"] == ["preparation_failed"]


# --- Input/binding errors raise InputError (not a blocked record) -----------------------


def test_missing_template_rule_ref_raises_before_io(tmp_path, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["protocol"]["preparation"]["receptor"]["receptor_template_rule"] = None
    with pytest.raises(InputError) as caught:
        prepare_receptor(tmp_path / "missing", **kwargs)
    text = "\n".join([caught.value.message, *caught.value.details])
    assert "template" in text.lower()


def test_unsupported_policy_raises_before_io(tmp_path, default_directory, default_kwargs):
    protocol = fx.residue_protocol(alternate_location_policy="highest_occupancy")
    document = rx.receptor_bundle_document()
    protocol, _template_bytes = rx.bind_template_protocol(
        protocol, document, rx.bundle_bytes(document)
    )
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["protocol"] = protocol
    with pytest.raises(InputError) as caught:
        prepare_receptor(tmp_path / "missing", **kwargs)
    text = "\n".join([caught.value.message, *caught.value.details])
    assert "alternate_location_policy" in text


def test_rdkit_version_mismatch_raises_before_io(tmp_path, default_directory, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["protocol"]["tool_versions"]["rdkit"]["version"] = "1999.01.0"
    with pytest.raises(InputError) as caught:
        prepare_receptor(tmp_path / "missing", **kwargs)
    text = "\n".join([caught.value.message, *caught.value.details])
    assert "tool_versions.rdkit.version" in text


def test_tampered_component_candidate_raises_input_error(default_directory, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["component_candidate"]["component_decisions"]["water"][0]["reason"] = "tampered"
    with pytest.raises(InputError):
        prepare_receptor(default_directory, **kwargs)


def test_tampered_residue_candidate_raises_input_error(default_directory, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["residue_candidate"]["protonation_assignments"][0]["basis"] = "tampered"
    with pytest.raises(InputError):
        prepare_receptor(default_directory, **kwargs)


def test_tampered_residue_candidate_status_raises_input_error(default_directory, default_kwargs):
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["residue_candidate"]["status"] = "blocked"
    kwargs["residue_candidate"]["reason_codes"] = ["preparation_failed"]
    with pytest.raises(InputError):
        prepare_receptor(default_directory, **kwargs)
