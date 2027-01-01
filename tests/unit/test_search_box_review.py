"""Adversarial M3.5 tests against independent frozen and ligand evidence."""

import copy

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.docking import build_search_box, check_links, replay_search_box
from rnp.docking._receptor_links import digest
from rnp.errors import InputError

pytest.importorskip("meeko")
from test_search_box import SITE, inputs  # noqa: E402


@pytest.fixture(scope="module")
def example(tmp_path_factory):
    directory = rx.realistic_frozen_directory(tmp_path_factory.mktemp("review"))
    args = inputs(directory)
    return directory, args, build_search_box(directory, **args)


@pytest.mark.parametrize("change", ["extent", "delete", "rename", "element", "tritium"])
def test_consistent_forgery(example, change):
    directory, args, box = example
    bad = copy.deepcopy(box)
    b = bad.record
    atoms = b["basis"]["atoms"]
    fit = b["ligand_accommodation_checks"][0]
    if change == "extent":
        fit["extent_angstrom"]["x"] = 1.0
        fit["remaining_clearance_angstrom"]["x"] = 4.0
    elif change == "delete":
        atoms.pop()
        b["center_angstrom"] = dict(x=66.0, y=132.0, z=198.0)
        b["size_angstrom"] = dict(x=12.0, y=12.0, z=12.0)
        b["oversize"]["largest_side_angstrom"] = 12.0
        fit["remaining_clearance_angstrom"] = dict(x=2.7355, y=3.323, z=3.683)
    elif change == "rename":
        atoms[0]["atom_id"] = "B1"
    else:
        atoms[0]["element"] = "T" if change == "tritium" else "N"
    bad.evidence["box_sha256"] = digest(b)
    with pytest.raises(InputError):
        check_links(args["receptor_inputs"]["protocol"], bad.link_records())
    with pytest.raises(InputError):
        replay_search_box(directory, candidate=bad, **args)


@pytest.mark.parametrize("kind", ["native", "site", "missing", "wrong", "duplicate", "complete"])
def test_frozen_input_precision_and_membership(tmp_path, kind):
    d = rx.realistic_frozen_directory(tmp_path / "fixture")
    raw = next(d.rglob("*.cif")).read_bytes()
    if kind in ("native", "site"):
        token = b"201.000" if kind == "native" else b"1.187"
        assert token in raw
        raw = raw.replace(token, token + b"000000000000000001")
    else:
        rows = {
            "complete": "O1 O\nC1 C\nH1 H\nD1 D",
            "missing": "C1 C\nO1 O\nN1 N",
            "wrong": "C1 N\nO1 O",
            "duplicate": "C1 C\nO1 O\nO1 O",
        }
        table = "".join("LIG " + line + "\n" for line in rows[kind].split("\n"))
        raw += (
            "\nloop_\n_chem_comp_atom.comp_id\n_chem_comp_atom.atom_id\n_chem_comp_atom.type_symbol\n"
            + table
            + "#\n"
        ).encode()
    fx.sync_structure_bytes(d, raw)
    args = inputs(d, padding=13.5)
    if kind == "site":
        args.update(site_evidence_type="literature", residues=[SITE])
    if kind == "complete":
        box = build_search_box(d, **args)
        assert box.status == "prepared"
        assert box.record["oversize"]["largest_side_angstrom"] == 30
        assert box.evidence["control_inventory"] == [
            {"atom_id": "C1", "element": "C"},
            {"atom_id": "O1", "element": "O"},
        ]
        return
    expected = "precision" if kind in ("native", "site") else "chem_comp_atom"
    with pytest.raises(InputError, match=expected):
        build_search_box(d, **args)


def test_replay_required_after_changing_both_inventory_and_basis(example):
    directory, args, box = example
    bad = copy.deepcopy(box)
    bad.record["basis"]["atoms"][0]["atom_id"] = "B1"
    bad.evidence["control_inventory"][0]["atom_id"] = "B1"
    bad.evidence["box_sha256"] = digest(bad.record)
    check_links(args["receptor_inputs"]["protocol"], bad.link_records())
    with pytest.raises(InputError, match="differs from replay"):
        replay_search_box(directory, candidate=bad, **args)


def test_rebuild_coordinate_drift_alone_breaks_fit_link(example):
    _, args, box = example
    records = box.link_records()
    records["dock_pdbqt_rebuild"][0]["structure"]["atoms"][0]["z"] += 100
    with pytest.raises(InputError) as error:
        check_links(args["receptor_inputs"]["protocol"], records)
    assert any("dock_box_evidence" in detail for detail in error.value.details)


def test_fit_uses_all_written_atoms_including_retained_hydrogen(example):
    _, _, box = example
    atoms = box.upstream["dock_pdbqt_rebuild"][0]["structure"]["atoms"]
    heavy = [atom for atom in atoms if atom["ad4_atom_type"] not in ("H", "HD", "HS")]
    assert len(heavy) < len(atoms)
    extent = box.record["ligand_accommodation_checks"][0]["extent_angstrom"]

    def span(rows, axis):
        return round(max(r[axis] for r in rows) - min(r[axis] for r in rows), 3)

    assert all(extent[a] == span(atoms, a) for a in "xyz")
    assert any(extent[a] > span(heavy, a) for a in "xyz")
