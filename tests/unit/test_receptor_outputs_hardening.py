"""Synthetic regressions for M3.4.5 template selection and rigid writer failures."""

from __future__ import annotations

import dock_receptor_outputs_support as support
import dock_residue_support as fx
import pytest

from rnp.docking import prepare_receptor, replay_receptor_preparation
from rnp.docking import receptor_outputs as outputs
from rnp.docking._receptor_io import parse_rigid_pdbqt_atoms

meeko = pytest.importorskip("meeko")


def assert_blocked(result):
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["preparation_failed"]
    assert result.record["outputs"] == {"receptor_pdb": None, "receptor_pdbqt": None}
    assert result.pdb is result.pdbqt is None
    assert result.atom_correspondence == ()
    assert result.problems


@pytest.mark.parametrize(
    "modified,protonation,fallback,expected",
    [
        ("TYR", None, False, "prepared"),
        (None, None, True, "blocked"),
        ("ALA", None, True, "blocked"),
        ("TYR", "TYR", False, "prepared"),
        ("ALA", "TYR", True, "blocked"),
        (None, "TYR", True, "blocked"),
        ("TYR", "missing", True, "blocked"),
    ],
)
def test_modified_template_binding(
    tmp_path, monkeypatch, modified, protonation, fallback, expected
):
    # A synthetic internal modification with TYR geometry. Replay both upstream
    # decisions for each new rule + bundle combination, without editing candidates.
    monkeypatch.setitem(support._PROTEIN_TEMPLATE_FOR_COMP, "XTY", "TYR")
    spec = fx.with_residue_changes(
        fx.BASE_SPEC, "A", 2, comp_id="XTY",
        altloc_atoms=fx._residue_atoms(fx.BASE_SPEC.residues[1]),
    )
    directory = support.realistic_frozen_directory(tmp_path, spec)
    protocol = fx.residue_protocol(modified_residue_policy="explicit_template_only")
    rules = fx.rule_bytes()
    bundle = support.receptor_bundle_document()
    if fallback:
        bundle["comp_id_templates"].append({"comp_id": "XTY", "meeko_key": "TYR"})
    for domain, template_id, key in (
        ("modified_residue", "XTY-M", modified),
        ("protonation", "XTY-P", protonation),
    ):
        if domain == "protonation" and key is None:
            continue
        doc = fx.residue_rule_documents()[domain]
        doc["templates"].append(
            {"template_id": template_id, "comp_id": "XTY", "heavy_atoms": ["CA", "CB"]}
        )
        doc["instance_rules"].append(
            {"label_asym_id": "A", "entity_seq_id": 2, "comp_id": "XTY", "template": template_id}
        )
        protocol, rules = fx.with_bound_rule(
            protocol, rules, domain, fx.canonical_json_bytes(doc)
        )
        if key not in (None, "missing"):
            bundle["template_map"].append({"template_id": template_id, "meeko_key": key})
    protocol, raw = support.bind_template_protocol(protocol, bundle, support.bundle_bytes(bundle))
    inputs, _, residues = support.recomputed_inputs(directory, protocol, rules, raw)
    assert residues.status == "decided"
    assert residues.record["nonstandard_residue_decisions"][0]["template"] == "XTY-M"
    result = prepare_receptor(directory, **inputs)
    assert result.status == expected, result.problems
    if expected == "blocked":
        assert_blocked(result)
    else:
        assert any(row["resname"] == "XTY" for row in result.atom_correspondence)
    assert replay_receptor_preparation(directory, **inputs, candidate=result) == result


@pytest.fixture(scope="module")
def directory(tmp_path_factory):
    return support.realistic_frozen_directory(tmp_path_factory.mktemp("dual"))


def test_duplicate_template_names_block_even_with_correct_bundle_hash(directory):
    bundle = support.receptor_bundle_document()
    names = bundle["residue_templates"]["ALA"]["atom_name"]
    names[names.index("CA")] = "CB"
    result = prepare_receptor(directory, **support.default_inputs(directory, bundle=bundle))
    assert_blocked(result)
    assert "atom_name" in result.problems[0]


def test_source_element_must_match_template(directory, monkeypatch):
    original = outputs._collect_input_plan

    def inconsistent_plan(**kwargs):
        plan = original(**kwargs)
        atoms = plan.input_units["A:1"]["written_atoms"]
        atoms[0] = (*atoms[0][:4], "Zn")
        return plan

    monkeypatch.setattr(outputs, "_collect_input_plan", inconsistent_plan)
    result = prepare_receptor(directory, **support.default_inputs(directory))
    assert_blocked(result)
    assert "source element mismatch" in result.problems[0]


@pytest.mark.parametrize(
    "start,replacement",
    [
        (11, "X"),
        (12, "   C"),
        (20, "X"),
        (27, "X"),
        (54, "  0.50"),
        (60, " 12.00"),
        (66, "XX"),
        (68, "  +9.123"),
        (76, "X"),
        (77, "Zn"),
        (77, " C"),
    ],
)
def test_writer_field_drift(directory, monkeypatch, start, replacement):
    original = meeko.PDBQTWriterLegacy.write_from_polymer

    def damaged(poly):
        text, flex = original(poly)
        assert text[start : start + len(replacement)] != replacement
        return text[:start] + replacement + text[start + len(replacement) :], flex

    monkeypatch.setattr(meeko.PDBQTWriterLegacy, "write_from_polymer", damaged)
    assert_blocked(prepare_receptor(directory, **support.default_inputs(directory)))


@pytest.mark.parametrize(
    "fault",
    [
        "wrong-template", "drop-HD", "unmerge-H", "missing-H-index", "swap-element",
        "duplicate-index", "flex-H", "rename-residue", "setup-charge", "setup-type",
    ],
)
def test_writer_must_not_change_template_or_retained_atoms(directory, monkeypatch, fault):
    original = meeko.PDBQTWriterLegacy.write_from_polymer
    injected = []

    def damaged(poly):
        monomer = poly.get_valid_monomers()["A:1"]
        atoms = monomer.molsetup.atoms
        mapped = monomer.molsetup_mapidx
        hd = next(a for a in atoms if a.index in mapped and a.atom_type == "HD")
        h = next(a for a in atoms if a.index in mapped and a.atom_type == "H")
        if fault == "wrong-template":
            monomer.residue_template_key = "HID"
        elif fault == "drop-HD":
            hd.is_ignore = True
        elif fault == "unmerge-H":
            h.is_ignore = False
        elif fault == "missing-H-index":
            del mapped[h.index]
        elif fault == "duplicate-index":
            mapped[h.index] = mapped[hd.index]
        elif fault == "flex-H":
            monomer.is_flexres_atom[hd.index] = True
        elif fault == "rename-residue":
            monomer.input_resname = "TYR"
        elif fault == "swap-element":
            monomer.rdkit_mol.GetAtomWithIdx(mapped[0]).SetAtomicNum(7)
        elif fault == "setup-charge":
            atoms[0].charge = 9.123
        elif fault == "setup-type":
            atoms[0].atom_type = "Zn"
        injected.append(fault)
        return original(poly)

    monkeypatch.setattr(meeko.PDBQTWriterLegacy, "write_from_polymer", damaged)
    result = prepare_receptor(directory, **support.default_inputs(directory))
    assert injected == [fault]
    assert_blocked(result)


@pytest.mark.parametrize("merged", [[], ["H"], ["HD"], ["H", "HD"]])
def test_hydrogen_policy_exact_membership(directory, merged):
    bundle = support.receptor_bundle_document()
    bundle["mk_prep"].update(merge_these_atom_types=merged, charge_model="zero")
    inputs = support.default_inputs(directory, bundle=bundle)
    result = prepare_receptor(directory, **inputs)
    assert result.status == "prepared", result.problems
    atoms = parse_rigid_pdbqt_atoms(result.pdbqt.decode("ascii"))
    assert all(a.charge == 0 for a in atoms)
    assert len(atoms) == 65 + (47 if "H" not in merged else 0) + (14 if "HD" not in merged else 0)
    assert {a.atom_type for a in atoms if a.atom_type in {"H", "HD"}} == {"H", "HD"} - set(merged)
    assert replay_receptor_preparation(directory, **inputs, candidate=result) == result
