"""Main-agent complementary adversarial guards for M3.4.5 receptor outputs.

Pure stdlib I/O, import-isolation and missing-Meeko guards run on every environment
(including ``dev+chem`` CI without Meeko). Meeko-backed guards use ``require_meeko``
so they skip cleanly where the optional ``dock`` extra is absent. Synthetic fixtures only.
"""

from __future__ import annotations

import copy
import dataclasses
import json
import subprocess
import sys
from collections import Counter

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
from rnp.docking.receptor_outputs import (
    ReceptorPreparation,
    prepare_receptor,
    replay_receptor_preparation,
)
from rnp.errors import InputError, as_json_error


@pytest.fixture
def require_meeko():
    return pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


# --- Pure stdlib parser/formatter boundaries (run without Meeko) ------------------------------


def _valid_line(**overrides) -> str:
    fields = dict(
        serial=1,
        atom_name="CA",
        resname="ALA",
        chain="A",
        resnum=10,
        icode="",
        x=12.345,
        y=-0.125,
        z=99.999,
        element="C",
    )
    fields.update(overrides)
    return format_pdb_atom_line(**fields)


@pytest.mark.parametrize(
    "overrides",
    [
        {"serial": 0},
        {"serial": 100000},
        {"serial": True},
        {"serial": 1.0},
        {"resnum": -1000},
        {"resnum": 10000},
        {"resnum": True},
        {"chain": ":"},
        {"chain": " "},
        {"chain": "é"},
        {"icode": "1"},
        {"icode": "?"},
        {"icode": "AB"},
        {"x": True},
        {"x": float("nan")},
        {"x": float("inf")},
        {"x": 1000.0},
        {"x": -1000.0},
        {"element": "C1"},
        {"element": ""},
        {"resname": "ABCD"},
        {"atom_name": "TOOLONG"},
    ],
)
def test_format_pdb_extra_boundaries_rejected(overrides):
    with pytest.raises(ValueError):
        _valid_line(**overrides)


def test_format_pdb_valid_boundaries_and_element_column():
    line_min = _valid_line(serial=1, resnum=-999, icode="B", x=-99.999, element="Cl")
    line_max = _valid_line(serial=99999, resnum=9999, icode="", x=999.999, element="ZN")
    assert len(line_min) == 79 and len(line_max) == 79
    assert line_min[76:78] == "Cl" and line_max[76:78] == "ZN"
    assert parse_pdb_atoms(f"{line_min}\nEND\n")[0].element == "Cl"
    assert line_max[6:11] == "99999" and line_max[22:26] == "9999" and line_max[76:78] == "ZN"
    # Integer numeric coordinate input is accepted and formatted to 3 decimals.
    assert "  10.000" in _valid_line(x=10)


@pytest.mark.parametrize(
    "text",
    [
        "ATOM\r\n",
        "ATOM      1  CA  ALA A   1      12.345  -0.125  99.999  1.00  0.00           C\n",
        # 80 columns instead of 79 (extra trailing space)
        _valid_line() + " \n",
        # 78 columns (missing trailing space)
        _valid_line()[:-1] + "\n",
        _valid_line(serial=1) + "\n" + _valid_line(serial=3) + "\n",
        # non-ASCII
        "ENDé\n",
        "END\n" + _valid_line() + "\n",
        _valid_line() + "\n\n",
    ],
)
def test_parse_pdb_strict_rejections(text):
    with pytest.raises(ValueError):
        parse_pdb_atoms(text)


def test_parse_rigid_pdbqt_rejects_hetatm_end_and_bad_charge():
    good = format_pdb_atom_line(1, "CA", "ALA", "A", 10, "", 12.345, -0.125, 99.999, "C")
    good = good[:12] + " CA " + good[16:]  # Meeko aligns carbon names at column 14.
    good = good[:54] + f"{1.00:6.2f}{0.0:6.2f}  {0.125:+8.3f} {'C':<2s}"
    assert len(good) == 79
    parsed = parse_rigid_pdbqt_atoms(good + "\n")
    assert len(parsed) == 1 and parsed[0].atom_type == "C" and parsed[0].charge == 0.125
    for bad in (
        "HETATM" + good[6:] + "\n",
        good[:12] + "  CA" + good[16:] + "\n",
        good[:54] + "  0.25" + good[60:] + "\n",
        good[:76] + "X" + good[77:] + "\n",
        good + "\nEND\n",
        good[:68] + "-99.9999" + good[76:] + "\n",
        good[:16] + "A" + good[17:] + "\n",
        good[:30] + " 12.345 " + good[38:] + "\n",
    ):
        with pytest.raises(ValueError):
            parse_rigid_pdbqt_atoms(bad)


def test_dual_output_differences_caps_list_at_20_plus_summary():
    pdb_atoms = [PdbAtom(1, "CA", "ALA", "A", 1, "", 0.0, 0.0, 0.0, "C")] * 25
    pdbqt_atoms = [PdbqtAtom(1, "CB", "ALA", "A", 1, "", 0.0, 0.0, 0.0, 0.0, "C")] * 25
    diffs = dual_output_differences(pdb_atoms, pdbqt_atoms)
    assert len(diffs) == 21
    assert "5 more" in diffs[-1]


# --- Missing Meeko & import guards (run without Meeko) ---------------------------------------


def test_missing_meeko_raises_input_error_before_io(tmp_path, monkeypatch):
    monkeypatch.setitem(sys.modules, "meeko", None)
    doc = rx.sample_bundle_document()
    kw = dict(
        pdb_id=fx.PDB_ID,
        accession=fx.ACCESSION,
        assembly_id=fx.ASSEMBLY_ID,
        receptor_id=fx.RECEPTOR_ID,
        protocol=fx.residue_protocol(),
        rule_bytes=fx.rule_bytes(),
        component_classes=fx.component_classes(),
        control_comp_id=fx.CONTROL_COMP_ID,
        control_label_asym_id=fx.CONTROL_LABEL_ASYM_ID,
        component_candidate={},
        residue_candidate={},
        template_bytes=b"",
    )
    kw["protocol"]["preparation"]["receptor"]["receptor_template_rule"] = {
        "rule_id": doc["rule_id"],
        "rule_version": doc["rule_version"],
        "content_sha256": "0" * 64,
    }
    with pytest.raises(InputError) as caught:
        prepare_receptor(tmp_path / "nonexistent", **kw)
    assert "dock" in caught.value.message
    json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")


def test_fresh_process_root_and_module_imports_do_not_load_meeko_or_rdkit():
    script = (
        "import sys\n"
        "import rnp.docking as d\n"
        "assert hasattr(d, 'prepare_receptor') and hasattr(d, 'replay_receptor_preparation')\n"
        "assert 'meeko' not in sys.modules and 'rdkit' not in sys.modules\n"
        "print('clean')\n"
    )
    completed = subprocess.run(
        [sys.executable, "-B", "-c", script],
        capture_output=True,
        text=True,
        timeout=60,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "clean"


# --- Meeko-backed hostile and independent contract guards -------------------------------------


@pytest.mark.usefixtures("require_meeko")
class TestMeekoAdversarialGuards:
    def test_oversized_and_4300_digit_numbers_in_template_bytes_block_cleanly(self, tmp_path):
        directory = rx.realistic_frozen_directory(tmp_path)
        bundle = rx.receptor_bundle_document()
        raw = rx.bundle_bytes(bundle).decode("ascii")
        assert '"auto_blunt":true' in raw
        for digits in ("9" * 400, "9" * 4500):
            mutated_text = raw.replace('"auto_blunt":true', f'"auto_blunt":{digits}', 1)
            mutated_bytes = mutated_text.encode("ascii")
            protocol = fx.residue_protocol()
            protocol, tbytes = rx.bind_template_protocol(protocol, bundle, mutated_bytes)
            inputs, _, _ = rx.recomputed_inputs(
                directory, protocol, fx.rule_bytes(), tbytes
            )
            result = prepare_receptor(directory, **inputs)
            assert result.status == "blocked"
            assert "preparation_failed" in result.record["reason_codes"]
            assert result.pdb is None and result.pdbqt is None
            assert result.record["outputs"] == {
                "receptor_pdbqt": None,
                "receptor_pdb": None,
            }
            validate_document(result.record, "dock_receptor_preparation", "test")
            assert receptor_decision_problems(result.record) == []

    @pytest.mark.parametrize(
        "kind", ["surrogate_nan", "surrogate_oversized", "tuple_key", "deep_nesting"]
    )
    def test_replay_hostile_candidate_extras_raise_utf8_safe_input_error(
        self, tmp_path, kind
    ):
        directory = rx.realistic_frozen_directory(tmp_path)
        kw = rx.default_inputs(directory)
        result = prepare_receptor(directory, **kw)
        cand = copy.deepcopy(result.record)
        if kind == "surrogate_nan":
            cand["\ud800"] = float("nan")
        elif kind == "surrogate_oversized":
            cand["\udfff"] = 10**400
        elif kind == "tuple_key":
            cand[(1, 2)] = 5  # type: ignore[index]
        else:
            deep: list = []
            node = deep
            for _ in range(2000):
                child: list = []
                node.append(child)
                node = child
            cand["extra"] = deep
        with pytest.raises(InputError) as caught:
            replay_receptor_preparation(directory, **kw, candidate=cand)
        json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")
        caught.value.render().encode("utf-8")

    def test_object_candidate_atom_correspondence_and_bytes_tamper_rejected(self, tmp_path):
        directory = rx.realistic_frozen_directory(tmp_path)
        kw = rx.default_inputs(directory)
        result = prepare_receptor(directory, **kw)
        altered_corr = [dict(row) for row in result.atom_correspondence]
        target = next(row for row in altered_corr if row["role"] == "template_added_hydrogen")
        target["role"] = "source_atom"
        target["source_atom_name"] = "FAKE"
        bad_corr = dataclasses.replace(
            result, atom_correspondence=tuple(altered_corr)
        )
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kw, candidate=bad_corr)
        flipped_pdb = bytearray(result.pdb)
        flipped_pdb[30] = (flipped_pdb[30] + 1) % 10 + 48
        bad_bytes = dataclasses.replace(result, pdb=bytes(flipped_pdb))
        with pytest.raises(InputError) as caught:
            replay_receptor_preparation(directory, **kw, candidate=bad_bytes)
        assert any("pdb" in detail for detail in caught.value.details)

    def test_blocked_candidate_object_with_stray_bytes_rejected(self, tmp_path):
        directory = rx.realistic_frozen_directory(tmp_path)
        kw = rx.default_inputs(directory)
        kw["template_bytes"] = b"bad"
        blocked = prepare_receptor(directory, **kw)
        assert blocked.status == "blocked" and blocked.pdb is None
        fake = ReceptorPreparation(
            record=copy.deepcopy(blocked.record),
            pdbqt=blocked.pdbqt,
            pdb=b"stray",
            problems=blocked.problems,
            atom_correspondence=(),
        )
        with pytest.raises(InputError):
            replay_receptor_preparation(directory, **kw, candidate=fake)

    def test_boundary_non_path_directory_and_surrogate_accession(self, tmp_path):
        directory = rx.realistic_frozen_directory(tmp_path)
        kw = rx.default_inputs(directory)
        for bad_dir in (None, 123, "\ud800"):
            with pytest.raises(InputError) as caught:
                prepare_receptor(bad_dir, **kw)
            json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")
        with pytest.raises(InputError) as caught_acc:
            prepare_receptor(directory, **{**kw, "accession": "\ud800"})
        json.dumps(as_json_error(caught_acc.value), ensure_ascii=False).encode("utf-8")

    def test_independent_source_heavy_multiset_and_coordinate_oracle(self, tmp_path):
        from rnp.receptors.mmcif import read_mmcf

        directory = rx.realistic_frozen_directory(tmp_path)
        kw = rx.default_inputs(directory)
        result = prepare_receptor(directory, **kw)
        assert result.status == "prepared"

        # Independent ground truth from raw mmCIF bytes (no library internals).
        cif_path = next(directory.rglob(f"{fx.PDB_ID}.cif"))
        wanted = {
            "atom_site": (
                "label_atom_id", "type_symbol", "label_alt_id", "label_comp_id",
                "label_asym_id", "label_seq_id", "auth_seq_id", "cartn_x", "cartn_y", "cartn_z",
            )
        }
        block = read_mmcf(cif_path.read_text(encoding="utf-8"), wanted)
        alt_row = next(
            r
            for r in result.record["alternate_conformer_decisions"]
            if r["selection"] == "selected"
        )
        selected_alt = (
            alt_row["label_asym_id"],
            alt_row["entity_seq_id"],
            alt_row["selected_altloc"],
        )
        retained = {r["label_asym_id"] for r in result.record["retained_protein_chains"]}
        expected_source: Counter = Counter()
        source_coords = []
        for row in block.rows("atom_site"):
            alt = row["label_alt_id"]
            alt = "" if alt in (".", "?", "") else alt
            elem = row["type_symbol"].upper()
            if elem in ("H", "D"):
                continue
            if row["label_asym_id"] in retained:
                seq = int(row["label_seq_id"])
                if (row["label_asym_id"], seq) == (selected_alt[0], selected_alt[1]):
                    if alt not in ("", selected_alt[2]):
                        continue
                elif alt != "":
                    continue
                expected_source[(row["label_asym_id"], seq, row["label_atom_id"])] += 1
                source_coords.append(
                    (
                        row["label_atom_id"],
                        float(row["cartn_x"]),
                        float(row["cartn_y"]),
                        float(row["cartn_z"]),
                    )
                )
            else:
                # Only kept COF instance K/301/C1,O1 is retained by default fixture.
                if row["label_asym_id"] == "K" and row["auth_seq_id"] == "301":
                    assert alt == ""
                    expected_source[("K", None, row["label_atom_id"])] += 1
                    source_coords.append(
                        (
                        row["label_atom_id"],
                        float(row["cartn_x"]),
                        float(row["cartn_y"]),
                        float(row["cartn_z"]),
                    )
                    )

        got_source = Counter(
            (r["label_asym_id"], r["entity_seq_id"], r["source_atom_name"])
            for r in result.atom_correspondence
            if r["role"] == "source_atom"
        )
        assert got_source == expected_source
        # Every source atom is a non-hydrogen element; every added entry is hydrogen.
        for row in result.atom_correspondence:
            if row["role"] == "source_atom":
                assert row["element"].upper() not in ("H", "D")
            else:
                assert row["element"].upper() in ("H", "D") and row["source_atom_name"] is None

        # Match PDB source-atom coordinates back to exact mmCIF coordinates (independent of serial).
        pdb_atoms = parse_pdb_atoms(result.pdb.decode("ascii"))
        corr_by_serial = {r["serial"]: r for r in result.atom_correspondence}
        for atom in pdb_atoms:
            corr = corr_by_serial[atom.serial]
            if corr["role"] != "source_atom":
                continue
            candidates = [
                (x, y, z)
                for (name, x, y, z) in source_coords
                if name == corr["source_atom_name"]
                and abs(x - atom.x) <= 0.001
                and abs(y - atom.y) <= 0.001
                and abs(z - atom.z) <= 0.001
            ]
            assert len(candidates) == 1, (atom.serial, atom.atom_name)
