"""Dependency-free guards for the M3.4.6 receptor cross-check module.

These tests also run on Windows without Meeko or RDKit.
"""

from __future__ import annotations

import importlib.metadata
import math
import os
import subprocess
import sys
from pathlib import Path
from types import ModuleType

import dock_residue_support as fx
import pytest
from test_dock_receptor_mapping_schemas import mapping_sample_document

from rnp.config import load_schema
from rnp.docking import build_receptor_mapping, mapping_snapshot_sha256
from rnp.docking import receptor_crosscheck as rc
from rnp.errors import InputError

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize(
    "field",
    [
        "pdb_row_index", "pdbqt_row_index", "pdb_serial", "pdbqt_serial",
        "owner_source_row_index", "owner_pdb_serial", "owner_pdbqt_serial",
    ],
)
def test_integer_valued_floats_in_hydrogen_indices_are_rejected(field):
    record = mapping_sample_document()
    row = record["mappings"][2]
    row[field] = float(row[field])
    record["mapping_sha256"] = mapping_snapshot_sha256(record)
    with pytest.raises(InputError, match=field):
        rc._validated_mapping(record)


def test_wrong_installed_meeko_version_precedes_frozen_input_io(tmp_path, monkeypatch):
    record = mapping_sample_document()
    protocol = fx.residue_protocol()
    protocol["preparation"]["receptor"]["receptor_template_rule"] = record[
        "receptor_template_rule"
    ]
    monkeypatch.setitem(sys.modules, "meeko", ModuleType("meeko"))
    monkeypatch.setattr(importlib.metadata, "version", lambda name: "0.8.0")
    kwargs = dict(
        pdb_id=fx.PDB_ID, accession=fx.ACCESSION, assembly_id=fx.ASSEMBLY_ID,
        receptor_id=fx.RECEPTOR_ID, protocol=protocol, rule_bytes=fx.rule_bytes(),
        component_classes=fx.component_classes(), control_comp_id=fx.CONTROL_COMP_ID,
        control_label_asym_id=fx.CONTROL_LABEL_ASYM_ID, component_candidate={},
        residue_candidate={}, template_bytes=b"", pdb_bytes=b"PDB", pdbqt_bytes=b"PDBQT",
    )
    for fn, extra in (
        (build_receptor_mapping, {}),
        (rc.cross_check_receptor_outputs, {"mapping": record}),
    ):
        with pytest.raises(InputError, match="Meeko version") as error:
            fn(tmp_path / "missing", **kwargs, **extra)
        assert "tool_versions.meeko.version" in error.value.details[0]


def test_reason_codes_equal_schema_enum_order():
    schema = load_schema("dock_receptor_cross_check")
    assert rc.RECEPTOR_CROSS_CHECK_REASON_CODES == tuple(
        schema["$defs"]["reason_code"]["enum"]
    )


def test_check_names_equal_schema_required_order():
    schema = load_schema("dock_receptor_cross_check")
    assert rc.CROSS_CHECK_NAMES == tuple(schema["properties"]["checks"]["required"])


def test_result_status_reads_record_status():
    result = rc.ReceptorCrossCheck(
        record={"status": "not_evaluable"},
        problems=("finding",),
    )
    assert result.status == "not_evaluable"
    assert result.problems == ("finding",)


def test_blocked_mapping_reason_codes_filter_translate_and_order():
    assert rc._blocked_mapping_reason_codes(
        {
            "reason_codes": [
                "index_not_closed",
                "mapping_only_future_code",
                "altloc_mismatch",
            ]
        }
    ) == ["altloc_mismatch", "index_not_closed", "mapping_failed"]
    assert rc._blocked_mapping_reason_codes({"reason_codes": []}) == [
        "mapping_failed"
    ]


def test_euclidean_distance_accepts_finite_triples():
    assert rc._euclidean_distance((0, 0, 0), (3, 4, 0)) == 5.0
    assert rc._euclidean_distance((1.0, 2.0, 3.0), (1.0, 2.0, 3.0)) == 0.0


@pytest.mark.parametrize(
    "left,right",
    [
        ((math.nan, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ((math.inf, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ((0.0, -math.inf, 0.0), (0.0, 0.0, 0.0)),
        ((True, 0.0, 0.0), (0.0, 0.0, 0.0)),
        ((0.0, 0.0, False), (0.0, 0.0, 0.0)),
        ((0.0, 0.0), (0.0, 0.0, 0.0)),
        ((0.0, 0.0, "0"), (0.0, 0.0, 0.0)),
    ],
    ids=[
        "nan",
        "inf",
        "negative-inf",
        "bool-first",
        "bool-second",
        "short-triple",
        "string-coordinate",
    ],
)
def test_euclidean_distance_rejects_nonfinite_or_bool(left, right):
    with pytest.raises(ValueError):
        rc._euclidean_distance(left, right)


def test_module_import_blocks_optional_dependencies_in_subprocess():
    script = """
import builtins
import sys

blocked = {"meeko", "rdkit", "scipy", "gemmi"}
for module_name in blocked:
    sys.modules[module_name] = None
real_import = builtins.__import__

def guarded_import(name, *args, **kwargs):
    if name.split(".")[0] in blocked:
        raise ImportError(f"blocked optional dependency: {name}")
    return real_import(name, *args, **kwargs)

builtins.__import__ = guarded_import
from rnp.docking import receptor_crosscheck

assert len(receptor_crosscheck.CROSS_CHECK_NAMES) == 8
print("IMPORT_GUARD_OK")
"""
    env = dict(os.environ)
    source_path = str(ROOT / "src")
    env["PYTHONPATH"] = (
        source_path
        if not env.get("PYTHONPATH")
        else source_path + os.pathsep + env["PYTHONPATH"]
    )
    result = subprocess.run(
        [sys.executable, "-c", script],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    assert result.returncode == 0, result.stderr or result.stdout
    assert result.stdout.strip().endswith("IMPORT_GUARD_OK")
