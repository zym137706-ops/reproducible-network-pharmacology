"""Dependency-free hardening tests for M3.4.6 receptor atom mapping.

These tests run without Meeko or RDKit so the public constant, canonical snapshot helper,
read-only mapping support and import isolation are exercised on Windows and in the formal
WSL environment.  All example data is synthetic.
"""

from __future__ import annotations

import hashlib
import json
import subprocess
import sys
from pathlib import Path
from types import MappingProxyType

import pytest

from rnp.config import load_schema
from rnp.docking import receptor_mapping
from rnp.docking._receptor_io import PdbAtom
from rnp.docking.receptor_mapping import (
    RECEPTOR_MAPPING_REASON_CODES,
    ReceptorAtomMapping,
    mapping_snapshot_sha256,
)

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize("reverse", [False, True])
def test_ambiguous_coordinates_do_not_get_resolved_by_source_name_or_order(reverse):
    source = receptor_mapping._SourceAtom("A:1", 1, "1", "CA", (1.0, 0.0, 0.0), "", "C")
    rows = [
        (0, PdbAtom(1, "CA", "ALA", "A", 1, "", 1.0, 0.0, 0.0, "C")),
        (1, PdbAtom(2, "CB", "ALA", "A", 1, "", 1.001, 0.0, 0.0, "C")),
    ]
    if reverse:
        rows.reverse()
    assigned, failures, leftovers = receptor_mapping._match_heavy_rows(
        [source], rows, tolerance=0.001
    )
    assert not assigned
    assert len(failures) == 1 and "ambiguous" in failures[0]
    assert leftovers == rows


def _snapshot_example() -> dict[str, object]:
    return {
        "chain_map": [
            {
                "label_asym_id": "A",
                "auth_asym_id": "A",
                "entity_id": "1",
                "output_chain": "A",
            }
        ],
        "mappings": [
            {
                "atom_name": "Caf\u00e9",
                "pdb_serial": 1,
            }
        ],
        "source_to_pdb": {"1": 1},
        "source_to_pdbqt": {"1": 1},
        "pdb_to_source": [1],
        "pdbqt_to_source": [1],
        "pdb_to_pdbqt": [1],
        "hydrogen_accounting": {"merged_hydrogens": []},
    }


def test_reason_codes_constant_matches_schema_enum_in_exact_order():
    schema = load_schema("dock_receptor_atom_mapping")
    assert RECEPTOR_MAPPING_REASON_CODES == tuple(
        schema["$defs"]["reason_code"]["enum"]
    )
    assert receptor_mapping.RECEPTOR_MAPPING_REASON_CODES == (
        "altloc_mismatch",
        "atom_count_mismatch",
        "chain_map_not_bijective",
        "excluded_source_atom_present",
        "hydrogen_owner_unresolved",
        "index_not_closed",
        "output_bytes_unreadable",
        "residue_identity_mismatch",
        "source_heavy_atom_unmapped",
        "template_identity_mismatch",
        "mapping_failed",
    )


def test_module_imports_when_optional_dock_packages_are_blocked():
    script = """
import sys

for name in ("meeko", "rdkit", "scipy", "gemmi", "tqdm"):
    sys.modules[name] = None

import rnp.docking.receptor_mapping as mapping

assert mapping.RECEPTOR_MAPPING_REASON_CODES[-1] == "mapping_failed"
assert mapping.ReceptorAtomMapping({"status": "blocked"}, ("synthetic",)).status == "blocked"
print("imported")
"""
    completed = subprocess.run(
        [sys.executable, "-c", script],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == "imported"


def test_mapping_snapshot_sha256_uses_canonical_utf8_json_and_selects_exact_fields():
    snapshot = _snapshot_example()
    expected_raw = json.dumps(
        snapshot,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")
    expected = hashlib.sha256(expected_raw).hexdigest()
    assert mapping_snapshot_sha256(snapshot) == expected

    full_record = {
        "status": "mapped",
        "reason_codes": [],
        **dict(reversed(list(snapshot.items()))),
    }
    assert mapping_snapshot_sha256(MappingProxyType(full_record)) == expected
    nested_proxy = MappingProxyType(
        {
            key: MappingProxyType(value) if isinstance(value, dict) else value
            for key, value in snapshot.items()
        }
    )
    assert mapping_snapshot_sha256(nested_proxy) == expected


def test_mapping_snapshot_sha256_rejects_missing_fields_and_non_mappings():
    snapshot = _snapshot_example()
    del snapshot["pdb_to_pdbqt"]
    with pytest.raises(ValueError, match="pdb_to_pdbqt"):
        mapping_snapshot_sha256(snapshot)
    with pytest.raises(TypeError, match="mapping"):
        mapping_snapshot_sha256([])  # type: ignore[arg-type]


def test_receptor_atom_mapping_status_property_reads_record():
    mapped = ReceptorAtomMapping(record={"status": "mapped"}, problems=())
    blocked = ReceptorAtomMapping(
        record={"status": "blocked"}, problems=("synthetic problem",)
    )
    assert mapped.status == "mapped"
    assert blocked.status == "blocked"
