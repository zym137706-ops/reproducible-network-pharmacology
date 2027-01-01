"""Pure M3.5 checks run without optional toolchains."""

import pytest

from rnp.config import validate_document
from rnp.docking.search_box import _fit, _geometry
from rnp.errors import ConfigError, InputError


@pytest.mark.parametrize(
    "field",
    [
        "control_inventory",
        "assembly_id",
        "receptor_sha256",
        "ligands_sha256",
        "box_sha256",
        "status",
        "reason_codes",
    ],
)
def test_evidence_schema(field):
    record = dict(
        schema_version="1.0",
        protocol_id="PROT-" + "0" * 64,
        receptor_id="REC-" + "0" * 12,
        assembly_id="1",
        control_inventory=None,
        pocket_id="synthetic",
        box_sha256="1" * 64,
        receptor_sha256="2" * 64,
        ligands_sha256="3" * 64,
        status="prepared",
        reason_codes=[],
    )
    validate_document(record, "dock_box_evidence", "box")
    with pytest.raises(ConfigError):
        validate_document(dict(record, status="blocked"), "dock_box_evidence", "box")
    record.update(status="blocked", reason_codes=["ligand_exceeds_box"])
    validate_document(record, "dock_box_evidence", "box")
    del record[field]
    with pytest.raises(ConfigError):
        validate_document(record, "dock_box_evidence", "box")


def test_decimal_and_per_face_clearance():
    atoms = [dict(x_angstrom=x, y_angstrom=0, z_angstrom=-2) for x in (0.1, 0.3)]
    center, size = _geometry(atoms, 6)
    assert center == dict(x=0.2, y=0, z=-2)
    assert size == dict(x=12.2, y=12, z=12)
    check = _fit(
        dict(ligand_source={}, ligand_state_id="id", conformer_id="c"),
        size,
        dict(x=8.2, y=8.001, z=7.999),
        2,
    )
    assert check["remaining_clearance_angstrom"] == dict(x=0, y=-0.0005, z=0.0005)
    assert check["exceeding_axes"] == ["y"]


@pytest.mark.parametrize("value", [True, float("nan"), float("inf"), "1", None])
def test_invalid_geometry(value):
    with pytest.raises(InputError):
        _geometry([dict(x_angstrom=value, y_angstrom=1, z_angstrom=1)], 6)
