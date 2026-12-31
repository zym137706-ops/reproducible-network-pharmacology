"""End-to-end decimal coordinate limits on the unchanged synthetic receptor."""

from __future__ import annotations

import math

import dock_receptor_crosscheck_support as cx
import dock_receptor_outputs_support as rx
import pytest

from rnp.docking import (
    build_receptor_mapping,
    cross_check_receptor_outputs,
    prepare_receptor,
)

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")


@pytest.fixture(scope="module")
def baseline(tmp_path_factory):
    directory = rx.realistic_frozen_directory(tmp_path_factory.mktemp("boundaries"))
    original = rx.default_inputs(directory)
    protocol = original["protocol"]
    protocol["tolerances"]["prepared_coordinate_angstrom"] = 0.001
    protocol["tolerances"]["receptor_output_coordinate_angstrom"] = math.nextafter(0.001, 0)
    inputs, component, residue = rx.recomputed_inputs(
        directory, protocol, original["rule_bytes"], original["template_bytes"]
    )
    assert component.status == residue.status == "decided"
    prepared = prepare_receptor(directory, **inputs)
    assert prepared.status == "prepared", prepared.problems
    return directory, inputs, prepared


def _shift(raw, delta):
    # 1.187 -> 1.186 and 1.188 used to fall on opposite sides of the same limit.
    assert float(raw[30:38]) == 1.187
    return cx.shift_x(raw, chain="A", resnum=1, resname="ALA", atom_name="C", delta=delta)


def _check(baseline, pdb_delta, pdbqt_delta):
    directory, inputs, prepared = baseline
    kwargs = dict(
        inputs,
        pdb_bytes=_shift(prepared.pdb, pdb_delta),
        pdbqt_bytes=_shift(prepared.pdbqt, pdbqt_delta),
    )
    mapping = build_receptor_mapping(directory, **kwargs)
    result = cross_check_receptor_outputs(directory, mapping=mapping.record, **kwargs)
    return mapping, result


@pytest.mark.parametrize("delta", [-0.002, -0.001, 0.001, 0.002])
def test_both_outputs_at_or_beyond_source_limit(baseline, delta):
    mapping, result = _check(baseline, delta, delta)
    coordinates = result.record["coordinates"]
    assert coordinates["declared_source_tolerance_angstrom"] == 0.001
    assert coordinates["max_source_to_pdb_angstrom"] == abs(delta)
    assert coordinates["max_source_to_pdbqt_angstrom"] == abs(delta)
    if abs(delta) == 0.001:
        assert mapping.status == "mapped", mapping.problems
        assert result.status == "passed", result.problems
    else:
        assert mapping.status == "blocked"
        assert result.status == "failed"
        assert set(coordinates["reason_codes"]) == {
            "coordinate_mismatch_source_to_pdb", "coordinate_mismatch_source_to_pdbqt",
        }


@pytest.mark.parametrize("delta", [-0.001, 0.001])
@pytest.mark.parametrize("side", ["pdb", "pdbqt"])
def test_one_tick_exceeds_even_largest_allowed_output_limit(baseline, delta, side):
    mapping, result = _check(
        baseline, delta if side == "pdb" else 0, delta if side == "pdbqt" else 0
    )
    assert mapping.status == "mapped", mapping.problems
    assert result.status == "failed"
    coordinates = result.record["coordinates"]
    assert coordinates["reason_codes"] == ["coordinate_mismatch_pdb_to_pdbqt"]
    assert coordinates["max_pdb_to_pdbqt_angstrom"] == 0.001
    assert coordinates["declared_output_tolerance_angstrom"] == math.nextafter(0.001, 0)
    evidence = result.record["checks"]["coordinate_comparison"]["evidence"]
    assert evidence["max_pdb_to_pdbqt_angstrom"] == 0.001
