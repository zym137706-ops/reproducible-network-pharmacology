"""Source-coordinate tolerance contract for receptor dual-output preparation.

Pure helpers and pre-I/O protocol validation run without Meeko.  Meeko-backed cases use
the synthetic offline fixture and skip where the optional ``dock`` extra is unavailable.
"""

from __future__ import annotations

import math
import sys
from decimal import localcontext
from pathlib import Path
from typing import Any

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.docking import prepare_receptor
from rnp.docking import receptor_outputs as outputs
from rnp.errors import InputError


def test_finite_positive_number_accepts_numbers_only() -> None:
    assert outputs._finite_positive_number(0.0025) == 0.0025
    assert outputs._finite_positive_number(1) == 1.0
    assert outputs._finite_positive_number(1e-3) == 1e-3


@pytest.mark.parametrize(
    "value",
    [True, False, 0, -1, float("nan"), float("inf"), "0.0025", None],
)
def test_finite_positive_number_rejects_invalid_values(value: Any) -> None:
    assert outputs._finite_positive_number(value) is None


def test_euclidean_deviation_is_symmetric() -> None:
    deviation = outputs._euclidean_deviation((0, 0, 0), (0.1, 0.2, 0.2))
    assert math.isclose(deviation, 0.3, rel_tol=0.0, abs_tol=1e-12)
    assert deviation == outputs._euclidean_deviation((0.1, 0.2, 0.2), (0, 0, 0))


@pytest.mark.parametrize("x", [1.186, 1.188])
def test_deviation_preserves_decimal_steps_under_low_caller_precision(x: float) -> None:
    with localcontext() as context:
        context.prec = 2
        a = (1.187, -6.789, 0.0)
        assert outputs._euclidean_deviation(a, (x, -6.789, 0.0)) == 0.001
        assert outputs._euclidean_deviation(a, (1.184, -6.785, 0.0)) == 0.005
        assert outputs._euclidean_deviation(a, (1.1871, -6.789, 0.0)) == 0.0001


def _invalid_protocol_inputs(protocol: dict[str, Any]) -> dict[str, Any]:
    document = rx.sample_bundle_document()
    protocol["preparation"]["receptor"]["receptor_template_rule"] = {
        "rule_id": document["rule_id"],
        "rule_version": document["rule_version"],
        "content_sha256": "0" * 64,
    }
    return {
        "pdb_id": fx.PDB_ID,
        "accession": fx.ACCESSION,
        "assembly_id": fx.ASSEMBLY_ID,
        "receptor_id": fx.RECEPTOR_ID,
        "protocol": protocol,
        "rule_bytes": fx.rule_bytes(),
        "component_classes": fx.component_classes(),
        "control_comp_id": fx.CONTROL_COMP_ID,
        "control_label_asym_id": fx.CONTROL_LABEL_ASYM_ID,
        "component_candidate": {},
        "residue_candidate": {},
        "template_bytes": b"",
    }


@pytest.mark.parametrize("value", [float("nan"), True])
def test_invalid_source_tolerance_fails_before_meeko(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    value: Any,
) -> None:
    protocol = fx.residue_protocol()
    protocol["tolerances"]["prepared_coordinate_angstrom"] = value
    with monkeypatch.context() as patched:
        patched.setitem(sys.modules, "meeko", None)
        with pytest.raises(InputError) as caught:
            prepare_receptor(tmp_path / "missing", **_invalid_protocol_inputs(protocol))
    text = "\n".join([caught.value.message, *caught.value.details])
    assert "tolerances.prepared_coordinate_angstrom" in text
    assert "Meeko" not in text


def _protocol_inputs(
    directory: Path,
    tolerance: float,
) -> dict[str, Any]:
    """Bind a fresh protocol and replay candidates after changing its tolerance."""
    protocol = fx.residue_protocol()
    protocol["tolerances"]["prepared_coordinate_angstrom"] = tolerance
    protocol, template_bytes = support_bound_protocol(protocol)
    inputs, _, _ = rx.recomputed_inputs(
        directory, protocol, fx.rule_bytes(), template_bytes
    )
    return inputs


def support_bound_protocol(
    protocol: dict[str, Any],
) -> tuple[dict[str, Any], bytes]:
    document = rx.receptor_bundle_document()
    return rx.bind_template_protocol(
        protocol, document, rx.bundle_bytes(document)
    )


@pytest.fixture(scope="module")
def require_meeko():
    return pytest.importorskip(
        "meeko", reason="Meeko is not installed (optional extra 'dock')"
    )


@pytest.fixture(scope="module")
def directory(require_meeko, tmp_path_factory: pytest.TempPathFactory) -> Path:
    return rx.realistic_frozen_directory(tmp_path_factory.mktemp("tolerance"))


@pytest.mark.usefixtures("require_meeko")
class TestMeekoSourceTolerance:
    def test_valid_preparation_uses_the_protocol_tolerance(self, directory: Path) -> None:
        result = prepare_receptor(directory, **rx.default_inputs(directory))
        assert result.status == "prepared", result.problems
        assert result.record["reason_codes"] == []

    def test_default_tolerates_synthetic_rounding(self, directory: Path) -> None:
        result = prepare_receptor(
            directory, **_protocol_inputs(directory, 0.0025)
        )
        assert result.status == "prepared", result.problems

    def test_too_small_tolerance_blocks_preparation(
        self,
        directory: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        # The standard fixture's measured source/output deviation is zero.  Add a
        # deterministic 0.0005 A source-only drift so a positive tolerance can be
        # tested below it without changing the fixture's three-decimal geometry.
        original = outputs._collect_input_plan

        def drifted_plan(**kwargs):
            plan = original(**kwargs)
            atoms = plan.input_units["A:1"]["written_atoms"]
            name, x, y, z, element = atoms[0]
            atoms[0] = (name, x + 0.0005, y, z, element)
            return plan

        monkeypatch.setattr(outputs, "_collect_input_plan", drifted_plan)
        result = prepare_receptor(directory, **_protocol_inputs(directory, 1e-6))
        assert result.status == "blocked"
        assert result.record["reason_codes"] == ["preparation_failed"]
        assert result.record["outputs"] == {
            "receptor_pdb": None,
            "receptor_pdbqt": None,
        }
        assert result.pdb is result.pdbqt is None
        assert result.atom_correspondence == ()
        assert any(
            "source coordinate mismatch (Euclidean)" in problem
            and "tolerances.prepared_coordinate_angstrom" in problem
            for problem in result.problems
        )

    def test_deviation_equal_to_tolerance_passes(
        self,
        directory: Path,
        monkeypatch: pytest.MonkeyPatch,
    ) -> None:
        monkeypatch.setattr(outputs, "_euclidean_deviation", lambda a, b: 0.0025)
        result = prepare_receptor(
            directory, **_protocol_inputs(directory, 0.0025)
        )
        assert result.status == "prepared", result.problems
