"""G10-admission entry tests for M3.4.4 residue decisions."""

from __future__ import annotations

from unittest.mock import Mock

import dock_residue_support as fx
import pytest

from rnp.docking.admission import G10Admission
from rnp.docking.residues import (
    ResidueDecisions,
    decide_admitted_residues,
    decide_residues,
)
from rnp.errors import InputError

PAIR_ID = "PAIR-0123456789ab"


def admitted_kwargs(inputs: dict) -> dict:
    return {
        "pair_id": PAIR_ID,
        "receptor_id": fx.RECEPTOR_ID,
        "protocol": inputs["protocol"],
        "rule_bytes": inputs["rule_bytes"],
        "component_classes": inputs["component_classes"],
        "component_candidate": inputs["component_candidate"],
    }


@pytest.mark.parametrize(
    "admission",
    [object(), {"status": "complete"}, None],
    ids=["object", "dict", "none"],
)
def test_decide_admitted_residues_rejects_non_admission(tmp_path, admission):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    with pytest.raises(InputError) as caught:
        decide_admitted_residues(
            directory,
            admission,
            **admitted_kwargs(inputs),
        )
    rendered = caught.value.render()
    rendered.encode("utf-8")
    assert "G10Admission" in rendered


def test_decide_admitted_residues_uses_the_require_included_entry(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    admission = Mock(spec=G10Admission)
    assert isinstance(admission, G10Admission)
    admission.require_included.return_value = {
        "pdb_id": fx.PDB_ID,
        "target_uniprot": fx.ACCESSION,
        "assembly_id": fx.ASSEMBLY_ID,
        "receptor_id": fx.RECEPTOR_ID,
        "control_comp_id": fx.CONTROL_COMP_ID,
        "control_label_asym_id": fx.CONTROL_LABEL_ASYM_ID,
    }
    kwargs = admitted_kwargs(inputs)
    result = decide_admitted_residues(directory, admission, **kwargs)
    admission.require_included.assert_called_once_with(PAIR_ID, fx.RECEPTOR_ID)
    expected = decide_residues(directory, **inputs)
    assert isinstance(result, ResidueDecisions)
    assert result.status == "decided"
    assert result.problems == expected.problems == ()
    assert fx.canonical_json_bytes(result.record) == fx.canonical_json_bytes(
        expected.record
    )


def test_decide_admitted_residues_propagates_not_included_input_error(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    inputs = fx.default_inputs(directory)
    admission = Mock(spec=G10Admission)
    assert isinstance(admission, G10Admission)
    admission.require_included.side_effect = InputError("synthetic pair not admitted")
    kwargs = admitted_kwargs(inputs)
    with pytest.raises(InputError, match="synthetic pair not admitted"):
        decide_admitted_residues(directory, admission, **kwargs)
    admission.require_included.assert_called_once_with(PAIR_ID, fx.RECEPTOR_ID)
