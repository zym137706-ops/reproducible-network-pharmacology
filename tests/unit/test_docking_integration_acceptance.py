"""Replay the M3.3.6 joint acceptance fixture in the locked WSL environment (literals only)."""

from __future__ import annotations

import copy
import hashlib
import json

import pytest

pytest.importorskip("meeko")

from dock_crosscheck_acceptance import EXPECTATIONS as CC_CELLS  # noqa: E402
from dock_integration_acceptance import (  # noqa: E402
    CELLS,
    OVERALL_SHA256,
    IntegrationCell,
    summary_dict,
)
from dock_ligand_support import (  # noqa: E402
    frozen_lactate,
    ligand_protocol,
    registered_source,
    registry_row,
)
from dock_pdbqt_samples import SAMPLES  # noqa: E402

from rnp.config import validate_document  # noqa: E402
from rnp.docking import (  # noqa: E402
    check_links,
    integrate_ligand_preparation,
    prepare_ligand,
    replay_ligand_integration,
    write_ligand_pdbqt,
)
from rnp.docking.protocol import protocol_id  # noqa: E402
from rnp.errors import InputError  # noqa: E402


def _canonical_sha(value) -> str:
    return hashlib.sha256(
        json.dumps(
            value,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        ).encode("utf-8")
    ).hexdigest()


def _protocol_of(cell: IntegrationCell) -> dict:
    protocol = ligand_protocol(**copy.deepcopy(cell.ligand_changes))
    protocol["preparation"]["meeko"].update(copy.deepcopy(cell.meeko_changes))
    return protocol


def _prepare_of(cell: IntegrationCell, protocol: dict):
    if cell.kind == "registered":
        return prepare_ligand(
            protocol,
            registered_source(cell.structure_id),
            embedding_seed=cell.embedding_seed,
            registry=[registry_row(cell.smiles, cell.structure_id)],
        )
    assert cell.kind == "frozen_control"
    frozen, source = frozen_lactate()
    return prepare_ligand(
        protocol,
        source,
        embedding_seed=cell.embedding_seed,
        frozen_structure=frozen,
    )


@pytest.mark.parametrize(
    "cell",
    CELLS,
    ids=lambda c: (
        f"{c.sample_label}-{'-'.join(c.meeko_changes['merge_these_atom_types']) or 'none'}"
    ),
)
def test_cell_replays_all_four_records_from_literal_inputs(cell: IntegrationCell):
    protocol = _protocol_of(cell)
    preparation = _prepare_of(cell, protocol)
    assert preparation.record["status"] == "prepared"
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    assert pdbqt.status == "written"
    integration = integrate_ligand_preparation(protocol, preparation, pdbqt)

    assert integration.status == cell.status
    assert integration.cross_check_status == cell.cross_check_status
    assert integration.rebuild_status == cell.rebuild_status
    assert tuple(integration.reason_codes) == cell.reason_codes
    assert integration.reason_codes == tuple(integration.ligand_record["reason_codes"])

    assert _canonical_sha(integration.ligand_record) == cell.ligand_sha256
    assert _canonical_sha(integration.mapping_record) == cell.mapping_sha256
    assert integration.rebuild_record is not None
    assert _canonical_sha(integration.rebuild_record) == cell.rebuild_sha256
    assert integration.cross_check_record is not None
    assert _canonical_sha(integration.cross_check_record) == cell.cross_check_sha256

    assert integration.ligand_record["outputs"]["ligand_pdbqt"]["sha256"] == cell.pdbqt_sha256
    assert integration.ligand_record["outputs"]["ligand_sdf"]["sha256"] == cell.sdf_sha256

    for schema_name, record in (
        ("dock_ligand_preparation", integration.ligand_record),
        ("dock_atom_mapping", integration.mapping_record),
        ("dock_pdbqt_rebuild", integration.rebuild_record),
        ("dock_cross_check", integration.cross_check_record),
    ):
        validate_document(record, schema_name, "acceptance replay record")

    # Full evidence replay confirms the exact records and rejects a one-field edit
    replayed = replay_ligand_integration(protocol, preparation, pdbqt, integration)
    assert replayed.mapping_record == integration.mapping_record
    bad = {
        "ligand_record": copy.deepcopy(integration.ligand_record),
        "mapping_record": copy.deepcopy(integration.mapping_record),
        "rebuild_record": copy.deepcopy(integration.rebuild_record),
        "cross_check_record": copy.deepcopy(integration.cross_check_record),
    }
    bad["ligand_record"]["protonation_basis"] = (
        str(bad["ligand_record"]["protonation_basis"]) + " edited"
    )
    with pytest.raises(InputError):
        replay_ligand_integration(protocol, preparation, pdbqt, bad)

    if cell.kind == "registered":
        check_links(protocol, integration.link_records())
        expected_cc = "not_evaluable" if cell.sample_label == "mg_ion_not_evaluable" else "passed"
        assert integration.cross_check_record["status"] == expected_cc


def test_overall_digest_matches_observed_literal_in_fixture_order():
    summaries = [summary_dict(cell) for cell in CELLS]
    assert _canonical_sha(summaries) == OVERALL_SHA256


def test_fixture_completeness_and_expected_passing_split():
    assert len(CELLS) == 29
    keys = {
        (c.sample_label, tuple(c.meeko_changes["merge_these_atom_types"])) for c in CELLS
    }
    assert len(keys) == 29
    passed = [c for c in CELLS if c.cross_check_status == "passed"]
    not_eval = [c for c in CELLS if c.cross_check_status == "not_evaluable"]
    assert len(passed) == 28
    assert len(not_eval) == 1
    assert not_eval[0].sample_label == "mg_ion_not_evaluable"
    assert not_eval[0].reason_codes == ("partial_charge_invalid",)
    assert not_eval[0].status == "blocked"
    assert all(c.rebuild_status == "rebuilt" for c in CELLS)


def test_fixture_inputs_agree_with_m332_and_m335_samples():
    by_label = {s.label: s for s in SAMPLES}
    cc_by_key = {(c.sample_label, c.merge): c for c in CC_CELLS}
    for cell in CELLS:
        if cell.sample_label == "mg_ion_not_evaluable":
            continue
        sample = by_label[cell.sample_label]
        assert cell.smiles == sample.smiles
        assert cell.structure_id == sample.structure_id
        assert cell.embedding_seed == sample.embedding_seed
        assert cell.ligand_changes == sample.ligand_changes
        meeko_without_merge = {
            k: v for k, v in cell.meeko_changes.items() if k != "merge_these_atom_types"
        }
        assert meeko_without_merge == sample.meeko_changes
        merge = tuple(cell.meeko_changes["merge_these_atom_types"])
        cc_cell = cc_by_key[(cell.sample_label, merge)]
        assert cell.pdbqt_sha256 == cc_cell.ligand_pdbqt_sha256
        if merge == ("H",):
            assert cell.pdbqt_sha256 == sample.expected_sha256
        protocol = _protocol_of(cell)
        assert protocol_id(protocol)


def test_repeated_integration_is_deterministic_and_link_records_are_copies():
    cell = next(c for c in CELLS if c.sample_label == "control lactate")
    protocol = _protocol_of(cell)
    preparation = _prepare_of(cell, protocol)
    pdbqt = write_ligand_pdbqt(protocol, preparation)
    first = integrate_ligand_preparation(protocol, preparation, pdbqt)
    second = integrate_ligand_preparation(protocol, preparation, pdbqt)
    assert first == second
    assert protocol_id(protocol) == first.ligand_record["protocol_id"]
    copied = first.link_records()
    copied["dock_ligand_preparation"][0]["status"] = "mutated"
    assert first.ligand_record["status"] == "prepared"
