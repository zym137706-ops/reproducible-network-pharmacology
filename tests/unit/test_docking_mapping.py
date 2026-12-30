"""M3.3.3 SDF-to-PDBQT atom mapping: protocol-bound rows, indexes and the record seam.

Everything here is a synthetic engineering fixture (the seven replayable M3.3.2 samples and
toy registered structures), not a G11 scientific decision, and no test claims that a mapped
ligand binds, is active or was validated. The module-level importorskip keeps the whole file
out of environments without the optional ``dock`` extra (the Windows development
environment); the locked dock environment (official target, WSL) runs it.

Two environment facts are pinned as tests because they bound the reachable mapping origins:
the toolkit SMILES parse (``chem.molecule_from_smiles``) strips plain bracket ``[H]`` atoms,
so a registered structure's source graph carries source hydrogens only when RDKit keeps them
(isotopes), and Meeko's REMARK validation blocks isotopic ligands before a PDBQT is written.
Registered ``equivalent_hydrogen`` rows are therefore exercised through the frozen control
(here the synthetic lactate component, whose methyl H1/H2/H3 form one equivalence class).

Decision under test (documented in ``rnp.docking.mapping``): whenever the unique positional
correspondence holds -- registered SDF order equals the hydrogenated source-graph order,
control SDF order equals the component-table order -- an ``equivalent_hydrogen`` row carries
BOTH its own ``source_atom_index``/``source_atom_id`` and the whole class in
``equivalent_source_atom_ids``.
"""

from __future__ import annotations

import copy

import pytest
from dock_ligand_support import (
    LACTATE_ATOMS,
    ligand_protocol,
    registered_source,
    registry_row,
)
from dock_pdbqt_samples import FROZEN_CONTROL, REGISTERED, SAMPLES, sample_protocol

from rnp.config import validate_document
from rnp.docking import build_atom_mapping
from rnp.docking import pdbqt as docking_pdbqt
from rnp.docking._atom_counts import atom_count_problems
from rnp.docking.ligand import LigandPreparation, prepare_ligand
from rnp.docking.pdbqt import (
    PREPARATION_FIELDS,
    WRITER_CONSTANTS,
    LigandPdbqt,
    SetupFacts,
    read_setup_facts,
    write_ligand_pdbqt,
)
from rnp.errors import InputError
from rnp.structures import chem

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

CONTROL_SAMPLES = [sample for sample in SAMPLES if sample.kind == FROZEN_CONTROL]

CONTROL_SOURCE_ATOMS = tuple(
    (atom_id, symbol) for atom_id, symbol, _, _, _, _ in LACTATE_ATOMS
)
MERGE_SETTINGS = (["H"], ["H", "HD"], [], ["HD"])


def text_of(error: BaseException) -> str:
    return "\n".join(
        [getattr(error, "message", str(error)), *getattr(error, "details", [])]
    )


def mapping_location(record: dict) -> str:
    """The record location the link check uses for atom mapping problems."""
    source = record["ligand_source"]
    if source["kind"] == "registered_structure":
        identity = source["structure_id"]
    else:
        identity = (
            f"frozen_control:{source['pdb_id']}:{source['control_comp_id']}:"
            f"{source['control_label_asym_id']}"
        )
    return f"atom_mapping[{identity}|{record['ligand_state_id']}|{record['conformer_id']}]"


#: A hand-checked, schema-valid prepared mapping record (synthetic methanol-like ligand).
#: index_map pairs follow the Meeko REMARK order (input 1-based, PDBQT serial 1-based), and
#: the merged nonpolar row carries the non-hydrogen-prefix AD4 type "H", exactly as the
#: dock_atom_mapping.schema.json role conditions require. A consistent atom_count_problems
#: implementation accepts it; the seam tests skip while the in-flight checker does not.
SENTINEL_MAPPING_RECORD = {
    "schema_version": "1.0",
    "ligand_source": {"kind": "registered_structure", "structure_id": "STR0001"},
    "ligand_state_id": "LSTATE-000000000000",
    "conformer_id": "CONF-000000000000",
    "protocol_id": "PROT-" + "0" * 64,
    "status": "prepared",
    "files": {
        "ligand_sdf": {"path": "mappings/a.sdf", "sha256": "0" * 64},
        "ligand_pdbqt": {"path": "mappings/a.pdbqt", "sha256": "0" * 64},
    },
    "atom_counts": {
        "source_heavy_atoms": 2,
        "sdf_atoms": 6,
        "sdf_heavy_atoms": 2,
        "pdbqt_atoms": 3,
        "pdbqt_heavy_atoms": 2,
        "pdbqt_polar_hydrogens": 1,
        "pdbqt_nonpolar_hydrogens": 0,
        "merged_hydrogens": 3,
    },
    "pdbqt_remarks": {
        "smiles_present": True,
        "smiles_idx_present": True,
        "index_map_present": True,
        "h_parent_present": True,
        "smiles": "CO",
        "smiles_idx": [[1, 1], [2, 2]],
        "index_map": [[1, 1], [2, 2], [6, 3]],
        "h_parent": [[2, 3]],
    },
    "mappings": [
        {
            "source_atom_index": 0,
            "source_atom_id": "idx:0",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 0,
            "pdbqt_atom_index": 0,
            "element": "C",
            "role": "heavy",
            "mapping_origin": "source_heavy_atom",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "C",
        },
        {
            "source_atom_index": 1,
            "source_atom_id": "idx:1",
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 1,
            "pdbqt_atom_index": 1,
            "element": "O",
            "role": "heavy",
            "mapping_origin": "source_heavy_atom",
            "owner_sdf_atom_index": None,
            "ad4_atom_type": "OA",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 2,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 3,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 4,
            "pdbqt_atom_index": 0,
            "element": "H",
            "role": "merged_nonpolar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 0,
            "ad4_atom_type": "H",
        },
        {
            "source_atom_index": None,
            "source_atom_id": None,
            "equivalent_source_atom_ids": None,
            "sdf_atom_index": 5,
            "pdbqt_atom_index": 2,
            "element": "H",
            "role": "retained_polar_hydrogen",
            "mapping_origin": "added_hydrogen",
            "owner_sdf_atom_index": 1,
            "ad4_atom_type": "HD",
        },
    ],
    "sdf_to_pdbqt": [
        {"sdf_atom_index": 0, "pdbqt_atom_index": 0, "role": "heavy"},
        {"sdf_atom_index": 1, "pdbqt_atom_index": 1, "role": "heavy"},
        {"sdf_atom_index": 2, "pdbqt_atom_index": 0, "role": "merged_nonpolar_hydrogen"},
        {"sdf_atom_index": 3, "pdbqt_atom_index": 0, "role": "merged_nonpolar_hydrogen"},
        {"sdf_atom_index": 4, "pdbqt_atom_index": 0, "role": "merged_nonpolar_hydrogen"},
        {"sdf_atom_index": 5, "pdbqt_atom_index": 2, "role": "retained_polar_hydrogen"},
    ],
    "pdbqt_to_sdf": [
        {
            "pdbqt_atom_index": 0,
            "sdf_atom_index": 0,
            "role": "heavy",
            "merged_hydrogen_sdf_indices": [2, 3, 4],
        },
        {
            "pdbqt_atom_index": 1,
            "sdf_atom_index": 1,
            "role": "heavy",
            "merged_hydrogen_sdf_indices": [],
        },
        {
            "pdbqt_atom_index": 2,
            "sdf_atom_index": 5,
            "role": "retained_polar_hydrogen",
            "merged_hydrogen_sdf_indices": [],
        },
    ],
    "reconstruction": {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": 0.0,
        "declared_coordinate_tolerance_angstrom": 0.0025,
    },
    "reason_codes": [],
}





def prepared_for(sample, *, merge=None) -> tuple[dict, LigandPreparation]:
    """Prepare the sample's conformer under its protocol, optionally with another merge list."""
    protocol = sample_protocol(sample)
    if merge is not None:
        protocol["preparation"]["meeko"]["merge_these_atom_types"] = merge
    if sample.kind == REGISTERED:
        preparation = prepare_ligand(
            protocol,
            registered_source(sample.structure_id),
            embedding_seed=sample.embedding_seed,
            registry=[registry_row(sample.smiles, sample.structure_id)],
        )
    else:
        from dock_ligand_support import frozen_lactate

        frozen, source = frozen_lactate()
        preparation = prepare_ligand(
            protocol, source, embedding_seed=sample.embedding_seed, frozen_structure=frozen
        )
    assert preparation.record["status"] == "prepared", preparation.record["reason_codes"]
    return protocol, preparation


def written(protocol: dict, preparation: LigandPreparation) -> LigandPdbqt:
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "written", result.notes
    return result


def built(sample, *, merge=None, **kwargs):
    protocol, preparation = prepared_for(sample, merge=merge)
    if sample.kind == FROZEN_CONTROL:
        kwargs.setdefault("source_atoms", CONTROL_SOURCE_ATOMS)
    result = written(protocol, preparation)
    mapping = build_atom_mapping(protocol, preparation, result, **kwargs)
    return protocol, preparation, result, mapping


def all_true_reconstruction(protocol: dict) -> dict:
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    return {
        "heavy_atom_graph_match": True,
        "bond_orders_match": True,
        "aromaticity_match": True,
        "formal_charges_match": True,
        "partial_charges_valid": True,
        "stereo_match": True,
        "atom_counts_match": True,
        "max_coordinate_deviation_angstrom": 0.0,
        "declared_coordinate_tolerance_angstrom": tolerance,
    }


def tampered_pdbqt(result: LigandPdbqt, mutate) -> LigandPdbqt:
    """The same written result with mutated REMARK facts (synthetic test fixture)."""
    remarks = copy.deepcopy(result.remarks)
    mutate(remarks)
    return LigandPdbqt(
        status=result.status,
        pdbqt=result.pdbqt,
        sha256=result.sha256,
        remarks=remarks,
        atom_counts=result.atom_counts,
        torsdof=result.torsdof,
        atom_types=result.atom_types,
        meeko_settings=result.meeko_settings,
        meeko_version=result.meeko_version,
        reason_codes=result.reason_codes,
        notes=result.notes,
    )


def pdbqt_index_of(remarks: dict, input_index: int) -> int:
    return next(
        pair[1] for pair in remarks["index_map"] if pair[0] == input_index + 1
    ) - 1


# --- the seven samples x four merge settings -----------------------------------------------------
@pytest.mark.parametrize(
    "merge", MERGE_SETTINGS, ids=lambda merge: "merge=" + "+".join(merge or ["none"])
)
@pytest.mark.parametrize("sample", SAMPLES, ids=lambda sample: sample.label)
def test_sample_mapping_rows_indexes_and_record(sample, merge):
    protocol, preparation, result, mapping = built(sample, merge=merge)
    counts = result.atom_counts
    remarks = result.remarks
    rows = mapping.mapping

    assert mapping.record is None
    assert mapping.notes  # deterministic, non-empty provenance notes
    assert mapping.counts == {"source_heavy_atoms": counts["pdbqt_heavy_atoms"], **counts}

    assert len(rows) == counts["sdf_atoms"]
    assert [row["sdf_atom_index"] for row in rows] == list(range(counts["sdf_atoms"]))
    facts = read_setup_facts(protocol, preparation)
    evidence = chem.molecule_from_sdf(preparation.files["ligand_sdf"])
    control_ids = {position: pair[0] for position, pair in enumerate(CONTROL_SOURCE_ATOMS)}
    source_molecule = None
    if preparation.record["ligand_source"]["kind"] == "registered_structure":
        source_molecule = chem.molecule_from_smiles(
            preparation.record["source_structure"]["smiles"]
        )
    for index, row in enumerate(rows):
        atom = facts.atoms[index]
        assert row["element"] == evidence.GetAtomWithIdx(index).GetSymbol()
        assert row["ad4_atom_type"] == atom.ad4_atom_type
        if atom.is_hydrogen:
            polar = atom.ad4_atom_type.startswith(("HD", "HS"))
            prefix = "merged" if atom.is_merged else "retained"
            assert row["role"] == f"{prefix}_{'polar' if polar else 'nonpolar'}_hydrogen"
            assert row["element"] == "H"
            assert row["owner_sdf_atom_index"] == atom.parent_index
            if atom.is_merged:
                owner = rows[atom.parent_index]
                assert row["pdbqt_atom_index"] == owner["pdbqt_atom_index"]
            else:
                expected = pdbqt_index_of(remarks, index)
                assert row["pdbqt_atom_index"] == expected
                child = next(pair for pair in remarks["h_parent"] if pair[1] == expected + 1)
                assert child[0] == facts.smiles_order[atom.parent_index]
        else:
            assert row["role"] == "heavy"
            assert row["mapping_origin"] == "source_heavy_atom"
            assert row["element"] != "H"
            assert row["owner_sdf_atom_index"] is None
            assert row["equivalent_source_atom_ids"] is None
            assert row["pdbqt_atom_index"] == pdbqt_index_of(remarks, index)
            # heavy PDBQT index == SMILES IDX second column - 1 for its setup SMILES index
            smiles_index = facts.smiles_order[index]
            pairs = [pair for pair in remarks["smiles_idx"] if pair[0] == smiles_index]
            assert len(pairs) == 1 and pairs[0][1] == row["pdbqt_atom_index"] + 1
        if preparation.record["ligand_source"]["kind"] == "registered_structure":
            assert row["source_atom_id"] in (None, f"idx:{row['source_atom_index']}")
            if row["source_atom_index"] is not None:
                assert source_molecule.GetAtomWithIdx(row["source_atom_index"]).GetSymbol() == (
                    row["element"]
                )
        else:
            assert row["source_atom_id"] == control_ids.get(row["source_atom_index"])
            if row["source_atom_index"] is not None:
                assert (
                    CONTROL_SOURCE_ATOMS[row["source_atom_index"]][1].capitalize() == row["element"]
                )

    heavy = [row for row in rows if row["role"] == "heavy"]
    assert sorted(row["source_atom_index"] for row in heavy) == list(range(len(heavy)))
    retained_polar = [row for row in rows if row["role"] == "retained_polar_hydrogen"]
    retained_nonpolar = [row for row in rows if row["role"] == "retained_nonpolar_hydrogen"]
    merged = [row for row in rows if row["role"].startswith("merged_")]
    assert mapping.counts == {
        "source_heavy_atoms": len(heavy),
        "sdf_atoms": len(rows),
        "sdf_heavy_atoms": len(heavy),
        "pdbqt_atoms": len(
            {
                row["pdbqt_atom_index"]
                for row in rows
                if row["role"] in ("heavy", "retained_polar_hydrogen", "retained_nonpolar_hydrogen")
            }
        ),
        "pdbqt_heavy_atoms": len(heavy),
        "pdbqt_polar_hydrogens": len(retained_polar),
        "pdbqt_nonpolar_hydrogens": len(retained_nonpolar),
        "merged_hydrogens": len(merged),
    }
    assert sum(1 for row in rows if row["element"] == "H") == (
        preparation.record["explicit_hydrogen_count"]
    )

    assert list(mapping.forward) == [
        {
            "sdf_atom_index": row["sdf_atom_index"],
            "pdbqt_atom_index": row["pdbqt_atom_index"],
            "role": row["role"],
        }
        for row in rows
    ]
    reverse = list(mapping.reverse)
    assert [entry["pdbqt_atom_index"] for entry in reverse] == list(range(counts["pdbqt_atoms"]))
    merged_of: dict[int, list[int]] = {}
    for row in merged:
        merged_of.setdefault(row["pdbqt_atom_index"], []).append(row["sdf_atom_index"])
    covered: set[int] = set()
    for entry in reverse:
        primary = rows[entry["sdf_atom_index"]]
        assert primary["role"] == entry["role"]
        assert entry["role"] in ("heavy", "retained_polar_hydrogen", "retained_nonpolar_hydrogen")
        assert entry["merged_hydrogen_sdf_indices"] == sorted(
            merged_of.get(entry["pdbqt_atom_index"], [])
        )
        covered.add(entry["sdf_atom_index"])
        covered.update(entry["merged_hydrogen_sdf_indices"])
    assert covered == set(range(counts["sdf_atoms"]))


# The record seam asserts atom_count_problems == [] against the same checker. The
# hand-checked sentinel record above must be accepted by that checker: if it ever is not,
# these tests must fail loudly instead of being skipped (explicit failure over silent
# recovery), so every test that depends on it calls this first.
def _require_consistent_atom_counts() -> None:
    problems = atom_count_problems(SENTINEL_MAPPING_RECORD, "atom_mapping[sentinel]")
    assert problems == [], (
        "_atom_counts.py rejects a hand-checked schema-valid mapping record; the record "
        f"seam tests cannot be trusted until this is fixed: {problems}"
    )


@pytest.mark.parametrize(
    "merge", MERGE_SETTINGS, ids=lambda merge: "merge=" + "+".join(merge or ["none"])
)
@pytest.mark.parametrize("sample", SAMPLES, ids=lambda sample: sample.label)
def test_sample_mapping_record_validates_against_the_schema(sample, merge):
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(sample, merge=merge)
    record = mapping.record_with(all_true_reconstruction(protocol))
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    validate_document(record, "dock_atom_mapping", "atom mapping record")
    assert atom_count_problems(record, mapping_location(record)) == []


@pytest.mark.parametrize("sample", CONTROL_SAMPLES, ids=lambda sample: sample.label)
def test_control_source_ids_are_the_mmCIF_atom_ids(sample):
    _, _, _, mapping = built(sample)
    heavy_ids = [
        row["source_atom_id"] for row in mapping.mapping if row["role"] == "heavy"
    ]
    assert heavy_ids == [
        atom_id for atom_id, symbol, _, _, _, _ in LACTATE_ATOMS if symbol != "H"
    ]


# --- hydrogen origins -----------------------------------------------------------------------------
def test_registered_hydrogens_without_explicit_smiles_hydrogens_are_added():
    _, preparation, _, mapping = built(SAMPLES[0])  # ethanol "CCO"
    assert preparation.record["ligand_source"]["kind"] == "registered_structure"
    hydrogen_rows = [row for row in mapping.mapping if row["element"] == "H"]
    assert hydrogen_rows
    for row in hydrogen_rows:
        assert row["mapping_origin"] == "added_hydrogen"
        assert row["source_atom_index"] is None
        assert row["source_atom_id"] is None
        assert row["equivalent_source_atom_ids"] is None


def test_explicit_smiles_hydrogens_are_registered_sources():
    smiles = "[H]OC([H])([H])C([H])([H])[H]"
    protocol = ligand_protocol()
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[registry_row(smiles)]
    )
    assert preparation.record["status"] == "prepared"
    mapping = build_atom_mapping(protocol, preparation, written(protocol, preparation))
    hydrogen_rows = [row for row in mapping.mapping if row["element"] == "H"]
    assert len(hydrogen_rows) == 6
    assert all(row["mapping_origin"] != "added_hydrogen" for row in hydrogen_rows)
    assert all(row["source_atom_id"] == f"idx:{row['source_atom_index']}" for row in hydrogen_rows)


def test_isotopic_smiles_hydrogens_cannot_reach_a_written_pdbqt():
    # Meeko's REMARK SMILES keeps [2H] atoms while SMILES IDX covers only heavy atoms, so
    # the M3.3.2 REMARK checks block the write; the mapping builder refuses the blocked result.
    smiles = "[2H]C([2H])([2H])C([2H])([2H])[2H]"
    protocol = ligand_protocol()
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101, registry=[registry_row(smiles)]
    )
    assert preparation.record["status"] == "prepared"
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    assert result.reason_codes == ("missing_pdbqt_remark",)
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result)
    assert "written" in text_of(caught.value)


def test_control_equivalence_classes_and_plain_source_hydrogens():
    control = CONTROL_SAMPLES[0]
    _, _, result, mapping = built(control, merge=["H", "HD"])
    rows = mapping.mapping
    assert len(rows) == 11  # all five component hydrogens are modelled
    by_sdf = {row["sdf_atom_index"]: row for row in rows}
    # component table order: C1 C2 O1 C3 O2 O3 H1 H2 H3 H4 H5; SDF order == table order
    for sdf_index, atom_id, parent in ((6, "H1", 0), (7, "H2", 0), (8, "H3", 0)):
        row = by_sdf[sdf_index]
        assert row["mapping_origin"] == "equivalent_hydrogen"
        assert row["role"] == "merged_nonpolar_hydrogen"
        assert row["source_atom_index"] == sdf_index
        assert row["source_atom_id"] == atom_id
        assert row["owner_sdf_atom_index"] == parent
        assert row["equivalent_source_atom_ids"] == ["H1", "H2", "H3"]
    h4 = by_sdf[9]
    assert h4["mapping_origin"] == "source_hydrogen"
    assert h4["role"] == "merged_nonpolar_hydrogen"
    assert h4["source_atom_id"] == "H4"
    assert h4["equivalent_source_atom_ids"] is None
    h5 = by_sdf[10]
    assert h5["mapping_origin"] == "source_hydrogen"
    # merge=["H", "HD"] merges every hydrogen; the hydroxyl H keeps its polar AD4 type HD.
    assert h5["role"] == "merged_polar_hydrogen"
    assert h5["ad4_atom_type"] == "HD"
    assert h5["source_atom_id"] == "H5"


def test_equivalence_classes_are_scoped_to_one_parent_and_origin():
    _, _, _, mapping = built(CONTROL_SAMPLES[0], merge=["H"])
    by_sdf = {row["sdf_atom_index"]: row for row in mapping.mapping}
    # merge=["H"]: the hydroxyl H (AD4 type HD) is retained and not equivalent to the
    # methyl class (parent C1); the methyl class stays whole.
    assert by_sdf[10]["equivalent_source_atom_ids"] is None
    assert by_sdf[10]["role"] == "retained_polar_hydrogen"
    assert by_sdf[10]["ad4_atom_type"] == "HD"
    assert [by_sdf[index]["source_atom_id"] for index in (6, 7, 8)] == ["H1", "H2", "H3"]
    assert all(
        by_sdf[index]["equivalent_source_atom_ids"] == ["H1", "H2", "H3"]
        for index in (6, 7, 8)
    )


# --- the setup facts ------------------------------------------------------------------------------
def test_read_setup_facts_describe_the_recorded_evidence():
    protocol, preparation = prepared_for(SAMPLES[0])  # ethanol "CCO"
    facts = read_setup_facts(protocol, preparation)
    assert isinstance(facts, SetupFacts)
    assert [atom.index for atom in facts.atoms] == list(range(9))
    assert facts.smiles_order == (1, 2, 3, None, None, None, None, None, None)
    assert [atom.is_hydrogen for atom in facts.atoms] == [False] * 3 + [True] * 6
    assert [atom.is_merged for atom in facts.atoms] == [False] * 3 + [True] * 5 + [False]
    assert facts.atoms[8].ad4_atom_type == "HD"
    assert facts.atoms[8].parent_index == 2
    assert facts.atoms[5].ad4_atom_type == "H"
    # AddHs appends per atom: hydrogens 3-5 on C0, 6-7 on C1, 8 on O2.
    assert [atom.parent_index for atom in facts.atoms[3:9]] == [0, 0, 0, 1, 1, 2]
    assert all(atom.parent_index is None for atom in facts.atoms[:3])


def test_setup_facts_come_from_the_recorded_bytes_not_the_in_memory_molecule():
    protocol, preparation = prepared_for(SAMPLES[0])
    before = read_setup_facts(protocol, preparation)
    preparation.molecule.SetProp("_edited", "after-preparation")
    after = read_setup_facts(protocol, preparation)
    assert after == before


# --- input binding refusals -----------------------------------------------------------------------
def test_pdbqt_written_under_another_protocol_is_refused():
    # The PDBQT result binds to the 14 Meeko settings plus writer constants of its protocol;
    # a protocol that changes merge_these_atom_types writes different meeko_settings.
    protocol_a = ligand_protocol()
    protocol_a["preparation"]["meeko"]["merge_these_atom_types"] = ["HD"]
    preparation_a = prepare_ligand(
        protocol_a, registered_source(), embedding_seed=101,
        registry=[registry_row("CCO")],
    )
    result_a = written(protocol_a, preparation_a)
    protocol_b, preparation_b = prepared_for(SAMPLES[0])
    assert result_a.meeko_settings != {
        **{field: protocol_b["preparation"]["meeko"][field] for field in PREPARATION_FIELDS},
        **WRITER_CONSTANTS,
    }
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol_b, preparation_b, result_a)
    message = text_of(caught.value)
    assert "meeko_settings" in message
    assert "not written under this protocol" in message


def test_blocked_pdbqt_result_is_refused():
    protocol = ligand_protocol()
    preparation = prepare_ligand(
        protocol, registered_source(), embedding_seed=101,
        registry=[registry_row("C1CCCCCCCCCCC1")],
    )
    result = write_ligand_pdbqt(protocol, preparation)
    assert result.status == "blocked"
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result)
    assert "written" in text_of(caught.value)
    assert "pdbqt.status" in text_of(caught.value)


def test_replaced_sdf_bytes_are_refused():
    sample = SAMPLES[0]
    protocol, preparation = prepared_for(sample)
    result = written(protocol, preparation)
    _, other = prepared_for(SAMPLES[3])  # butene bytes, hash bound to the ethanol record
    tampered = LigandPreparation(
        record=copy.deepcopy(preparation.record),
        files={"ligand_sdf": other.files["ligand_sdf"]},
        molecule=preparation.molecule,
        notes=preparation.notes,
    )
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, tampered, result)
    assert "do not match the recorded hash" in text_of(caught.value)


# --- REMARK tampering -----------------------------------------------------------------------------
def test_dropped_index_map_pair_is_refused_naming_the_remark_and_atom():
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    dropped = result.remarks["index_map"][0]

    def mutate(remarks):
        remarks["index_map"] = [
            pair for pair in remarks["index_map"] if pair != dropped
        ]

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, tampered_pdbqt(result, mutate))
    message = text_of(caught.value)
    assert "REMARK INDEX MAP" in message
    assert f"input atom {dropped[0] - 1}" in message


def test_swapped_smiles_idx_serials_are_refused_naming_the_remark():
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    first, second = result.remarks["smiles_idx"][0], result.remarks["smiles_idx"][1]

    def mutate(remarks):
        remarks["smiles_idx"][0][1], remarks["smiles_idx"][1][1] = (
            second[1],
            first[1],
        )

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, tampered_pdbqt(result, mutate))
    message = text_of(caught.value)
    assert "REMARK SMILES IDX" in message
    assert f"SMILES atom {first[0]}" in message


def test_h_parent_child_that_is_not_a_hydrogen_is_refused_naming_the_remark():
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    heavy_serial = result.remarks["smiles_idx"][0][1]

    def mutate(remarks):
        remarks["h_parent"][0][1] = heavy_serial

    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, tampered_pdbqt(result, mutate))
    assert "REMARK H PARENT" in text_of(caught.value)


def test_tampered_smiles_order_is_refused(monkeypatch):
    # A patched read_setup_facts whose SMILES order swaps a carbon with the oxygen gives an
    # element-inconsistent order; the builder refuses it (the per-atom REMARK SMILES IDX
    # cross-check fires first and names the disagreement).
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    original = docking_pdbqt.read_setup_facts

    def swap_carbon_with_oxygen(p, prep):
        facts = original(p, prep)
        order = list(facts.smiles_order)
        order[0], order[2] = order[2], order[0]
        return SetupFacts(smiles_order=tuple(order), atoms=facts.atoms)

    monkeypatch.setattr(docking_pdbqt, "read_setup_facts", swap_carbon_with_oxygen)
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result)
    message = text_of(caught.value)
    assert "disagree" in message
    assert "SMILES IDX" in message


def test_frozen_control_without_source_atoms_is_refused():
    protocol, preparation = prepared_for(CONTROL_SAMPLES[0])
    result = written(protocol, preparation)
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result)
    message = text_of(caught.value)
    assert "source_atoms" in message
    assert "_chem_comp_atom" in message


# --- the record seam ------------------------------------------------------------------------------
@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("heavy_atom_graph_match", False),
        ("atom_counts_match", None),
        ("max_coordinate_deviation_angstrom", None),
        ("declared_coordinate_tolerance_angstrom", 0),
    ],
)
def test_failing_or_incomplete_reconstruction_is_refused(field, value):
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    reconstruction = all_true_reconstruction(protocol)
    reconstruction[field] = value
    with pytest.raises(InputError) as caught:
        mapping.record_with(reconstruction)
    assert field in text_of(caught.value)


def test_reconstruction_with_unknown_and_missing_keys_is_refused():
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    reconstruction = all_true_reconstruction(protocol)
    del reconstruction["stereo_match"]
    reconstruction["extra"] = True
    with pytest.raises(InputError) as caught:
        mapping.record_with(reconstruction)
    message = text_of(caught.value)
    assert "stereo_match" in message
    assert "extra" in message


def test_record_with_returns_a_schema_valid_prepared_record():
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    record = mapping.record_with(all_true_reconstruction(protocol))
    assert record["status"] == "prepared"
    assert record["reason_codes"] == []
    assert record["ligand_state_id"] == mapping.ligand_state_id
    assert record["files"]["ligand_pdbqt"]["path"] == (
        f"mappings/{mapping.ligand_state_id}_{mapping.conformer_id}.pdbqt"
    )
    validate_document(record, "dock_atom_mapping", "atom mapping record")


def test_reconstruction_accepts_deviation_equal_to_protocol_tolerance():
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    assert mapping.coordinate_tolerance_angstrom == tolerance
    reconstruction = all_true_reconstruction(protocol)
    reconstruction["max_coordinate_deviation_angstrom"] = tolerance

    record = mapping.record_with(reconstruction)

    assert record["status"] == "prepared"
    assert record["reconstruction"] == reconstruction
    validate_document(record, "dock_atom_mapping", "atom mapping record")


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("max_coordinate_deviation_angstrom", float("nan")),
        ("max_coordinate_deviation_angstrom", float("inf")),
        ("max_coordinate_deviation_angstrom", -float("inf")),
        ("declared_coordinate_tolerance_angstrom", float("nan")),
        ("declared_coordinate_tolerance_angstrom", float("inf")),
        ("declared_coordinate_tolerance_angstrom", -float("inf")),
    ],
)
def test_non_finite_reconstruction_values_are_refused(field, value):
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    reconstruction = all_true_reconstruction(protocol)
    reconstruction[field] = value

    with pytest.raises(InputError) as caught:
        mapping.record_with(reconstruction)

    message = text_of(caught.value)
    assert field in message
    assert "finite" in message


def test_reconstruction_deviation_above_protocol_tolerance_is_refused():
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    reconstruction = all_true_reconstruction(protocol)
    reconstruction["max_coordinate_deviation_angstrom"] = 2 * tolerance

    with pytest.raises(InputError) as caught:
        mapping.record_with(reconstruction)

    message = text_of(caught.value)
    assert "max_coordinate_deviation_angstrom" in message
    assert "exceeds protocol tolerances.prepared_coordinate_angstrom" in message


def test_reconstruction_declaration_must_match_protocol_tolerance():
    _require_consistent_atom_counts()
    protocol, _, _, mapping = built(SAMPLES[0])
    tolerance = protocol["tolerances"]["prepared_coordinate_angstrom"]
    reconstruction = all_true_reconstruction(protocol)
    reconstruction["declared_coordinate_tolerance_angstrom"] = 2 * tolerance

    with pytest.raises(InputError) as caught:
        mapping.record_with(reconstruction)

    message = text_of(caught.value)
    assert "declared_coordinate_tolerance_angstrom" in message
    assert "does not match protocol tolerances.prepared_coordinate_angstrom" in message


# --- files, determinism and side effects ----------------------------------------------------------
def evidence_name(preparation: LigandPreparation) -> str:
    return f"{preparation.record['ligand_state_id']}_{preparation.record['conformer_id']}"


def test_pdbqt_path_and_directory_land_in_files():
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    named = build_atom_mapping(
        protocol, preparation, result, pdbqt_path="mappings/custom.pdbqt"
    )
    assert named.files["ligand_pdbqt"] == {
        "path": "mappings/custom.pdbqt",
        "sha256": result.sha256,
    }
    assert named.files["ligand_sdf"] == preparation.record["outputs"]["ligand_sdf"]
    derived = build_atom_mapping(protocol, preparation, result, directory="derived")
    assert derived.files["ligand_pdbqt"]["path"] == f"derived/{evidence_name(preparation)}.pdbqt"


@pytest.mark.parametrize(
    "kwargs", [{"directory": "/abs"}, {"pdbqt_path": "a b.pdbqt"}, {"directory": ""}]
)
def test_paths_outside_the_relative_path_pattern_are_refused(kwargs):
    protocol, preparation = prepared_for(SAMPLES[0])
    result = written(protocol, preparation)
    with pytest.raises(InputError) as caught:
        build_atom_mapping(protocol, preparation, result, **kwargs)
    assert "relative_path" in text_of(caught.value)


def test_building_twice_gives_equal_mappings_and_records():
    _require_consistent_atom_counts()
    sample = SAMPLES[1]
    first_protocol, first_preparation = prepared_for(sample)
    first = build_atom_mapping(
        first_protocol, first_preparation, written(first_protocol, first_preparation)
    )
    second_protocol, second_preparation = prepared_for(sample)
    second = build_atom_mapping(
        second_protocol, second_preparation, written(second_protocol, second_preparation)
    )
    assert first == second
    record = first.record_with(all_true_reconstruction(first_protocol))
    assert record == second.record_with(all_true_reconstruction(second_protocol))
    assert record == first.record_with(all_true_reconstruction(first_protocol))  # repeated calls


def test_building_writes_no_files(monkeypatch, tmp_path):
    _require_consistent_atom_counts()
    monkeypatch.chdir(tmp_path)
    protocol, preparation = prepared_for(SAMPLES[0])
    mapping = build_atom_mapping(
        protocol, preparation, written(protocol, preparation)
    )
    mapping.record_with(all_true_reconstruction(protocol))
    assert sorted(str(path.relative_to(tmp_path)) for path in tmp_path.rglob("*")) == []
