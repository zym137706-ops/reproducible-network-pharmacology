"""M3.4.6 independent receptor atom mapping tests on a synthetic fixture.

Every structure, template bundle, rule document and output here is synthetic.  The tests
assert deterministic engineering contracts only and make no biological or validation
claim.  The module-level ``importorskip`` keeps the real-Meeko cases out of exploratory
Windows environments; dependency-free hardening tests live in the companion module.
"""

from __future__ import annotations

import copy
import hashlib
import inspect
from pathlib import Path
from types import MappingProxyType

import dock_receptor_mapping_support as mx
import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pytest

from rnp.config import validate_document
from rnp.docking.protocol import validate_protocol
from rnp.docking.receptor_mapping import (
    RECEPTOR_MAPPING_REASON_CODES,
    ReceptorAtomMapping,
    build_receptor_mapping,
    mapping_snapshot_sha256,
    replay_receptor_mapping,
)
from rnp.docking.receptor_outputs import prepare_receptor
from rnp.errors import InputError

pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")

_REASON_ORDER = {
    code: index for index, code in enumerate(RECEPTOR_MAPPING_REASON_CODES)
}


def assert_blocked(
    result: ReceptorAtomMapping,
    *,
    expected: tuple[str, ...] | None = None,
) -> None:
    assert isinstance(result, ReceptorAtomMapping)
    assert result.status == "blocked"
    assert result.record["outputs"] == {
        "receptor_pdbqt": None,
        "receptor_pdb": None,
    }
    assert result.record["mappings"] == []
    assert result.record["source_to_pdb"] == {}
    assert result.record["source_to_pdbqt"] == {}
    assert result.record["pdb_to_source"] == []
    assert result.record["pdbqt_to_source"] == []
    assert result.record["pdb_to_pdbqt"] == []
    assert result.record["hydrogen_accounting"] == {"merged_hydrogens": []}
    assert result.record["atom_counts"]["pdb_rows"] == 0
    assert result.record["atom_counts"]["pdbqt_rows"] == 0
    assert result.record["atom_counts"]["mapped_source_heavy_atoms"] == 0
    assert result.record["atom_counts"]["template_added_hydrogens_in_output"] == 0
    assert result.record["atom_counts"]["merged_hydrogens_not_in_output"] == 0
    codes = result.record["reason_codes"]
    assert codes
    assert codes == sorted(codes, key=_REASON_ORDER.__getitem__)
    if expected is not None:
        for code in expected:
            assert code in codes
    assert result.problems
    for problem in result.problems:
        assert problem == problem.strip()
        assert problem
        assert "\n" not in problem and "\r" not in problem
    validate_document(result.record, "dock_receptor_atom_mapping", "test")
    assert result.record["mapping_sha256"] == mapping_snapshot_sha256(
        result.record
    )


def assert_mapped(result: ReceptorAtomMapping) -> None:
    assert isinstance(result, ReceptorAtomMapping)
    assert result.status == "mapped"
    assert result.record["reason_codes"] == []
    assert result.problems == ()
    validate_document(result.record, "dock_receptor_atom_mapping", "test")
    assert result.record["mapping_sha256"] == mapping_snapshot_sha256(
        result.record
    )


def _atom_position(
    pdb_bytes: bytes, *, chain: str, resnum: int, atom_name: str
) -> int:
    for index, line in enumerate(mx.pdb_atom_lines(pdb_bytes), 1):
        if (
            line[21] == chain
            and line[22:26].strip() == str(resnum)
            and line[12:16].strip() == atom_name
        ):
            return index
    raise AssertionError(f"missing fixture atom {chain}:{resnum}:{atom_name}")


def _error_text(error: InputError) -> str:
    return "\n".join([error.message, *error.details])


@pytest.fixture(scope="module")
def default_directory(tmp_path_factory) -> Path:
    return rx.realistic_frozen_directory(tmp_path_factory.mktemp("receptor_mapping"))


@pytest.fixture(scope="module")
def default_kwargs(default_directory: Path) -> dict:
    return rx.default_inputs(default_directory)


@pytest.fixture(scope="module")
def prepared(default_directory: Path, default_kwargs: dict):
    result = prepare_receptor(default_directory, **default_kwargs)
    assert result.status == "prepared", (result.record, result.problems)
    return result


@pytest.fixture(scope="module")
def mapped(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> ReceptorAtomMapping:
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    assert_mapped(result)
    return result


# --- Happy path and record provenance ---------------------------------------------------


def test_default_fixture_maps_successfully_with_bound_metadata(
    mapped: ReceptorAtomMapping,
    default_kwargs: dict,
    prepared,
) -> None:
    record = mapped.record
    assert mapped.status == "mapped"
    assert record["schema_version"] == "1.0"
    assert record["receptor_id"] == fx.RECEPTOR_ID
    assert record["assembly_id"] == fx.ASSEMBLY_ID
    assert record["protocol_id"] == validate_protocol(default_kwargs["protocol"])
    assert record["receptor_template_rule"] == default_kwargs["protocol"][
        "preparation"
    ]["receptor"]["receptor_template_rule"]
    assert record["tolerances"] == {
        "source_coordinate_angstrom": default_kwargs["protocol"]["tolerances"][
            "prepared_coordinate_angstrom"
        ],
        "output_coordinate_angstrom": default_kwargs["protocol"]["tolerances"][
            "receptor_output_coordinate_angstrom"
        ],
    }
    assert record["outputs"]["receptor_pdb"] == {
        "path": "receptor/receptor.pdb",
        "sha256": hashlib.sha256(prepared.pdb).hexdigest(),
    }
    assert record["outputs"]["receptor_pdbqt"] == {
        "path": "receptor/receptor.pdbqt",
        "sha256": hashlib.sha256(prepared.pdbqt).hexdigest(),
    }
    assert record["mapping_sha256"] == mapping_snapshot_sha256(record)


def test_chain_map_is_bijective_and_uses_frozen_entity_ids(
    mapped: ReceptorAtomMapping,
) -> None:
    chain_map = mapped.record["chain_map"]
    assert chain_map == [
        {
            "label_asym_id": "A",
            "auth_asym_id": "A",
            "entity_id": "1",
            "output_chain": "A",
        },
        {
            "label_asym_id": "B",
            "auth_asym_id": "B",
            "entity_id": "1",
            "output_chain": "B",
        },
        {
            "label_asym_id": "K",
            "auth_asym_id": "K",
            "entity_id": "6",
            "output_chain": "K",
        },
    ]
    labels = [row["label_asym_id"] for row in chain_map]
    outputs = [row["output_chain"] for row in chain_map]
    assert len(labels) == len(set(labels))
    assert len(outputs) == len(set(outputs))


def test_source_heavy_atoms_map_once_and_all_indices_are_mutually_inverse(
    mapped: ReceptorAtomMapping,
    default_directory: Path,
) -> None:
    record = mapped.record
    mappings = record["mappings"]
    heavy_rows = [row for row in mappings if row["role"] == "source_heavy_atom"]
    hydrogen_rows = [
        row for row in mappings if row["role"] == "template_added_hydrogen"
    ]
    assert heavy_rows
    source_indices = [row["source_row_index"] for row in heavy_rows]
    assert len(source_indices) == len(set(source_indices))
    assert len(heavy_rows) == record["atom_counts"]["source_heavy_atoms"]
    assert len(heavy_rows) == record["atom_counts"]["mapped_source_heavy_atoms"]
    assert len(mappings) == record["atom_counts"]["pdb_rows"]
    assert len(mappings) == record["atom_counts"]["pdbqt_rows"]
    assert len(hydrogen_rows) == record["atom_counts"][
        "template_added_hydrogens_in_output"
    ]

    raw_rows = mx.read_atom_site_rows(default_directory)
    total_heavy = sum(
        row["_atom_site.type_symbol"].upper() not in ("H", "D")
        for row in raw_rows
    )
    assert (
        record["atom_counts"]["source_heavy_atoms"]
        + record["atom_counts"]["excluded_source_atoms"]
        == total_heavy
    )
    expected_source_rows: set[int] = set()
    for position, raw in enumerate(raw_rows, 1):
        if raw["_atom_site.type_symbol"].upper() in ("H", "D"):
            continue
        label = raw["_atom_site.label_asym_id"]
        if label not in {"A", "B", "K"}:
            continue
        alt = raw["_atom_site.label_alt_id"]
        blank = alt in ("", ".", "?")
        if label == "A" and raw["_atom_site.label_seq_id"] == "5":
            if not (blank or alt == "A"):
                continue
        elif not blank:
            continue
        expected_source_rows.add(position)
    assert set(source_indices) == expected_source_rows

    for row in heavy_rows:
        source_key = str(row["source_row_index"])
        assert record["source_to_pdb"][source_key] == row["pdb_serial"]
        assert record["source_to_pdbqt"][source_key] == row["pdbqt_serial"]
        assert (
            record["pdb_to_source"][row["pdb_row_index"] - 1]
            == row["source_row_index"]
        )
        assert (
            record["pdbqt_to_source"][row["pdbqt_row_index"] - 1]
            == row["source_row_index"]
        )
        assert (
            record["pdb_to_pdbqt"][row["pdb_row_index"] - 1]
            == row["pdbqt_serial"]
        )
    assert record["pdb_to_pdbqt"] == list(range(1, len(mappings) + 1))

    by_source = {row["source_row_index"]: row for row in heavy_rows}
    by_pdb = {row["pdb_serial"]: row for row in mappings}
    by_pdbqt = {row["pdbqt_serial"]: row for row in mappings}
    for row in hydrogen_rows:
        assert row["source_row_index"] == row["owner_source_row_index"]
        assert row["source_atom_id"] is None
        owner_pdb = by_pdb[row["owner_pdb_serial"]]
        owner_pdbqt = by_pdbqt[row["owner_pdbqt_serial"]]
        owner_source = by_source[row["owner_source_row_index"]]
        assert owner_pdb["role"] == "source_heavy_atom"
        assert owner_pdbqt["role"] == "source_heavy_atom"
        assert owner_pdb["source_row_index"] == owner_source["source_row_index"]
        assert owner_pdbqt["source_row_index"] == owner_source["source_row_index"]
        for field in (
            "label_asym_id",
            "entity_seq_id",
            "auth_asym_id",
            "auth_seq_num",
            "ins_code",
            "comp_id",
        ):
            assert row[field] == owner_pdb[field]
        assert record["pdb_to_source"][row["pdb_row_index"] - 1] is None
        assert record["pdbqt_to_source"][row["pdbqt_row_index"] - 1] is None


def test_mapping_rows_reconstruct_frozen_source_identity(
    mapped: ReceptorAtomMapping,
    default_directory: Path,
) -> None:
    raw_rows = mx.read_atom_site_rows(default_directory)
    for row in mapped.record["mappings"]:
        assert 1 <= row["pdb_row_index"] <= mapped.record["atom_counts"]["pdb_rows"]
        assert 1 <= row["pdbqt_row_index"] <= mapped.record["atom_counts"]["pdbqt_rows"]
        if row["role"] != "source_heavy_atom":
            continue
        raw = raw_rows[row["source_row_index"] - 1]
        raw_id = raw["_atom_site.id"]
        assert row["source_atom_id"] == (
            None if raw_id in ("", ".", "?") else raw_id
        )
        assert row["source_atom_name"] == raw["_atom_site.label_atom_id"]
        assert row["source_coord"] == {
            "x": float(raw["_atom_site.Cartn_x"]),
            "y": float(raw["_atom_site.Cartn_y"]),
            "z": float(raw["_atom_site.Cartn_z"]),
        }
        raw_alt = raw["_atom_site.label_alt_id"]
        assert row["source_altloc_id"] == (
            "" if raw_alt in ("", ".", "?") else raw_alt
        )
        assert row["comp_id"] == raw["_atom_site.label_comp_id"]
        assert row["label_asym_id"] == raw["_atom_site.label_asym_id"]
        assert row["auth_asym_id"] == raw["_atom_site.auth_asym_id"]
        assert row["auth_seq_num"] == int(raw["_atom_site.auth_seq_id"])
        raw_ins = raw["_atom_site.pdbx_PDB_ins_code"]
        assert row["ins_code"] == ("" if raw_ins in ("", ".", "?") else raw_ins)
        assert row["element"] == raw["_atom_site.type_symbol"]


def test_retained_and_merged_hydrogen_accounting_is_complete(
    mapped: ReceptorAtomMapping,
) -> None:
    mappings = mapped.record["mappings"]
    hydrogen_rows = [
        row for row in mappings if row["role"] == "template_added_hydrogen"
    ]
    merged = mapped.record["hydrogen_accounting"]["merged_hydrogens"]
    assert hydrogen_rows
    assert merged
    assert len(merged) == mapped.record["atom_counts"][
        "merged_hydrogens_not_in_output"
    ]
    assert all(row["element"] == "H" for row in hydrogen_rows)
    assert all(row["pdbqt_atom_type"] == "HD" for row in hydrogen_rows)
    assert all(row["pdbqt_atom_type"] == "H" for row in merged)

    heavy_by_source = {
        row["source_row_index"]: row
        for row in mappings
        if row["role"] == "source_heavy_atom"
    }
    for row in merged:
        owner = heavy_by_source[row["owner_source_row_index"]]
        assert owner["meeko_key"] == row["meeko_key"]
        assert row["template_atom_name"]
        assert row["pdbqt_atom_type"] in ("H", "HD")


def test_mapping_is_deterministic_and_writes_nothing(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    before = mx.snapshot_tree(default_directory)
    again = build_receptor_mapping(
        default_directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    after = mx.snapshot_tree(default_directory)
    assert before == after
    assert again.record == mapped.record
    assert again.problems == mapped.problems
    assert again.record["mapping_sha256"] == mapped.record["mapping_sha256"]


def test_mapping_uses_only_frozen_inputs_and_exact_output_bytes() -> None:
    parameters = inspect.signature(build_receptor_mapping).parameters
    assert "pdb_bytes" in parameters
    assert "pdbqt_bytes" in parameters
    assert "prepared" not in parameters
    assert "atom_correspondence" not in parameters


# --- Replay ----------------------------------------------------------------------------


def test_replay_accepts_object_shallow_dict_and_read_only_mapping(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    kwargs = {
        "pdb_bytes": prepared.pdb,
        "pdbqt_bytes": prepared.pdbqt,
        **default_kwargs,
    }
    for candidate in (
        mapped,
        dict(mapped.record),
        MappingProxyType(dict(mapped.record)),
    ):
        replayed = replay_receptor_mapping(
            default_directory,
            candidate=candidate,
            **kwargs,
        )
        assert replayed.record == mapped.record
        assert replayed.problems == ()


@pytest.mark.parametrize(
    ("path", "value", "expected_fragment"),
    [
        (("mappings", 0, "atom_name"), "ZZ", "candidate.mappings[0].atom_name"),
        (
            ("source_to_pdb",),
            {"1": 2, "2": 1},
            "candidate.source_to_pdb",
        ),
    ],
    ids=["mapping-atom-name", "swapped-source-to-pdb"],
)
def test_replay_rejects_mutated_candidate_with_field_path(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
    path: tuple,
    value,
    expected_fragment: str,
) -> None:
    candidate = copy.deepcopy(mapped.record)
    if len(path) == 1:
        candidate[path[0]] = value
    else:
        candidate[path[0]][path[1]][path[2]] = value
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=candidate,
            **default_kwargs,
        )
    text = _error_text(caught.value)
    assert expected_fragment in text


def test_replay_rejects_object_problems_tuple_mismatch(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    candidate = ReceptorAtomMapping(
        record=copy.deepcopy(mapped.record),
        problems=("tampered problem",),
    )
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=candidate,
            **default_kwargs,
        )
    assert "candidate.problems" in _error_text(caught.value)


def test_replay_caps_differences_at_50_with_remaining_count(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    candidate = copy.deepcopy(mapped.record)
    for index, row in enumerate(candidate["mappings"][:60]):
        row["atom_name"] = f"Z{index}"
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=candidate,
            **default_kwargs,
        )
    details = caught.value.details
    assert len(details) == 51
    summaries = [line for line in details if "more differences" in line]
    assert summaries == ["candidate: ... (10 more differences)"]


def test_replay_rejects_nonfinite_and_oversized_numbers(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    nonfinite = copy.deepcopy(mapped.record)
    nonfinite["tolerances"]["source_coordinate_angstrom"] = float("nan")
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=nonfinite,
            **default_kwargs,
        )
    text = _error_text(caught.value)
    assert "candidate.tolerances.source_coordinate_angstrom" in text
    assert "non-finite" in text

    oversized = copy.deepcopy(mapped.record)
    oversized["mappings"][0]["source_row_index"] = 10**10000
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=oversized,
            **default_kwargs,
        )
    text = _error_text(caught.value)
    assert "candidate.mappings[0].source_row_index" in text
    assert "integer exceeds" in text


def test_replay_rejects_boolean_in_integer_field(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    candidate = copy.deepcopy(mapped.record)
    candidate["atom_counts"]["pdb_rows"] = True
    with pytest.raises(InputError) as caught:
        replay_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            candidate=candidate,
            **default_kwargs,
        )
    assert "atom_counts.pdb_rows" in _error_text(caught.value)


# --- Pre-I/O and candidate guards -------------------------------------------------------


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("pdb_bytes", "text"),
        ("pdb_bytes", bytearray(b"text")),
        ("pdb_bytes", b""),
        ("pdbqt_bytes", "text"),
        ("pdbqt_bytes", bytearray(b"text")),
        ("pdbqt_bytes", b""),
    ],
    ids=[
        "pdb-str",
        "pdb-bytearray",
        "pdb-empty",
        "pdbqt-str",
        "pdbqt-bytearray",
        "pdbqt-empty",
    ],
)
def test_non_bytes_or_empty_output_streams_raise_input_error(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    field: str,
    value,
) -> None:
    kwargs = {
        "pdb_bytes": prepared.pdb,
        "pdbqt_bytes": prepared.pdbqt,
        **default_kwargs,
    }
    kwargs[field] = value
    with pytest.raises(InputError) as caught:
        build_receptor_mapping(default_directory, **kwargs)
    assert field in _error_text(caught.value)


def test_non_path_directory_and_bad_accession_raise_before_io(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    with pytest.raises(InputError) as caught:
        build_receptor_mapping(
            123,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            **default_kwargs,
        )
    assert "directory" in _error_text(caught.value)

    with pytest.raises(InputError) as caught:
        build_receptor_mapping(
            default_directory / "missing-acquisition",
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            **{**default_kwargs, "accession": "not-a-uniprot-accession"},
        )
    assert "accession" in _error_text(caught.value)


def test_missing_template_rule_raises_input_error_before_io(
    tmp_path: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["protocol"]["preparation"]["receptor"]["receptor_template_rule"] = None
    with pytest.raises(InputError) as caught:
        build_receptor_mapping(
            tmp_path / "missing",
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            **kwargs,
        )
    assert "template" in _error_text(caught.value).lower()


def test_unsupported_receptor_policy_raises_input_error(
    tmp_path: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    document = rx.receptor_bundle_document()
    protocol, _template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(alternate_location_policy="highest_occupancy"),
        document,
        rx.bundle_bytes(document),
    )
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["protocol"] = protocol
    with pytest.raises(InputError) as caught:
        build_receptor_mapping(
            tmp_path / "missing",
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            **kwargs,
        )
    assert "alternate_location_policy" in _error_text(caught.value)


@pytest.mark.parametrize(
    ("candidate_name", "mutation"),
    [
        (
            "component_candidate",
            lambda row: row["component_decisions"]["water"][0].__setitem__(
                "reason", "tampered"
            ),
        ),
        (
            "residue_candidate",
            lambda row: row["protonation_assignments"][0].__setitem__(
                "basis", "tampered"
            ),
        ),
    ],
    ids=["component-candidate", "residue-candidate"],
)
def test_tampered_upstream_candidate_raises_input_error(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    candidate_name: str,
    mutation,
) -> None:
    kwargs = copy.deepcopy(default_kwargs)
    mutation(kwargs[candidate_name])
    with pytest.raises(InputError):
        build_receptor_mapping(
            default_directory,
            pdb_bytes=prepared.pdb,
            pdbqt_bytes=prepared.pdbqt,
            **kwargs,
        )


def test_template_hash_mismatch_blocks_with_template_identity_mismatch(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    kwargs = copy.deepcopy(default_kwargs)
    kwargs["template_bytes"] = kwargs["template_bytes"] + b"\n"
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=prepared.pdbqt,
        **kwargs,
    )
    assert_blocked(result, expected=("template_identity_mismatch",))
    assert result.record["reason_codes"] == ["template_identity_mismatch"]


def test_wrong_template_mapping_blocks_with_template_identity_mismatch(
    default_directory: Path,
) -> None:
    document = rx.receptor_bundle_document()
    for row in document["template_map"]:
        if row["template_id"] == "HIE-T":
            row["meeko_key"] = "ALA"
    raw = rx.bundle_bytes(document)
    protocol, template_bytes = rx.bind_template_protocol(
        fx.residue_protocol(),
        document,
        raw,
    )
    inputs, component_result, residue_result = rx.recomputed_inputs(
        default_directory,
        protocol,
        fx.rule_bytes(),
        template_bytes,
    )
    assert component_result.status == "decided", component_result.problems
    assert residue_result.status == "decided", residue_result.problems
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=b"unused",
        pdbqt_bytes=b"unused",
        **inputs,
    )
    assert_blocked(result, expected=("template_identity_mismatch",))
    assert result.record["reason_codes"] == ["template_identity_mismatch"]


def test_nonempty_blank_output_bytes_block_instead_of_raising_input_error(
    default_directory: Path,
    default_kwargs: dict,
) -> None:
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=b"   ",
        pdbqt_bytes=b"   ",
        **default_kwargs,
    )
    assert_blocked(result, expected=("output_bytes_unreadable",))
    assert result.record["reason_codes"] == ["output_bytes_unreadable"]


def test_blocked_upstream_maps_to_blocked_mapping_failed(tmp_path: Path) -> None:
    spec = fx.with_residue_changes(
        fx.BASE_SPEC,
        "A",
        1,
        omit_atoms=("CB",),
    )
    directory = rx.realistic_frozen_directory(tmp_path, spec=spec)
    inputs, component_result, residue_result = mx.unchecked_inputs(directory)
    assert component_result.status == "decided", component_result.problems
    assert residue_result.status == "blocked", residue_result.problems
    result = build_receptor_mapping(
        directory,
        pdb_bytes=b"unused",
        pdbqt_bytes=b"unused",
        **inputs,
    )
    assert_blocked(result, expected=("mapping_failed",))
    assert result.record["reason_codes"] == ["mapping_failed"]


# --- Blocked output symmetries ----------------------------------------------------------


def test_unreadable_pdb_and_pdbqt_forms_block_with_output_bytes_unreadable(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    pdb_atoms = mx.pdb_atom_lines(prepared.pdb)
    cases = {
        "missing-end": (
            ("\n".join(pdb_atoms) + "\n").encode("ascii"),
            prepared.pdbqt,
        ),
        "ter-record": (
            mx.encode_pdb(
                [
                    *pdb_atoms,
                    "TER NOT A REAL RECORD",
                ]
            ),
            prepared.pdbqt,
        ),
        "pdbqt-root": (
            prepared.pdb,
            mx.encode_pdbqt(["ROOT", *mx.pdbqt_atom_lines(prepared.pdbqt)]),
        ),
        "pdbqt-branch": (
            prepared.pdb,
            mx.encode_pdbqt(["BRANCH 1 2", *mx.pdbqt_atom_lines(prepared.pdbqt)]),
        ),
        "nonblank-altloc": (
            mx.set_pdb_altloc(prepared.pdb, position=1, altloc="A"),
            prepared.pdbqt,
        ),
        "blank-pdbqt": (
            prepared.pdb,
            b"   ",
        ),
        "non-ascii": (
            prepared.pdb.replace(b"ALA", b"AL\xff", 1),
            prepared.pdbqt,
        ),
    }
    for name, (pdb_bytes, pdbqt_bytes) in cases.items():
        result = build_receptor_mapping(
            default_directory,
            pdb_bytes=pdb_bytes,
            pdbqt_bytes=pdbqt_bytes,
            **default_kwargs,
        )
        assert_blocked(result, expected=("output_bytes_unreadable",))
        assert result.record["reason_codes"] == ["output_bytes_unreadable"], name


def test_removed_component_atom_injected_into_pdb_is_blocked(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    injected = mx.append_pdb_atom(
        prepared.pdb,
        atom_name="C1",
        resname="LIG",
        chain="C",
        resnum=100,
        coords=(12.0, 13.0, 14.0),
        element="C",
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=injected,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    assert_blocked(
        result,
        expected=(
            "atom_count_mismatch",
            "excluded_source_atom_present",
            "residue_identity_mismatch",
        ),
    )


def test_swapped_output_chain_label_blocks_residue_identity_mismatch(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    mutated = mx.set_pdb_chain(prepared.pdb, position=1, chain="Z")
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=mutated,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    assert_blocked(result, expected=("residue_identity_mismatch",))
    assert result.record["reason_codes"] == ["residue_identity_mismatch"]


def test_atom_swapped_between_chains_in_both_outputs_is_blocked(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    pdb_bytes, pdbqt_bytes = mx.swap_ca_coordinates_between_chains(
        prepared.pdb,
        prepared.pdbqt,
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        **default_kwargs,
    )
    assert_blocked(result, expected=("source_heavy_atom_unmapped",))
    assert result.record["reason_codes"] == ["source_heavy_atom_unmapped"]


def test_deleted_heavy_atom_from_both_outputs_is_blocked(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    def is_target(line: str) -> bool:
        return (
            line[12:16].strip() == "CA"
            and line[17:20].strip() == "ALA"
            and line[21] == "A"
            and line[22:26].strip() == "1"
        )

    pdb_bytes = mx.remove_pdb_atoms(prepared.pdb, is_target)
    pdbqt_bytes = mx.remove_pdbqt_atoms(prepared.pdbqt, is_target)
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        **default_kwargs,
    )
    assert_blocked(result, expected=("source_heavy_atom_unmapped",))
    assert result.record["reason_codes"] == ["source_heavy_atom_unmapped"]


def test_deleted_retained_hydrogen_from_both_outputs_is_blocked(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    serial = mx.first_hydrogen_serial(prepared.pdb)

    def is_target(line: str) -> bool:
        return int(line[6:11].strip()) == serial

    pdb_bytes = mx.remove_pdb_atoms(prepared.pdb, is_target)
    pdbqt_bytes = mx.remove_pdbqt_atoms(prepared.pdbqt, is_target)
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        **default_kwargs,
    )
    assert_blocked(result, expected=("hydrogen_owner_unresolved",))
    assert result.record["reason_codes"] == ["hydrogen_owner_unresolved"]


def test_renamed_template_hydrogen_in_both_outputs_is_blocked(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    pdb_bytes, pdbqt_bytes = mx.rename_template_hydrogen_in_both(
        prepared.pdb,
        prepared.pdbqt,
        new_name="X1",
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=pdbqt_bytes,
        **default_kwargs,
    )
    assert_blocked(result)
    assert {
        "hydrogen_owner_unresolved",
        "template_identity_mismatch",
    } & set(result.record["reason_codes"])


# --- Single-file tampering stays mapped for independent cross-check --------------------


def test_single_file_pdb_atom_name_change_remains_mapped(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    position = _atom_position(prepared.pdb, chain="A", resnum=1, atom_name="CA")
    pdb_bytes = mx.rename_pdb_atom(
        prepared.pdb,
        position=position,
        atom_name="Q1",
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    assert_mapped(result)
    changed = next(
        row
        for row in result.record["mappings"]
        if row["role"] == "source_heavy_atom"
        and row["source_atom_name"] == "CA"
        and row["label_asym_id"] == "A"
        and row["entity_seq_id"] == 1
    )
    assert changed["atom_name"] == "Q1"
    assert changed["source_atom_name"] == "CA"
    assert changed["pdbqt_atom_type"] == "C"
    original = next(
        row
        for row in mapped.record["mappings"]
        if row["role"] == "source_heavy_atom"
        and row["source_atom_name"] == "CA"
        and row["label_asym_id"] == "A"
        and row["entity_seq_id"] == 1
    )
    assert changed["source_row_index"] == original["source_row_index"]
    assert changed["pdb_serial"] == original["pdb_serial"]


def test_single_file_pdbqt_atom_type_change_remains_mapped(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
) -> None:
    pdbqt_bytes = mx.tamper_first_pdbqt_atom_type(
        prepared.pdbqt,
        atom_type="N",
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=prepared.pdb,
        pdbqt_bytes=pdbqt_bytes,
        **default_kwargs,
    )
    assert_mapped(result)
    assert result.record["mappings"][0]["pdbqt_atom_type"] == "N"
    assert result.record["mappings"][0]["element"] == "C"


def test_single_file_pdb_coordinate_change_remains_mapped(
    default_directory: Path,
    default_kwargs: dict,
    prepared,
    mapped: ReceptorAtomMapping,
) -> None:
    pdb_bytes = mx.set_pdb_coordinates(
        prepared.pdb,
        position=1,
        coords=(9.187, -1.098, -0.329),
    )
    result = build_receptor_mapping(
        default_directory,
        pdb_bytes=pdb_bytes,
        pdbqt_bytes=prepared.pdbqt,
        **default_kwargs,
    )
    assert_mapped(result)
    changed = result.record["mappings"][0]
    original = mapped.record["mappings"][0]
    assert changed["source_coord"] == original["source_coord"]
    assert changed["pdb_serial"] == original["pdb_serial"]
    assert changed["pdbqt_serial"] == original["pdbqt_serial"]
