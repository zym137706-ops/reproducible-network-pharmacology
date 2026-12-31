"""Deterministic assembly enumeration tests for a verified frozen synthetic acquisition."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path

import dock_assembly_support as fixture
import pytest
from dock_assembly_support import BASE, frozen_directory
from dock_linked_fixture import full_assembly_protocol, synthetic_protocol
from jsonschema import Draft202012Validator
from test_docking_protocol import synthetic_protocol as fresh_synthetic_protocol

from rnp.config import load_schema, validate_document
from rnp.docking import validate_protocol
from rnp.docking.assembly import enumerate_assembly
from rnp.errors import ConfigError, InputError, as_json_error

DECLARED_A = {"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A"}
DECLARED_B = dict(DECLARED_A, label_asym_id="B", auth_asym_id="B")


def _protein_row(entity_id: str, label: str, auth: str) -> dict[str, str]:
    return {"entity_id": entity_id, "label_asym_id": label, "auth_asym_id": auth}


def _sync_structure_bytes(directory: Path, raw: bytes) -> None:
    """Replace only the frozen mmCIF and its record hashes for a targeted parse failure."""
    record_path = directory / "acquisition_record.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    for request in record["requests"]:
        if request["role"] == "structure_mmcif":
            path = directory / request["frozen_file"]
            path.write_bytes(raw)
            request["bytes"] = len(raw)
            request["sha256"] = __import__("hashlib").sha256(raw).hexdigest()
            break
    record_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")


def test_full_assembly_enumerates_both_protein_instances(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = full_assembly_protocol()
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=protocol,
    )
    assert result.status == "enumerated"
    assert result.problems == ()
    assert result.record["protein_chains"] == [
        _protein_row("1", "A", "A"),
        _protein_row("1", "B", "B"),
    ]
    assert result.record["retained_protein_chains"] == result.record["protein_chains"]
    assert result.retained_chains == tuple(result.record["retained_protein_chains"])
    assert result.record["other_instances"] == [
        {"entity_id": "2", "label_asym_id": "L", "comp_ids": ["LIG"]}
    ]
    assert result.record["assembly_instances"] == [
        {"label_asym_id": "A", "entity_id": "1"},
        {"label_asym_id": "B", "entity_id": "1"},
        {"label_asym_id": "L", "entity_id": "2"},
    ]
    assert result.record["oper_expressions"] == ["1"]
    assert result.record["model_count"] == 1
    assert result.record["requires_symmetry_expansion"] is False
    validate_document(result.record, "dock_assembly_enumeration", "test")


def test_declared_chain_policy_keeps_only_one_synthetic_instance(tmp_path):
    directory = frozen_directory(tmp_path)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=synthetic_protocol(),
        declared_chains=[DECLARED_A],
    )
    assert result.status == "enumerated"
    assert result.problems == ()
    assert result.retained_chains == (_protein_row("1", "A", "A"),)


def test_optional_declarations_are_checked_under_full_policy(tmp_path):
    directory = frozen_directory(tmp_path)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
        declared_chains=[DECLARED_A, DECLARED_B],
    )
    assert result.status == "enumerated"
    assert result.problems == ()
    assert result.retained_chains == (
        _protein_row("1", "A", "A"),
        _protein_row("1", "B", "B"),
    )


def test_missing_model_column_and_dot_operators_are_identity(tmp_path):
    directory = frozen_directory(tmp_path, replace(BASE, emit_model_column=False))
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.record["model_count"] == 1
    assert result.record["requires_symmetry_expansion"] is False
    assert result.status == "enumerated"

    dot = replace(BASE, gen_rows=(("1", ".", "A,B,L"),))
    directory = frozen_directory(tmp_path, dot, name="dot")
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.record["oper_expressions"] == ["."]
    assert result.record["requires_symmetry_expansion"] is False
    assert result.status == "enumerated"


def test_two_identity_gen_rows_merge_their_instances(tmp_path):
    directory = frozen_directory(
        tmp_path,
        replace(BASE, gen_rows=(("1", "1", "A"), ("1", "1", "B,L"))),
        name="two-gen",
    )
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.record["oper_expressions"] == ["1"]
    assert result.record["assembly_instances"] == [
        {"label_asym_id": "A", "entity_id": "1"},
        {"label_asym_id": "B", "entity_id": "1"},
        {"label_asym_id": "L", "entity_id": "2"},
    ]
    assert result.status == "enumerated"


def test_record_binds_the_derived_protocol_identity(tmp_path):
    directory = frozen_directory(tmp_path)
    declared = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=synthetic_protocol(),
        declared_chains=[DECLARED_A],
    )
    full = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert declared.record["protocol_id"] == validate_protocol(synthetic_protocol())
    assert full.record["protocol_id"] == validate_protocol(full_assembly_protocol())
    assert declared.record["protocol_id"] != full.record["protocol_id"]


def test_enumeration_is_deterministic_across_calls_and_directories(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = full_assembly_protocol()
    first = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=protocol,
    )
    second = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=protocol,
    )
    assert first.record == second.record
    assert first.problems == second.problems

    other = frozen_directory(tmp_path, name="second")
    third = enumerate_assembly(
        other,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=protocol,
    )
    assert first.record == third.record
    assert first.problems == third.problems


@pytest.mark.parametrize(
    ("label", "spec", "expected_reasons", "requires_symmetry", "located"),
    [
        (
            "missing-assembly",
            BASE,
            ["assembly_drift", "no_retained_protein_chain"],
            False,
            "pdbx_struct_assembly: assembly_id '2' is absent",
        ),
        (
            "missing-gen",
            replace(BASE, omit_gen=True),
            ["assembly_drift", "no_retained_protein_chain"],
            False,
            "pdbx_struct_assembly_gen: assembly_id '1' has no rows",
        ),
        (
            "parenthesised-oper",
            replace(BASE, gen_rows=(("1", "(1)(2-2)", "A,B,L"),)),
            ["symmetry_expansion_required"],
            True,
            "symmetry expansion is required",
        ),
        (
            "symmetry-word-oper",
            replace(BASE, gen_rows=(("1", "P", "A,B,L"),)),
            ["symmetry_expansion_required"],
            True,
            "symmetry expansion is required",
        ),
        (
            "point-symmetry-oper-list",
            replace(
                BASE,
                oper_list=(("1", "point symmetry operation", "1_555", "x,y,z"),),
            ),
            ["symmetry_expansion_required"],
            True,
            "symmetry expansion is required",
        ),
        (
            "multiple-models",
            replace(
                BASE,
                chains=(
                    BASE.chains[0],
                    replace(BASE.chains[1], model=2),
                    BASE.chains[2],
                ),
            ),
            ["multiple_models"],
            False,
            "multiple models observed (2)",
        ),
        (
            "unknown-gen-instance",
            replace(BASE, gen_rows=(("1", "1", "A,B,Q"),)),
            ["unknown_assembly_instance"],
            False,
            "label_asym_id 'Q' is not in _struct_asym",
        ),
        (
            "missing-struct-asym",
            replace(BASE, omit_struct_asym=True),
            ["no_retained_protein_chain", "unknown_assembly_instance"],
            False,
            "label_asym_id 'A' is not in _struct_asym",
        ),
        (
            "protein-without-coordinates",
            replace(
                BASE,
                chains=(
                    replace(BASE.chains[0], with_coordinates=False),
                    *BASE.chains[1:],
                ),
            ),
            ["assembly_instance_without_coordinates"],
            False,
            "label_asym_id 'A' has no _atom_site rows",
        ),
        (
            "duplicate-author-chain",
            replace(
                BASE,
                chains=(
                    BASE.chains[0],
                    replace(BASE.chains[1], auth_asym_id="A"),
                    BASE.chains[2],
                ),
            ),
            ["instance_identity_conflict"],
            False,
            "auth_asym_id 'A' occurs on protein instances",
        ),
        (
            "only-non-protein",
            replace(BASE, gen_rows=(("1", "1", "L"),)),
            ["no_retained_protein_chain"],
            False,
            "no assembly protein instance is available",
        ),
        (
            "declared-chain-absent",
            BASE,
            ["declared_chain_absent"],
            False,
            "no protein instance matches",
        ),
        (
            "missing-assembly-category",
            replace(BASE, omit_assembly=True),
            ["assembly_drift"],
            False,
            "pdbx_struct_assembly: assembly_id '1' is absent",
        ),
    ],
)
def test_blocked_cases_collect_and_repeat_deterministic_problems(
    tmp_path, label, spec, expected_reasons, requires_symmetry, located
):
    query_assembly = "2" if label == "missing-assembly" else "1"
    directory = frozen_directory(tmp_path, spec, name=f"case-{label}")
    declared = [dict(DECLARED_A, label_asym_id="C", auth_asym_id="C")] if (
        label == "declared-chain-absent"
    ) else None
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id=query_assembly,
        protocol=full_assembly_protocol(),
        declared_chains=declared,
    )
    assert result.status == "blocked"
    assert result.record["status"] == "blocked"
    assert result.record["reason_codes"] == expected_reasons
    assert result.record["requires_symmetry_expansion"] is requires_symmetry
    assert result.record["protein_chains"] == []
    assert result.record["retained_protein_chains"] == []
    assert result.record["other_instances"] == []
    assert located in "\n".join(result.problems)
    assert all(
        item.startswith(f"assembly[9ZZZ/{query_assembly}]: ")
        for item in result.problems
    )
    repeated = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id=query_assembly,
        protocol=full_assembly_protocol(),
        declared_chains=declared,
    )
    assert result.problems == repeated.problems


def test_multiple_problems_are_collected_and_sorted(tmp_path):
    spec = replace(
        BASE,
        omit_assembly=True,
        gen_rows=(("1", "1", "A,B,Q"),),
        chains=(
            replace(BASE.chains[0], with_coordinates=False),
            BASE.chains[1],
            BASE.chains[2],
        ),
    )
    directory = frozen_directory(tmp_path, spec, name="multi")
    cif_path = next(directory.rglob("9ZZZ.cif"))
    _sync_structure_bytes(
        directory,
        _rewrite_atom_row(cif_path.read_bytes(), "B", 7, "?"),
    )
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.record["reason_codes"] == [
        "assembly_drift",
        "assembly_instance_without_coordinates",
        "instance_identity_conflict",
        "unknown_assembly_instance",
    ]
    assert [item.removeprefix("assembly[9ZZZ/1]: ") for item in result.problems] == sorted(
        item.removeprefix("assembly[9ZZZ/1]: ") for item in result.problems
    )


def test_changed_structure_bytes_are_rejected_after_freezing(tmp_path):
    directory = frozen_directory(tmp_path)
    path = next(
        child
        for child in directory.rglob("*")
        if child.is_file() and child.name == "9ZZZ.cif"
    )
    path.write_bytes(path.read_bytes() + b"# changed\n")
    with pytest.raises(InputError, match="frozen files do not match") as caught:
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )
    assert any("sha256 of" in detail for detail in caught.value.details)


def test_changed_acquisition_record_is_rejected(tmp_path):
    directory = frozen_directory(tmp_path)
    path = directory / "acquisition_record.json"
    raw = path.read_text(encoding="utf-8")
    assert '"pdb_id": "9ZZZ"' in raw
    path.write_text(raw.replace('"pdb_id": "9ZZZ"', '"pdb_id": "8ZZZ"', 1), encoding="utf-8")
    with pytest.raises(InputError, match="does not contain 9ZZZ:P00918"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )


def test_block_name_mismatch_is_rejected_after_record_sync(tmp_path):
    directory = frozen_directory(tmp_path)
    raw = fixture.mmcif_text(replace(BASE, cif_block="8YYY")).encode("utf-8")
    _sync_structure_bytes(directory, raw)
    with pytest.raises(InputError, match="data_8YYY"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )


def test_non_utf8_structure_bytes_are_rejected_after_record_sync(tmp_path):
    directory = frozen_directory(tmp_path)
    raw = b"data_9ZZZ\n#\n\xff\xfe\n"
    _sync_structure_bytes(directory, raw)
    with pytest.raises(InputError, match="not UTF-8"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )


def test_malformed_mmcif_is_rejected_after_record_sync(tmp_path):
    directory = frozen_directory(tmp_path)
    raw = (fixture.mmcif_text() + "orphan\n").encode("utf-8")
    _sync_structure_bytes(directory, raw)
    with pytest.raises(InputError, match="not a readable mmCIF"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )


@pytest.mark.parametrize(
    ("pdb_id", "assembly_id"),
    [("short", "1"), ("12_3", "1"), ("9ZZZ", ""), ("9ZZZ", "two\nlines")],
    ids=["short-pdb", "underscore-pdb", "empty-assembly", "multiline-assembly"],
)
def test_invalid_identifier_shapes_are_rejected(tmp_path, pdb_id, assembly_id):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError):
        enumerate_assembly(
            directory,
            pdb_id=pdb_id,
            accession="P00918",
            assembly_id=assembly_id,
            protocol=full_assembly_protocol(),
        )


@pytest.mark.parametrize(
    ("declared", "located"),
    [
        ([{"entity_id": "1", "label_asym_id": "A"}], "missing"),
        ([{"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "A",
          "extra": "x"}],
         "unexpected"),
        ([DECLARED_A, DECLARED_A], "duplicate"),
        ("A", "sequence"),
    ],
    ids=["missing-key", "extra-key", "duplicate-row", "string-instead-of-sequence"],
)
def test_invalid_declared_chain_shapes_are_rejected(tmp_path, declared, located):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError) as caught:
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=synthetic_protocol(),
            declared_chains=declared,
        )
    rendered = "\n".join([caught.value.message, *caught.value.details])
    assert located in rendered


def test_declared_policy_requires_at_least_one_chain(tmp_path):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError, match="declared_receptor_chain_only"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=synthetic_protocol(),
            declared_chains=None,
        )


def test_invalid_protocol_is_rejected(tmp_path):
    directory = frozen_directory(tmp_path)
    protocol = fresh_synthetic_protocol()
    del protocol["preparation"]
    with pytest.raises((ConfigError, InputError)):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=protocol,
        )


def test_retained_chain_rows_match_the_receptor_preparation_row_shape(tmp_path):
    directory = frozen_directory(tmp_path)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    row_schema = load_schema("dock_receptor_preparation")["properties"][
        "retained_protein_chains"
    ]["items"]
    validator = Draft202012Validator(row_schema)
    assert list(validator.iter_errors(result.record["retained_protein_chains"][0])) == []


def _rewrite_atom_row(raw: bytes, label: str, column_index: int, value: str) -> bytes:
    lines = raw.decode("utf-8").splitlines()
    header = next(
        i for i, line in enumerate(lines) if line == "_atom_site.group_PDB"
    )
    replaced = 0
    for index in range(header, len(lines)):
        parts = lines[index].split()
        if len(parts) == 17 and parts[6] == label:
            parts[column_index] = value
            lines[index] = " ".join(parts)
            replaced += 1
            break
    assert replaced == 1, (label, column_index)
    return ("\n".join(lines) + "\n").encode("utf-8")


def _rewrite_mmcif(tmp_path, name: str, transform) -> Path:
    directory = frozen_directory(tmp_path / name, name="acq")
    path = next(directory.rglob("9ZZZ.cif"))
    _sync_structure_bytes(directory, transform(path.read_bytes()))
    return directory


@pytest.mark.parametrize(
    "assembly_id",
    [" 1", "1 ", "\t1", "1 "],
    ids=["leading-space", "trailing-space", "leading-tab", "trailing-space-2"],
)
def test_assembly_id_leading_or_trailing_whitespace_is_rejected(tmp_path, assembly_id):
    directory = frozen_directory(tmp_path)
    with pytest.raises(InputError):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id=assembly_id,
            protocol=full_assembly_protocol(),
        )


@pytest.mark.parametrize(
    "gen_rows,expected_codes,expected_fragments",
    [
        (
            (("1", "", "A,B,L"),),
            ["assembly_drift"],
            ["oper_expression", "non-blank single tokens"],
        ),
    ],
    ids=["empty-oper-expression"],
)
def test_blank_oper_expression_blocks_without_raising_config_error(
    tmp_path, gen_rows, expected_codes, expected_fragments
):
    directory = frozen_directory(
        tmp_path,
        replace(BASE, gen_rows=gen_rows),
        name="oper",
    )
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == expected_codes
    assert result.record["oper_expressions"] == []
    rendered = "\n".join(result.problems)
    for fragment in expected_fragments:
        assert fragment in rendered


def test_quoted_whitespace_oper_expression_blocks_without_raising_config_error(tmp_path):
    def set_spaced_oper(raw: bytes) -> bytes:
        return raw.decode("utf-8").replace("1 1 A,B,L\n", "1 ' 1 ' A,B,L\n").encode("utf-8")

    directory = _rewrite_mmcif(tmp_path, "spaced-oper", set_spaced_oper)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["assembly_drift"]
    assert result.record["oper_expressions"] == []
    assert "non-blank single tokens" in "\n".join(result.problems)


def test_missing_oper_expression_column_is_assembly_drift(tmp_path):
    def drop_oper_expression(raw: bytes) -> bytes:
        text = raw.decode("utf-8")
        lines = text.splitlines()
        start = lines.index("_pdbx_struct_assembly_gen.assembly_id")
        assert lines[start + 1] == "_pdbx_struct_assembly_gen.oper_expression"
        del lines[start + 1]
        for index in range(start + 2, len(lines)):
            parts = lines[index].split()
            if parts[0] == "#":
                break
            assert len(parts) == 3
            lines[index] = f"{parts[0]} {parts[2]}"
        return ("\n".join(lines) + "\n").encode("utf-8")

    directory = _rewrite_mmcif(tmp_path, "no-oper-col", drop_oper_expression)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["assembly_drift"]
    assert result.record["oper_expressions"] == []


def test_oper_list_missing_identity_row_blocks_symmetry_expansion(tmp_path):
    def replace_oper_list(raw: bytes) -> bytes:
        text = raw.decode("utf-8").replace(
            "1 'identity operation' 1_555 x,y,z",
            "2 'identity operation' 1_555 x,y,z",
        )
        return text.encode("utf-8")

    directory = _rewrite_mmcif(tmp_path, "no-oper-one", replace_oper_list)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["requires_symmetry_expansion"] is True
    assert result.record["reason_codes"] == ["symmetry_expansion_required"]
    assert "oper_list id '1' rows 0" in "\n".join(result.problems)


@pytest.mark.parametrize(
    ("label", "column", "value", "reason", "fragment"),
    [
        (
            "A",
            7,
            "?",
            "instance_identity_conflict",
            "unknown or invalid _atom_site.label_entity_id",
        ),
        ("A", 15, ".", "instance_identity_conflict", "unknown auth_asym_id rows 1"),
        ("L", 5, "?", "instance_identity_conflict", "unknown rows 1"),
    ],
    ids=["atom-label-entity-unknown", "protein-auth-asym-unknown", "non-protein-comp-unknown"],
)
def test_partial_unknown_atom_identity_fields_are_not_ignored(
    tmp_path, label, column, value, reason, fragment
):
    directory = _rewrite_mmcif(
        tmp_path,
        f"mixed-{column}-{label}",
        lambda raw: _rewrite_atom_row(raw, label, column, value),
    )
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == [reason]
    assert fragment in "\n".join(result.problems)


def test_non_protein_without_coordinates_reports_only_missing_coordinates(tmp_path):
    spec = replace(
        BASE,
        chains=(
            BASE.chains[0],
            BASE.chains[1],
            replace(BASE.chains[2], with_coordinates=False),
        ),
    )
    directory = frozen_directory(tmp_path, spec, name="nonprotein-no-coords")
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["assembly_instance_without_coordinates"]


def test_entity_missing_from_entity_category_gets_specific_diagnostic(tmp_path):
    def drop_entity_one(raw: bytes) -> bytes:
        text = raw.decode("utf-8").replace("1 polypeptide(L) 'synthetic entity'\n", "")
        return text.encode("utf-8")

    directory = _rewrite_mmcif(tmp_path, "missing-entity-1", drop_entity_one)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert "unknown_assembly_instance" in result.record["reason_codes"]
    assert "entity_id '1' which is absent from _entity" in "\n".join(result.problems)


@pytest.mark.parametrize(
    "label",
    [".", "?", "A-1"],
    ids=["dot-label", "question-label", "hyphen-label"],
)
def test_atom_rows_with_unlocatable_label_asym_id_are_refused(tmp_path, label):
    directory = _rewrite_mmcif(
        tmp_path,
        f"bad-label-{ord(label[0])}",
        lambda raw: _rewrite_atom_row(raw, "A", 6, label),
    )
    with pytest.raises(InputError, match="label_asym_id"):
        enumerate_assembly(
            directory,
            pdb_id="9ZZZ",
            accession="P00918",
            assembly_id="1",
            protocol=full_assembly_protocol(),
        )


@pytest.mark.parametrize(
    "entity_type",
    ["?", ".", ""],
    ids=["question-type", "dot-type", "empty-type"],
)
def test_unknown_entity_type_is_not_silently_treated_as_non_protein(tmp_path, entity_type):
    def set_type(raw: bytes) -> bytes:
        token = "''" if entity_type == "" else entity_type
        text = raw.decode("utf-8").replace(
            "1 polypeptide(L) 'synthetic entity'\n",
            f"1 {token} 'synthetic entity'\n",
        )
        return text.encode("utf-8")

    name = f"entity-type-{entity_type or 'empty'}"
    directory = _rewrite_mmcif(tmp_path, name.replace("?", "q").replace(".", "dot"), set_type)
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert "instance_identity_conflict" in result.record["reason_codes"]
    assert result.record["other_instances"] == []
    assert "has unknown or malformed type" in "\n".join(result.problems)


@pytest.mark.parametrize(
    ("column", "value", "fragment"),
    [
        (15, "A-1", "unknown auth_asym_id rows 1"),
        (7, "E1", "unknown or invalid _atom_site.label_entity_id"),
    ],
    ids=["hyphen-auth-asym", "alpha-entity-seq"],
)
def test_malformed_atom_identity_tokens_block_before_schema_validation(
    tmp_path, column, value, fragment
):
    directory = _rewrite_mmcif(
        tmp_path,
        f"token-{column}",
        lambda raw: _rewrite_atom_row(raw, "A", column, value),
    )
    result = enumerate_assembly(
        directory,
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    assert result.status == "blocked"
    assert result.record["reason_codes"] == ["instance_identity_conflict"]
    assert fragment in "\n".join(result.problems)

@pytest.mark.parametrize(
    "kwargs, fragment",
    [
        ({"pdb_id": 10**5000}, "pdb_id <int outside printable range> must match"),
        (
            {
                "declared_chains": [
                    {"entity_id": "1", "label_asym_id": 10**5000, "auth_asym_id": "A"}
                ]
            },
            "declared_chains[0].label_asym_id: <int outside printable range> "
            "is not a valid chain field",
        ),
        (
            {
                "declared_chains": [
                    {
                        10**5000: "x",
                        1: "y",
                        "entity_id": "1",
                        "label_asym_id": "A",
                        "auth_asym_id": "A",
                    }
                ]
            },
            "unexpected ['1', '<int outside printable range>']",
        ),
    ],
)
def test_unprintable_identifiers_and_chain_fields_are_input_errors(tmp_path, kwargs, fragment):
    """repr of a 5000-digit integer raises ValueError; the entry point must not leak it."""
    directory = frozen_directory(tmp_path)
    call = dict(
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    call.update(kwargs)
    with pytest.raises(InputError) as caught:
        enumerate_assembly(directory, **call)
    text = caught.value.render()
    assert fragment in text
    text.encode("utf-8")


@pytest.mark.parametrize(
    "bad_accession",
    [None, 123, "\ud800", "\udc80", "p00918", "P1", "P00918-2", " P00918"],
)
def test_accession_must_be_canonical_uniprot_before_io(tmp_path, bad_accession):
    call = dict(
        pdb_id="9ZZZ",
        accession=bad_accession,
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    missing_dir = tmp_path / "never-touched"
    with pytest.raises(InputError) as caught:
        enumerate_assembly(missing_dir, **call)
    assert "must be a canonical UniProt accession" in caught.value.message
    assert "not a directory" not in caught.value.message
    json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")


@pytest.mark.parametrize("bad_assembly_id", ["\ud800", "1\udfff", 123, ""])
def test_assembly_id_must_be_utf8_encodable_text_before_io(tmp_path, bad_assembly_id):
    call = dict(
        pdb_id="9ZZZ",
        accession="P00918",
        assembly_id=bad_assembly_id,
        protocol=full_assembly_protocol(),
    )
    missing_dir = tmp_path / "never-touched"
    with pytest.raises(InputError) as caught:
        enumerate_assembly(missing_dir, **call)
    assert "must be non-empty single-line UTF-8 text" in caught.value.message
    assert "not a directory" not in caught.value.message
    json.dumps(as_json_error(caught.value), ensure_ascii=False).encode("utf-8")


@pytest.mark.parametrize("accession", ["P00918", "P07751", "A0A123B456"])
def test_canonical_accession_formats_pass_input_gate(accession, tmp_path):
    directory = frozen_directory(tmp_path)
    call = dict(
        pdb_id="9ZZZ",
        accession=accession,
        assembly_id="1",
        protocol=full_assembly_protocol(),
    )
    if accession == "P00918":
        assert enumerate_assembly(directory, **call).record["accession"] == accession
    else:
        with pytest.raises(InputError) as caught:
            enumerate_assembly(directory, **call)
        assert "does not contain" in caught.value.message
