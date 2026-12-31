"""Main-agent adversarial guards for M3.4.4 residue decisions and replay."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import dock_residue_support as fx
import pytest
from jsonschema import Draft202012Validator

from rnp.config import load_schema
from rnp.docking import (
    decide_components,
    decide_residues,
    replay_residue_decisions,
    residue_decision_problems,
)
from rnp.docking.residues import _collect_nonprotein_heavy
from rnp.errors import InputError, as_json_error

VALIDATOR = Draft202012Validator(load_schema("dock_residue_decisions"))


def _rewrite_structure(directory: Path, text: str) -> None:
    fx.sync_structure_bytes(directory, (text + "\n").encode("utf-8"))


def _cof_with_split_altlocs(directory: Path) -> None:
    """Put C1 only in conformer A and O1 only in conformer B of kept cofactor COF."""
    lines = []
    for line in fx.mmcif_text().splitlines():
        parts = line.split()
        if len(parts) > 8 and parts[5] == "COF" and parts[6] == "K":
            parts[4] = "A" if parts[2] == "C1" else "B"
            line = " ".join(parts)
        lines.append(line)
    _rewrite_structure(directory, "\n".join(lines))


def _add_hydrogen_altloc_on_tyr(text: str) -> str:
    """Give TYR (chain A, label_seq_id 2) hydrogen-only altloc labels A and B."""
    out = []
    inserted = False
    for line in text.splitlines():
        out.append(line)
        parts = line.split()
        if (
            not inserted
            and len(parts) > 8
            and parts[5] == "TYR"
            and parts[6] == "A"
            and parts[8] == "2"
        ):
            for atom_id, alt in (("9001", "A"), ("9002", "B")):
                clone = list(parts)
                clone[1] = atom_id
                clone[2] = "HD1"
                clone[3] = "H"
                clone[4] = alt
                out.append(" ".join(clone))
            inserted = True
    assert inserted
    return "\n".join(out)


def test_cofactor_template_cannot_mix_atoms_across_unresolved_conformers(tmp_path):
    """Regression: C1 in A plus O1 in B must never be summed into a complete template."""
    directory = fx.frozen_directory(tmp_path)
    _cof_with_split_altlocs(directory)
    kw = fx.default_inputs(directory)
    # Upstream M3.4.3 keys occurrences by residue locator, so its decision is unchanged.
    upstream = decide_components(directory, **{k: kw[k] for k in (
        "pdb_id", "accession", "assembly_id", "receptor_id", "protocol",
        "rule_bytes", "component_classes", "control_comp_id", "control_label_asym_id",
    )})
    assert upstream.status == "decided"

    result = decide_residues(directory, **kw)
    assert result.status == "blocked"
    assert result.record["status"] == "blocked"
    assert result.record["reason_codes"] == ["cofactor_template_unavailable"]
    cof = result.record["cofactor_templates"]
    assert len(cof) == 1
    assert cof[0]["decision"] == "blocked"
    assert cof[0]["template"] is None
    assert any("unresolved altloc labels" in detail for detail in result.problems)
    assert list(VALIDATOR.iter_errors(result.record)) == []
    assert replay_residue_decisions(directory, **kw, candidate=result) == result


def test_hydrogen_only_altloc_labels_are_decided_and_replayed(tmp_path):
    """Regression: altloc labels carried only on H rows must not silently pass."""
    directory = fx.frozen_directory(tmp_path)
    _rewrite_structure(
        directory, _add_hydrogen_altloc_on_tyr(fx.mmcif_text())
    )
    kw = fx.default_inputs(directory)
    unresolved = decide_residues(directory, **kw)
    assert unresolved.status == "blocked"
    assert unresolved.record["reason_codes"] == ["unresolved_alternate_conformer"]
    alt_rows = unresolved.record["alternate_conformer_decisions"]
    tyr_rows = [row for row in alt_rows if row["residue"] == "TYR"]
    assert len(tyr_rows) == 1
    assert tyr_rows[0]["label_asym_id"] == "A"
    assert tyr_rows[0]["entity_seq_id"] == 2
    assert tyr_rows[0]["altloc_ids"] == ["A", "B"]
    assert tyr_rows[0]["selection"] == "unresolved"
    assert tyr_rows[0]["selected_altloc"] is None
    assert replay_residue_decisions(directory, **kw, candidate=unresolved) == unresolved

    # Once an explicit rule selects A for that residue, the record becomes decided.
    docs = fx.residue_rule_documents()
    alt_doc = copy.deepcopy(docs["alternate_location"])
    alt_doc["instance_rules"].append(
        {
            "label_asym_id": "A",
            "entity_seq_id": 2,
            "comp_id": "TYR",
            "selected_altloc": "A",
        }
    )
    alt_doc["instance_rules"].sort(
        key=lambda entry: (entry["label_asym_id"], entry["entity_seq_id"])
    )
    protocol, rb = fx.with_bound_rule(
        kw["protocol"],
        kw["rule_bytes"],
        "alternate_location",
        fx.canonical_json_bytes(alt_doc),
    )
    kw2 = dict(kw, protocol=protocol, rule_bytes=rb)
    comp_kw = {
        k: kw2[k]
        for k in (
            "pdb_id",
            "accession",
            "assembly_id",
            "receptor_id",
            "protocol",
            "rule_bytes",
            "component_classes",
            "control_comp_id",
            "control_label_asym_id",
        )
    }
    kw2["component_candidate"] = decide_components(directory, **comp_kw).record
    decided = decide_residues(directory, **kw2)
    assert decided.status == "decided"
    selected = [
        row for row in decided.record["alternate_conformer_decisions"]
        if row["residue"] == "TYR"
    ][0]
    assert selected["selection"] == "selected"
    assert selected["selected_altloc"] == "A"
    assert replay_residue_decisions(directory, **kw2, candidate=decided.record) == decided


@pytest.mark.parametrize("case", ["unsorted", "chain_conflict", "cofactor_on_chain"])
def test_semantic_guards_reject_schema_valid_inconsistent_records(tmp_path, case):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    result = decide_residues(directory, **kw)
    record = copy.deepcopy(result.record)
    if case == "unsorted":
        rows = record["protonation_assignments"]
        rows[0], rows[-1] = rows[-1], rows[0]
        expected_fragment = "strictly increasing"
    elif case == "chain_conflict":
        record["protonation_assignments"].append(
            dict(record["protonation_assignments"][0], auth_seq_num=9999)
        )
        record["status"] = "blocked"
        record["reason_codes"] = ["residue_rule_invalid"]
        expected_fragment = "conflicting residue auth_seq_num"
    else:
        record["cofactor_templates"] = [
            {
                "comp_id": "COF",
                "label_asym_id": "A",
                "auth_asym_id": "K",
                "auth_seq_num": 301,
                "ins_code": "",
                "decision": "templated",
                "template": "COF-T",
                "rule": None,
            }
        ]
        expected_fragment = "conflicts with a retained protein chain"
    assert list(VALIDATOR.iter_errors(record)) == []
    problems = residue_decision_problems(record)
    assert problems
    if expected_fragment is not None:
        assert any(expected_fragment in detail for detail in problems)
    with pytest.raises(InputError):
        replay_residue_decisions(directory, **kw, candidate=record)


def _kw_with(directory, protocol=None, rules=None):
    kw = fx.default_inputs(directory)
    if protocol is not None:
        kw["protocol"] = protocol
    if rules is not None:
        kw["rule_bytes"] = rules
    comp_kw = {
        name: kw[name]
        for name in (
            "pdb_id",
            "accession",
            "assembly_id",
            "receptor_id",
            "protocol",
            "rule_bytes",
            "component_classes",
            "control_comp_id",
            "control_label_asym_id",
        )
    }
    kw["component_candidate"] = decide_components(directory, **comp_kw).record
    return kw


def _assert_utf8_safe_input_error(excinfo):
    error = excinfo.value
    assert isinstance(error, InputError)
    json.dumps(as_json_error(error), ensure_ascii=False).encode("utf-8")
    error.render().encode("utf-8")


# --- M3.4.4.1 B1: explicit protonation rule hits must never be silently dropped ------------------


@pytest.mark.parametrize(("label", "seq", "comp"), [("A", 2, "TYR"), ("B", 2, "VAL")])
@pytest.mark.parametrize("mode", ["missing_catalog", "comp_id_mismatch", "locked_map_fallback"])
def test_nonrequired_explicit_protonation_bad_template_blocks(
    tmp_path, label, seq, comp, mode
):
    directory = fx.frozen_directory(tmp_path)
    policy = "locked_template_map" if mode == "locked_map_fallback" else "explicit_per_residue"
    protocol = fx.residue_protocol(protonation_policy=policy)
    pdoc = fx.residue_rule_documents()["protonation"]
    template_name = "NO_SUCH_TPL"
    if mode == "comp_id_mismatch":
        template_name = "ALA-ONLY-T"
        pdoc["templates"].append(
            {
                "template_id": template_name,
                "comp_id": "ALA",
                "heavy_atoms": ["N", "CA", "C", "O", "CB"],
            }
        )
    if mode == "locked_map_fallback":
        pdoc["comp_id_rules"] = [
            row for row in pdoc["comp_id_rules"] if row["comp_id"] != comp
        ]
        pdoc["comp_id_rules"].append({"comp_id": comp, "template": template_name})
    else:
        pdoc["instance_rules"].append(
            {
                "label_asym_id": label,
                "entity_seq_id": seq,
                "comp_id": comp,
                "template": template_name,
            }
        )
    protocol, rules = fx.with_bound_rule(
        protocol, fx.rule_bytes(), "protonation", fx.canonical_json_bytes(pdoc)
    )
    kw = _kw_with(directory, protocol, rules)
    result = decide_residues(directory, **kw)
    assert result.status == "blocked"
    assert "protonation_template_unavailable" in result.record["reason_codes"]
    assert result.record["missing_atom_residues"] == []
    assert all(
        not (row["label_asym_id"] == label and row["entity_seq_id"] == seq)
        for row in result.record["protonation_assignments"]
    )
    assert any(template_name in problem for problem in result.problems)
    replayed = replay_residue_decisions(directory, **kw, candidate=result)
    assert replayed.record == result.record
    assert replayed.problems == result.problems


@pytest.mark.parametrize("use_comp_rule", [False, True])
def test_nonrequired_valid_rule_hit_assigns_and_no_rule_hit_still_decides(
    tmp_path, use_comp_rule
):
    directory = fx.frozen_directory(tmp_path)
    policy = "locked_template_map" if use_comp_rule else "explicit_per_residue"
    protocol = fx.residue_protocol(protonation_policy=policy)
    pdoc = fx.residue_rule_documents()["protonation"]
    val_heavy = sorted(
        {
            parts[2]
            for line in fx.mmcif_text().splitlines()
            for parts in [line.split()]
            if len(parts) > 5
            and parts[0] == "ATOM"
            and parts[5] == "VAL"
            and parts[3].upper() not in ("H", "D")
        }
    )
    assert len(val_heavy) == 7
    pdoc["templates"].append(
        {"template_id": "VAL-VALID-T", "comp_id": "VAL", "heavy_atoms": val_heavy}
    )
    pdoc["comp_id_rules"] = [
        row for row in pdoc["comp_id_rules"] if row["comp_id"] != "VAL"
    ]
    pdoc["comp_id_rules"].append({"comp_id": "VAL", "template": "VAL-VALID-T"})
    pdoc["instance_rules"].append(
        {
            "label_asym_id": "B",
            "entity_seq_id": 2,
            "comp_id": "VAL",
            "template": "VAL-VALID-T",
        }
    )
    protocol, rules = fx.with_bound_rule(
        protocol, fx.rule_bytes(), "protonation", fx.canonical_json_bytes(pdoc)
    )
    kw = _kw_with(directory, protocol, rules)
    result = decide_residues(directory, **kw)
    assert result.status == "decided", result.problems
    assigned = {
        (row["label_asym_id"], row["entity_seq_id"]): row["template"]
        for row in result.record["protonation_assignments"]
    }
    assert assigned[("B", 2)] == "VAL-VALID-T"
    assert ("A", 5) not in assigned  # non-required SER has no rule hit
    assert replay_residue_decisions(directory, **kw, candidate=result).record == result.record


# --- M3.4.4.1 B2: non-protein atom rows must fail explicitly on malformed fields ----------------

_COF_TOKEN_INDEX = {
    "label_atom_id": 2,
    "type_symbol": 3,
    "label_alt_id": 4,
    "auth_seq_id": 10,
    "pdbx_PDB_ins_code": 11,
}


@pytest.mark.parametrize(
    ("field", "bad_value", "extra_row"),
    [
        ("type_symbol", "??", True),
        ("type_symbol", ".", True),
        ("type_symbol", "??", False),
        ("label_atom_id", "TOOLONGATOMNAME", True),
        ("label_atom_id", "?", True),
        ("label_alt_id", "AB", True),
        ("label_alt_id", "AB", False),
    ],
)
def test_malformed_nonprotein_atom_rows_raise_input_error(
    tmp_path, field, bad_value, extra_row
):
    directory = fx.frozen_directory(tmp_path)
    lines = fx.mmcif_text().splitlines()
    src_idx = next(
        i
        for i, line in enumerate(lines)
        if line.startswith("HETATM")
        and len(line.split()) > 6
        and line.split()[5] == "COF"
        and line.split()[6] == "K"
        and line.split()[2] == "O1"
    )
    col = _COF_TOKEN_INDEX[field]
    if extra_row:
        clone = lines[src_idx].split()
        clone[1] = str(int(clone[1]) + 500)
        clone[2] = "X9" if field != "label_atom_id" else clone[2]
        clone[col] = bad_value
        lines.insert(src_idx + 1, " ".join(clone))
    else:
        edited = lines[src_idx].split()
        edited[col] = bad_value
        lines[src_idx] = " ".join(edited)
    raw = ("\n".join(lines) + "\n").encode("utf-8")
    fx.sync_structure_bytes(directory, raw)
    kw = _kw_with(directory)
    source_file = kw["component_candidate"]["source"]["structure_file"]["file"]

    with pytest.raises(InputError) as caught_decide:
        decide_residues(directory, **kw)
    _assert_utf8_safe_input_error(caught_decide)
    assert f"{source_file}: atom_site[" in caught_decide.value.message
    assert f".{field}:" in caught_decide.value.message

    with pytest.raises(InputError) as caught_replay:
        replay_residue_decisions(directory, **kw, candidate={})
    _assert_utf8_safe_input_error(caught_replay)


@pytest.mark.parametrize(
    ("overrides", "field"),
    [
        ({"label_atom_id": "TOOLONGATOMNAME"}, "label_atom_id"),
        ({"type_symbol": "??"}, "type_symbol"),
        ({"label_alt_id": "AB"}, "label_alt_id"),
        ({"auth_seq_id": "abc"}, "auth_seq_id"),
        ({"pdbx_pdb_ins_code": "12"}, "pdbx_PDB_ins_code"),
        ({"auth_asym_id": None}, "auth_asym_id"),
    ],
)
def test_collect_nonprotein_heavy_rejects_invalid_fields_without_mutating(
    overrides, field
):
    base = {
        "auth_asym_id": "K",
        "auth_seq_id": "301",
        "label_alt_id": ".",
        "pdbx_pdb_ins_code": "?",
        "label_atom_id": "C1",
        "type_symbol": "C",
    }
    base.update(overrides)
    info: dict = {}
    with pytest.raises(InputError) as caught:
        _collect_nonprotein_heavy(base, "K", info, "structure.cif", 42)
    _assert_utf8_safe_input_error(caught)
    assert f"structure.cif: atom_site[42].{field}:" in caught.value.message
    assert info == {}


def test_collect_nonprotein_heavy_rejects_non_string_label_asym_id():
    info: dict = {}
    with pytest.raises(InputError) as caught:
        _collect_nonprotein_heavy({}, None, info, "structure.cif", 7)
    _assert_utf8_safe_input_error(caught)
    assert "atom_site[7].label_asym_id" in caught.value.message
    assert info == {}


# --- M3.4.4.1 R1-R3: boundary inputs and surrogate diagnostics ----------------------------------


@pytest.mark.parametrize("bad_directory", [None, 123, ["x"], {"a": 1}, 4.5])
def test_non_path_directory_is_input_error_on_decide_and_replay(tmp_path, bad_directory):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    with pytest.raises(InputError) as caught_decide:
        decide_residues(bad_directory, **kw)
    _assert_utf8_safe_input_error(caught_decide)
    with pytest.raises(InputError) as caught_replay:
        replay_residue_decisions(bad_directory, **kw, candidate={})
    _assert_utf8_safe_input_error(caught_replay)


def test_bad_fspath_directory_is_input_error():
    class BadPathLike:
        def __fspath__(self):
            return 123

    with pytest.raises(InputError) as caught:
        from rnp.receptors.frozen import open_acquisition

        open_acquisition(BadPathLike())
    _assert_utf8_safe_input_error(caught)


def test_surrogate_directory_and_accession_are_utf8_safe_input_errors(tmp_path):
    from rnp.receptors.frozen import open_acquisition

    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    with pytest.raises(InputError) as caught_dir:
        decide_residues("\ud800", **kw)
    _assert_utf8_safe_input_error(caught_dir)
    with pytest.raises(InputError) as caught_open:
        open_acquisition("\ud800")
    _assert_utf8_safe_input_error(caught_open)

    for kwargs in ({"accession": "\ud800"}, {"accession": "P00918\udc80"}):
        with pytest.raises(InputError) as caught_acc:
            decide_residues(directory, **{**kw, **kwargs})
        _assert_utf8_safe_input_error(caught_acc)

    with pytest.raises(InputError) as caught_item:
        open_acquisition(directory).item(fx.PDB_ID, "\ud800")
    _assert_utf8_safe_input_error(caught_item)


@pytest.mark.parametrize("field", ["assembly_id", "pdb_id"])
def test_surrogate_identity_strings_are_utf8_safe_input_errors(tmp_path, field):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    with pytest.raises(InputError) as caught:
        decide_residues(directory, **{**kw, field: "1\ud800"})
    _assert_utf8_safe_input_error(caught)


@pytest.mark.parametrize("bad_value", [float("nan"), float("inf"), 10**400])
@pytest.mark.parametrize("where", ["top", "nested"])
def test_replay_surrogate_key_numeric_problems_are_utf8_safe(
    tmp_path, bad_value, where
):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    result = decide_residues(directory, **kw)
    cand = copy.deepcopy(result.record)
    if where == "top":
        cand["\ud800"] = bad_value
    else:
        cand["protonation_assignments"][0]["\udfff"] = bad_value
    with pytest.raises(InputError) as caught:
        replay_residue_decisions(directory, **kw, candidate=cand)
    _assert_utf8_safe_input_error(caught)


def test_protocol_surrogate_numeric_details_are_utf8_safe(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    p_bad = copy.deepcopy(kw["protocol"])
    p_bad["\ud800"] = float("nan")
    with pytest.raises(InputError) as caught_protocol:
        decide_residues(directory, **{**kw, "protocol": p_bad})
    _assert_utf8_safe_input_error(caught_protocol)


def test_candidate_surrogate_pattern_value_error_is_utf8_safe(tmp_path):
    directory = fx.frozen_directory(tmp_path)
    kw = fx.default_inputs(directory)
    result = decide_residues(directory, **kw)
    cand = copy.deepcopy(result.record)
    cand["pdb_id"] = "\ud800"
    with pytest.raises(InputError) as caught_schema:
        replay_residue_decisions(directory, **kw, candidate=cand)
    _assert_utf8_safe_input_error(caught_schema)
