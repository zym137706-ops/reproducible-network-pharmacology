"""Synthetic G10 review from the acquisition boundary through CLI and manifest."""

import json
from dataclasses import replace
from pathlib import Path

import pytest
import receptor_support as support
from jsonschema import Draft202012Validator
from test_receptors_cli import COLUMNS, setup_check

from rnp.analysis import receptor_review
from rnp.cli import main
from rnp.config import load_schema
from rnp.io.tables import write_table
from rnp.provenance import sha256_file, write_json
from rnp.receptors import RULE_VERSION, quality

FIELDS = list(load_schema("receptor_review_input_row")["properties"])
CIF = support.cif_text

BINDING_FIELDS = (
    "pair_id",
    "receptor_id",
    "receptor_records_sha256",
    "residue_map_sha256",
    "assembly_id",
    "pocket_id",
    "control_comp_id",
    "control_label_asym_id",
    "control_role",
    "site_evidence_refs",
    "local_quality_refs",
    "control_rationale",
)
EVIDENCE_FILE = "evidence/g10-local-3.json"
SITE_EVIDENCE_REFS = (
    "Fictional 9ZZZ entry: chain A auth residue 104 GLU maps to entity residue 4 "
    "and lines the declared LIG pocket."
)
LOCAL_QUALITY_REFS = (
    "Fictional 9ZZZ coordinate audit: GLU104 has all nine expected heavy atoms at full "
    "occupancy and every positive-occupancy alternate is included."
)
CONTROL_RATIONALE = (
    "Fictional 9ZZZ ligand LIG on label chain L is the nearby noncovalent control "
    "chosen as the native reference for the GLU104 pocket."
)
ASSESSMENTS = {
    "site_assessment": (
        "Fictional 9ZZZ coordinates place GLU104 at entity residue 4 along the edge of "
        "the pocket occupied by LIG."
    ),
    "local_quality_assessment": (
        "The fictional 9ZZZ site contains nine GLU104 heavy atoms at full occupancy "
        "with no omitted same-chain ligand contacts."
    ),
    "control_assessment": (
        "The fictional 9ZZZ control LIG is one noncovalent carbon-containing instance "
        "on label chain L beside GLU104."
    ),
}
ADDITIVE_COMPONENTS = {
    "EDO": ("C2 H6 O2", ["C", "C", "O", "O"]),
    "AKR": ("C3 H4 O", ["C", "C", "C", "O"]),
    "B3P": ("C11 H26 N2 O6", ["C"] * 11 + ["N"] * 2 + ["O"] * 6),
    "GOL": ("C3 H8 O3", ["C"] * 3 + ["O"] * 3),
    "SO4": ("O4 S", ["O"] * 4 + ["S"]),
}


def read(path):
    return json.loads(path.read_text(encoding="utf8"))


def _control(comp, case):
    if comp == "LIG":
        formula = "C2 H4 O" if case == "missing_ligand_atom" else "C H4 O"
        atoms = [
            ("C1", "C", 0, 3, 0, "1.00", 1),
            ("O1", "O", 0, 4, 0, "1.00", 1),
        ]
    else:
        formula, elements = ADDITIVE_COMPONENTS[comp]
        atoms = [
            (
                f"{element}{index}",
                element,
                round(0.2 * index, 1),
                3 + 0.1 * (index % 4),
                0,
                "1.00",
                1,
            )
            for index, element in enumerate(elements, 1)
        ]
    return formula, atoms


def geometry(sp, case="ok", comp="LIG"):
    # Build an explicit synthetic coordinate loop before freezing. Only GLU 104 is the site.
    head, atoms = CIF(sp).split("_atom_site.auth_asym_id\n")
    head = head.replace(
        "_pdbx_struct_assembly_gen.asym_id_list\n1 A,B\n",
        "_pdbx_struct_assembly_gen.asym_id_list\n"
        "_pdbx_struct_assembly_gen.oper_expression\n1 A,B,L 1\n",
    )
    head += "_atom_site.auth_asym_id\n"
    head += "".join(
        "_atom_site." + name + "\n"
        for name in (
            "label_atom_id",
            "type_symbol",
            "Cartn_x",
            "Cartn_y",
            "Cartn_z",
            "pdbx_PDB_model_num",
        )
    )
    lines = []
    environment_seen = False
    for line in atoms.split("#")[0].splitlines():
        fields = line.split()
        residue = (fields[4], fields[5]) if len(fields) >= 6 else ("", "")
        if "GLU A 4 " in line:
            for n, atom in enumerate("N CA C O CB CG CD OE1 OE2".split()):
                if case == "incomplete" and atom == "OE1":
                    continue
                lines.append(f"{line} {atom} {atom[0]} {n} 0 0 1")
        elif residue == ("A", "6") and case == "omitted_contact":
            lines.append(f"{line} CA C 0 6.5 0 1")
        elif residue == ("A", "6") and case == "alternate_contact":
            alt_a = fields.copy()
            alt_a[2] = "A"
            alt_a[7] = "0.50"
            alt_b = fields.copy()
            alt_b[2] = "B"
            alt_b[7] = "0.50"
            lines.append(" ".join(alt_a) + " CA C 100 0 0 1")
            lines.append(" ".join(alt_b) + " CA C 0 6.5 0 1")
        else:
            if case == "environment" and residue[0] == "A" and not environment_seen:
                lines.append(f"{line} CA C 0 0.1 0 1")
                environment_seen = True
            else:
                lines.append(f"{line} CA C {100 + len(lines)} 0 0 1")
    formula, ligand_atoms = _control(comp, case)
    for index, (atom, element, x, y, z, occupancy, model) in enumerate(ligand_atoms, 80):
        lines.append(
            f"HETATM {index} . {comp} L . ? {occupancy} 501 L {atom} {element} {x} {y} {z} {model}"
        )
    data = (
        head
        + "\n".join(lines)
        + f"\n#\n_chem_comp.id {comp}\n_chem_comp.type non-polymer\n"
        + f"_chem_comp.formula '{formula}'\n#\n"
    )
    if case == "covalent":
        data += (
            "_struct_conn.conn_type_id covale\n_struct_conn.ptnr1_label_asym_id L\n"
            "_struct_conn.ptnr2_label_asym_id A\n#\n"
        )
    edits = {
        "alternate": ("ATOM 4 . GLU", "ATOM 4 B GLU"),
        "clash": ("C1 C 0 3", "C1 C 0 0.3"),
        "assembly": ("A,B,L 1", "A,B 1"),
        "coordinate": ("C1 C 0 3", "C1 C ? 3"),
        "occupancy": ("1.00 501 L", "0.00 501 L"),
        "model": ("O1 O 0 4 0 1", "O1 O 0 4 0 2"),
    }
    if case in edits:
        before, after = edits[case]
        assert before in data
        data = data.replace(before, after)
    return data


def evidence_document(row, **changes):
    document = {field: row[field] for field in BINDING_FIELDS}
    document.update(ASSESSMENTS)
    document.update(changes)
    return document


def prepare(
    tmp_path,
    monkeypatch,
    *,
    case="ok",
    site="104:GLU",
    mode="normal",
    multi=False,
    control_comp_id="LIG",
):
    monkeypatch.setattr(support, "cif_text", lambda sp: geometry(sp, case, control_comp_id))
    graphql = support.graphql_text
    monkeypatch.setattr(
        support,
        "graphql_text",
        lambda sp: graphql(replace(sp, ligands=((control_comp_id, "fictional control", ("L",)),))),
    )
    check, review, path, request = setup_check(tmp_path, mode)
    request["site_residues"] = site
    write_table(path, [request, dict(request, chain="B")] if multi else [request], COLUMNS)
    assert main(check + (["--allow-partial"] if mode == "partial" else [])) == (
        3 if mode == "partial" else 0
    )
    root = review.parent / "receptors"
    record = json.loads(
        (root / "receptor_records.jsonl").read_text(encoding="utf8").splitlines()[0]
    )
    row = dict(
        pair_id=request["pair_id"],
        receptor_id=record["receptor_id"],
        receptor_records_sha256=sha256_file(root / "receptor_records.jsonl"),
        residue_map_sha256=sha256_file(root / "residue_map.tsv"),
        decision="include",
        reason_codes="",
        reviewer="fictional-9ZZZ-reviewer",
        rules_version="fictional-g10-v2",
        assembly_id="1",
        pocket_id="9ZZZ-GLU104",
        site_evidence_type="native_ligand",
        site_evidence_refs=SITE_EVIDENCE_REFS,
        local_quality_refs=LOCAL_QUALITY_REFS,
        evidence_file="",
        evidence_sha256="",
        control_comp_id=control_comp_id,
        control_label_asym_id="L",
        control_role="native_reference",
        control_kind="noncovalent_small_molecule",
        control_rationale=CONTROL_RATIONALE,
        clash_min_angstrom="1.1",
        contact_max_angstrom="4",
    )
    path = tmp_path / "g10.tsv"
    evidence_path = tmp_path / EVIDENCE_FILE
    write_json(evidence_path, evidence_document(row))
    row["evidence_file"] = EVIDENCE_FILE
    row["evidence_sha256"] = sha256_file(evidence_path)
    write_table(path, [row], FIELDS)
    args = [
        "receptors",
        "review",
        "--config",
        check[3],
        "--receptors",
        str(root),
        "--decisions",
        str(path),
    ]
    return args, root, path, row


@pytest.fixture
def ready(tmp_path, monkeypatch):
    return prepare(tmp_path, monkeypatch)


def test_inclusion_and_manifest(ready, tmp_path):
    args, root, path, row = ready
    assert main(args) == 0
    out = root.parent / "receptors_review"
    reviewed = out / "reviewed_receptors.jsonl"
    record = read(reviewed)
    assert record["eligibility_status"] == "included"
    assert record["decision_ref"].startswith("RDEC-")
    assert "no_decision_recorded" not in record["issue_codes"]
    assert read(root / "receptor_records.jsonl")["eligibility_status"] == "needs_review"
    audit = read(out / "receptors_review_audit.json")
    saved = audit["decisions"][0]
    assert saved["decision_ref"] == record["decision_ref"]
    assert saved["input"] == row
    assert saved["verification"]["status"] == "passed"
    assert saved["verification"]["geometry_status"] == "inspected"
    assert saved["verification"]["site_heavy_atoms"] == 9
    assert saved["verification"]["control_heavy_atoms"] == 2
    assert saved["verification"]["closest_contact_angstrom"] == 3
    assert saved["verification"]["contact_seq_ids"] == [4]
    assert saved["verification"]["omitted_seq_ids"] == []
    assert read(root / "receptors_audit.json")["summary"]["rules_version"] == RULE_VERSION
    assert RULE_VERSION == "v0.4.0-receptor-check.3"
    assert audit["verification_version"] == "g10-local-3"
    assert quality.VERSION == "g10-local-3"
    assert audit["reviewed_receptors_sha256"] == sha256_file(reviewed)
    assert audit["summary"]["statuses"]["included"] == 1
    manifest = read(out / "run_manifest.json")
    assert manifest["parents"] == audit["parents"]
    assert manifest["parents"][0]["audit_sha256"] == sha256_file(root / "receptors_audit.json")
    assert manifest["inputs"] == audit["inputs"]
    inputs = {Path(i["path"]): i["sha256"] for i in manifest["inputs"]}
    evidence_path = path.parent / row["evidence_file"]
    assert {
        root / f
        for f in (
            "receptor_records.jsonl",
            "residue_map.tsv",
            "run_manifest.json",
            "receptors_audit.json",
        )
    } | {path, evidence_path} <= set(inputs)
    assert row["evidence_file"] == EVIDENCE_FILE
    assert row["evidence_sha256"] == sha256_file(evidence_path)
    assert inputs[evidence_path] == row["evidence_sha256"]
    for schema, good, bad in [
        ("receptor_review_input_row", row, dict(row, control_rationale="")),
        ("receptors_review_audit", audit, dict(audit, residue_map_sha256="wrong")),
    ]:
        validator = Draft202012Validator(load_schema(schema))
        validator.validate(good)
        assert not validator.is_valid(bad)
    assert main(args) == 2
    other = tmp_path / "new"
    assert main(args + ["--out", str(other)]) == 0
    assert reviewed.read_bytes() == (other / reviewed.name).read_bytes()
    verify = ["manifest", "--run-dir", str(out), "--check-inputs"]
    assert main(verify) == 0
    path.write_bytes(path.read_bytes() + b"\n")
    assert main(verify) == 3


def test_old_check_rules_version_is_rejected_before_replay(ready, tmp_path, monkeypatch, capsys):
    args, root, _, _ = ready
    audit_path = root / "receptors_audit.json"
    audit = read(audit_path)
    audit["summary"]["rules_version"] = "v0.4.0-receptor-check.2"
    write_json(audit_path, audit)
    before = {path.name: path.read_bytes() for path in root.iterdir() if path.is_file()}

    def unexpected_replay(*_args, **_kwargs):
        pytest.fail("historical check audit entered replay")

    monkeypatch.setattr(receptor_review, "derive_check", unexpected_replay)
    out = tmp_path / "rerun"
    assert main([*args, "--out", str(out)]) == 2
    error = capsys.readouterr().err
    assert "v0.4.0-receptor-check.2" in error
    assert "v0.4.0-receptor-check.3" in error
    assert "new --out directory" in error
    assert {path.name: path.read_bytes() for path in root.iterdir() if path.is_file()} == before
    assert not out.exists()


def test_audit_schemas_reject_previous_rule_versions(ready, tmp_path):
    args, root, _, _ = ready
    check_audit = read(root / "receptors_audit.json")
    check_validator = Draft202012Validator(load_schema("receptors_audit"))
    check_validator.validate(check_audit)
    previous_check = {
        **check_audit,
        "summary": {**check_audit["summary"], "rules_version": "v0.4.0-receptor-check.2"},
    }
    assert not check_validator.is_valid(previous_check)

    out = tmp_path / "current"
    assert main([*args, "--out", str(out)]) == 0
    review_audit = read(out / "receptors_review_audit.json")
    review_validator = Draft202012Validator(load_schema("receptors_review_audit"))
    review_validator.validate(review_audit)
    previous_review = {**review_audit, "verification_version": "g10-local-2"}
    assert not review_validator.is_valid(previous_review)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("receptor_records_sha256", "0" * 64),
        ("residue_map_sha256", "1" * 64),
        ("pair_id", "PAIR-ffffffffffff"),
        ("receptor_id", "REC-ffffffffffff"),
        ("site_evidence_refs", ""),
        ("control_rationale", "?"),
        ("local_quality_refs", ""),
        ("reviewer", ""),
        ("control_kind", "other"),
        ("control_comp_id", "HOH"),
        ("control_label_asym_id", "A"),
        ("assembly_id", "2"),
        ("contact_max_angstrom", "2"),
        ("clash_min_angstrom", "0"),
        ("rules_version", ""),
        ("pocket_id", ""),
        ("duplicate", ""),
        ("wrong_header", ""),
    ],
)
def test_bad_decisions(ready, field, value, capsys):
    args, root, path, row = ready
    if field in row:
        row[field] = value
    write_table(
        path,
        [row, row] if field == "duplicate" else [row],
        FIELDS[:-1] if field == "wrong_header" else FIELDS,
    )
    assert main(args) == 2
    assert "g10.tsv" in capsys.readouterr().err
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize(
    "case",
    [
        "incomplete",
        "clash",
        "alternate",
        "missing_ligand_atom",
        "covalent",
        "model",
        "occupancy",
        "assembly",
        "coordinate",
        "environment",
    ],
)
def test_local_evidence_must_support_inclusion(tmp_path, monkeypatch, case, capsys):
    args, root, path, row = prepare(tmp_path, monkeypatch, case=case)
    assert main(args) == 2
    assert "cannot include" in capsys.readouterr().err
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize("site", ["", "111", "999", "104:SER", "101:GLY"])
def test_unmapped_missing_or_mismatched_site_is_blocked(tmp_path, monkeypatch, site, capsys):
    args, root, _, _ = prepare(tmp_path, monkeypatch, site=site)
    assert main(args) == 2
    assert "cannot include" in capsys.readouterr().err
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize(
    ("decision", "status"),
    [("exclude", "excluded"), ("needs_review", "needs_review"), ("", "needs_review")],
)
def test_exclusion_deferral_and_unrecorded(tmp_path, monkeypatch, decision, status):
    args, root, path, row = prepare(tmp_path, monkeypatch, case="incomplete")
    row.update(
        decision=decision,
        reason_codes="missing_atoms;check_again",
        control_role="other",
        evidence_file="",
        evidence_sha256="",
    )
    write_table(path, [row] if decision else [], FIELDS)
    assert main(args) == (0 if decision == "exclude" else 3)
    out = root.parent / "receptors_review"
    record = read(out / "reviewed_receptors.jsonl")
    audit = read(out / "receptors_review_audit.json")
    assert record["eligibility_status"] == status
    if decision:
        assert record["reason_codes"] == ["check_again", "missing_atoms"]
        verification = audit["decisions"][0]["verification"]
        assert verification["status"] == "blocked"
        assert verification["geometry_status"] == "inspected"
        assert verification["site_heavy_atoms"] == 8
        assert verification["control_heavy_atoms"] == 2
        assert "missing atoms: OE1" in " ".join(verification["findings"])
    else:
        assert record == read(root / "receptor_records.jsonl")
        assert audit["decisions"] == []


@pytest.mark.parametrize("file", ["receptor_records.jsonl", "residue_map.tsv"])
@pytest.mark.parametrize("rehash", [False, True])
def test_forged_results_fail_even_with_matching_hashes(ready, file, rehash, capsys):
    args, root, path, row = ready
    changed = root / file
    changed.write_bytes(changed.read_bytes().replace(b"GLU", b"TRP"))
    if rehash:
        audit = read(root / "receptors_audit.json")
        key = file.split(".")[0] + "_sha256"
        row[key] = audit[key] = sha256_file(changed)
        write_json(root / "receptors_audit.json", audit)
        write_table(path, [row], FIELDS)
    assert main(args) == 2
    error = capsys.readouterr().err
    assert "replay" in error if rehash else "SHA-256" in error
    assert not (root.parent / "receptors_review").exists()


@pytest.mark.parametrize("case", ["summary", "parent", "command", "inputs", "upstream", "frozen"])
def test_check_provenance(ready, tmp_path, case):
    args, root, _, _ = ready
    audit = read(root / "receptors_audit.json")
    manifest = read(root / "run_manifest.json")
    if case == "summary":
        audit["summary"]["receptors"] = 777
    elif case == "parent":
        audit["parents"][0]["audit_sha256"] = manifest["parents"][0]["audit_sha256"] = "0" * 64
    elif case == "command":
        manifest["command"] = "pairs review"
    elif case == "inputs":
        audit["inputs"].pop()
        manifest["inputs"].pop()
    else:
        changed = (
            tmp_path / "acquisition" / "acquisition_record.json"
            if case == "frozen"
            else root.parent / "pairs_review" / "reviewed_pairs.tsv"
        )
        changed.write_bytes(changed.read_bytes() + b"\n")
    write_json(root / "receptors_audit.json", audit)
    write_json(root / "run_manifest.json", manifest)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()


def test_partial_override_propagates(tmp_path, monkeypatch):
    args, root, _, _ = prepare(tmp_path, monkeypatch, mode="partial")
    assert main(args) == 2
    assert main([*args, "--allow-partial"]) == 3
    audit = read(root.parent / "receptors_review" / "receptors_review_audit.json")
    assert audit["stage_status"] == "partial_override"
    assert audit["parents"][0]["status_override"] is True


def test_runtime_change_discards_output(ready, monkeypatch):
    args, root, path, _ = ready
    original = receptor_review.build_manifest

    def change(**kw):
        path.write_bytes(path.read_bytes() + b"\n")
        return original(**kw)

    monkeypatch.setattr(receptor_review, "build_manifest", change)
    assert main(args) == 2
    assert not (root.parent / "receptors_review").exists()
    assert not list(root.parent.glob(".receptors_review.tmp-*"))


def test_not_applicable_cannot_be_overridden(tmp_path, monkeypatch):
    original = support.uniprot_text
    monkeypatch.setattr(support, "uniprot_text", lambda sp: original(replace(sp, taxon_id=10090)))
    args, root, path, _ = prepare(tmp_path, monkeypatch)
    assert main(args + ["--allow-partial"]) == 2
    write_table(path, [], FIELDS)
    assert main(args) == 0
    data = read(root.parent / "receptors_review" / "reviewed_receptors.jsonl")
    assert data["eligibility_status"] == "not_applicable"
    assert data["decision_ref"] == ""


def test_multi_chain_review_preserves_order_and_separate_decisions(tmp_path, monkeypatch):
    args, root, path, row = prepare(tmp_path, monkeypatch, multi=True)
    records = (root / "receptor_records.jsonl").read_text(encoding="utf8").splitlines()
    other = dict(
        row,
        receptor_id=json.loads(records[1])["receptor_id"],
        decision="exclude",
        reason_codes="missing_atoms",
        control_label_asym_id="",
        control_role="other",
        evidence_file="",
        evidence_sha256="",
    )
    write_table(path, [other, row], FIELDS)
    assert main(args) == 0
    out = root.parent / "receptors_review"
    reviewed = (out / "reviewed_receptors.jsonl").read_text(encoding="utf8").splitlines()
    assert [json.loads(line)["eligibility_status"] for line in reviewed] == ["included", "excluded"]
    audit = read(out / "receptors_review_audit.json")
    assert [d["verification"]["status"] for d in audit["decisions"]] == ["passed", "not_assessed"]
    assert audit["decisions"][1]["verification"]["geometry_status"] == "not_run"
    assert audit["decisions"][1]["verification"]["site_heavy_atoms"] is None
    assert audit["decisions"][1]["verification"]["control_heavy_atoms"] is None
    write_table(path, [row, other], FIELDS)
    assert main(args + ["--out", str(tmp_path / "reverse")]) == 0
    assert (tmp_path / "reverse" / "reviewed_receptors.jsonl").read_bytes() == (
        out / "reviewed_receptors.jsonl"
    ).read_bytes()
