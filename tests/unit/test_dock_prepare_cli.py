import json

import pytest

from rnp.cli import main
from rnp.provenance import sha256_file
from rnp.receptors.frozen import RECORD_FILENAME


@pytest.fixture
def case(tmp_path, monkeypatch, capsys, request):
    return make_case(tmp_path, monkeypatch, capsys, site=getattr(request, "param", "native_ligand"))


def make_case(tmp_path, monkeypatch, capsys, *, site="native_ligand"):
    pytest.importorskip("meeko")
    import dock_receptor_outputs_support as rx
    import dock_residue_support as fx
    from dock_ligand_support import ligand_protocol
    from dock_prepare_support import make_review

    from rnp.config import load_config
    from rnp.docking.admission import inspect_g10

    config, review, acq = make_review(tmp_path, monkeypatch, site=site)
    capsys.readouterr()
    item = inspect_g10(load_config(config), review).admitted[0]
    doc = rx.receptor_bundle_document()
    p, template = rx.bind_template_protocol(fx.residue_protocol(), doc, rx.bundle_bytes(doc))
    p["preparation"]["ligand"] = ligand_protocol()["preparation"]["ligand"]
    p["box"].update(
        oversize_policy="block_over_threshold",
        oversize_exhaustiveness_multiplier=None,
        oversize_exhaustiveness_rounding=None,
        max_side_angstrom=40,
    )
    for rule in p["box"]["by_site_evidence_type"].values():
        rule.update(padding_angstrom=6, ligand_clearance_angstrom=2)
    protocol = tmp_path / "protocol.json"
    protocol.write_text(json.dumps(p))
    policy = p["preparation"]["receptor"]
    blobs = fx.rule_bytes()
    ref = policy["receptor_template_rule"]
    blobs[ref["rule_id"], ref["rule_version"]] = template
    rules = []
    for key, raw in blobs.items():
        path = tmp_path / f"rule{len(rules)}.json"
        path.write_bytes(raw)
        if sha256_file(path) in json.dumps(policy):
            rules.append(
                dict(rule_id=key[0], rule_version=key[1], path=path.name, sha256=sha256_file(path))
            )
    plan = tmp_path / "plan.json"
    data = dict(
        schema_version="1.0",
        source_type="synthetic_fixture",
        rules=rules,
        review_manifest_sha256=sha256_file(review / "run_manifest.json"),
        acquisition_record_sha256=sha256_file(acq / RECORD_FILENAME),
        protocol_sha256=sha256_file(protocol),
        combinations=[
            dict(
                pair_id=item["pair_id"],
                receptor_id=item["receptor_id"],
                include_native_reference=False,
                component_classes=fx.component_classes(),
            )
        ],
    )
    plan.write_text(json.dumps(data))
    return dict(
        config=config, review=review, protocol=protocol, plan=plan, out=tmp_path / "prepared"
    )


def invoke(case):
    return main(["dock", "prepare", *[arg for k, v in case.items() for arg in ("--" + k, str(v))]])


@pytest.mark.parametrize("case", ["native_ligand", "literature"], indirect=True)
def test_success(case, capsys):
    rc = invoke(case)
    assert rc == 0, capsys.readouterr()
    root = case["out"]
    tasks = [json.loads(row) for row in (root / "dock_task.jsonl").read_bytes().splitlines()]
    assert len(tasks) == 2
    assert tasks[0]["task_id"] < tasks[1]["task_id"]
    for task in tasks:
        assert task["status"] == "prepared"
        folder = root / "tasks" / task["task_id"]
        assert sha256_file(folder / "box.json") == task["box_sha256"]
        for ref in task["input_files"].values():
            assert sha256_file(folder / ref["path"]) == ref["sha256"]

    def snapshot(root):
        return {
            p.relative_to(root).as_posix(): p.read_bytes()
            for p in root.rglob("*")
            if p.is_file() and p.name != "run_manifest.json"
        }

    before = snapshot(root)
    assert invoke(case) == 2
    assert snapshot(root) == before
    other = root.with_name("repeat")
    assert invoke(dict(case, out=other)) == 0
    assert snapshot(other) == before
    for directory in (root, other):
        manifest = json.loads((directory / "run_manifest.json").read_bytes())
        assert manifest["run_id"] == directory.name
        assert manifest["args"]["out"] == str(directory)
        for name in before:
            assert manifest["references"]["output:" + name] == sha256_file(directory / name)


def change(case, mode):
    plan = json.loads(case["plan"].read_bytes())
    protocol = json.loads(case["protocol"].read_bytes())
    choice = plan["combinations"][0]
    if mode == "box":
        for rule in protocol["box"]["by_site_evidence_type"].values():
            rule.update(padding_angstrom=0.5)
    elif mode == "template":
        ref = protocol["preparation"]["receptor"]["receptor_template_rule"]
        rule = next(r for r in plan["rules"] if r["rule_id"] == ref["rule_id"])
        template = case["plan"].parent / rule["path"]
        template.write_bytes(b"{}")
        rule["sha256"] = ref["content_sha256"] = sha256_file(template)
    elif mode == "native":
        choice["include_native_reference"] = True
    elif mode == "receptor":
        choice["component_classes"] = {}
    case["protocol"].write_text(json.dumps(protocol))
    plan["protocol_sha256"] = sha256_file(case["protocol"])
    case["plan"].write_text(json.dumps(plan))


@pytest.mark.parametrize("mode", ["box", "native", "template"])
def test_block(case, capsys, mode):
    change(case, mode)
    rc = invoke(case)
    assert rc == 3, capsys.readouterr()
    tasks = [json.loads(row) for row in (case["out"] / "dock_task.jsonl").read_bytes().splitlines()]
    blocked = [t for t in tasks if t["status"] == "blocked"]
    assert len(blocked) == 2
    assert len(tasks) == (4 if mode == "native" else 2)
    for task in blocked:
        assert not task["input_files"]
        assert task["reason_codes"] == [
            {
                "native": "unsupported_ligand",
                "box": "ligand_exceeds_box",
                "template": "preparation_failed",
            }[mode]
        ]
        assert (task["box_sha256"] is None) == (mode != "box")
    manifest = json.loads((case["out"] / "run_manifest.json").read_bytes())
    assert manifest["stage_status"] == "partial" and manifest["exit_code"] == 3


@pytest.mark.parametrize(
    "mode",
    [
        "pair",
        "rule",
        "review",
        "protocol",
        "frozen",
        "extra",
        "duplicate",
        "receptor",
        "parent",
        "path",
        "real",
    ],
)
def test_invalid(case, mode, capsys):
    plan = json.loads(case["plan"].read_bytes())
    if mode == "pair":
        plan["combinations"][0]["pair_id"] = "PAIR-ffffffffffff"
    elif mode == "duplicate":
        plan["combinations"] *= 2
    elif mode == "rule":
        (case["plan"].parent / plan["rules"][0]["path"]).write_bytes(b"drift")
    elif mode == "path":
        plan["rules"][0]["path"] = "../elsewhere"
    elif mode == "review":
        plan["review_manifest_sha256"] = "0" * 64
    elif mode == "parent":
        (case["review"] / "reviewed_receptors.jsonl").write_bytes(b"")
    elif mode == "protocol":
        plan["protocol_sha256"] = "f" * 64
    elif mode == "frozen":
        plan["acquisition_record_sha256"] = "0" * 64
    elif mode == "extra":
        plan["override"] = True
    elif mode == "real":
        plan["source_type"] = "researcher_record"
    else:
        change(case, mode)
        plan = json.loads(case["plan"].read_bytes())
    case["plan"].write_text(json.dumps(plan))
    assert invoke(case) == 2, capsys.readouterr()
    assert not case["out"].exists()
    assert not list(case["out"].parent.glob(".rnp-prepare-*"))


@pytest.mark.parametrize("mode", ["interrupt", "input", "output", "race", "before_manifest"])
def test_publication(case, monkeypatch, mode):
    from rnp.docking import prepare

    finish = prepare.finish

    def sabotage(stage, *args, **kwargs):
        if mode == "interrupt":
            raise OSError("disk full")
        if mode == "before_manifest":
            next(stage.rglob("*.sdf")).write_bytes(b"staged drift")
            return finish(stage, *args, **kwargs)
        audit = finish(stage, *args, **kwargs)
        if mode == "input":
            case["plan"].write_bytes(b"changed")
        elif mode == "output":
            (stage / "dock_task.jsonl").write_bytes(b"changed")
        else:
            case["out"].mkdir()
            (case["out"] / "keep").write_bytes(b"keep")
        return audit

    monkeypatch.setattr(prepare, "finish", sabotage)
    assert invoke(case) == 2
    if mode == "race":
        assert (case["out"] / "keep").read_bytes() == b"keep"
    else:
        assert not case["out"].exists()
    assert not list(case["out"].parent.glob(".rnp-prepare-*"))


def test_cli_missing_extra(case, monkeypatch, capsys):
    import sys

    monkeypatch.setitem(sys.modules, "meeko", None)
    assert invoke(case) == 2
    assert "extra 'dock'" in capsys.readouterr().err
    assert not case["out"].exists()


def test_missing_dock_extra(monkeypatch):
    import sys

    from rnp.docking.receptor_outputs import _check_toolchain
    from rnp.errors import InputError

    monkeypatch.setitem(sys.modules, "meeko", None)
    with pytest.raises(InputError, match="extra 'dock'"):
        _check_toolchain({})


def test_help(capsys):
    with pytest.raises(SystemExit) as result:
        main(["dock", "prepare", "--help"])
    assert result.value.code == 0
    help_text = capsys.readouterr().out
    for flag in ("--config", "--review", "--protocol", "--plan", "--out"):
        assert flag in help_text


def test_complete_native_reference(tmp_path, monkeypatch, capsys):
    pytest.importorskip("meeko")
    import dock_prepare_support as fixture

    # The mixed-status fixture omits the four hydrogens in its component dictionary.
    complete = fixture._CONTROL.replace(
        "LIG O1 O 0", "LIG O1 O 0\nLIG H1 H 0\nLIG H2 H 0\nLIG H3 H 0\nLIG H4 H 0"
    ).replace(
        "LIG C1 O1 SING N",
        "LIG C1 O1 SING N\nLIG C1 H1 SING N\nLIG C1 H2 SING N\nLIG C1 H3 SING N\nLIG O1 H4 SING N",
    )
    monkeypatch.setattr(fixture, "_CONTROL", complete)
    args = make_case(tmp_path, monkeypatch, capsys)
    change(args, "native")
    assert invoke(args) == 0, capsys.readouterr()
    root = args["out"]
    summary = json.loads((root / "dock_prepare_audit.json").read_bytes())["summary"]
    assert summary["prepared"] == 4 and summary["blocked"] == 0
    assert summary["roles"] == {"candidate": 2, "native_reference": 2}
    for folder in (root / "tasks").iterdir():
        task = json.loads((folder / "dock_task.json").read_bytes())
        ligand = json.loads((folder / "dock_ligand_preparation.json").read_bytes())
        crystal = ligand["outputs"]["crystal_reference"]
        if task["role"] == "native_reference":
            assert sha256_file(folder / crystal["path"]) == crystal["sha256"]
        else:
            assert crystal is None


def test_late_receptor_block(case, monkeypatch, capsys):
    import hashlib
    from dataclasses import replace

    import dock_receptor_crosscheck_support as cx

    from rnp.docking import receptor_integration as ri

    original = ri.prepare_receptor

    def shift(*args, **kwargs):
        prep = original(*args, **kwargs)
        raw = cx.shift_x(prep.pdb, chain="A", resnum=1, resname="ALA", atom_name="C", delta=0.02)
        prep.record["outputs"]["receptor_pdb"]["sha256"] = hashlib.sha256(raw).hexdigest()
        return replace(prep, pdb=raw)

    monkeypatch.setattr(ri, "prepare_receptor", shift)
    assert invoke(case) == 3, capsys.readouterr()
    root = case["out"]
    tasks = list(map(json.loads, (root / "dock_task.jsonl").read_bytes().splitlines()))
    assert len(tasks) == 2
    for task in tasks:
        assert "coordinate_mismatch_source_to_pdb" in task["reason_codes"]
        assert task["status"] == "blocked" and not task["input_files"]
    assert not list(root.rglob("receptor.pdb*"))


@pytest.mark.parametrize(
    "mode",
    [
        "seed_swap",
        "early_reason",
        "manifest",
        "alias",
        "linked_output",
        "empty_race",
        "rule_alias",
        "shared",
    ],
)
def test_independent_boundaries(case, monkeypatch, mode, capsys):
    import os

    from rnp.docking import prepare

    original = prepare._task
    finish = prepare.finish
    if mode == "early_reason":
        change(case, "native")
    if mode == "rule_alias":
        rule = json.loads(case["plan"].read_bytes())["rules"][0]
        alias = case["plan"].parent / rule["path"]
        first = alias.with_suffix(".first")
        second = alias.with_suffix(".second")
        alias.rename(first)
        second.write_bytes(first.read_bytes())
        alias.symlink_to(first)
    if mode == "alias":
        alias = case["plan"].with_name("alias.json")
        alias.symlink_to(case["plan"])
        case["plan"] = alias

    def task(*args):
        if mode == "seed_swap":
            args = (*args[:-1], 303 - args[-1])
        result = original(*args)
        row = result["dock_task"][0]
        if mode == "shared":
            kind = "dock_receptor_integration"
            result[kind][0]["declared_chains_sha256"] = "b" * 64
            path = args[0] / "tasks" / row["task_id"] / (kind + ".json")
            path.write_bytes(prepare._json(result[kind][0]))
        if mode == "early_reason" and row["status"] == "blocked":
            row["reason_codes"] = ["wrong_reason"]
            path = args[0] / "tasks" / row["task_id"] / "dock_task.json"
            path.write_bytes(prepare._json(row))
        return result

    def finalize(stage, *args, **kwargs):
        report = finish(stage, *args, **kwargs)
        if mode == "manifest":
            path = stage / "run_manifest.json"
            value = json.loads(path.read_bytes())
            value["inputs"] = []
            path.write_bytes(prepare._json(value))
        elif mode == "alias":
            alias.unlink()
            alias.symlink_to(case["protocol"])
        elif mode == "rule_alias":
            alias.unlink()
            alias.symlink_to(second)
        elif mode == "linked_output":
            path = next(stage.rglob("*.sdf"))
            other = stage.parent / "external.sdf"
            path.rename(other)
            path.symlink_to(other)
        return report

    exists = os.path.lexists

    def race(path):
        value = exists(path)
        if mode == "empty_race" and path == case["out"] and not value:
            path.mkdir()
        return value

    monkeypatch.setattr(prepare, "_task", task)
    monkeypatch.setattr(prepare, "finish", finalize)
    monkeypatch.setattr(os.path, "lexists", race)
    assert invoke(case) == 2, capsys.readouterr()
    if mode == "empty_race":
        assert not list(case["out"].iterdir())
    else:
        assert not case["out"].exists()
    assert not list(case["out"].parent.glob(".rnp-prepare-*"))
