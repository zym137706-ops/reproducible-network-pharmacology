"""Synthetic frozen acquisition to M3.5. No network, Vina or real-system inputs."""

import copy
from dataclasses import replace

import dock_receptor_outputs_support as rx
import pytest
from dock_ligand_support import ligand_protocol, registered_source, registry_row

from rnp.docking import (
    build_search_box,
    check_links,
    integrate_receptor_preparation,
    prepare_ligand,
    replay_search_box,
    write_ligand_pdbqt,
)
from rnp.docking._receptor_links import digest
from rnp.errors import InputError

pytest.importorskip("meeko")

SITE = dict(label_asym_id="A", auth_seq_num=1, ins_code="", residue="ALA")


def ligand(protocol, seed):
    prep = prepare_ligand(
        protocol,
        registered_source("STR0001"),
        embedding_seed=seed,
        registry=[registry_row("CCO", "STR0001")],
    )
    return dict(preparation=prep, pdbqt=write_ligand_pdbqt(protocol, prep))


@pytest.fixture(scope="module")
def frozen(tmp_path_factory):
    return rx.realistic_frozen_directory(tmp_path_factory.mktemp("box"))


def inputs(directory, padding=6):
    kw = rx.default_inputs(directory)
    kw.pop("component_candidate")
    kw.pop("residue_candidate")
    p = kw["protocol"]
    p["preparation"]["ligand"] = ligand_protocol()["preparation"]["ligand"]
    p["box"].update(
        oversize_policy="block_over_threshold",
        oversize_exhaustiveness_multiplier=None,
        oversize_exhaustiveness_rounding=None,
        max_side_angstrom=40,
    )
    for rule in p["box"]["by_site_evidence_type"].values():
        rule.update(padding_angstrom=padding, ligand_clearance_angstrom=2)
    return dict(
        receptor_inputs=kw,
        receptor=integrate_receptor_preparation(directory, **kw),
        pocket_id="P1",
        site_evidence_type="native_ligand",
        ligands=[ligand(p, 101)],
    )


@pytest.fixture(scope="module")
def baseline(frozen):
    args = inputs(frozen)
    return args, build_search_box(frozen, **args)


def test_native_hand_computed(frozen, baseline):
    args, box = baseline
    assert box.status == "prepared" and box.reason_codes == ()
    assert box.record["center_angstrom"] == dict(x=66.5, y=133, z=199.5)
    assert box.record["size_angstrom"] == dict(x=13, y=14, z=15)
    assert [r["atom_id"] for r in box.record["basis"]["atoms"]] == ["C1", "O1"]
    fit = box.record["ligand_accommodation_checks"][0]
    assert fit["extent_angstrom"] == dict(x=2.529, y=1.354, z=0.634)
    assert fit["remaining_clearance_angstrom"] == dict(x=3.2355, y=4.323, z=5.183)
    assert replay_search_box(frozen, candidate=box, **args) == box


@pytest.mark.parametrize("kind", ["literature", "pocket_detection"])
def test_site_source_heavy_atoms(frozen, baseline, kind):
    args = dict(baseline[0], site_evidence_type=kind, residues=[SITE])
    box = build_search_box(frozen, **args)
    assert box.record["center_angstrom"] == dict(x=0.68, y=-0.0545, z=-0.365)
    assert box.record["size_angstrom"] == dict(x=15.45, y=14.283, z=13.366)
    assert {a["atom_id"] for a in box.record["basis"]["atoms"]} == {"C", "CA", "CB", "N", "O"}
    assert replay_search_box(frozen, candidate=box, **args) == box
    records = box.link_records()
    records["dock_box"][0]["basis"]["atoms"][0]["x_angstrom"] += 1
    with pytest.raises(InputError):
        check_links(args["receptor_inputs"]["protocol"], records)


@pytest.mark.parametrize(
    "residues",
    [
        [],
        [SITE, SITE],
        [dict(SITE, residue="HIS")],
        [dict(SITE, label_asym_id="L")],
        [dict(SITE, ins_code="X")],
        [dict(SITE, auth_seq_num=True)],
    ],
)
def test_bad_site(frozen, baseline, residues):
    with pytest.raises(InputError):
        build_search_box(
            frozen, **dict(baseline[0], site_evidence_type="literature", residues=residues)
        )


@pytest.mark.parametrize(
    "padding,reason",
    [
        (13.5, None),
        (13.5005, "box_oversize_blocked"),
        (18.5, "box_oversize_blocked"),
        (18.5005, "box_exceeds_max_side"),
        (0.5, "ligand_exceeds_box"),
    ],
)
def test_block_and_replay(frozen, padding, reason):
    args = inputs(frozen, padding)
    box = build_search_box(frozen, **args)
    assert box.status == ("blocked" if reason else "prepared")
    assert box.reason_codes == ((reason,) if reason else ())
    if padding == 0.5:
        fit = box.record["ligand_accommodation_checks"][0]
        assert fit["status"] == "exceeds_box" and fit["exceeding_axes"] == ["x", "y", "z"]
    assert replay_search_box(frozen, candidate=box, **args) == box


@pytest.mark.parametrize(
    "field",
    ["center", "size", "fit", "digest", "status", "missing", "duplicate", "coverage", "source"],
)
def test_reject_rehashed_conflicts(baseline, field):
    args, box = baseline
    records = box.link_records()
    b = records["dock_box"][0]
    e = records["dock_box_evidence"][0]
    if field in ("center", "size"):
        b[field + "_angstrom"]["x"] += 0.01
    elif field == "fit":
        b["ligand_accommodation_checks"][0]["remaining_clearance_angstrom"]["y"] = 10
    elif field == "digest":
        e["ligands_sha256"] = "0" * 64
    elif field == "status":
        e.update(status="blocked", reason_codes=["ligand_exceeds_box"])
    elif field == "missing":
        del records["dock_box_evidence"]
    elif field == "duplicate":
        records["dock_box_evidence"].append(e)
    elif field == "coverage":
        b["ligand_accommodation_checks"].clear()
    else:
        e["assembly_id"] = "99"
    e["box_sha256"] = digest(b)
    with pytest.raises(InputError):
        check_links(args["receptor_inputs"]["protocol"], records)


def test_consistent_translation_requires_original_replay(frozen, baseline):
    args, box = baseline
    bad = copy.deepcopy(box)
    for atom in bad.record["basis"]["atoms"]:
        atom["x_angstrom"] += 1
    bad.record["center_angstrom"]["x"] += 1
    bad.evidence["box_sha256"] = digest(bad.record)
    check_links(args["receptor_inputs"]["protocol"], bad.link_records())
    with pytest.raises(InputError, match="differs from replay"):
        replay_search_box(frozen, candidate=bad, **args)


def test_conformer_order_and_duplicate(frozen, baseline):
    args = baseline[0]
    pair = [*args["ligands"], ligand(args["receptor_inputs"]["protocol"], 202)]
    one = build_search_box(frozen, **dict(args, ligands=pair))
    assert len(one.record["ligand_accommodation_checks"]) == 2
    assert one == build_search_box(frozen, **dict(args, ligands=pair[::-1]))
    with pytest.raises(InputError, match="duplicate"):
        build_search_box(frozen, **dict(args, ligands=pair[:1] * 2))


def test_upstream_drift(frozen, baseline):
    args, box = baseline
    receptor = args["receptor"]
    with pytest.raises(InputError):
        replay_search_box(
            frozen, candidate=box, **dict(args, receptor=replace(receptor, pdb=receptor.pdb + b" "))
        )
    package = args["ligands"][0]
    written = package["pdbqt"]
    altered = dict(package, pdbqt=replace(written, pdbqt=written.pdbqt + b" "))
    with pytest.raises(InputError):
        replay_search_box(frozen, candidate=box, **dict(args, ligands=[altered]))


def test_blocked_receptor(frozen, baseline):
    args = baseline[0]
    kw = dict(args["receptor_inputs"], template_bytes=b"wrong")
    blocked = integrate_receptor_preparation(frozen, **kw)
    with pytest.raises(InputError, match="blocked receptor"):
        build_search_box(frozen, **dict(args, receptor=blocked, receptor_inputs=kw))


@pytest.mark.parametrize("kind", ["dock_cross_check", "dock_atom_mapping", "dock_pdbqt_rebuild"])
def test_incomplete_ligand_evidence(baseline, kind):
    args, box = baseline
    records = box.link_records()
    del records[kind]
    with pytest.raises(InputError):
        check_links(args["receptor_inputs"]["protocol"], records)


def test_no_sampling_fallback(frozen, baseline):
    args = baseline[0]
    kw = copy.deepcopy(args["receptor_inputs"])
    kw["protocol"]["box"].update(
        oversize_policy="increase_exhaustiveness",
        oversize_exhaustiveness_multiplier=2.0,
        oversize_exhaustiveness_rounding="ceiling",
    )
    with pytest.raises(InputError, match="block_over_threshold"):
        build_search_box(frozen, **dict(args, receptor_inputs=kw))


def test_both_blockers(frozen):
    args = inputs(frozen, 14)
    kw = args["receptor_inputs"]
    p = kw["protocol"]
    p["box"]["by_site_evidence_type"]["native_ligand"]["ligand_clearance_angstrom"] = 15
    args.update(receptor=integrate_receptor_preparation(frozen, **kw), ligands=[ligand(p, 101)])
    box = build_search_box(frozen, **args)
    assert box.reason_codes == ("box_oversize_blocked", "ligand_exceeds_box")
