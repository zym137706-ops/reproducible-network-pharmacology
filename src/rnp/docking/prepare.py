"""Strict offline synthetic M3.6 preparation. Every task has its own evidence namespace."""

from __future__ import annotations

import hashlib
import json
import os
import sys
import tempfile
from pathlib import Path

from ..config import load_config, validate_document
from ..errors import InputError
from ..provenance import sha256_file, utc_now_iso
from ..receptors.frozen import RECORD_FILENAME, open_acquisition
from ..strict_json import decode_object
from ..structures import chem
from ..structures.tables import read_rows
from ._prepare_audit import finish
from ._receptor_links import SUMMARY, digest
from .admission import REVIEW_AUDIT, REVIEWED_RECEPTORS, inspect_g10
from .integration import integrate_ligand_preparation
from .ligand import FrozenStructure, prepare_ligand
from .links import LINK_RECORD_SCHEMAS, check_links
from .pdbqt import write_ligand_pdbqt
from .protocol import protocol_id, validate_protocol
from .receptor_integration import integrate_receptor_preparation
from .receptor_outputs import _check_toolchain
from .search_box import build_search_box


def _json(value):
    return json.dumps(
        value, sort_keys=True, ensure_ascii=False, allow_nan=False, separators=(",", ":")
    ).encode()


def _hash(raw):
    return hashlib.sha256(raw).hexdigest()


def _read(path, hashes, expected=None):
    raw = path.read_bytes()
    actual = _hash(raw)
    if hashes.setdefault(path, actual) != actual or (expected is not None and actual != expected):
        raise InputError(f"{path}: SHA-256 differs from locked input")
    return raw


def _rules(plan, root, policy, hashes):
    files = {}
    for row in plan["rules"]:
        path = (root / row["path"]).resolve()
        key = row["rule_id"], row["rule_version"]
        if Path(row["path"]).is_absolute() or not path.is_relative_to(root) or key in files:
            raise InputError(f"invalid rule path or duplicate identity: {key}")
        files[key] = _read(path, hashes, row["sha256"])
    refs = [
        *policy["component_rules"].values(),
        *(v for k, v in policy.items() if k.endswith("_rule")),
    ]
    if not policy["receptor_template_rule"]:
        raise InputError("a bound receptor template is required")
    required = set()
    for ref in refs:
        if ref:
            key = ref["rule_id"], ref["rule_version"]
            required.add(key)
            if not files.get(key) or _hash(files[key]) != ref["content_sha256"]:
                raise InputError(f"missing or changed protocol rule {key}")
    if files.keys() != required:
        raise InputError("unexpected rule outside locked receptor policy")
    ref = policy["receptor_template_rule"]
    template = files.pop((ref["rule_id"], ref["rule_version"]))
    return files, template


def _chain(config, review, plan, hashes):
    manifest_path = review / "run_manifest.json"
    manifest = decode_object(
        _read(manifest_path, hashes, plan["review_manifest_sha256"]), str(manifest_path)
    )
    admission = inspect_g10(config, review)
    for item in manifest["inputs"]:
        path = Path(item["path"]).resolve()
        if hashes.setdefault(path, item["sha256"]) != item["sha256"]:
            raise InputError(f"{path}: inconsistent G10 digest")
    _read(review / REVIEW_AUDIT, hashes)
    rows = _read(review / REVIEWED_RECEPTORS, hashes).splitlines()
    reviewed = {}
    for line in rows:
        row = decode_object(line, "reviewed_receptors")
        reviewed[row["pair_id"], row["receptor_id"]] = row
    check = Path(manifest["args"]["receptors"]).resolve() / "run_manifest.json"
    if check not in hashes:
        raise InputError("G10 check manifest missing from frozen inputs")
    args = decode_object(_read(check, hashes), str(check))["args"]
    acquisition = Path(args["acquisition"]).resolve()
    frozen = open_acquisition(acquisition)
    if (
        frozen.record_sha256 != plan["acquisition_record_sha256"]
        or hashes.get(acquisition / RECORD_FILENAME) != frozen.record_sha256
    ):
        raise InputError("acquisition SHA-256 differs from plan or G10 parent")
    pair_path = Path(args["review"]).resolve() / "reviewed_pairs.tsv"
    tables = [path for path in hashes if path.name == "compound_structures.tsv"]
    if pair_path not in hashes or len(tables) != 1:
        raise InputError("G10 must bind reviewed pairs and one registered structure table")
    pairs = {row["pair_id"]: row for row in read_rows(pair_path)[1]}
    registry = read_rows(tables[0])[1]
    choices = {(r["pair_id"], r["receptor_id"]): r for r in plan["combinations"]}
    included = {(r["pair_id"], r["receptor_id"]): r for r in admission.admitted}
    if len(choices) != len(plan["combinations"]) or choices.keys() != included.keys():
        raise InputError("plan must cover each included G10 combination exactly once")
    return (
        frozen,
        [(included[k], choices[k], reviewed[k]["chain"], pairs[k[0]]) for k in sorted(included)],
        registry,
    )


def _registered(pair, registry):
    sid = pair["structure_id"]
    rows = [
        row
        for row in registry
        if sid and row["structure_id"] == sid and row["compound_id"] == pair["compound_id"]
    ]
    if (
        len(rows) != 1
        or rows[0]["structure_status"] != "registered"
        or pair["eligibility_status"] != "included"
    ):
        raise InputError(f"{pair['pair_id']}: no unique included registered structure")
    row = rows[0]
    try:
        info = chem.describe_smiles(row["smiles"])
    except chem.StructureError as exc:
        raise InputError(f"{sid}: invalid registered structure") from exc
    if info.inchikey != row["inchikey"] or info.stereo_status != row["stereo_status"]:
        raise InputError(f"{sid}: registry identity drift")
    return dict(
        ligand_source=dict(kind="registered_structure", structure_id=sid),
        registry=[
            dict(
                row,
                status="current",
                net_charge=str(info.net_charge),
                fragment_count=str(info.fragment_count),
            )
        ],
    )


def _native(item, frozen, hashes):
    entry = frozen.item(item["pdb_id"], item["target_uniprot"])
    ref = entry.files["structure"]
    path = (frozen.root / ref["file"]).resolve()
    raw = _read(path, hashes, ref["sha256"])
    source = dict(
        kind="frozen_control",
        structure_file_sha256=ref["sha256"],
        **{k: item[k] for k in ("pdb_id", "control_comp_id", "control_label_asym_id")},
    )
    return dict(ligand_source=source, frozen_structure=FrozenStructure(ref["file"], raw))


def _put(root, ref, raw):
    path = root / ref["path"]
    if not path.resolve().is_relative_to(root.resolve()) or _hash(raw) != ref["sha256"]:
        raise InputError(f"invalid preparation output {ref['path']}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("xb") as stream:
        stream.write(raw)
    if sha256_file(path) != ref["sha256"]:
        raise InputError(f"write verification failed for {path}")


def _task(stage, frozen, item, chain, receptor, kwargs, source, seed):
    protocol = kwargs["protocol"]
    prep = prepare_ligand(protocol, embedding_seed=seed, **source)
    lig = prep.record
    ids = {k: item[k] for k in ("pair_id", "receptor_id", "assembly_id", "pocket_id")}
    ids.update(
        {k: lig[k] for k in ("protocol_id", "ligand_source", "ligand_state_id", "conformer_id")}
    )
    role = (
        "candidate"
        if lig["ligand_source"]["kind"] == "registered_structure"
        else "native_reference"
    )
    task_id = "TASK-" + digest(ids)[:12]
    root = stage / "tasks" / task_id
    root.mkdir(parents=True)
    records = receptor.link_records()
    codes = set(receptor.reason_codes) | set(lig["reason_codes"])
    box_hash = None
    files = {}
    records["dock_ligand_preparation"] = [lig]
    if lig["status"] == "prepared":
        written = write_ligand_pdbqt(protocol, prep)
        package = dict(preparation=prep, pdbqt=written, source_atoms=prep.control_source_atoms)
        integrated = integrate_ligand_preparation(protocol, **package)
        records.update(integrated.link_records())
        lig = integrated.ligand_record
        codes.update(integrated.reason_codes)
        if not codes:
            site = []
            if item["site_evidence_type"] != "native_ligand":
                for row in item["site_residues"]:
                    if row["status"] != "observed" or row["name_matches"] is False:
                        raise InputError("site residue not confirmed by G10")
                    site.append(
                        dict(
                            label_asym_id=chain["label_asym_id"],
                            **{k: row[k] for k in ("residue", "auth_seq_num", "ins_code")},
                        )
                    )
            box = build_search_box(
                frozen.root,
                receptor=receptor,
                receptor_inputs=kwargs,
                pocket_id=item["pocket_id"],
                site_evidence_type=item["site_evidence_type"],
                residues=site,
                ligands=[package],
            )
            records = box.link_records()
            codes.update(box.reason_codes)
            box_hash = box.evidence["box_sha256"]
            _put(root, dict(path="box.json", sha256=box_hash), _json(box.record))
        if written.pdbqt is not None and lig["outputs"]["ligand_pdbqt"]:
            _put(root, lig["outputs"]["ligand_pdbqt"], written.pdbqt)
    for key, raw in prep.files.items():
        _put(root, lig["outputs"][key], raw)
    if receptor.status == "prepared":
        for key, raw in (("receptor_pdb", receptor.pdb), ("receptor_pdbqt", receptor.pdbqt)):
            _put(root, receptor.stages["dock_receptor_preparation"]["outputs"][key], raw)
    if not codes:
        files.update(receptor.stages["dock_receptor_preparation"]["outputs"])
        files.update({k: lig["outputs"][k] for k in ("ligand_sdf", "ligand_pdbqt")})
        raw = _json(records["dock_atom_mapping"][0])
        files["atom_map"] = dict(path="atom_map.json", sha256=_hash(raw))
        _put(root, files["atom_map"], raw)
    base = protocol["sampling"]["exhaustiveness"]
    task = dict(
        schema_version="1.0",
        task_id=task_id,
        role=role,
        **ids,
        box_sha256=box_hash,
        sampling_budget=dict(
            exhaustiveness=base,
            effective_exhaustiveness=base,
            oversize_multiplier=None,
            rounding=None,
        ),
        status="blocked" if codes else "prepared",
        reason_codes=sorted(codes),
        notices=[],
        input_files=files,
    )
    validate_document(task, "dock_task", task_id)
    # Early blockers have no box to resolve. Validate every available stage in that case.
    if box_hash:
        records["dock_task"] = [task]
    check_links(protocol, records)
    records["dock_task"] = [task]
    for kind, rows in records.items():
        if len(rows) != 1:
            raise InputError(f"{task_id}: ambiguous {kind}")
        (root / f"{kind}.json").write_bytes(_json(rows[0]))
    return records


def _check_batch(batch, item, receptor, source, seed, identity):
    """Bind each returned task to its requested slot even when blocked before boxing."""
    (task,) = batch["dock_task"]
    (ligand,) = batch["dock_ligand_preparation"]
    ids = {k: item[k] for k in ("pair_id", "receptor_id", "assembly_id", "pocket_id")}
    ids.update(
        protocol_id=identity,
        ligand_source=source,
        ligand_state_id=ligand["ligand_state_id"],
        conformer_id=ligand["conformer_id"],
    )
    key = "TASK-" + digest(ids)[:12]
    if (
        task["task_id"] != key
        or any(task[k] != v for k, v in ids.items())
        or ligand["embedding_seed"] != seed
        or ligand["ligand_source"] != source
        or ligand["protocol_id"] != identity
    ):
        raise InputError(f"{key}: task disagrees with combination, source or seed")
    for kind, rows in receptor.link_records().items():
        if digest(batch.get(kind)) != digest(rows):
            raise InputError(f"{key}: inconsistent shared receptor evidence: {kind}")
    codes = set(receptor.reason_codes) | set(ligand["reason_codes"])
    box = batch.get("dock_box_evidence", [])
    if bool(codes) == bool(box) or len(box) > 1:
        raise InputError(f"{key}: box availability disagrees with upstream blockers")
    if box:
        codes.update(box[0]["reason_codes"])
    if (
        task["reason_codes"] != sorted(codes)
        or task["status"] != ("blocked" if codes else "prepared")
        or task["box_sha256"] != (box[0]["box_sha256"] if box else None)
    ):
        raise InputError(f"{key}: task does not propagate preparation evidence")
    return key


def _verify_outputs(stage, batches, records, audit, seal):
    """Compare staged bytes to the computed records independently of the manifest."""
    expected = {}
    for key, batch in batches.items():
        root = stage / "tasks" / key
        for kind, rows in batch.items():
            expected[root / f"{kind}.json"] = _hash(_json(rows[0]))
        task = batch["dock_task"][0]
        if task["box_sha256"]:
            expected[root / "box.json"] = task["box_sha256"]
        for refs in (
            task["input_files"],
            batch[SUMMARY][0]["outputs"],
            batch["dock_ligand_preparation"][0]["outputs"],
        ):
            for ref in refs.values():
                if ref:
                    path = root / ref["path"]
                    if expected.setdefault(path, ref["sha256"]) != ref["sha256"]:
                        raise InputError(f"{path}: inconsistent file references")
    for kind, rows in records.items():
        expected[stage / f"{kind}.jsonl"] = _hash(b"".join(_json(row) + b"\n" for row in rows))
    report = stage / "dock_prepare_audit.json"
    if decode_object(report.read_bytes(), str(report)) != audit:
        raise InputError("staged audit differs from preparation")
    expected[report] = sha256_file(report)
    manifest_path = stage / "run_manifest.json"
    for path in stage.rglob("*"):
        if path.is_symlink() or (path.is_file() and path.stat().st_nlink != 1):
            raise InputError(f"{path}: linked output is not self-contained")
    manifest = decode_object(manifest_path.read_bytes(), str(manifest_path))
    if _json(manifest) != _json(seal):
        raise InputError("staged manifest differs from computed provenance")
    actual = {p: sha256_file(p) for p in stage.rglob("*") if p.is_file() and p != manifest_path}
    if actual != expected:
        raise InputError("staged output does not match preparation records")
    refs = {"output:" + p.relative_to(stage).as_posix(): value for p, value in actual.items()}
    if refs != {k: v for k, v in manifest["references"].items() if k.startswith("output:")}:
        raise InputError("staged files differ from manifest")


def _run(config, review, protocol_path, plan_path, out, stage):
    started = utc_now_iso()
    hashes = {config.path: config.sha256}
    plan = decode_object(_read(plan_path, hashes), str(plan_path))
    validate_document(plan, "dock_prepare_plan", str(plan_path))
    protocol = decode_object(
        _read(protocol_path, hashes, plan["protocol_sha256"]), str(protocol_path)
    )
    validate_protocol(protocol)
    if (
        protocol["confirmation_source"]["source_type"] != "synthetic_fixture"
        or protocol["box"]["oversize_policy"] != "block_over_threshold"
    ):
        raise InputError("require synthetic_fixture and block_over_threshold")
    policy = protocol["preparation"]["receptor"]
    rules, template = _rules(plan, plan_path.parent, policy, hashes)
    frozen, work, registry = _chain(config, review, plan, hashes)
    if any(out.resolve().is_relative_to(root) for root in (review, frozen.root)):
        raise InputError("cannot publish preparation inside review or acquisition")
    _check_toolchain(protocol)
    identity = protocol_id(protocol)
    batches = {}
    for item, choice, chain, pair in work:
        source = _registered(pair, registry)
        kwargs = dict(
            protocol=protocol,
            rule_bytes=rules,
            template_bytes=template,
            component_classes=choice["component_classes"],
            accession=item["target_uniprot"],
            declared_chains=[{k: chain[k] for k in ("entity_id", "label_asym_id", "auth_asym_id")}],
            **{
                k: item[k]
                for k in (
                    "pdb_id",
                    "assembly_id",
                    "receptor_id",
                    "control_comp_id",
                    "control_label_asym_id",
                )
            },
        )
        receptor = integrate_receptor_preparation(frozen.root, **kwargs)
        sources = [source]
        if choice["include_native_reference"]:
            sources.append(_native(item, frozen, hashes))
        for package in sources:
            for seed in protocol["preparation"]["ligand"]["embedding_seeds"]:
                batch = _task(stage, frozen, item, chain, receptor, kwargs, package, seed)
                key = _check_batch(batch, item, receptor, package["ligand_source"], seed, identity)
                if key in batches:
                    raise InputError(f"duplicate task {key}")
                batches[key] = batch
    if not batches:
        raise InputError("no synthetic tasks")
    records = {
        kind: [row for key in sorted(batches) for row in batches[key].get(kind, [])]
        for kind in LINK_RECORD_SCHEMAS
    }
    seal = {}
    audit = finish(
        stage,
        out,
        config,
        review,
        protocol,
        protocol_path,
        sorted(hashes),
        started,
        records,
        plan_path=plan_path,
        seal=seal,
    )
    _verify_outputs(stage, batches, records, audit, seal)
    # A rule symlink can change while its originally resolved file stays intact.
    if _rules(plan, plan_path.parent, policy, hashes) != (rules, template):
        raise InputError("rule bindings changed during preparation")
    if set(hashes) != {Path(i["path"]) for i in seal["inputs"]}:
        raise InputError("resolved input paths differ from manifest")
    for path, expected in hashes.items():
        if sha256_file(path) != expected:
            raise InputError(f"{path}: input changed during preparation")
    return dict(stage_status=audit["stage_status"], run_dir=str(out), summary=audit["summary"])


def _publish(stage, out):
    """Refuse replacement even if another process creates an empty destination."""
    if sys.platform == "linux":
        import ctypes

        rename = getattr(ctypes.CDLL(None, use_errno=True), "renameat2", None)
        if rename is None:
            raise InputError("atomic no-replace rename unavailable")
        # Linux AT_FDCWD and RENAME_NOREPLACE. Unsupported filesystems fail closed.
        if rename(-100, os.fsencode(stage), -100, os.fsencode(out), 1):
            error = ctypes.get_errno()
            raise OSError(error, os.strerror(error), str(out))
    elif os.name == "nt":
        stage.rename(out)
    else:
        raise InputError("atomic no-replace publication requires Linux or Windows")


def run_prepare(*, config, review, protocol, plan, out):
    """Publish one new sibling directory only after all checks and audit writes succeed."""
    out = Path(out).absolute()
    if out.exists() or out.is_symlink():
        raise InputError(f"refusing to overwrite {out}")
    try:
        paths = [Path(path).absolute() for path in (config, review, protocol, plan, out)]
        locked = [path.resolve() for path in paths]
        # Stage in the nearest existing ancestor. Invalid input creates no output parents.
        parent = next(p for p in out.parents if p.exists())
        with tempfile.TemporaryDirectory(prefix=".rnp-prepare-", dir=parent) as tmp:
            stage = Path(tmp)
            result = _run(
                load_config(locked[0]),
                *locked[1:4],
                locked[4],
                stage,
            )
            if os.path.lexists(out):
                raise InputError(f"refusing to overwrite {out}")
            if locked != [path.resolve() for path in paths]:
                raise InputError("preparation path changed during execution")
            locked[4].parent.mkdir(parents=True, exist_ok=True)
            _publish(stage, locked[4])
            return result
    except (OSError, ValueError, RecursionError) as exc:
        raise InputError(f"cannot prepare synthetic tasks: {exc}") from exc
