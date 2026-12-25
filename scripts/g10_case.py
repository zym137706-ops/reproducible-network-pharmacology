"""Prepare blank G10 forms and run one explicit offline review step at a time."""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from rnp.cli import main as cli
from rnp.config import load_schema, validate_document
from rnp.errors import InputError
from rnp.io.tables import read_table, write_table
from rnp.output import staged_output
from rnp.provenance import sha256_file, write_json

STAGES = {
    "pairs": ("pairs nominate", ["candidate_pairs.tsv"]),
    "pairs_review": ("pairs review", ["reviewed_pairs.tsv"]),
    "receptors": ("receptors check", ["receptor_records.jsonl", "residue_map.tsv"]),
    "receptors_review": ("receptors review", ["reviewed_receptors.jsonl"]),
}


def run(*args):
    code = cli(list(map(str, args)))
    if code:
        raise SystemExit(code)


def read(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require(ok, path):
    if not ok:
        raise SystemExit(f"Incomplete stage or inconsistent snapshot: {path}")


def verify(root, config, stage, bindings):
    folder = root / stage
    command, outputs = STAGES[stage]
    run("manifest", "--run-dir", folder, "--check-inputs")
    manifest = read(folder / "run_manifest.json")
    audit = read(folder / f"{stage}_audit.json")
    validate_document(audit, f"{stage}_audit", str(folder))
    require(
        manifest["command"] == command
        and manifest["stage_status"] == audit["stage_status"] == "complete"
        and manifest["inputs"] == audit["inputs"]
        and manifest["parents"] == audit["parents"]
        and audit["config"]["sha256"] == sha256_file(config),
        folder,
    )
    for key, path in dict(bindings, config=config, out=folder).items():
        require(manifest["args"][key] == str(path), path)
    for name in outputs:
        path = folder / name
        require(sha256_file(path) == audit[path.stem + "_sha256"], path)
    return audit


def require_new(path):
    if path.exists() or path.is_symlink():
        raise SystemExit(f"Refusing to overwrite {path}")


def draft(path, schema, rows):
    require_new(path)
    write_table(path, rows, list(load_schema(schema)["properties"]))


def evidence(row):
    return {key: row.get(key, "") for key in load_schema("receptor_evidence")["required"]}


def main(argv=None):
    try:
        return workflow(argv)
    except InputError as exc:
        raise SystemExit(exc.render()) from exc
    except (OSError, ValueError, KeyError) as exc:
        raise SystemExit(f"Invalid case files: {exc}") from exc


def workflow(argv):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "action", choices=["prepare", "review-pairs", "check", "review-receptors", "verify"]
    )
    parser.add_argument("root", type=Path)
    parser.add_argument("frozen", type=Path)
    parser.add_argument("--config", type=Path)
    args = parser.parse_args(argv)
    root, frozen = args.root.resolve(), args.frozen.resolve()
    config = (args.config or root / "run.yaml").resolve()
    forms = root / "forms"
    pairs = forms / "pair_decisions.tsv"
    requests = forms / "receptor_requests.tsv"
    decisions = forms / "receptor_decisions.tsv"
    run("acquire", "--verify", frozen)
    audit = verify(root, config, "pairs", {})
    for parent in audit["parents"]:
        run("manifest", "--run-dir", parent["dir"], "--check-inputs")
        path = Path(parent["dir"]) / parent["audit"]
        require(sha256_file(path) == parent["audit_sha256"], path)
    if args.action == "prepare":
        require_new(forms)
        rows = read_table(root / "pairs/candidate_pairs.tsv")
        with staged_output(forms) as work:
            draft(
                work / pairs.name,
                "pair_review_input_row",
                [
                    dict(
                        pair_id=r["pair_id"], candidate_pairs_sha256=audit["candidate_pairs_sha256"]
                    )
                    for r in rows
                    if r["eligibility_status"] == "needs_review"
                ],
            )
            draft(work / "receptor_requests.template.tsv", "receptor_request_row", [])
            draft(work / "receptor_decisions.template.tsv", "receptor_review_input_row", [])
            write_json(work / "receptor_evidence.template.json", evidence({}))
        return 0

    pair_args = dict(pairs=root / "pairs", decisions=pairs)
    check_args = dict(review=root / "pairs_review", requests=requests, acquisition=frozen)
    review_args = dict(receptors=root / "receptors", decisions=decisions)

    def execute(stage, bindings, out):
        options = [value for k, v in bindings.items() for value in ("--" + k, v)]
        run(*STAGES[stage][0].split(), "--config", config, *options, "--out", out)

    if args.action == "review-pairs":
        require_new(requests)
        execute("pairs_review", pair_args, root / "pairs_review")
    audit = verify(root, config, "pairs_review", pair_args)
    if args.action == "review-pairs":
        rows = read_table(root / "pairs_review/reviewed_pairs.tsv")
        draft(
            requests,
            "receptor_request_row",
            [
                dict(pair_id=r["pair_id"], reviewed_pairs_sha256=audit["reviewed_pairs_sha256"])
                for r in rows
                if r["eligibility_status"] == "included"
            ],
        )
        return 0

    if args.action == "check":
        require_new(decisions)
        require_new(forms / "evidence")
        execute("receptors", check_args, root / "receptors")
    audit = verify(root, config, "receptors", check_args)
    if args.action == "check":
        records = root / "receptors/receptor_records.jsonl"
        rows = []
        with staged_output(forms / "evidence") as work:
            for line in records.read_text(encoding="utf-8").splitlines():
                record = json.loads(line)
                if record["eligibility_status"] != "needs_review":
                    continue
                row = {k: record[k] for k in ("pair_id", "receptor_id")}
                row.update({k: audit[k] for k in ("receptor_records_sha256", "residue_map_sha256")})
                rows.append(row)
                name = f"{row['pair_id']}_{row['receptor_id']}.json"
                document = evidence(row)
                if record["construct_review"]["conflict_count"]:
                    document["sequence_conflict_assessment"] = ""
                write_json(work / name, document)
        draft(decisions, "receptor_review_input_row", rows)
        return 0

    if args.action == "review-receptors":
        execute("receptors_review", review_args, root / "receptors_review")
    audit = verify(root, config, "receptors_review", review_args)
    if args.action == "verify":
        # Replay the complete CLI chain and compare the final decision audit, including evidence.
        with TemporaryDirectory() as tmp:
            replay = Path(tmp) / "receptors_review"
            execute("receptors_review", review_args, replay)
            require(read(replay / "receptors_review_audit.json") == audit, replay)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
