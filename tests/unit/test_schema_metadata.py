"""Global metadata contracts for every schema under ``schemas/``."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest
from jsonschema import Draft202012Validator

BASE_ID = "https://github.com/zym137706-ops/reproducible-network-pharmacology/schemas/"
SCHEMA_DIR = Path(__file__).resolve().parents[2] / "schemas"
SCHEMA_FILES = sorted(SCHEMA_DIR.rglob("*.schema.json"))


def load_raw(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def test_schema_directory_contains_json_schemas():
    assert SCHEMA_FILES


@pytest.mark.parametrize("path", SCHEMA_FILES, ids=lambda path: path.name)
def test_every_schema_has_the_repository_id_and_passes_draft_2020_12_metaschema(path: Path):
    schema = load_raw(path)
    Draft202012Validator.check_schema(schema)

    assert schema.get("$schema") == "https://json-schema.org/draft/2020-12/schema"
    schema_id = schema.get("$id")
    assert isinstance(schema_id, str)
    assert schema_id.strip()
    assert schema_id == f"{BASE_ID}{path.relative_to(SCHEMA_DIR).as_posix()}"


def test_every_schema_id_is_unique():
    schema_ids = [load_raw(path).get("$id") for path in SCHEMA_FILES]
    duplicates = [schema_id for schema_id, count in Counter(schema_ids).items() if count > 1]
    assert duplicates == []
