"""Strict JSON decoding for shared parent-stage audits."""

from __future__ import annotations

from pathlib import Path

import pytest

from rnp.analysis.parents import load_parent_audit
from rnp.errors import InputError
from rnp.provenance import write_json

DIGEST = "a" * 64


def _audit(status: str = "complete") -> dict:
    return {
        "schema_version": "1.1",
        "generated_by": "rnp network build",
        "stage_status": status,
        "config": {"path": "config.yaml", "sha256": DIGEST},
        "disease_label": "fictional disease",
        "inputs": {
            "intersect_dir": "intersect",
            "edges_sha256": DIGEST,
            "intersection_sha256": DIGEST,
            "disease_sha256": DIGEST,
            "compounds_sha256": DIGEST,
        },
        "parents": [],
        "groups": {},
    }


def _write(tmp_path: Path, status: str = "complete") -> Path:
    path = tmp_path / "network_audit.json"
    write_json(path, _audit(status))
    return path


def _replace(path: Path, old: bytes, new: bytes) -> None:
    raw = path.read_bytes()
    assert old in raw
    path.write_bytes(raw.replace(old, new, 1))


def _load(path: Path, *, allow_partial: bool = False):
    return load_parent_audit(
        path, "network", stage_name="network", allow_partial=allow_partial
    )


@pytest.mark.parametrize(
    ("old", "new", "key"),
    [
        (
            b'  "stage_status": "complete",',
            b'  "stage_status": "complete",\n  "stage_status": "empty",',
            "stage_status",
        ),
        (
            b'    "path": "config.yaml",',
            b'    "path": "config.yaml",\n    "path": "other.yaml",',
            "path",
        ),
    ],
    ids=["root", "nested"],
)
def test_duplicate_keys_are_refused(tmp_path, old, new, key):
    path = _write(tmp_path)
    _replace(path, old, new)
    with pytest.raises(InputError) as caught:
        _load(path)
    text = " ".join([str(caught.value), *caught.value.details])
    assert str(path) in text
    assert "not strict JSON" in text
    assert f"duplicate JSON key '{key}'" in text


@pytest.mark.parametrize(
    ("literal", "detail"),
    [
        ("NaN", "invalid JSON constant NaN"),
        ("Infinity", "invalid JSON constant Infinity"),
        ("1e400", "non-finite JSON number 1e400"),
    ],
)
def test_non_finite_numbers_are_refused(tmp_path, literal, detail):
    path = _write(tmp_path)
    old = b'"disease_label": "fictional disease"'
    new = f'"disease_label": {literal}'.encode()
    _replace(path, old, new)
    with pytest.raises(InputError) as caught:
        _load(path)
    text = " ".join([str(caught.value), *caught.value.details])
    assert str(path) in text
    assert "not strict JSON" in text
    assert detail in text


def test_invalid_utf8_is_refused(tmp_path):
    path = _write(tmp_path)
    _replace(path, b"fictional disease", b"fictional \xffdisease")
    with pytest.raises(InputError) as caught:
        _load(path)
    text = " ".join([str(caught.value), *caught.value.details])
    assert str(path) in text
    assert "is not UTF-8" in text


def test_non_object_root_is_refused(tmp_path):
    path = tmp_path / "network_audit.json"
    path.write_bytes(b"[]\n")
    with pytest.raises(InputError) as caught:
        _load(path)
    text = " ".join([str(caught.value), *caught.value.details])
    assert str(path) in text
    assert "must contain one JSON object" in text


def test_complete_audit_still_loads(tmp_path):
    path = _write(tmp_path)
    audit, override = _load(path)
    assert audit == _audit()
    assert override is False


def test_non_complete_audit_is_refused_unless_allow_partial(tmp_path):
    path = _write(tmp_path, "empty")
    with pytest.raises(InputError, match="not 'complete'") as caught:
        _load(path)
    assert any("--allow-partial" in detail for detail in caught.value.details)
    audit, override = _load(path, allow_partial=True)
    assert audit == _audit("empty")
    assert override is True


def test_missing_audit_still_reports_not_found(tmp_path):
    path = tmp_path / "missing_audit.json"
    with pytest.raises(InputError, match="audit not found"):
        _load(path)
