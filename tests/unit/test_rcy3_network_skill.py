"""Contract checks for the in-repo RCy3 companion skill."""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SKILL_DIR = REPO_ROOT / "skills" / "rcy3-network-drafts"
SKILL = SKILL_DIR / "SKILL.md"
RENDERER = SKILL_DIR / "scripts" / "render_drafts.R"


def test_skill_files_exist() -> None:
    assert SKILL.is_file()
    assert RENDERER.is_file()


def test_skill_documents_the_manifest_contract() -> None:
    text = SKILL.read_text(encoding="utf-8")
    for token in ("type_map", "cyrest_host", "cyrest_port", "manifest.tsv"):
        assert token in text


def test_renderer_reads_type_map_and_cyrest_from_manifest() -> None:
    text = RENDERER.read_text(encoding="utf-8")
    for token in (
        "parse_type_map",
        "row_api",
        "type_map",
        "cyrest_host",
        "cyrest_port",
        "discreteMapping",
    ):
        assert token in text


def test_renderer_does_not_include_legacy_shape_inference_or_fixed_api() -> None:
    text = RENDERER.read_text(encoding="utf-8")
    for forbidden in ("VEE", "HEXAGON", "127.0.0.1", "1234"):
        assert forbidden not in text
