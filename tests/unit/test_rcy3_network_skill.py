"""Contract checks for the in-repo RCy3 companion skill."""

from __future__ import annotations

from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SKILL_DIR = REPO_ROOT / "skills" / "rcy3-network-drafts"
SKILL = SKILL_DIR / "SKILL.md"
RENDERER = SKILL_DIR / "scripts" / "render_drafts.R"
PREFLIGHT = SKILL_DIR / "scripts" / "preflight.R"
DOC_FIGURES = REPO_ROOT / "docs" / "network-figures.md"
DOC_ACCEPTANCE = REPO_ROOT / "docs" / "network-figures-acceptance.md"


def test_skill_files_exist() -> None:
    assert SKILL.is_file()
    assert RENDERER.is_file()
    assert PREFLIGHT.is_file()


def test_skill_documents_the_manifest_contract() -> None:
    text = SKILL.read_text(encoding="utf-8")
    for token in ("type_map", "cyrest_host", "cyrest_port", "manifest.tsv", "不可字节复现"):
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


def test_renderer_and_preflight_refuse_cleanly_without_cytoscape_or_rcy3() -> None:
    renderer = RENDERER.read_text(encoding="utf-8")
    preflight = PREFLIGHT.read_text(encoding="utf-8")
    for token in ("requireNamespace", "require_cytoscape", "RENDER_REFUSED", "tryCatch"):
        assert token in renderer
    assert renderer.index("require_cytoscape") < renderer.index("dir.create(out)")
    for token in ("requireNamespace", "PREFLIGHT_BLOCKED", "Cytoscape", "tryCatch"):
        assert token in preflight


def test_docs_declare_non_byte_reproducible_figures_and_stay_deidentified() -> None:
    for doc in (DOC_FIGURES, DOC_ACCEPTANCE):
        text = doc.read_text(encoding="utf-8")
        assert "不可字节复现" in text
        assert "唯一事实来源" in text
        for forbidden in ("HQJS", "KOA", "C:\\DSH", "D:\\templates", "D:\\audited"):
            assert forbidden not in text


def test_renderer_does_not_include_legacy_shape_inference_or_fixed_api() -> None:
    text = RENDERER.read_text(encoding="utf-8")
    for forbidden in ("VEE", "HEXAGON", "127.0.0.1", "1234"):
        assert forbidden not in text
