"""Version metadata stays aligned for an unreleased release candidate."""

from __future__ import annotations

import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import sysconfig
from pathlib import Path

import yaml

import rnp

ROOT = Path(__file__).resolve().parents[2]
EXPECTED_VERSION = "0.4.0-alpha.1"


def _project_version() -> str:
    text = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    section = re.search(r"(?ms)^\[project\]\s*\n(.*?)(?=^\[|\Z)", text)
    assert section is not None
    versions = re.findall(r'(?m)^version\s*=\s*"([^"]+)"\s*$', section.group(1))
    assert len(versions) == 1
    return versions[0]


def _editable_package_version() -> str:
    text = (ROOT / "uv.lock").read_text(encoding="utf-8")
    blocks = text.split("[[package]]")
    matches = [
        block
        for block in blocks
        if re.search(
            r'(?m)^name = "reproducible-network-pharmacology"\s*$',
            block,
        )
    ]
    assert len(matches) == 1
    block = matches[0]
    assert re.search(r'(?m)^source = \{ editable = "\." \}\s*$', block)
    versions = re.findall(r'(?m)^version = "([^"]+)"\s*$', block)
    assert len(versions) == 1
    return versions[0]


def _cli_command() -> list[str]:
    script = Path(sysconfig.get_path("scripts")) / ("rnp.exe" if os.name == "nt" else "rnp")
    if script.is_file():
        return [str(script), "--version"]
    located = shutil.which("rnp")
    if located:
        return [located, "--version"]
    return [sys.executable, "-m", "rnp.cli", "--version"]


def test_pyproject_and_source_declare_the_candidate_version() -> None:
    source = (ROOT / "src" / "rnp" / "__init__.py").read_text(encoding="utf-8")
    versions = re.findall(r'(?m)^__version__\s*=\s*"([^"]+)"\s*$', source)
    assert versions == [EXPECTED_VERSION]
    assert _project_version() == EXPECTED_VERSION
    assert rnp.__version__ == EXPECTED_VERSION


def test_uv_lock_pins_the_editable_candidate_version() -> None:
    assert _editable_package_version() == EXPECTED_VERSION


def test_citation_declares_the_unreleased_candidate_without_release_date() -> None:
    citation = yaml.safe_load((ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert citation["version"] == EXPECTED_VERSION
    assert "date-released" not in citation


def test_installed_metadata_and_cli_report_the_candidate_version() -> None:
    assert importlib.metadata.version("reproducible-network-pharmacology") == EXPECTED_VERSION
    completed = subprocess.run(
        _cli_command(),
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert completed.stdout.strip() == f"rnp {EXPECTED_VERSION}"
