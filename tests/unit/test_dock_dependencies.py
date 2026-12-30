"""Plumbing, lock integrity and import isolation for the optional ``dock`` extra."""

from __future__ import annotations

import importlib.metadata
import re
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
PYPROJECT = ROOT / "pyproject.toml"
UV_LOCK = ROOT / "uv.lock"
TUNA_INDEX = "https://pypi.tuna.tsinghua.edu.cn/simple"
PYTHON_312 = "python_version >= '3.12'"
PYTHON_312_FULL = "python_full_version >= '3.12'"
DOCK_NAMES = ("gemmi", "meeko", "rdkit", "scipy", "tqdm")


def _pyproject() -> str:
    return PYPROJECT.read_text(encoding="utf-8")


def _lock() -> str:
    return UV_LOCK.read_text(encoding="utf-8")


def _optional_group(text: str, name: str) -> list[str]:
    section = re.search(
        r"^\[project\.optional-dependencies\]\n(.*?)(?=^\[)",
        text,
        re.S | re.M,
    )
    assert section is not None
    group = re.search(
        rf"^{re.escape(name)}\s*=\s*\[(.*?)\]",
        section.group(1),
        re.S | re.M,
    )
    assert group is not None, f"missing optional dependency group {name!r}"
    return re.findall(r'"([^"]+)"', group.group(1))


def _lock_packages(lock: str, name: str) -> list[str]:
    blocks = re.findall(
        r"(?ms)^\[\[package\]\]\n.*?(?=^\[\[package\]\]\n|\Z)",
        lock,
    )
    return [
        block
        for block in blocks
        if re.search(rf'^name = "{re.escape(name)}"$', block, re.M)
    ]


def _one_lock_package(lock: str, name: str) -> str:
    blocks = _lock_packages(lock, name)
    assert len(blocks) == 1, f"expected one lock entry for {name}, found {len(blocks)}"
    return blocks[0]


def test_default_and_chem_extras_keep_python_310_support():
    text = _pyproject()
    assert re.search(r'^requires-python = ">=3\.10"$', text, re.M)
    defaults = re.search(r"^dependencies = \[(.*?)\]", text, re.S | re.M)
    assert defaults is not None
    assert re.findall(r'"([^"]+)"', defaults.group(1)) == [
        "openpyxl>=3.1",
        "jsonschema>=4.21",
        "PyYAML>=6.0",
    ]
    assert _optional_group(text, "dev") == ["pytest>=8.0", "ruff>=0.5"]
    assert _optional_group(text, "chem") == ["rdkit>=2026.3.1,<2027"]


def test_dock_extra_is_complete_pinned_and_limited_to_python_312_or_newer():
    text = _pyproject()
    dock = _optional_group(text, "dock")
    assert dock == [
        f"rdkit>=2026.3.1,<2027; {PYTHON_312}",
        f"meeko==0.9.0; {PYTHON_312}",
        f"scipy==1.18.1; {PYTHON_312}",
        f"gemmi==0.7.5; {PYTHON_312}",
        f"tqdm==4.70.2; {PYTHON_312}",
    ]
    assert all(PYTHON_312 in requirement for requirement in dock)
    rendered = "\n".join(dock)
    assert "sys_platform" not in rendered
    assert "platform_system" not in rendered
    assert "platform_machine" not in rendered


def test_lock_uses_tuna_and_pins_the_complete_dock_extra():
    lock = _lock()
    assert set(re.findall(r'registry = "([^"]+)"', lock)) == {TUNA_INDEX}
    expected = {
        "gemmi": "0.7.5",
        "meeko": "0.9.0",
        "rdkit": "2026.9.1",
        "scipy": "1.18.1",
        "tqdm": "4.70.2",
    }
    for name, version in expected.items():
        block = _one_lock_package(lock, name)
        assert re.search(rf'^version = "{re.escape(version)}"$', block, re.M)
        assert f'source = {{ registry = "{TUNA_INDEX}" }}' in block

    root = _one_lock_package(lock, "reproducible-network-pharmacology")
    dock = re.search(r"^dock = \[\n(.*?)^\]$", root, re.S | re.M)
    assert dock is not None
    entries = dict(
        re.findall(
            r'\{ name = "([^"]+)", marker = "([^"]+)" \}',
            dock.group(1),
        )
    )
    assert entries == {name: PYTHON_312_FULL for name in DOCK_NAMES}

    metadata = re.search(
        r"^\[package\.metadata\]\n(.*?)(?=^\[\[package\]\]|\Z)",
        root,
        re.S | re.M,
    )
    assert metadata is not None
    requirements = {
        (name, marker): specifier
        for name, marker, specifier in re.findall(
            r'\{ name = "([^"]+)", marker = "([^"]+)", specifier = "([^"]+)" \}',
            metadata.group(1),
        )
    }
    dock_marker = f"{PYTHON_312_FULL} and extra == 'dock'"
    assert requirements[("rdkit", "extra == 'chem'")] == ">=2026.3.1,<2027"
    for name, specifier in {
        "rdkit": ">=2026.3.1,<2027",
        "meeko": "==0.9.0",
        "scipy": "==1.18.1",
        "gemmi": "==0.7.5",
        "tqdm": "==4.70.2",
    }.items():
        assert requirements[(name, dock_marker)] == specifier
    assert 'provides-extras = ["dev", "chem", "dock"]' in root


def test_license_documents_are_mapped_to_the_wheel_and_left_to_sdist_defaults():
    text = _pyproject()
    force_include = re.search(
        r"^\[tool\.hatch\.build\.targets\.wheel\.force-include\]\n(.*?)(?=^\[)",
        text,
        re.S | re.M,
    )
    assert force_include is not None
    assert '"THIRD_PARTY_NOTICES.md" = "rnp/THIRD_PARTY_NOTICES.md"' in force_include.group(1)
    assert (
        '"docs/software-licenses.md" = "rnp/docs/software-licenses.md"'
        in force_include.group(1)
    )
    assert "[tool.hatch.build.targets.sdist]" not in text


def test_core_and_docking_imports_do_not_require_dock_dependencies():
    script = """
import importlib
import pkgutil
import sys

for name in ("rdkit", "meeko", "scipy", "gemmi", "tqdm"):
    sys.modules[name] = None

import rnp

modules = [item.name for item in pkgutil.walk_packages(rnp.__path__, rnp.__name__ + ".")]
for module in modules:
    importlib.import_module(module)
print(len(modules))
"""
    completed = subprocess.run(
        [sys.executable, "-c", script],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert int(completed.stdout.strip()) > 0


@pytest.mark.skipif(
    sys.version_info < (3, 12),
    reason="the dock extra requires Python 3.12 or newer",
)
@pytest.mark.parametrize("smiles", ["CCO", "C[C@H](F)O", "c1ccccc1O", "C/C=C/C"])
def test_optional_meeko_api_in_memory_roundtrip(smiles, tmp_path, monkeypatch):
    meeko = pytest.importorskip("meeko", reason="Meeko is not installed (optional extra 'dock')")
    assert importlib.metadata.version("meeko") == "0.9.0"
    for name in ("MoleculePreparation", "PDBQTWriterLegacy", "PDBQTMolecule", "RDKitMolCreate"):
        assert hasattr(meeko, name)

    from rnp.structures import chem

    monkeypatch.chdir(tmp_path)
    molecule = chem.with_hydrogens(chem.molecule_from_smiles(smiles))
    assert chem.embed(molecule, 101)
    expected = chem.canonical_smiles(molecule)
    from test_docking_protocol import synthetic_protocol

    settings = synthetic_protocol()["preparation"]["meeko"].copy()
    writer = {
        key: settings.pop(key) for key in ("add_index_map", "remove_smiles", "bad_charge_ok")
    }
    setups = meeko.MoleculePreparation(**settings).prepare(molecule)
    assert len(setups) == 1

    pdbqt_string, ok, error = meeko.PDBQTWriterLegacy.write_string(
        setups[0], **writer
    )
    assert ok is True
    assert error == ""
    assert isinstance(pdbqt_string, str)
    assert "ROOT" in pdbqt_string
    assert "ENDROOT" in pdbqt_string
    for marker in ("SMILES", "SMILES IDX", "INDEX MAP"):
        assert f"REMARK {marker} " in pdbqt_string
    if "O" in smiles:
        assert "REMARK H PARENT " in pdbqt_string
    parsed = meeko.PDBQTMolecule(pdbqt_string, skip_typing=True)
    rebuilt = meeko.RDKitMolCreate.from_pdbqt_mol(parsed)
    assert len(rebuilt) == 1
    assert chem.canonical_smiles(rebuilt[0]) == expected
    assert list(tmp_path.iterdir()) == []
