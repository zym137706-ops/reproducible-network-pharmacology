"""Shared helpers for the metabolites import tests.

The masses are computed from the same monoisotopic constants that
``rules/adducts.yaml`` documents (H 1.00782503223, O 15.99491461957,
proton 1.007276466621), so the mz/adduct pairs below are internally
consistent with the neutral masses and agree within the 10 ppm identity
tolerance by construction.
"""

from __future__ import annotations

from pathlib import Path

import yaml

FEATURE_COLUMNS = [
    "feature_id",
    "name",
    "pubchem_cid",
    "inchikey",
    "formula",
    "mz",
    "adduct",
    "charge",
    "ion_mode",
    "neutral_mass",
    "rt_seconds",
    "msi_level",
    "intensity",
    "sample_group",
    "source_record_id",
    "evidence_refs",
]

# C7H6O5 (gallic acid) exact mass from the documented constants.
NEUTRAL_GALLIC = "170.02152329123"
# 170.02152329123 - 1.007276466621
MZ_GALLIC_MH_MINUS = "169.014246824609"
# 170.02152329123 + 1.007276466621
MZ_GALLIC_MH_PLUS = "171.028799757851"


def feature_row(feature_id: str, name: str, **overrides: str) -> dict[str, str]:
    """A complete [M-H]- gallic-acid row; override any column (empty when absent)."""
    row = {column: "" for column in FEATURE_COLUMNS}
    row.update(
        {
            "feature_id": feature_id,
            "name": name,
            "formula": "C7H6O5",
            "mz": MZ_GALLIC_MH_MINUS,
            "adduct": "[M-H]-",
            "charge": "-1",
            "ion_mode": "negative",
            "rt_seconds": "120.5",
            "msi_level": "2",
            "intensity": "1000.5",
            "sample_group": "ctrl",
            "source_record_id": "SRC-" + feature_id,
        }
    )
    row.update(overrides)
    return row


def write_features(tmp_path: Path, rows: list[dict[str, str]]) -> Path:
    """Write the feature table under ``tmp_path/inputs`` and return its path."""
    inputs_dir = tmp_path / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    path = inputs_dir / "features.tsv"
    lines = ["\t".join(FEATURE_COLUMNS)]
    lines.extend("\t".join(row.get(column, "") for column in FEATURE_COLUMNS) for row in rows)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def write_config(tmp_path: Path, features_path: Path) -> Path:
    """A minimal valid run config whose inputs.metabolites points at ``features_path``.

    The entry-A inputs are placeholders: the metabolites stage never reads
    them, and the run schema only requires the keys to be present.
    """
    data = {
        "project": "metabolites-fixture",
        "species": "Mus_musculus",
        "inputs": {
            "compounds": "unused-compounds.tsv",
            "stp_dir": "unused-stp",
            "disease_genes": "unused-genes.tsv",
            "metabolites": str(features_path),
        },
        "thresholds": {"stp_probability": 0.10},
        "enrichment": {"engine": "r", "gene_sets": "GO_BP"},
        "outputs": {"dir": str(tmp_path / "results")},
    }
    path = tmp_path / "run.yaml"
    path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
    return path


def import_command(config: Path, run_id: str = "r1") -> list[str]:
    return ["metabolites", "import", "--config", str(config), "--run-id", run_id]
