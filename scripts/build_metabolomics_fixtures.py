#!/usr/bin/env python3
"""Regenerate the entry B metabolomics fixtures (task book section 5).

Everything is derived from frozen constants: the twelve compounds of
metabolites_identity.tsv were fetched from PubChem once (2026-11-27, see
docs/metabolite-fixture-provenance.md) and are never looked up again. The
script needs no network; m/z values come from rules/adducts.yaml through the
same conversion code the import stage uses, so the fixtures stay
self-consistent with the toolkit. Run from the repository root:

    uv run python scripts/build_metabolomics_fixtures.py

Deterministic output: rerunning rewrites the same bytes.
"""

from __future__ import annotations

import sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from rnp.io.tables import write_table  # noqa: E402
from rnp.metabolites.adducts import load_adducts, mz_from_neutral_mass  # noqa: E402

FIXTURES = ROOT / "examples" / "metabolomics" / "fixtures"

FETCHED = "2026-11-27"

# Frozen PubChem records (docs/metabolite-fixture-provenance.md). The neutral
# exact mass is the PubChem MonoisotopicMass as fetched; RDKit recomputes it
# from the SMILES during tests and agrees to the printed precision.
COMPOUNDS = [
    {
        "name": "gallic acid",
        "pubchem_cid": "370",
        "inchikey": "LNTHITQWFMADLM-UHFFFAOYSA-N",
        "smiles": "C1=C(C=C(C(=C1O)O)O)C(=O)O",
        "formula": "C7H6O5",
        "neutral_exact_mass": "170.02152329",
    },
    {
        "name": "caffeic acid",
        "pubchem_cid": "689043",
        "inchikey": "QAIPRVGONGVQAS-DUXPYHPUSA-N",
        "smiles": "C1=CC(=C(C=C1/C=C/C(=O)O)O)O",
        "formula": "C9H8O4",
        "neutral_exact_mass": "180.04225873",
    },
    {
        "name": "ferulic acid",
        "pubchem_cid": "445858",
        "inchikey": "KSEBMYQBYZTDHS-HWKANZROSA-N",
        "smiles": "COC1=C(C=CC(=C1)/C=C/C(=O)O)O",
        "formula": "C10H10O4",
        "neutral_exact_mass": "194.05790880",
    },
    {
        "name": "p-coumaric acid",
        "pubchem_cid": "637542",
        "inchikey": "NGSWKAQJJWESNS-ZZXKWVIFSA-N",
        "smiles": "C1=CC(=CC=C1/C=C/C(=O)O)O",
        "formula": "C9H8O3",
        "neutral_exact_mass": "164.047344113",
    },
    {
        "name": "vanillic acid",
        "pubchem_cid": "8468",
        "inchikey": "WKOLLVMJNQIZCI-UHFFFAOYSA-N",
        "smiles": "COC1=C(C=CC(=C1)C(=O)O)O",
        "formula": "C8H8O4",
        "neutral_exact_mass": "168.04225873",
    },
    {
        "name": "chlorogenic acid",
        "pubchem_cid": "1794427",
        "inchikey": "CWVRJTMFETXNAD-JUHZACGLSA-N",
        "smiles": "C1[C@H]([C@H]([C@@H](C[C@@]1(C(=O)O)O)OC(=O)/C=C/C2=CC(=C(C=C2)O)O)O)O",
        "formula": "C16H18O9",
        "neutral_exact_mass": "354.09508215",
    },
    {
        "name": "quercetin",
        "pubchem_cid": "5280343",
        "inchikey": "REFJWTPEDVJJIY-UHFFFAOYSA-N",
        "smiles": "C1=CC(=C(C=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O)O",
        "formula": "C15H10O7",
        "neutral_exact_mass": "302.04265265",
    },
    {
        "name": "kaempferol",
        "pubchem_cid": "5280863",
        "inchikey": "IYRMWMYZSQPJKC-UHFFFAOYSA-N",
        "smiles": "C1=CC(=CC=C1C2=C(C(=O)C3=C(C=C(C=C3O2)O)O)O)O",
        "formula": "C15H10O6",
        "neutral_exact_mass": "286.04773803",
    },
    {
        "name": "catechin",
        "pubchem_cid": "9064",
        "inchikey": "PFTAWBLQPZVEMU-DZGCQCFKSA-N",
        "smiles": "C1[C@@H]([C@H](OC2=CC(=CC(=C21)O)O)C3=CC(=C(C=C3)O)O)O",
        "formula": "C15H14O6",
        "neutral_exact_mass": "290.07903816",
    },
    {
        "name": "lactic acid",
        "pubchem_cid": "612",
        "inchikey": "JVTAAEKCZFNVCJ-UHFFFAOYSA-N",
        "smiles": "CC(C(=O)O)O",
        "formula": "C3H6O3",
        "neutral_exact_mass": "90.031694049",
    },
    {
        "name": "acetic acid",
        "pubchem_cid": "176",
        "inchikey": "QTBSBXVTEAMEQO-UHFFFAOYSA-N",
        "smiles": "CC(=O)O",
        "formula": "C2H4O2",
        "neutral_exact_mass": "60.021129366",
    },
    {
        "name": "succinic acid",
        "pubchem_cid": "1110",
        "inchikey": "KDYFGRWQOYBRFD-UHFFFAOYSA-N",
        "smiles": "C(CC(=O)O)C(=O)O",
        "formula": "C4H6O4",
        "neutral_exact_mass": "118.02660867",
    },
]

BY_NAME = {compound["name"]: compound for compound in COMPOUNDS}

IDENTITY_COLUMNS = (
    "name",
    "pubchem_cid",
    "inchikey",
    "smiles",
    "formula",
    "neutral_exact_mass",
    "fetched",
)

# Feature rows derived from the frozen compounds: (name, adduct, group, msi,
# ppm offset, explicit identifier). Most rows sit inside a typical 5 ppm
# window; the two 30 ppm rows exist so the resolve stage has mass mismatches
# to report.
FEATURE_ROWS = [
    # two adducts for one identity, and one identity across ctrl and treated
    ("gallic acid", "[M-H]-", "ctrl", "2", "2", ""),
    ("gallic acid", "[M+FA-H]-", "treated", "2", "0", ""),
    ("caffeic acid", "[M-H]-", "ctrl", "1", "1", ""),
    ("ferulic acid", "[M-H]-", "treated", "3", "-2", ""),
    ("p-coumaric acid", "[M-H]-", "ctrl", "2", "30", ""),
    ("vanillic acid", "[M-H]-", "treated", "2", "2", ""),
    ("chlorogenic acid", "[M-H]-", "ctrl", "2", "-1", ""),
    ("quercetin", "[M-H]-", "treated", "1", "2", ""),
    ("kaempferol", "[M-H]-", "ctrl", "2", "1", ""),
    ("catechin", "[M-H]-", "treated", "2", "2", "inchikey"),
    # MSI level 4 with a name only: resolve must not attempt a lookup
    ("lactic acid", "[M-H]-", "ctrl", "4", "2", ""),
    ("acetic acid", "[M-H]-", "treated", "2", "-30", ""),
    # MSI level 4 with an explicit CID: allowed to resolve
    ("succinic acid", "[M-H]-", "ctrl", "4", "2", "cid"),
]

FEATURE_COLUMNS = (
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
)


def mz_text(neutral, adduct_name, ppm):
    """Convert the frozen neutral mass and apply the declared ppm offset."""
    rule = load_adducts().get(adduct_name)
    if rule is None:
        raise SystemExit(f"adduct {adduct_name!r} is not in rules/adducts.yaml")
    base = mz_from_neutral_mass(neutral, rule)
    shifted = base * (Decimal(1) + Decimal(ppm) / Decimal(1_000_000))
    return str(shifted.quantize(Decimal("0.000001")))


def build_identity_rows():
    rows = []
    for compound in COMPOUNDS:
        row = {column: compound[column] for column in IDENTITY_COLUMNS if column != "fetched"}
        row["fetched"] = FETCHED
        rows.append(row)
    return rows


def build_feature_rows():
    rules = load_adducts()
    rows = []
    for number, (name, adduct, group, msi, ppm, ids) in enumerate(FEATURE_ROWS, start=1):
        compound = BY_NAME[name]
        rule = rules.get(adduct)
        rows.append(
            {
                "feature_id": f"f{number:03d}",
                "name": name,
                "pubchem_cid": compound["pubchem_cid"] if ids == "cid" else "",
                "inchikey": compound["inchikey"] if ids == "inchikey" else "",
                "formula": compound["formula"] if ids else "",
                "mz": mz_text(compound["neutral_exact_mass"], adduct, ppm),
                "adduct": adduct,
                "charge": str(rule.charge),
                "ion_mode": rule.ion_mode,
                "neutral_mass": "",
                "rt_seconds": str(60 * number),
                "msi_level": msi,
                "intensity": str(100_000 + 1_237 * number),
                "sample_group": group,
                "source_record_id": f"demo-{number:03d}",
                "evidence_refs": "",
            }
        )
    return rows


# (slug, feature_id whose row is broken, expected exit code). The two exit 3
# cases keep one row per identity group so the import has to quarantine the
# identity instead of rejecting the file outright.
NEGATIVE_CASES = [
    ("01_missing_name_column", None, "2"),
    ("02_empty_name", "1", "2"),
    ("03_mz_without_adduct", "1", "2"),
    ("04_adduct_mode_mismatch", "1", "2"),
    ("05_msi_level_out_of_range", "1", "2"),
    ("06_duplicate_feature_id", "1", "2"),
    ("07_formula_conflict", "1", "3"),
    ("08_neutral_mass_conflict", "1", "3"),
    ("09_header_only", "header", "2"),
]


def negative_rows(features_rows, kind):
    """Build the broken table for one negative case, from the good row 1."""
    if kind == "header":
        return []
    rows = [dict(features_rows[0]), dict(features_rows[1])]
    if kind == "missing_column":
        for row in rows:
            del row["name"]
        return rows
    second = rows[1]
    if kind == "empty_name":
        second["name"] = ""
    elif kind == "mz_without_adduct":
        second["adduct"] = ""
    elif kind == "adduct_mode_mismatch":
        second["adduct"] = "[M+H]+"
        second["charge"] = "1"
        second["ion_mode"] = "negative"
    elif kind == "msi_level_out_of_range":
        second["msi_level"] = "5"
    elif kind == "duplicate_feature_id":
        second["feature_id"] = rows[0]["feature_id"]
    elif kind == "formula_conflict":
        rows[0]["formula"] = "C7H6O5"
        second["formula"] = "C7H6O4"
    elif kind == "neutral_mass_conflict":
        rows[0]["neutral_mass"] = "170.02152329"
        second["adduct"] = "[M+H]+"
        second["charge"] = "1"
        second["ion_mode"] = "positive"
        second["neutral_mass"] = "172.02"
    return rows


KIND_BY_SLUG = {
    "01_missing_name_column": "missing_column",
    "02_empty_name": "empty_name",
    "03_mz_without_adduct": "mz_without_adduct",
    "04_adduct_mode_mismatch": "adduct_mode_mismatch",
    "05_msi_level_out_of_range": "msi_level_out_of_range",
    "06_duplicate_feature_id": "duplicate_feature_id",
    "07_formula_conflict": "formula_conflict",
    "08_neutral_mass_conflict": "neutral_mass_conflict",
    "09_header_only": "header",
}


def write_negative(features_rows):
    negative = FIXTURES / "negative"
    for slug, _row, expected in NEGATIVE_CASES:
        case_dir = negative / slug
        case_dir.mkdir(parents=True, exist_ok=True)
        kind = KIND_BY_SLUG[slug]
        rows = negative_rows(features_rows, kind)
        if kind == "missing_column":
            columns = tuple(column for column in FEATURE_COLUMNS if column != "name")
        else:
            columns = FEATURE_COLUMNS
        write_table(case_dir / "features.tsv", rows, columns)
        (case_dir / "expected_exit.txt").write_text(expected + "\n", encoding="utf-8")


def main() -> None:
    FIXTURES.mkdir(parents=True, exist_ok=True)
    write_table(FIXTURES / "metabolites_identity.tsv", build_identity_rows(), IDENTITY_COLUMNS)
    features = build_feature_rows()
    write_table(FIXTURES / "features_public.tsv", features, FEATURE_COLUMNS)
    write_negative(features)
    print(f"wrote {len(COMPOUNDS)} identity rows and {len(features)} feature rows")


if __name__ == "__main__":
    main()
