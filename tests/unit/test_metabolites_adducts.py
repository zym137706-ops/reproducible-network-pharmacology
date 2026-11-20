"""Tests for rules/adducts.yaml and the adduct conversion library (entry B)."""

from decimal import Decimal

import pytest

from rnp.errors import ConfigError, InputError
from rnp.metabolites.adducts import (
    load_adducts,
    mz_from_neutral_mass,
    neutral_mass_from_mz,
    parse_decimal,
    require_adduct,
)


def fake_rules(tmp_path, text):
    """Write one rules file and load it."""
    path = tmp_path / "adducts.yaml"
    path.write_text(text, encoding="utf-8")
    return load_adducts(path)


# --- the shipped rules file -------------------------------------------------------------------


def test_the_shipped_rules_load_and_validate_against_the_schema() -> None:
    rules = load_adducts()
    assert rules.path.name == "adducts.yaml"
    assert len(rules.adducts) >= 6


def test_the_shipped_adducts_are_fixed() -> None:
    rules = load_adducts()
    assert rules.names() == (
        "[M+H]+",
        "[M+Na]+",
        "[M+NH4]+",
        "[M+2H]2+",
        "[M-H]-",
        "[M+FA-H]-",
    )
    expected = {
        "[M+H]+": ("1.007276466621", 1, "positive"),
        "[M+Na]+": ("22.9892207", 1, "positive"),
        "[M+NH4]+": ("18.033825553", 1, "positive"),
        "[M+2H]2+": ("2.014552933242", 2, "positive"),
        "[M-H]-": ("-1.007276466621", -1, "negative"),
        "[M+FA-H]-": ("44.998202837", -1, "negative"),
    }
    for name, (delta, charge, mode) in expected.items():
        adduct = rules.get(name)
        assert adduct is not None, name
        assert str(adduct.mass_delta) == delta
        assert adduct.charge == charge
        assert adduct.ion_mode == mode


# --- conversion --------------------------------------------------------------------------------


def test_mz_from_neutral_mass_matches_the_formula() -> None:
    rules = load_adducts()
    # gallic acid, neutral monoisotopic mass 170.02149
    assert str(mz_from_neutral_mass("170.02149", rules.get("[M-H]-"))) == "169.014213533379"
    assert str(mz_from_neutral_mass("170.02149", rules.get("[M+H]+"))) == "171.028766466621"
    assert str(mz_from_neutral_mass("170.02149", rules.get("[M+Na]+"))) == "193.0107107"
    assert str(mz_from_neutral_mass("170.02149", rules.get("[M+2H]2+"))) == "86.018021466621"


def test_neutral_mass_from_mz_inverts_the_conversion() -> None:
    rules = load_adducts()
    for name in rules.names():
        adduct = rules.get(name)
        back = neutral_mass_from_mz("169.014213533379", adduct)
        forward = mz_from_neutral_mass(str(back), adduct)
        assert forward == Decimal("169.014213533379"), name


def test_a_doubly_charged_adduct_divides_by_the_absolute_charge() -> None:
    rules = load_adducts()
    adduct = rules.get("[M+2H]2+")
    mz = mz_from_neutral_mass("170.02149", adduct)
    assert mz == (Decimal("170.02149") + adduct.mass_delta) / 2


# --- input checks ------------------------------------------------------------------------------


@pytest.mark.parametrize("value", ["", "   ", "abc", "12,5", "NaN", "Infinity", "-Infinity"])
def test_a_cell_that_is_not_a_finite_number_is_refused(value) -> None:
    with pytest.raises(InputError, match="is not a number|is empty|not a finite number"):
        parse_decimal(value, "test cell")


def test_an_unknown_adduct_names_the_known_ones() -> None:
    rules = load_adducts()
    with pytest.raises(InputError, match="unknown adduct.*known:") as caught:
        require_adduct(rules, "[M+K]+")
    assert "[M+H]+" in str(caught.value)


# --- rules file validation --------------------------------------------------------------------


def test_a_rules_file_must_match_the_schema(tmp_path) -> None:
    with pytest.raises(ConfigError, match="does not match adducts.schema.json"):
        fake_rules(tmp_path, "schema_version: \"2.0\"\nadducts: []\n")


def test_duplicate_adduct_names_are_refused(tmp_path) -> None:
    text = (
        'schema_version: "1.0"\n'
        "adducts:\n"
        '  - name: "[M+H]+"\n'
        "    mass_delta: 1.007276466621\n"
        "    charge: 1\n"
        "    ion_mode: positive\n"
        '  - name: "[M+H]+"\n'
        "    mass_delta: 1.0\n"
        "    charge: 1\n"
        "    ion_mode: positive\n"
    )
    with pytest.raises(InputError, match="duplicate adduct name"):
        fake_rules(tmp_path, text)


def test_the_adduct_name_sign_must_match_the_ion_mode(tmp_path) -> None:
    text = (
        'schema_version: "1.0"\n'
        "adducts:\n"
        '  - name: "[M+H]+"\n'
        "    mass_delta: 1.0\n"
        "    charge: -1\n"
        "    ion_mode: negative\n"
    )
    with pytest.raises(InputError, match="implies positive but ion_mode is negative"):
        fake_rules(tmp_path, text)


def test_an_adduct_name_must_end_in_a_sign(tmp_path) -> None:
    text = (
        'schema_version: "1.0"\n'
        "adducts:\n"
        '  - name: "[M+H]"\n'
        "    mass_delta: 1.0\n"
        "    charge: 1\n"
        "    ion_mode: positive\n"
    )
    with pytest.raises(InputError, match="must end in"):
        fake_rules(tmp_path, text)


def test_a_missing_rules_file_is_an_input_error(tmp_path) -> None:
    with pytest.raises(InputError, match="cannot read adduct rules"):
        load_adducts(tmp_path / "nope.yaml")
