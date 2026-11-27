"""Adduct rules and m/z <-> neutral mass conversion (entry B).

The rules live in 'rules/adducts.yaml' and are shipped with the package next
to the JSON Schemas. Conversion is exact decimal arithmetic:
mz = (neutral_mass + mass_delta) / abs(charge). 'rnp metabolites import' uses
it to give every occurrence a canonical neutral mass (the explicit
neutral_mass column, or the conversion of a complete mz/adduct/charge
triple); 'rnp structures resolve' uses it to compute the theoretical m/z of a
candidate structure for the ppm reconciliation.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from pathlib import Path

import yaml

from ..config import validate_document
from ..errors import InputError
from ..io.tables import clean_text


@dataclass(frozen=True)
class Adduct:
    """One adduct rule from rules/adducts.yaml."""

    name: str
    mass_delta: Decimal
    charge: int
    ion_mode: str


@dataclass(frozen=True)
class AdductRules:
    """The loaded rules file: the adducts it defines and where it came from."""

    path: Path
    adducts: tuple[Adduct, ...]
    schema_version: str = "1.0"

    def get(self, name: str) -> Adduct | None:
        """Return the adduct with this exact name, or None."""
        for adduct in self.adducts:
            if adduct.name == name:
                return adduct
        return None

    def names(self) -> tuple[str, ...]:
        """All adduct names in file order."""
        return tuple(adduct.name for adduct in self.adducts)


def _rules_path(path: str | Path | None) -> Path:
    """An explicit path wins; otherwise the packaged rules file (mirrors config)."""
    if path is not None:
        return Path(path)
    packaged = Path(__file__).resolve().parents[1] / "rules"
    if (packaged / "adducts.yaml").is_file():
        return packaged / "adducts.yaml"
    return Path(__file__).resolve().parents[3] / "rules" / "adducts.yaml"


def _adduct_from_rule(rule: dict, position: int) -> Adduct:
    """Build one Adduct from a validated rule mapping, checking the signs."""
    name = clean_text(rule["name"])
    if not name:
        raise InputError(f"adduct rule {position + 1}: name is empty")
    if not name.endswith(("+", "-")):
        raise InputError(f"adduct rule {position + 1}: name must end in '+' or '-': {name}")
    ion_mode = rule["ion_mode"]
    expected_mode = "positive" if name.endswith("+") else "negative"
    if ion_mode != expected_mode:
        raise InputError(
            f"adduct rule {position + 1}: name {name} implies {expected_mode} "
            f"but ion_mode is {ion_mode}"
        )
    # yaml gives floats; the decimal string of the float round-trips the literal.
    mass_delta = Decimal(str(rule["mass_delta"]))
    return Adduct(name=name, mass_delta=mass_delta, charge=int(rule["charge"]), ion_mode=ion_mode)


def load_adducts(path: str | Path | None = None) -> AdductRules:
    """Load, validate and cross-check rules/adducts.yaml (or an explicit file)."""
    resolved = _rules_path(path)
    try:
        text = resolved.read_text(encoding="utf-8")
    except OSError as error:
        raise InputError(f"cannot read adduct rules: {resolved}") from error
    try:
        document = yaml.safe_load(text)
    except yaml.YAMLError as error:
        raise InputError(f"adduct rules are not valid YAML: {resolved}") from error
    validate_document(document, "adducts", f"adduct rules {resolved}")

    adducts = [
        _adduct_from_rule(rule, position)
        for position, rule in enumerate(document["adducts"])
    ]
    seen: set[str] = set()
    for adduct in adducts:
        if adduct.name in seen:
            raise InputError(f"adduct rules {resolved}: duplicate adduct name {adduct.name}")
        seen.add(adduct.name)
    return AdductRules(
        path=resolved,
        adducts=tuple(adducts),
        schema_version=str(document["schema_version"]),
    )


def parse_decimal(value: str, what: str) -> Decimal:
    """Parse one finite decimal from a table cell; anything else is an InputError."""
    text = clean_text(value)
    if not text:
        raise InputError(f"{what} is empty")
    try:
        parsed = Decimal(text)
    except InvalidOperation as error:
        raise InputError(f"{what} is not a number: {value!r}") from error
    if not parsed.is_finite():
        raise InputError(f"{what} is not a finite number: {value!r}")
    return parsed


def require_adduct(rules: AdductRules, name: str) -> Adduct:
    """Look up one adduct by exact name; an unknown name is an InputError."""
    adduct = rules.get(clean_text(name))
    if adduct is None:
        known = ", ".join(rules.names())
        raise InputError(f"unknown adduct {clean_text(name)!r} (known: {known})")
    return adduct


def mz_from_neutral_mass(neutral_mass: str, adduct: Adduct) -> Decimal:
    """mz = (neutral_mass + mass_delta) / abs(charge), exact decimal arithmetic."""
    neutral = parse_decimal(neutral_mass, f"neutral mass for {adduct.name}")
    return (neutral + adduct.mass_delta) / abs(Decimal(adduct.charge))


def neutral_mass_from_mz(mz: str, adduct: Adduct) -> Decimal:
    """neutral_mass = mz * abs(charge) - mass_delta, exact decimal arithmetic."""
    observed = parse_decimal(mz, f"m/z for {adduct.name}")
    return observed * abs(Decimal(adduct.charge)) - adduct.mass_delta
