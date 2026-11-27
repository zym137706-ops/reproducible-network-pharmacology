"""Neutral monoisotopic masses and the ppm reconciliation (entry B, section 4.3).

The theoretical mass of a candidate is always the neutral monoisotopic mass
RDKit computes from its SMILES; no supplier field is trusted. An occurrence
that carries an ``mz``/``adduct``/``charge`` triple is compared through the
adduct rule, an occurrence that carries only a ``neutral_mass`` is compared
directly, and everything else is ``mass_not_evaluable``. A mass inside the
tolerance only means that the candidate cannot be excluded, never that the
structure is confirmed.
"""

from __future__ import annotations

from dataclasses import dataclass
from decimal import Decimal

from ..structures import chem
from .adducts import AdductRules, mz_from_neutral_mass, parse_decimal

WITHIN_TOLERANCE = "within_tolerance"
MASS_MISMATCH = "mass_mismatch"
MASS_NOT_EVALUABLE = "mass_not_evaluable"

_PPM_QUANTUM = Decimal("0.01")
_MILLION = Decimal(1_000_000)


def neutral_mass(smiles: str) -> Decimal:
    """The neutral monoisotopic mass RDKit computes for one SMILES string."""
    return Decimal(repr(chem.monoisotopic_mass(smiles)))


def mass_text(value: Decimal) -> str:
    """Plain decimal notation without exponent or trailing zeros."""
    return format(value.normalize(), "f")


def ppm_error(observed: Decimal, theoretical: Decimal) -> Decimal:
    """|observed - theoretical| / theoretical * 1e6."""
    return abs(observed - theoretical) / theoretical * _MILLION


def ppm_text(value: Decimal) -> str:
    """The ppm error rounded to 0.01 for the tables (comparison is unrounded)."""
    return format(value.quantize(_PPM_QUANTUM), "f")


@dataclass(frozen=True)
class MassCheck:
    """The comparison of one occurrence with the mass of one candidate."""

    feature_id: str
    observed_mz: str
    adduct: str
    charge: str
    theoretical_mz: str
    ppm: str
    status: str
    detail: str


def _not_evaluable(occurrence: dict[str, str], detail: str) -> MassCheck:
    return MassCheck(
        feature_id=occurrence["feature_id"],
        observed_mz=occurrence["mz"],
        adduct=occurrence["adduct"],
        charge=occurrence["charge"],
        theoretical_mz="",
        ppm="",
        status=MASS_NOT_EVALUABLE,
        detail=detail,
    )


def evaluate_occurrence(
    occurrence: dict[str, str],
    candidate_mass: Decimal,
    rules: AdductRules,
    *,
    tolerance_ppm: int,
) -> MassCheck:
    """Compare one registered occurrence with the mass of one candidate."""
    label = f"occurrence {occurrence['feature_id']}"
    if occurrence["mz"]:
        adduct = rules.get(occurrence["adduct"])
        if adduct is None:
            return _not_evaluable(
                occurrence, f"adduct {occurrence['adduct']!r} is not in rules/adducts.yaml"
            )
        theoretical = mz_from_neutral_mass(mass_text(candidate_mass), adduct)
        observed = parse_decimal(occurrence["mz"], f"m/z of {label}")
        theoretical_mz = mass_text(theoretical)
    elif occurrence["neutral_mass"]:
        theoretical = candidate_mass
        observed = parse_decimal(occurrence["neutral_mass"], f"neutral mass of {label}")
        theoretical_mz = ""
    else:
        return _not_evaluable(
            occurrence, "the occurrence carries neither an m/z nor a neutral mass"
        )

    ppm = ppm_error(observed, theoretical)
    if ppm <= Decimal(tolerance_ppm):
        status, detail = WITHIN_TOLERANCE, ""
    else:
        status = MASS_MISMATCH
        detail = f"{ppm_text(ppm)} ppm from the theoretical value (tolerance {tolerance_ppm} ppm)"
    return MassCheck(
        feature_id=occurrence["feature_id"],
        observed_mz=occurrence["mz"],
        adduct=occurrence["adduct"],
        charge=occurrence["charge"],
        theoretical_mz=theoretical_mz,
        ppm=ppm_text(ppm),
        status=status,
        detail=detail,
    )
