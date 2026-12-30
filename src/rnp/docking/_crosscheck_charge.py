"""Charge-consistency checks for M3.3.5 cross-check reports.

The caller validates the schema and numeric types first.  This module stays independent of
``rnp.docking.crosscheck`` so it can be called at the end of
``cross_check_record_problems`` without introducing a circular import.
"""

from __future__ import annotations

_DEVIATION_BOUND = 0.0005 + 1e-9
_SUM_ROUNDING_TOLERANCE = _DEVIATION_BOUND


def _round3(value: float) -> float:
    rounded = round(float(value), 3)
    return 0.0 if rounded == 0.0 else rounded


def _charged_atom_problems(
    entries: list[list[int]],
    path: str,
    net_charge: int,
    upper_bound: int | None,
    location: str,
    problems: list[str],
) -> None:
    if entries != sorted(entries, key=lambda entry: entry[0]):
        problems.append(f"{location}: {path}: expected sorted by atom index")
    indices = [entry[0] for entry in entries]
    if len(indices) != len(set(indices)):
        problems.append(f"{location}: {path}: duplicate atom index")
    if any(entry[1] == 0 for entry in entries):
        problems.append(
            f"{location}: {path}: expected [atom_index, nonzero charge] pairs"
        )
    if upper_bound is not None and any(index >= upper_bound for index in indices):
        problems.append(
            f"{location}: {path}: atom index outside the SDF atom range 0..{upper_bound - 1}"
        )
    if net_charge != sum(entry[1] for entry in entries):
        problems.append(
            f"{location}: {path.rsplit('.', 1)[0]}.net_charge: differs from the sum of the "
            "charged atoms"
        )


def _formal_charge_problems(
    record: dict,
    location: str,
    problems: list[str],
) -> None:
    checks = record["checks"]
    formal = checks["formal_charges_match"]
    evidence = formal["evidence"]
    source = evidence["source"]
    record_evidence = evidence["record"]
    sdf = evidence["sdf"]
    rebuilt = evidence["rebuilt"]

    source_entries = source["charged_atoms_by_source_index"]
    kind = record["ligand_source"]["kind"]
    if kind == "frozen_control" and source_entries is not None:
        problems.append(
            f"{location}: checks.formal_charges_match.evidence.source."
            "charged_atoms_by_source_index: expected null for a frozen control"
        )
    if kind == "registered_structure" and source_entries is None:
        problems.append(
            f"{location}: checks.formal_charges_match.evidence.source."
            "charged_atoms_by_source_index: expected the registered source atom charges"
        )

    sdf_atom_count = checks["atom_counts_match"]["evidence"]["sdf"]["atoms"]
    sdf_entries = sdf["charged_atoms_by_sdf_index"]
    _charged_atom_problems(
        sdf_entries,
        "checks.formal_charges_match.evidence.sdf.charged_atoms_by_sdf_index",
        sdf["net_charge"],
        sdf_atom_count,
        location,
        problems,
    )
    if source_entries is not None:
        _charged_atom_problems(
            source_entries,
            "checks.formal_charges_match.evidence.source.charged_atoms_by_source_index",
            source["net_charge"],
            None,
            location,
            problems,
        )

    molecule_present = record["rebuild"]["molecule_present"]
    if molecule_present != (rebuilt is not None):
        problems.append(
            f"{location}: checks.formal_charges_match.evidence.rebuilt: expected "
            + ("an object when rebuild.molecule_present is true" if molecule_present else "null")
        )
    if rebuilt is not None:
        _charged_atom_problems(
            rebuilt["charged_atoms_by_sdf_index"],
            "checks.formal_charges_match.evidence.rebuilt.charged_atoms_by_sdf_index",
            rebuilt["net_charge"],
            sdf_atom_count,
            location,
            problems,
        )

    visible_difference = record_evidence["net_charge"] is None or (
        record_evidence["net_charge"] != sdf["net_charge"]
    )
    declared_change = record_evidence["net_charge_change_declared"] is True
    if not declared_change and (
        source["net_charge"] is None or source["net_charge"] != sdf["net_charge"]
    ):
        visible_difference = True
    if rebuilt is not None and (
        rebuilt["net_charge"] != sdf["net_charge"]
        or rebuilt["charged_atoms_by_sdf_index"] != sdf_entries
    ):
        visible_difference = True

    hidden_source_atoms = (
        kind == "registered_structure"
        and source_entries is not None
        and not declared_change
    )
    status = record["rebuild"]["status"]
    if status == "failed" or visible_difference:
        allowed = {"failed"}
    elif status == "insufficient_information":
        allowed = {"not_evaluable", "failed"} if hidden_source_atoms else {"not_evaluable"}
    else:
        allowed = {"passed", "failed"} if hidden_source_atoms else {"passed"}
    verdict = formal["verdict"]
    if verdict not in allowed:
        expected = " or ".join(repr(value) for value in sorted(allowed))
        problems.append(
            f"{location}: checks.formal_charges_match.verdict: {verdict!r} is inconsistent "
            f"with the charge evidence and rebuild status; expected {expected}"
        )


def _partial_charge_problems(
    record: dict,
    location: str,
    problems: list[str],
) -> None:
    checks = record["checks"]
    partial = checks["partial_charges_valid"]
    evidence = partial["evidence"]
    model = evidence["model"]

    formal_charge = evidence["formal_charge"]
    sdf_net_charge = checks["formal_charges_match"]["evidence"]["sdf"]["net_charge"]
    if formal_charge != sdf_net_charge:
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence.formal_charge: disagrees with "
            "checks.formal_charges_match.evidence.sdf.net_charge"
        )

    atom_count = evidence["pdbqt_atoms"]
    pdbqt = record["checks"]["atom_counts_match"]["evidence"]["pdbqt"]
    if atom_count != (pdbqt["atoms"] if pdbqt is not None else 0):
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence.pdbqt_atoms: "
            "inconsistent with the PDBQT atom count"
        )
    non_finite = evidence["non_finite_charges"]
    if non_finite != sorted(set(non_finite)):
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence.non_finite_charges: expected "
            "sorted unique atom indices"
        )
    if any(index >= atom_count for index in non_finite):
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence.non_finite_charges: atom index "
            "outside the PDBQT atom range"
        )

    finite_count = atom_count - len({index for index in non_finite if 0 <= index < atom_count})
    minimum = evidence["min_charge"]
    maximum = evidence["max_charge"]
    if finite_count > 0:
        if minimum is None or maximum is None:
            problems.append(
                f"{location}: checks.partial_charges_valid.evidence: finite charges require "
                "min_charge and max_charge"
            )
        elif not (minimum <= maximum):
            problems.append(
                f"{location}: checks.partial_charges_valid.evidence: min_charge exceeds "
                "max_charge"
            )
    elif minimum is not None or maximum is not None:
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence: min_charge and max_charge "
            "must be null without finite charges"
        )

    total = evidence["sum_charge"]
    net_deviation = evidence["net_deviation_from_formal_charge"]
    if non_finite or atom_count == 0:
        if total is not None or net_deviation is not None:
            problems.append(
                f"{location}: checks.partial_charges_valid.evidence: sum_charge and "
                "net_deviation_from_formal_charge must be null without all charges finite"
            )
    elif total is None or net_deviation is None:
        problems.append(
            f"{location}: checks.partial_charges_valid.evidence: finite charges require "
            "sum_charge and net_deviation_from_formal_charge"
        )
    else:
        expected_deviation = _round3(total - formal_charge)
        if net_deviation != expected_deviation:
            problems.append(
                f"{location}: checks.partial_charges_valid.evidence."
                "net_deviation_from_formal_charge: expected "
                f"{expected_deviation!r} from sum_charge {total!r} minus formal_charge "
                f"{formal_charge!r}"
            )
        if minimum is not None and maximum is not None:
            # Each observed extreme occurs at least once, even for a single atom.
            lower = (atom_count - 1) * minimum + maximum - _SUM_ROUNDING_TOLERANCE
            upper = (atom_count - 1) * maximum + minimum + _SUM_ROUNDING_TOLERANCE
            if not (lower <= total <= upper):
                problems.append(
                    f"{location}: checks.partial_charges_valid.evidence.sum_charge: {total!r} "
                    f"is outside the range implied by {atom_count} charges in "
                    f"[{minimum!r}, {maximum!r}]"
                )

    if model is not None:
        base = "checks.partial_charges_valid.evidence.model"
        expected_method = (
            "zero" if evidence["charge_model"] == "zero" else "toolkit_gasteiger"
        )
        if model["method"] != expected_method:
            problems.append(
                f"{location}: {base}.method: expected {expected_method!r} for charge_model "
                f"{evidence['charge_model']!r}"
            )

        deviations = model["deviations"]
        if deviations != sorted(deviations, key=lambda entry: entry["pdbqt_atom_index"]):
            problems.append(f"{location}: {base}.deviations: expected sorted by pdbqt_atom_index")
        deviation_indices = [entry["pdbqt_atom_index"] for entry in deviations]
        if len(set(deviation_indices)) != len(deviation_indices):
            problems.append(f"{location}: {base}.deviations: duplicate pdbqt_atom_index")
        if any(
            index >= atom_count or index in non_finite for index in deviation_indices
        ):
            problems.append(
                f"{location}: {base}.deviations: pdbqt_atom_index outside the finite PDBQT "
                "atom range"
            )

        bound = model["deviation_bound"]
        max_deviation = model["max_abs_deviation"]
        if bound != _DEVIATION_BOUND:
            problems.append(
                f"{location}: {base}.deviation_bound: expected {_DEVIATION_BOUND!r}, got "
                f"{bound!r}"
            )
        if not (max_deviation >= 0):
            problems.append(f"{location}: {base}.max_abs_deviation: expected a non-negative number")

        differences: list[float] = []
        for entry in deviations:
            difference = abs(entry["written"] - entry["expected"])
            differences.append(difference)
            if not (difference > _DEVIATION_BOUND):
                problems.append(
                    f"{location}: {base}.deviations: pdbqt atom {entry['pdbqt_atom_index']} "
                    f"(deviation {difference!r}) does not exceed deviation_bound "
                    f"{_DEVIATION_BOUND!r}"
                )
        if (len(deviations) > 0) != (max_deviation > _DEVIATION_BOUND):
            problems.append(
                f"{location}: {base}: deviations must be non-empty exactly when "
                "max_abs_deviation exceeds deviation_bound"
            )
        if differences and max_deviation != max(differences):
            problems.append(
                f"{location}: {base}.max_abs_deviation: {max_deviation!r} differs from the "
                f"largest listed deviation {max(differences)!r}"
            )

        model_sum = model["model_sum"]
        # The written and model sums are both rounded to three decimals.
        if total is not None and abs(total - model_sum) > atom_count * max_deviation + 0.001000001:
            problems.append(
                f"{location}: {base}.model_sum: sum_charge differs by more than "
                "the combined per-atom deviations and rounding allowance"
            )
        if evidence["charge_model"] == "zero":
            if model_sum != 0.0:
                problems.append(
                    f"{location}: {base}.model_sum: expected 0.0 for the zero charge model"
                )
            if any(entry["expected"] != 0.0 for entry in deviations):
                problems.append(
                    f"{location}: {base}.deviations: expected charge must be 0.0 for the zero "
                    "charge model"
                )
        elif model_sum != float(formal_charge):
            problems.append(
                f"{location}: {base}.model_sum: expected the net formal charge "
                f"{formal_charge!r} for toolkit_gasteiger, got {model_sum!r}"
            )

    if not record["rebuild"]["structure_present"] or non_finite:
        expected_verdict = "failed"
    elif model is None:
        expected_verdict = "not_evaluable"
    elif model["deviations"]:
        expected_verdict = "failed"
    else:
        expected_verdict = "passed"
    verdict = partial["verdict"]
    if verdict != expected_verdict:
        problems.append(
            f"{location}: checks.partial_charges_valid.verdict: {verdict!r} is inconsistent "
            f"with the charge evidence; expected {expected_verdict!r}"
        )


def problems(record: dict, location: str) -> list[str]:
    """Return charge-evidence and charge-verdict problems beyond the validated schema."""
    found: list[str] = []
    _formal_charge_problems(record, location, found)
    _partial_charge_problems(record, location, found)
    return sorted(set(found))


__all__ = ["problems"]
