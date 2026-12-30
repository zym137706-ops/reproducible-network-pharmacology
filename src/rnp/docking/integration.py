"""Ligand preparation record integration (M3.3.6).

Scope: a pure library that turns one prepared ligand conformer, its written PDBQT and the
M3.3.3-M3.3.5 evidence into the four linked records the docking preparation record set
carries: the final ``dock_ligand_preparation`` record (now carrying the PDBQT output
reference, ``prepared`` or ``blocked``), the complete ``dock_atom_mapping`` record, the
``dock_pdbqt_rebuild`` report and the ``dock_cross_check`` report.  Nothing is written to
disk, no command runs, Vina is not used and no G11 value is chosen.  An integrated
``prepared`` result means the recorded evidence was reproduced and consistently linked
under the protocol; it is not binding evidence and does not mean the ligand binds, is
active or was validated.

:func:`integrate_ligand_preparation` binds its inputs before assembling anything: it
re-checks the preparation record snapshot and consistency, re-hashes the recorded SD-file
bytes (and the frozen control's crystal reference bytes when present) against the recorded
digests, replays :func:`rnp.docking.pdbqt.write_ligand_pdbqt` and compares the caller's
PDBQT result against that replay field by field, then re-derives the atom mapping, the
independent rebuild and the seven-item cross-check through
:func:`rnp.docking.crosscheck.cross_check_ligand` (which re-derives the mapping and
rebuild itself).  A ``written`` cross-check verdict gives ``prepared`` records; a ``failed``
or ``not_evaluable`` verdict blocks the ligand and atom-mapping records with the verdict's
reason codes (an unevaluated check never becomes a match).  A blocked PDBQT write blocks
both records without mapping or cross-check evidence.

:func:`replay_ligand_integration` is the anti-tamper seam of the project plan's M3.3.5.1
admission condition: it never trusts a candidate's self-checks or its seven booleans.  It
re-runs the full integration above from the bound originals and then compares the four
candidate records against the freshly computed ones leaf by leaf (canonical JSON, so
``True``/``1`` and ``1``/``1.0`` are distinguished), raising
:class:`rnp.errors.InputError` with field-addressed differences when anything differs.

Records the library itself assembles that then fail their schema, their consistency checks
or the receptor-independent ligand-side rules of
:func:`rnp.docking.links.check_links` (shared via ``links._ligand_evidence_problems``) are
library bugs and raise ``RuntimeError``; anything wrong with the caller's inputs raises
:class:`rnp.errors.InputError`. An integration pack carries no receptor record, so for a
frozen control ``check_links`` itself still checks the M3.1 rule matching ``ligand_source``
against a receptor ``native_control`` row: callers linking a full directory's records pass
the receptor records alongside ``link_records()``. This module never imports Meeko; Meeko
runs only inside :func:`rnp.docking.pdbqt.write_ligand_pdbqt`.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from ..config import load_schema, validate_document
from ..errors import ConfigError, InputError
from ._atom_counts import atom_count_problems
from ._numbers import oversized_numbers
from .crosscheck import cross_check_ligand
from .ligand import preparation_record_problems, record_snapshot_sha256
from .links import _ligand_evidence_problems
from .pdbqt import write_ligand_pdbqt
from .protocol import validate_protocol

SCHEMA_NAME = "dock_ligand_preparation"
MAPPING_SCHEMA_NAME = "dock_atom_mapping"

#: The four record keys a replay candidate carries, in comparison order.
RECORD_KEYS = ("ligand_record", "mapping_record", "rebuild_record", "cross_check_record")

#: Leaf differences reported per record before a deterministic count line is appended.
MAX_LEAF_DIFFERENCES = 50

#: Maximum characters of one rendered leaf difference value.
_CLIP = 120

_CROSS_CHECK_STATUSES = ("passed", "failed", "not_evaluable")


@dataclass(frozen=True)
class LigandIntegration:
    """The four integrated records of one prepared ligand conformer (M3.3.6).

    ``ligand_record`` is the final ``dock_ligand_preparation`` record: the preparation's
    ``prepared`` record with the PDBQT output reference filled in, ``prepared`` when the
    cross-check passed and ``blocked`` with the propagated reason codes otherwise (or when
    the PDBQT write itself was blocked).  ``mapping_record`` is the complete
    ``dock_atom_mapping`` record with the same status.  ``rebuild_record`` and
    ``cross_check_record`` are the M3.3.4/M3.3.5 reports; both are ``None`` exactly when the
    PDBQT write was blocked, because then no PDBQT bytes exist to rebuild or cross-check.
    ``status`` mirrors the two record statuses; ``cross_check_status`` and ``rebuild_status``
    are the report statuses or ``None`` without PDBQT bytes.  ``reason_codes`` repeats
    ``ligand_record["reason_codes"]`` as a tuple (empty when prepared); ``notes`` holds
    deterministic English explanations.  :meth:`link_records` returns the records as the
    mapping :func:`rnp.docking.links.check_links` takes.  Nothing here claims binding,
    activity or validation.
    """

    ligand_record: dict[str, Any]
    mapping_record: dict[str, Any]
    rebuild_record: dict[str, Any] | None
    cross_check_record: dict[str, Any] | None
    status: str
    cross_check_status: str | None
    rebuild_status: str | None
    reason_codes: tuple[str, ...]
    notes: tuple[str, ...]

    def link_records(self) -> dict[str, list[dict[str, Any]]]:
        """Return deep copies of the records for ``check_links``.

        ``dock_ligand_preparation`` and ``dock_atom_mapping`` are always present;
        ``dock_pdbqt_rebuild`` and ``dock_cross_check`` appear exactly when their records
        exist (no PDBQT bytes, no evidence reports).  Mutating the returned mapping never
        changes this integration.
        """
        records: dict[str, list[dict[str, Any]]] = {
            "dock_ligand_preparation": [copy.deepcopy(self.ligand_record)],
            "dock_atom_mapping": [copy.deepcopy(self.mapping_record)],
        }
        if self.rebuild_record is not None:
            records["dock_pdbqt_rebuild"] = [copy.deepcopy(self.rebuild_record)]
        if self.cross_check_record is not None:
            records["dock_cross_check"] = [copy.deepcopy(self.cross_check_record)]
        return records


def integrate_ligand_preparation(
    protocol: Any,
    preparation: Any,
    pdbqt: Any,
    *,
    source_atoms: Sequence[tuple[str, str]] | None = None,
    directory: str = "mappings",
    pdbqt_path: str | None = None,
) -> LigandIntegration:
    """Integrate one prepared conformer, its PDBQT and its evidence into four records.

    ``preparation`` must be the untouched return value of
    :func:`rnp.docking.ligand.prepare_conformer` under exactly ``protocol``, ``pdbqt`` the
    result :func:`rnp.docking.pdbqt.write_ligand_pdbqt` returned for it (either status);
    for a frozen control, ``source_atoms`` carries the ``_chem_comp_atom`` rows in table
    order (the preparation's sealed binding is used when omitted).  ``directory`` and
    ``pdbqt_path`` are the PDBQT file reference recorded in the outputs and evidence
    records.  Every recorded digest is re-computed from the bound bytes, the PDBQT write is
    replayed and the mapping, rebuild and cross-check are re-derived, so the returned
    :class:`LigandIntegration` is a function of the recorded evidence and the protocol.
    Input problems raise :class:`rnp.errors.InputError`; records assembled here that fail
    their own checks are library bugs and raise ``RuntimeError``.
    """
    identity = validate_protocol(protocol)
    prep_record = _bound_preparation_record(preparation)
    _check_preparation_binding(protocol, identity, prep_record, preparation)
    sdf_sha256 = _check_recorded_bytes(prep_record, preparation)
    replayed = write_ligand_pdbqt(protocol, preparation)
    status = getattr(pdbqt, "status", None)
    if status != replayed.status:
        raise InputError(
            "the PDBQT result status does not match the write_ligand_pdbqt replay",
            details=[
                f"pdbqt.status: got {_clip(status)}, the write_ligand_pdbqt replay gives "
                f"{replayed.status!r}"
            ],
        )
    if replayed.status == "blocked":
        return _blocked_integration(protocol, prep_record, pdbqt, replayed)
    _check_written_pdbqt(identity, prep_record, pdbqt, replayed, sdf_sha256)
    cross_check = cross_check_ligand(
        protocol,
        preparation,
        pdbqt,
        source_atoms=source_atoms,
        directory=directory,
        pdbqt_path=pdbqt_path,
    )
    ligand_record, mapping_record = _records_from_cross_check(
        protocol, prep_record, cross_check.mapping, cross_check.record
    )
    rebuild_record = copy.deepcopy(cross_check.rebuild.record)
    cross_check_record = copy.deepcopy(cross_check.record)
    status_value = ligand_record["status"]
    if status_value != mapping_record["status"]:
        raise RuntimeError(
            "integrated ligand and atom mapping record statuses disagree (library bug): "
            f"{status_value!r} vs {mapping_record['status']!r}"
        )
    notes: tuple[str, ...] = ()
    if status_value != "prepared":
        notes = (
            "cross-check verdict "
            f"{cross_check_record['status']}: blocked ligand preparation and atom "
            "mapping records",
        )
    result = LigandIntegration(
        ligand_record=ligand_record,
        mapping_record=mapping_record,
        rebuild_record=rebuild_record,
        cross_check_record=cross_check_record,
        status=status_value,
        cross_check_status=cross_check_record["status"],
        rebuild_status=rebuild_record["status"],
        reason_codes=tuple(ligand_record["reason_codes"]),
        notes=notes,
    )
    return _self_checked(protocol, result)


def replay_ligand_integration(
    protocol: Any,
    preparation: Any,
    pdbqt: Any,
    candidate: Any,
    *,
    source_atoms: Sequence[tuple[str, str]] | None = None,
    directory: str = "mappings",
    pdbqt_path: str | None = None,
) -> LigandIntegration:
    """Re-run the full integration and reject a candidate that differs from it.

    ``candidate`` is either the :class:`LigandIntegration` to verify or a mapping with
    exactly the four keys :data:`RECORD_KEYS` holding its records.  Nothing about the
    candidate is trusted: the integration is recomputed from the bound originals (fresh
    digests, replayed PDBQT write, re-derived mapping, rebuild and cross-check) and the
    four records are compared leaf by leaf. Object candidates also have their status,
    reasons and notes checked. Canonical JSON encoding ensures that ``True`` and
    ``1``, ``1`` and ``1.0`` and ``-0.0`` and ``0.0`` never compare equal.  Any difference
    raises :class:`rnp.errors.InputError` whose details name the differing record field
    paths; matching candidates return the freshly computed :class:`LigandIntegration`.
    """
    expected = integrate_ligand_preparation(
        protocol,
        preparation,
        pdbqt,
        source_atoms=source_atoms,
        directory=directory,
        pdbqt_path=pdbqt_path,
    )
    expected_records = {
        "ligand_record": expected.ligand_record,
        "mapping_record": expected.mapping_record,
        "rebuild_record": expected.rebuild_record,
        "cross_check_record": expected.cross_check_record,
    }
    candidate_records = _candidate_records(candidate)
    problems: list[str] = []
    if isinstance(candidate, LigandIntegration):
        for field in ("status", "cross_check_status", "rebuild_status", "reason_codes", "notes"):
            actual = getattr(candidate, field)
            wanted = getattr(expected, field)
            if type(actual) is not type(wanted) or actual != wanted:
                problems.append(f"candidate.{field}: disagrees with the replayed integration")
    for key in RECORD_KEYS:
        expected_value = expected_records[key]
        actual_value = candidate_records[key]
        if expected_value is None:
            if actual_value is not None:
                problems.append(
                    f"{key}: expected no record (None), got "
                    f"{type(actual_value).__name__}"
                )
            continue
        if not isinstance(actual_value, Mapping):
            problems.append(
                f"{key}: expected the record mapping, got "
                f"{'null' if actual_value is None else type(actual_value).__name__}"
            )
            continue
        differences = oversized_numbers(actual_value, key) or _record_differences(
            expected_value, actual_value, key
        )
        problems.extend(_capped_differences(differences, key))
    ordered = sorted(set(problems))
    if ordered:
        raise InputError(
            "ligand integration records do not match full replay from the bound originals",
            details=ordered,
        )
    return expected


def _records_from_cross_check(
    protocol: Mapping[str, Any],
    prep_record: Mapping[str, Any],
    mapping: Any,
    cross_check_report: Mapping[str, Any],
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Assemble the ligand and atom-mapping records from one cross-check report.

    This is the internal pure assembly seam behind :func:`integrate_ligand_preparation`
    (which always feeds it the report it derived itself); tests drive it directly with
    ``failed``/``not_evaluable`` reports.  ``status`` must be a cross-check verdict; the
    ligand record is the preparation record with the PDBQT output reference from the
    report, ``prepared`` with empty reason codes for a ``passed`` report and ``blocked``
    with the report's reason codes otherwise (an unevaluated or failed check never becomes
    a prepared record).  ``mapping.record_with``/``mapping.blocked_record`` receive the
    nine-key comparison the report implies.  Malformed blocking evidence raises
    :class:`InputError`; records that still fail their schemas or consistency checks are
    library bugs and raise ``RuntimeError``.
    """
    status = cross_check_report.get("status")
    if status not in _CROSS_CHECK_STATUSES:
        raise InputError(
            "cross_check_report.status: expected a cross-check verdict",
            details=[
                f"cross_check_report.status: got {status!r}; expected one of "
                f"{list(_CROSS_CHECK_STATUSES)}"
            ],
        )
    files = cross_check_report.get("files")
    pdbqt_reference = files.get("ligand_pdbqt") if isinstance(files, Mapping) else None
    if not isinstance(pdbqt_reference, Mapping):
        raise InputError(
            "cross_check_report.files: expected the ligand file references",
            details=[
                "cross_check_report.files.ligand_pdbqt: expected the PDBQT file reference"
            ],
        )
    checks = cross_check_report.get("checks")
    coordinates = cross_check_report.get("coordinates")
    if not isinstance(checks, Mapping) or not isinstance(coordinates, Mapping):
        raise InputError(
            "cross_check_report: expected the seven checks and the coordinate comparison",
            details=[
                "cross_check_report.checks: expected a mapping"
                if not isinstance(checks, Mapping)
                else "cross_check_report.coordinates: expected a mapping"
            ],
        )
    ligand_record = copy.deepcopy(dict(prep_record))
    ligand_record["outputs"]["ligand_pdbqt"] = copy.deepcopy(dict(pdbqt_reference))
    if status == "passed":
        mapping_record = mapping.record_with(_reconstruction(checks, coordinates))
        ligand_record["status"] = "prepared"
        ligand_record["reason_codes"] = []
    else:
        codes = _blocking_reason_codes(cross_check_report)
        mapping_record = mapping.blocked_record(_reconstruction(checks, coordinates), codes)
        ligand_record["status"] = "blocked"
        ligand_record["reason_codes"] = list(codes)
    _validate_or_bug(
        ligand_record, SCHEMA_NAME, "integrated ligand preparation record"
    )
    count_problems = atom_count_problems(mapping_record, "atom_mapping")
    if count_problems:
        raise RuntimeError(
            "integrated atom mapping record fails its own consistency checks "
            "(library bug): " + "; ".join(count_problems)
        )
    return ligand_record, mapping_record


# --- binding and integrity checks ---------------------------------------------------------------
def _bound_preparation_record(preparation: Any) -> Mapping[str, Any]:
    record = getattr(preparation, "record", None)
    if not isinstance(record, Mapping):
        raise InputError(
            "ligand preparation carries no record to integrate",
            details=[
                "ligand_preparation.record: expected a mapping, got "
                f"{type(record).__name__ if record is not None else 'nothing'}"
            ],
        )
    return record


def _check_preparation_binding(
    protocol: Any, identity: str, prep_record: Mapping[str, Any], preparation: Any
) -> None:
    """Refuse a record that was edited after preparation, is inconsistent or misbound."""
    numeric = oversized_numbers(prep_record, "ligand_preparation.record")
    if numeric:
        raise InputError("invalid preparation record numbers", details=numeric)
    snapshot = getattr(preparation, "record_snapshot_sha256", None)
    digest = record_snapshot_sha256(prep_record)
    if not isinstance(snapshot, str) or snapshot != digest:
        raise InputError(
            "the ligand preparation record was changed after it was prepared (or the "
            "preparation was not produced by prepare_conformer)",
            details=[
                "ligand_preparation.record: the digest recorded with the preparation is "
                f"{snapshot!r}, but the record now hashes to {digest!r}",
                "ligand_preparation.record_snapshot_sha256: does not match the record",
            ],
        )
    problems = preparation_record_problems(
        protocol, prep_record, getattr(preparation, "molecule", None)
    )
    if problems:
        raise InputError("ligand preparation record is not consistent", details=problems)
    if prep_record.get("protocol_id") != identity:
        raise InputError(
            "ligand preparation was recorded under a different protocol",
            details=[
                f"ligand_preparation.record.protocol_id: {prep_record.get('protocol_id')!r}",
                f"protocol: this protocol derives {identity!r}",
                "the integration must use a conformer prepared under this protocol",
            ],
        )
    if prep_record.get("status") != "prepared":
        raise InputError(
            f"ligand preparation record status is {prep_record.get('status')!r}; "
            "M3.3.6 integrates prepared conformers only (a record blocked in M3.2 is not "
            "re-run or upgraded here)",
            details=[
                "ligand_preparation.status: expected 'prepared', got "
                f"{prep_record.get('status')!r}"
            ],
        )


def _check_recorded_bytes(prep_record: Mapping[str, Any], preparation: Any) -> str:
    """Re-hash the recorded SD bytes (and crystal reference) and return the SD digest."""
    outputs = prep_record.get("outputs")
    if not isinstance(outputs, Mapping):
        raise InputError(
            "ligand preparation record has no outputs to bind against",
            details=[
                "ligand_preparation.record.outputs: expected a mapping, got "
                f"{type(outputs).__name__ if outputs is not None else 'nothing'}"
            ],
        )
    sdf_reference = outputs.get("ligand_sdf")
    if not isinstance(sdf_reference, Mapping) or not sdf_reference:
        raise InputError(
            "ligand preparation record has no ligand_sdf output to bind against",
            details=[
                "ligand_preparation.record.outputs.ligand_sdf: must be a non-empty file "
                "reference"
            ],
        )
    files = getattr(preparation, "files", None)
    sdf_bytes = files.get("ligand_sdf") if isinstance(files, Mapping) else None
    if not isinstance(sdf_bytes, bytes):
        raise InputError(
            "the preparation carries no recorded ligand_sdf bytes",
            details=[
                "ligand_preparation.files.ligand_sdf: expected the recorded SD-file "
                f"bytes, got {type(sdf_bytes).__name__ if sdf_bytes is not None else 'nothing'}"
            ],
        )
    sdf_sha256 = hashlib.sha256(sdf_bytes).hexdigest()
    if sdf_reference.get("sha256") != sdf_sha256:
        raise InputError(
            "the recorded SD-file bytes do not match the recorded hash",
            details=[
                f"outputs.ligand_sdf.sha256: recorded {sdf_reference.get('sha256')!r}, "
                f"ligand_preparation.files.ligand_sdf hashes to {sdf_sha256!r}"
            ],
        )
    crystal_reference = outputs.get("crystal_reference")
    if crystal_reference is not None:
        crystal_bytes = files.get("crystal_reference") if isinstance(files, Mapping) else None
        crystal_sha256 = (
            hashlib.sha256(crystal_bytes).hexdigest() if isinstance(crystal_bytes, bytes) else None
        )
        if crystal_sha256 is None or crystal_reference.get("sha256") != crystal_sha256:
            raise InputError(
                "the recorded crystal reference bytes do not match the recorded hash",
                details=[
                    f"outputs.crystal_reference.sha256: recorded "
                    f"{crystal_reference.get('sha256')!r}, ligand_preparation.files."
                    f"crystal_reference hashes to {crystal_sha256!r}"
                ],
            )
    return sdf_sha256


def _check_written_pdbqt(
    identity: str,
    prep_record: Mapping[str, Any],
    pdbqt: Any,
    replayed: Any,
    sdf_sha256: str,
) -> None:
    """Compare the caller's ``written`` PDBQT result field by field with the replay."""
    pdbqt_bytes = getattr(pdbqt, "pdbqt", None)
    if not isinstance(pdbqt_bytes, bytes) or pdbqt_bytes != replayed.pdbqt:
        raise InputError(
            "the PDBQT bytes do not match the write_ligand_pdbqt replay",
            details=[
                "pdbqt.pdbqt: the supplied bytes differ from the replayed output (or are "
                "not bytes)"
            ],
        )
    pdbqt_sha256 = hashlib.sha256(pdbqt_bytes).hexdigest()
    expectations = (
        ("sha256", getattr(pdbqt, "sha256", None), pdbqt_sha256),
        ("replay_sha256", replayed.sha256, pdbqt_sha256),
        ("protocol_id", getattr(pdbqt, "protocol_id", None), identity),
        (
            "ligand_state_id",
            getattr(pdbqt, "ligand_state_id", None),
            prep_record["ligand_state_id"],
        ),
        ("conformer_id", getattr(pdbqt, "conformer_id", None), prep_record["conformer_id"]),
        ("sdf_sha256", getattr(pdbqt, "sdf_sha256", None), sdf_sha256),
    )
    problems = []
    for field, actual, expected in expectations:
        if actual != expected:
            problems.append(f"pdbqt.{field}: got {_clip(actual)}, expected {expected!r}")
    if problems:
        raise InputError(
            "the PDBQT result is not bound to this preparation and protocol",
            details=problems,
        )


# --- blocked PDBQT branch -----------------------------------------------------------------------
def _blocked_integration(
    protocol: Any, prep_record: Mapping[str, Any], pdbqt: Any, replayed: Any
) -> LigandIntegration:
    """Assemble the blocked records for a ``blocked`` PDBQT write."""
    reported = getattr(pdbqt, "reason_codes", None)
    if isinstance(reported, (str, bytes, bytearray)) or not isinstance(reported, Sequence):
        raise InputError(
            "pdbqt.reason_codes: expected the blocking reason codes of the PDBQT result",
            details=[f"pdbqt.reason_codes: got {type(reported).__name__}"],
        )
    replayed_codes = list(replayed.reason_codes)
    if list(reported) != replayed_codes:
        raise InputError(
            "the PDBQT result reason codes do not match the write_ligand_pdbqt replay",
            details=[
                f"pdbqt.reason_codes: got {_clip(list(reported))}, the write_ligand_pdbqt "
                f"replay gives {replayed_codes!r}"
            ],
        )
    # Two different ligands may legitimately fail with the same reason code.
    issues = []
    for field in ("pdbqt", "sha256"):
        if getattr(pdbqt, field, ...) is not None:
            issues.append(f"pdbqt.{field}: a blocked write must carry null")
    for field in (
        "protocol_id", "ligand_state_id", "conformer_id", "sdf_sha256",
        "meeko_settings", "meeko_version", "remarks", "atom_counts", "torsdof", "atom_types",
    ):
        actual = _canonical_json(getattr(pdbqt, field, ...))
        if actual is None or actual != _canonical_json(getattr(replayed, field)):
            issues.append(f"pdbqt.{field}: differs from the blocked write replay")
    if issues:
        raise InputError("blocked PDBQT result is not bound to this preparation", details=issues)
    codes = sorted(set(replayed_codes))
    ligand_record = _blocked_ligand_record(prep_record, codes)
    mapping_record = _blocked_mapping_record(prep_record, codes)
    _validate_or_bug(ligand_record, SCHEMA_NAME, "blocked ligand preparation record")
    _validate_or_bug(mapping_record, MAPPING_SCHEMA_NAME, "blocked atom mapping record")
    count_problems = atom_count_problems(mapping_record, "atom_mapping")
    if count_problems:
        raise RuntimeError(
            "blocked atom mapping record fails its own consistency checks (library bug): "
            + "; ".join(count_problems)
        )
    result = LigandIntegration(
        ligand_record=ligand_record,
        mapping_record=mapping_record,
        rebuild_record=None,
        cross_check_record=None,
        status="blocked",
        cross_check_status=None,
        rebuild_status=None,
        reason_codes=tuple(codes),
        notes=(
            "the PDBQT write was blocked; the ligand preparation and atom mapping records "
            "are blocked without mapping, rebuild or cross-check evidence",
        ),
    )
    return _self_checked(protocol, result)


# --- record assembly helpers --------------------------------------------------------------------
def _blocked_ligand_record(
    prep_record: Mapping[str, Any], codes: Sequence[str]
) -> dict[str, Any]:
    """Return the blocked ligand record: the preparation record with propagated codes.

    ``outputs.ligand_pdbqt`` stays ``None``: no PDBQT bytes exist when the write was
    blocked.  Everything else is a deep copy of the preparation record.
    """
    ligand_record = copy.deepcopy(dict(prep_record))
    ligand_record["status"] = "blocked"
    ligand_record["reason_codes"] = list(codes)
    return ligand_record


def _blocked_mapping_record(
    prep_record: Mapping[str, Any], codes: Sequence[str]
) -> dict[str, Any]:
    """Return the minimal legal blocked atom-mapping record for a blocked PDBQT write.

    No mapping was built and no REMARK facts exist, so the record carries ``atom_counts``
    ``None``, no rows, no indexes, no reconstruction and ``pdbqt_remarks`` ``None``; the
    files keep the recorded SDF reference and a ``None`` PDBQT reference.
    """
    return {
        "schema_version": "1.0",
        "ligand_source": copy.deepcopy(prep_record["ligand_source"]),
        "ligand_state_id": prep_record["ligand_state_id"],
        "conformer_id": prep_record["conformer_id"],
        "protocol_id": prep_record["protocol_id"],
        "status": "blocked",
        "files": {
            "ligand_sdf": copy.deepcopy(prep_record["outputs"]["ligand_sdf"]),
            "ligand_pdbqt": None,
        },
        "atom_counts": None,
        "pdbqt_remarks": None,
        "mappings": [],
        "sdf_to_pdbqt": None,
        "pdbqt_to_sdf": None,
        "reconstruction": None,
        "reason_codes": list(codes),
    }
def _reconstruction(checks: Mapping[str, Any], coordinates: Mapping[str, Any]) -> dict[str, Any]:
    """Return the nine-key comparison the cross-check report implies.

    Key for key the same derivation as ``CrossCheck.reconstruction()``: every boolean is
    true exactly when its check verdict is ``passed``; ``stereo_match`` is spelled
    ``stereochemistry_match`` in the report.
    """
    if not isinstance(coordinates, Mapping):
        raise InputError(
            "cross_check_report.coordinates: expected the coordinate comparison",
            details=["cross_check_report.coordinates: expected a mapping"],
        )

    def verdict(name: str) -> bool:
        check = checks.get(name)
        if not isinstance(check, Mapping):
            raise InputError(
                "cross_check_report.checks: expected every named check",
                details=[f"cross_check_report.checks.{name}: expected the check mapping"],
            )
        return check.get("verdict") == "passed"

    return {
        "heavy_atom_graph_match": verdict("heavy_atom_graph_match"),
        "bond_orders_match": verdict("bond_orders_match"),
        "aromaticity_match": verdict("aromaticity_match"),
        "formal_charges_match": verdict("formal_charges_match"),
        "partial_charges_valid": verdict("partial_charges_valid"),
        "stereo_match": verdict("stereochemistry_match"),
        "atom_counts_match": verdict("atom_counts_match"),
        "max_coordinate_deviation_angstrom": coordinates.get("max_deviation_angstrom"),
        "declared_coordinate_tolerance_angstrom": coordinates.get(
            "declared_coordinate_tolerance_angstrom"
        ),
    }


def _blocking_reason_codes(report: Mapping[str, Any]) -> list[str]:
    """Return the sorted unique atom-mapping reason codes of a non-passed report."""
    codes = report.get("reason_codes")
    if isinstance(codes, (str, bytes, bytearray)) or not isinstance(codes, Sequence):
        raise InputError(
            "cross_check_report.reason_codes: expected the blocking reason codes",
            details=[f"cross_check_report.reason_codes: got {type(codes).__name__}"],
        )
    allowed = set(load_schema(MAPPING_SCHEMA_NAME)["$defs"]["reason_code"]["enum"])
    unknown = sorted(set(map(str, codes)) - allowed)
    if not codes:
        raise InputError(
            "the cross-check report declares no blocking reason code",
            details=[
                "cross_check_report.reason_codes: a non-passed cross-check report "
                "requires at least one reason code"
            ],
        )
    if unknown:
        raise InputError(
            "the cross-check report declares unknown blocking reason codes",
            details=[
                f"cross_check_report.reason_codes: unknown atom-mapping reason code(s) "
                f"{unknown}"
            ],
        )
    return sorted(set(map(str, codes)))


def _validate_or_bug(document: Mapping[str, Any], schema_name: str, what: str) -> None:
    """Validate an assembled record; a failure is a library bug, not an input problem."""
    try:
        validate_document(document, schema_name, what)
    except ConfigError as error:
        raise RuntimeError(
            f"{what} violates {schema_name}.schema.json (library bug): "
            + "; ".join(error.details)
        ) from error


def _self_checked(protocol: Any, result: LigandIntegration) -> LigandIntegration:
    """Run the shared receptor-independent ligand-side link rules on ``result``.

    Uses the exact helper :func:`rnp.docking.links.check_links` calls for ligand-side
    cross-record rules (no problem is filtered or ignored). Receptor, box and task rules
    are outside a ligand-side pack and run in ``check_links`` when the caller supplies
    those records. Any problem is a library bug and raises ``RuntimeError``.
    """
    records = result.link_records()
    problems = _ligand_evidence_problems(
        validate_protocol(protocol),
        protocol,
        records.get("dock_ligand_preparation", []),
        records.get("dock_atom_mapping", []),
        records.get("dock_pdbqt_rebuild", []),
        records.get("dock_cross_check", []),
    )
    if problems:
        raise RuntimeError(
            "integrated ligand records fail their own link check (library bug): "
            + "; ".join(sorted(set(problems)))
        )
    return result


# --- replay comparison --------------------------------------------------------------------------
def _candidate_records(candidate: Any) -> dict[str, Any]:
    """Return the four candidate records, refusing malformed candidate shapes."""
    if isinstance(candidate, LigandIntegration):
        return {key: getattr(candidate, key) for key in RECORD_KEYS}
    if isinstance(candidate, Mapping):
        if any(not isinstance(key, str) for key in candidate):
            raise InputError("candidate: expected string record keys")
        keys = set(candidate)
        expected_keys = set(RECORD_KEYS)
        missing = sorted(expected_keys - keys)
        unexpected = sorted(keys - expected_keys)
        if missing or unexpected:
            details = []
            if missing:
                details.append(f"candidate: missing key(s) {missing}")
            if unexpected:
                details.append(f"candidate: unexpected key(s) {unexpected}")
            raise InputError(
                "candidate: expected exactly the four integration record keys",
                details=details,
            )
        return {key: candidate[key] for key in RECORD_KEYS}
    raise InputError(
        "candidate: expected a LigandIntegration or its four-record mapping",
        details=[f"candidate: got {type(candidate).__name__}"],
    )


def _canonical_json(value: Any) -> str | None:
    """Return the canonical JSON text of ``value``, or None when it is not encodable."""
    try:
        return json.dumps(
            value,
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
            allow_nan=False,
        )
    except (TypeError, ValueError):
        return None


def _clip(value: Any) -> str:
    """Return the repr of ``value`` clipped to a deterministic maximum length."""
    try:
        text = repr(value)
    except ValueError:
        return f"<{type(value).__name__} outside printable range>"
    if len(text) > _CLIP:
        text = text[:_CLIP] + "..."
    return text


def _capped_differences(differences: list[str], path: str) -> list[str]:
    """Cap one record's differences at :data:`MAX_LEAF_DIFFERENCES` deterministically.

    Beyond the cap the first differences are kept and one closing line records exactly how
    many more there are, so even a wholly swapped report cannot produce a huge error
    message while the count stays reproducible.
    """
    if len(differences) <= MAX_LEAF_DIFFERENCES:
        return differences
    more = len(differences) - MAX_LEAF_DIFFERENCES
    return differences[:MAX_LEAF_DIFFERENCES] + [f"{path}: ... ({more} more differences)"]


def _record_differences(expected: Any, actual: Any, path: str) -> list[str]:
    """Return the leaf-level differences between two records, addressed by ``path``.

    Values whose canonical JSON (sorted keys, no NaN/Infinity) matches are equal: ``True``
    and ``1`` differ (``true`` vs ``1``), ``1`` and ``1.0`` differ, and so do ``-0.0`` and
    ``0.0``.  Mappings compare per key (missing/unexpected keys are reported), sequences
    compare per index after their lengths, anything else is one leaf line with both
    reprs clipped.  Values that cannot be canonically encoded (NaN, arbitrary objects)
    become leaf differences instead of exceptions.
    """
    expected_text = _canonical_json(expected)
    actual_text = _canonical_json(actual)
    if expected_text is not None and actual_text is not None and expected_text == actual_text:
        return []
    if isinstance(expected, Mapping) and isinstance(actual, Mapping):
        expected_by_key = {str(key): key for key in expected}
        actual_by_key = {str(key): key for key in actual}
        differences: list[str] = []
        for key in sorted(set(expected_by_key) | set(actual_by_key)):
            child = f"{path}.{key}"
            if key not in actual_by_key:
                differences.append(f"{child}: missing")
            elif key not in expected_by_key:
                differences.append(f"{child}: unexpected key")
            else:
                differences.extend(
                    _record_differences(
                        expected[expected_by_key[key]], actual[actual_by_key[key]], child
                    )
                )
        return differences
    if isinstance(expected, (list, tuple)) and isinstance(actual, (list, tuple)):
        differences = []
        if len(expected) != len(actual):
            differences.append(
                f"{path}: expected {len(expected)} item(s), got {len(actual)}"
            )
        for index in range(min(len(expected), len(actual))):
            differences.extend(
                _record_differences(expected[index], actual[index], f"{path}[{index}]")
            )
        return differences
    if expected_text is None or actual_text is None:
        return [f"{path}: expected {_clip(expected)}, got {_clip(actual)} (not canonical JSON)"]
    return [f"{path}: expected {_clip(expected)}, got {_clip(actual)}"]


__all__ = [
    "LigandIntegration",
    "integrate_ligand_preparation",
    "replay_ligand_integration",
]
