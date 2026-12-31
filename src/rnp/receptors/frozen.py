"""Load what ``rnp acquire`` froze for one (PDB ID, UniProt accession) item, after verifying it.

Every byte the receptor check uses is read from a frozen file whose size and SHA-256 are
compared with ``acquisition_record.json`` first. A modified, missing, truncated or extra file
makes the whole directory unusable until the records are acquired again into a new directory.
Nothing here writes.
"""

from __future__ import annotations

import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from ..acquire.endpoints import ROLE_ENTRY, ROLE_GRAPHQL, ROLE_MMCIF, ROLE_UNIPROT
from ..acquire.freeze import RECORD_FILENAME, verify_acquisition
from ..errors import InputError, describe, safe_text
from .mmcif import Block, MmcifError, read_mmcf

#: The mmCIF categories and tags the receptor check reads (lower case, without the underscore);
#: everything else in the file is read past and dropped.
WANTED = {
    "entity": ("id", "type", "pdbx_description"),
    "entity_poly": ("entity_id", "type", "pdbx_seq_one_letter_code_can"),
    "entity_poly_seq": ("entity_id", "num", "mon_id"),
    "pdbx_poly_seq_scheme": (
        "asym_id",
        "entity_id",
        "seq_id",
        "pdb_seq_num",
        "auth_seq_num",
        "pdb_strand_id",
        "pdb_ins_code",
    ),
    "struct_ref": (
        "id",
        "db_name",
        "db_code",
        "pdbx_db_accession",
        "pdbx_db_isoform",
        "entity_id",
    ),
    "struct_ref_seq": (
        "align_id",
        "ref_id",
        "pdbx_strand_id",
        "seq_align_beg",
        "seq_align_end",
        "db_align_beg",
        "db_align_end",
        "pdbx_seq_align_beg",
        "pdbx_seq_align_end",
        "pdbx_seq_align_beg_ins_code",
        "pdbx_seq_align_end_ins_code",
    ),
    "struct_ref_seq_dif": (
        "align_id",
        "mon_id",
        "db_mon_id",
        "seq_num",
        "pdbx_seq_db_seq_num",
        "details",
    ),
    "entity_src_gen": ("entity_id", "pdbx_gene_src_scientific_name"),
    "entity_src_nat": ("entity_id", "organism_scientific_name"),
    "pdbx_entity_src_syn": ("entity_id", "organism_scientific_name"),
    "struct": ("title",),
    "exptl": ("method",),
    "refine": ("ls_d_res_high",),
    "reflns": ("d_resolution_high",),
    "pdbx_struct_assembly": ("id", "oligomeric_details", "oligomeric_count"),
    "pdbx_struct_assembly_gen": ("assembly_id", "asym_id_list", "oper_expression"),
    "chem_comp": ("id", "type", "formula"),
    "struct_conn": ("conn_type_id", "ptnr1_label_asym_id", "ptnr2_label_asym_id"),
    "pdbx_unobs_or_zero_occ_residues": ("label_asym_id", "auth_asym_id", "label_seq_id"),
    "atom_site": (
        "group_pdb",
        "label_atom_id",
        "type_symbol",
        "cartn_x",
        "cartn_y",
        "cartn_z",
        "pdbx_pdb_model_num",
        "label_alt_id",
        "label_comp_id",
        "label_asym_id",
        "label_seq_id",
        "pdbx_pdb_ins_code",
        "occupancy",
        "auth_seq_id",
        "auth_asym_id",
    ),
}

_ROLE_ORDER = (
    ("structure", ROLE_MMCIF),
    ("uniprot", ROLE_UNIPROT),
    ("rcsb_entry", ROLE_ENTRY),
    ("rcsb_graphql", ROLE_GRAPHQL),
)


@dataclass(frozen=True)
class FrozenFiles:
    """The four frozen records of one item, parsed and tied to the hashes the acquisition wrote."""

    pdb_id: str
    accession: str
    acquisition_id: str
    record_sha256: str
    files: dict[str, dict[str, str]]
    mmcif: Block
    uniprot: dict[str, Any]
    graphql: dict[str, Any]
    entry: dict[str, Any]


def _identifier(value: object) -> str:
    """Keep the plain spelling of a UTF-8 string identifier; describe anything else safely."""
    return safe_text(value) if isinstance(value, str) else describe(value)


class Acquisition:
    """A frozen acquisition directory that matched its record when it was opened."""

    def __init__(self, root: Path, record: dict[str, Any], record_sha256: str) -> None:
        self.root = root
        self.record = record
        self.record_sha256 = record_sha256

    def items(self) -> list[str]:
        return [f"{item['pdb_id']}:{item['uniprot_accession']}" for item in self.record["items"]]

    def item(self, pdb_id: str, accession: str) -> FrozenFiles:
        """Read and parse the four frozen records of one item, checking each against the record."""
        matching = [
            item
            for item in self.record["items"]
            if item["pdb_id"] == pdb_id and item["uniprot_accession"] == accession
        ]
        if not matching:
            raise InputError(
                f"{self.root}: the acquisition does not contain "
            f"{_identifier(pdb_id)}:{_identifier(accession)}",
                details=self.items(),
            )
        requests = {entry["request_id"]: entry for entry in self.record["requests"]}
        by_role = {
            requests[number]["role"]: requests[number] for number in matching[0]["request_ids"]
        }
        files: dict[str, dict[str, str]] = {}
        blobs: dict[str, bytes] = {}
        for name, role in _ROLE_ORDER:
            request = by_role.get(role)
            if request is None or request["frozen_file"] is None:
                raise InputError(
                    f"{pdb_id}:{accession}: the acquisition did not freeze a {role} record"
                )
            path = self.root / request["frozen_file"]
            try:
                raw = path.read_bytes()
            except OSError as error:
                raise InputError(f"{path}: cannot read the frozen file: {error}") from error
            digest = hashlib.sha256(raw).hexdigest()
            if len(raw) != request["bytes"] or digest != request["sha256"]:
                raise InputError(
                    f"{path}: changed while it was being read (sha256 {digest}, "
                    f"the record says {request['sha256']})"
                )
            files[name] = {"file": request["frozen_file"], "sha256": digest}
            blobs[role] = raw
        try:
            text = blobs[ROLE_MMCIF].decode("utf-8")
        except UnicodeDecodeError as error:
            raise InputError(
                f"{self.root / files['structure']['file']}: not UTF-8: {error}"
            ) from error
        path = self.root / files["structure"]["file"]
        try:
            block = read_mmcf(text, WANTED)
        except MmcifError as error:
            raise InputError(f"{path}: not a readable mmCIF file: {error}") from error
        if block.name.upper() != pdb_id:
            raise InputError(f"{path}: the mmCIF block is data_{block.name}, not data_{pdb_id}")
        uniprot = _json_object(blobs[ROLE_UNIPROT], self.root, files, "uniprot", pdb_id)
        graphql = _json_object(blobs[ROLE_GRAPHQL], self.root, files, "rcsb_graphql", pdb_id)
        entry = _json_object(blobs[ROLE_ENTRY], self.root, files, "rcsb_entry", pdb_id)
        if uniprot.get("primaryAccession") != accession:
            raise InputError(
                f"{self.root / files['uniprot']['file']}: the UniProt record describes "
                f"{uniprot.get('primaryAccession')!r}, not {accession}"
            )
        entries = _graphql_entries(graphql, self.root, files, pdb_id)
        if entry.get("rcsb_id") != pdb_id:
            raise InputError(
                f"{self.root / files['rcsb_entry']['file']}: the RCSB entry describes "
                f"{entry.get('rcsb_id')!r}, not {pdb_id}"
            )
        return FrozenFiles(
            pdb_id=pdb_id,
            accession=accession,
            acquisition_id=self.record["acquisition_id"],
            record_sha256=self.record_sha256,
            files=files,
            mmcif=block,
            uniprot=uniprot,
            graphql=entries[0],
            entry=entry,
        )


def open_acquisition(directory) -> Acquisition:
    """Verify a frozen directory against its record and refuse anything but a complete run."""
    if not isinstance(directory, (str, os.PathLike)):
        raise InputError(
            "directory: expected a filesystem path string or os.PathLike object, "
            f"got {describe(directory)}"
        )
    try:
        root = Path(directory)
    except (TypeError, ValueError, OSError) as error:
        raise InputError(
            "directory: cannot be interpreted as a filesystem path",
            details=[safe_text(str(error))],
        ) from error
    if safe_text(str(root)) != str(root):
        raise InputError(
            "directory: path contains lone surrogates that cannot be encoded as UTF-8",
            details=[safe_text(str(root))],
        )
    problems = verify_acquisition(root)
    if problems:
        raise InputError(
            f"{root}: the frozen files do not match {RECORD_FILENAME}; "
            "acquire the records again into a new directory",
            details=problems,
        )
    raw = (root / RECORD_FILENAME).read_bytes()
    record = json.loads(raw.decode("utf-8"))
    if record["status"] != "complete":
        failed = [
            f"{item['pdb_id']}:{item['uniprot_accession']}: {item['status']}"
            for item in record["items"]
            if item["status"] != "complete"
        ]
        raise InputError(
            f"{root / RECORD_FILENAME}: the acquisition is {record['status']}; "
            "only a complete acquisition can be assessed",
            details=failed,
        )
    return Acquisition(root, record, hashlib.sha256(raw).hexdigest())


def _json_object(raw: bytes, root: Path, files, name: str, pdb_id: str) -> dict[str, Any]:
    path = root / files[name]["file"]
    try:
        parsed = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as error:
        raise InputError(f"{path}: not a JSON record: {error}") from error
    if not isinstance(parsed, dict):
        raise InputError(f"{path}: the JSON record is not an object")
    return parsed


def _graphql_entries(graphql: dict[str, Any], root: Path, files, pdb_id: str) -> list[dict]:
    path = root / files["rcsb_graphql"]["file"]
    data = graphql.get("data")
    entries = data.get("entries") if isinstance(data, dict) else None
    if not isinstance(entries, list) or len(entries) != 1:
        raise InputError(f"{path}: expected exactly one entry for {pdb_id}")
    described = entries[0].get("rcsb_id") if isinstance(entries[0], dict) else entries[0]
    if described != pdb_id:
        raise InputError(f"{path}: the RCSB GraphQL record describes {described!r}, not {pdb_id}")
    return entries
