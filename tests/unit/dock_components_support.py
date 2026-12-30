"""Synthetic frozen acquisitions, rule payloads and helper builders for component-decision tests.

Everything written here is synthetic. The frozen directories are produced through the real
``rnp acquire`` path with a fake fetcher and a fake clock, so the acquisition record and file
hashes are genuine verified bytes. Nothing here reads a real structure or touches the network.
"""

from __future__ import annotations

import copy
import hashlib
import json
from collections.abc import Mapping
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import receptor_support as _receptor_support
from acquire_support import FakeClock as _FakeClock
from acquire_support import FakeFetcher as _FakeFetcher
from acquire_support import entry_url as _entry_url
from acquire_support import mmcif_url as _mmcif_url
from acquire_support import reply as _reply
from acquire_support import uniprot_url as _uniprot_url
from dock_linked_fixture import full_assembly_protocol as _full_assembly_protocol

from rnp.acquire import acquire as _acquire
from rnp.receptors.model import ONE_LETTER as _ONE_LETTER

__all__ = [
    "ACCESSION",
    "ASSEMBLY_ID",
    "COMPONENT_BASE",
    "CONTROL_COMP_ID",
    "CONTROL_LABEL_ASYM_ID",
    "DEFAULT_ASYM_LIST",
    "DEFAULT_COMPONENT_CLASSES",
    "DEFAULT_LABELS",
    "DEFAULT_RULE_IDS",
    "DEFAULT_RULE_REFS",
    "DEFAULT_RULE_VERSION",
    "NON_NATIVE_CATEGORIES",
    "PDB_ID",
    "PROTEIN",
    "RECEPTOR_ID",
    "ComponentSpec",
    "Entity",
    "NonPolymerResidue",
    "ProteinChain",
    "bind_component_rules",
    "canonical_json_bytes",
    "component_classes",
    "component_inputs",
    "component_protocol",
    "default_rule_documents",
    "frozen_directory",
    "mmcif_text",
    "replace_residue",
    "rule_bytes",
    "rule_payload",
    "set_policy",
    "structure_path",
    "sync_structure_bytes",
    "with_bound_rule",
]

PROTEIN = "polypeptide(L)"
PDB_ID = "9ZZZ"
ACCESSION = "P00918"
ASSEMBLY_ID = "1"
RECEPTOR_ID = "REC-0123456789ab"
CONTROL_COMP_ID = "LIG"
CONTROL_LABEL_ASYM_ID = "L"
DEFAULT_RULE_VERSION = "2000.1-synthetic"
NON_NATIVE_CATEGORIES = ("water", "metal", "cofactor", "other_ligand")
DEFAULT_RULE_IDS = {
    "water": "synthetic-component-water",
    "metal": "synthetic-component-metal",
    "cofactor": "synthetic-component-cofactor",
    "other_ligand": "synthetic-component-other-ligand",
}
DEFAULT_COMPONENT_CLASSES = {
    "LIG": "other_ligand",
    "HOH": "water",
    "ZN": "metal",
    "COF": "cofactor",
    "FAD": "cofactor",
}


@dataclass(frozen=True)
class Entity:
    id: str
    type: str
    description: str = "synthetic entity"


@dataclass(frozen=True)
class ProteinChain:
    label_asym_id: str = "A"
    entity_id: str = "1"
    auth_asym_id: str = "A"
    residues: tuple[str, ...] = ("ALA", "GLY")
    model: int = 1


@dataclass(frozen=True)
class NonPolymerResidue:
    label_asym_id: str
    auth_asym_id: str
    comp_id: str
    auth_seq_num: int | str
    ins_code: str = "?"
    entity_id: str = "2"
    atoms: int = 1


def _default_entities() -> tuple[Entity, ...]:
    return (
        Entity("1", PROTEIN, "synthetic protein"),
        Entity("2", "water", "synthetic water"),
        Entity("3", "non-polymer", "synthetic metal"),
        Entity("4", "non-polymer", "synthetic cofactor"),
        Entity("5", "non-polymer", "synthetic native ligand"),
        Entity("6", "non-polymer", "synthetic other ligand"),
    )


def _default_residues() -> tuple[NonPolymerResidue, ...]:
    return (
        NonPolymerResidue("W", "W", "HOH", 1, entity_id="2"),
        NonPolymerResidue("W", "W", "HOH", 2, entity_id="2"),
        NonPolymerResidue("W", "W", "HOH", 3, entity_id="2"),
        NonPolymerResidue("M", "M", "ZN", 201, entity_id="3"),
        NonPolymerResidue("M", "M", "ZN", 202, entity_id="3"),
        NonPolymerResidue("C1", "E", "COF", 301, entity_id="4"),
        NonPolymerResidue("C2", "F", "COF", 302, entity_id="4"),
        NonPolymerResidue("C3", "G", "FAD", 303, entity_id="4"),
        NonPolymerResidue("L", "C", "LIG", 501, entity_id="5", atoms=3),
        NonPolymerResidue("L2", "D", "LIG", 502, entity_id="6"),
    )


@dataclass(frozen=True)
class ComponentSpec:
    pdb_id: str = PDB_ID
    accession: str = ACCESSION
    assembly_id: str = ASSEMBLY_ID
    assembly_details: str = "monomeric"
    protein_chains: tuple[ProteinChain, ...] = (
        ProteinChain("A", "1", "A"),
        ProteinChain("B", "1", "B"),
    )
    residues: tuple[NonPolymerResidue, ...] = _default_residues()
    entities: tuple[Entity, ...] = _default_entities()
    gen_rows: tuple[tuple[str, str, str], ...] | None = None
    oper_list: tuple[tuple[str, str, str, str], ...] = (
        ("1", "identity operation", "1_555", "x,y,z"),
    )
    emit_model_column: bool = True
    reverse_non_protein: bool = False
    omit_assembly: bool = False
    omit_gen: bool = False
    omit_oper_list: bool = False
    omit_struct_asym: bool = False
    cif_block: str | None = None


COMPONENT_BASE = ComponentSpec()


def _all_labels(spec: ComponentSpec) -> tuple[str, ...]:
    labels = [chain.label_asym_id for chain in spec.protein_chains]
    for residue in spec.residues:
        if residue.label_asym_id not in labels:
            labels.append(residue.label_asym_id)
    return tuple(labels)


DEFAULT_LABELS = _all_labels(COMPONENT_BASE)
DEFAULT_ASYM_LIST = ",".join(DEFAULT_LABELS)


def component_classes() -> dict[str, str]:
    """Return a fresh default ``comp_id -> category`` mapping."""
    return dict(DEFAULT_COMPONENT_CLASSES)


def rule_bytes() -> dict[tuple[str, str], bytes]:
    """Return a fresh mapping of ``(rule_id, rule_version)`` to canonical rule bytes."""
    return dict(_DEFAULT_RULE_BYTES)


def default_rule_documents() -> dict[str, dict[str, Any]]:
    """Return fresh copies of the four default synthetic rule documents."""
    return copy.deepcopy(_DEFAULT_RULE_DOCUMENTS)


def canonical_json_bytes(value: Any) -> bytes:
    """Encode ``value`` as deterministic canonical UTF-8 JSON bytes."""
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def rule_payload(
    category: str,
    rule_id: str,
    *,
    comp_id_rules: tuple[Mapping[str, Any], ...] | list[Mapping[str, Any]] = (),
    instance_rules: tuple[Mapping[str, Any], ...] | list[Mapping[str, Any]] = (),
    rule_version: str = DEFAULT_RULE_VERSION,
) -> tuple[bytes, dict[str, str]]:
    """Build deterministic rule bytes and the matching bound rule reference."""
    document = {
        "schema_version": "1.0",
        "rule_id": rule_id,
        "rule_version": rule_version,
        "category": category,
        "comp_id_rules": [dict(entry) for entry in comp_id_rules],
        "instance_rules": [dict(entry) for entry in instance_rules],
    }
    raw = canonical_json_bytes(document)
    reference = {
        "rule_id": rule_id,
        "rule_version": rule_version,
        "content_sha256": hashlib.sha256(raw).hexdigest(),
    }
    return raw, reference


_DEFAULT_RULE_DOCUMENTS: dict[str, dict[str, Any]] = {
    "water": {
        "schema_version": "1.0",
        "rule_id": DEFAULT_RULE_IDS["water"],
        "rule_version": DEFAULT_RULE_VERSION,
        "category": "water",
        "comp_id_rules": [
            {
                "comp_id": "HOH",
                "decision": "removed",
                "reason": "synthetic water removal",
            }
        ],
        "instance_rules": [],
    },
    "metal": {
        "schema_version": "1.0",
        "rule_id": DEFAULT_RULE_IDS["metal"],
        "rule_version": DEFAULT_RULE_VERSION,
        "category": "metal",
        "comp_id_rules": [
            {
                "comp_id": "ZN",
                "decision": "removed",
                "reason": "synthetic metal removal",
            }
        ],
        "instance_rules": [
            {
                "comp_id": "ZN",
                "label_asym_id": "M",
                "auth_asym_id": "M",
                "auth_seq_num": 202,
                "ins_code": "",
                "decision": "kept",
                "reason": "synthetic metal instance retention",
            }
        ],
    },
    "cofactor": {
        "schema_version": "1.0",
        "rule_id": DEFAULT_RULE_IDS["cofactor"],
        "rule_version": DEFAULT_RULE_VERSION,
        "category": "cofactor",
        "comp_id_rules": [
            {
                "comp_id": "COF",
                "decision": "kept",
                "reason": "synthetic critical cofactor kept",
                "critical": True,
                "template": "COF-TPL",
            },
            {
                "comp_id": "FAD",
                "decision": "kept",
                "reason": "synthetic optional cofactor kept",
                "critical": False,
                "template": None,
            },
        ],
        "instance_rules": [],
    },
    "other_ligand": {
        "schema_version": "1.0",
        "rule_id": DEFAULT_RULE_IDS["other_ligand"],
        "rule_version": DEFAULT_RULE_VERSION,
        "category": "other_ligand",
        "comp_id_rules": [
            {
                "comp_id": "LIG",
                "decision": "removed",
                "reason": "synthetic other ligand removal",
            }
        ],
        "instance_rules": [],
    },
}


def _default_rule_bundle() -> tuple[
    dict[tuple[str, str], bytes], dict[str, dict[str, str]]
]:
    raw: dict[tuple[str, str], bytes] = {}
    refs: dict[str, dict[str, str]] = {}
    for category, document in _DEFAULT_RULE_DOCUMENTS.items():
        data = canonical_json_bytes(document)
        key = (document["rule_id"], document["rule_version"])
        raw[key] = data
        refs[category] = {
            "rule_id": document["rule_id"],
            "rule_version": document["rule_version"],
            "content_sha256": hashlib.sha256(data).hexdigest(),
        }
    return raw, refs


_DEFAULT_RULE_BYTES, DEFAULT_RULE_REFS = _default_rule_bundle()


def component_protocol() -> dict[str, Any]:
    """Return a fresh full-assembly protocol bound to the default synthetic rules."""
    protocol = _full_assembly_protocol()
    receptor = protocol["preparation"]["receptor"]
    for category in NON_NATIVE_CATEGORIES:
        receptor[f"{category}_policy"] = "explicit_per_component"
        receptor["component_rules"][category] = copy.deepcopy(DEFAULT_RULE_REFS[category])
    return protocol


def set_policy(
    protocol: Mapping[str, Any],
    category: str,
    policy: str,
    *,
    refs: Mapping[str, Mapping[str, str]] | None = None,
) -> dict[str, Any]:
    """Return a copy of ``protocol`` with one component policy and its rule binding set."""
    if category not in NON_NATIVE_CATEGORIES:
        raise ValueError(f"unknown component category {category!r}")
    if policy not in ("explicit_per_component", "remove_all", "retain_all"):
        raise ValueError(f"unknown component policy {policy!r}")
    out = copy.deepcopy(dict(protocol))
    receptor = out["preparation"]["receptor"]
    receptor[f"{category}_policy"] = policy
    if policy in ("remove_all", "retain_all"):
        receptor["component_rules"][category] = None
    else:
        source = DEFAULT_RULE_REFS if refs is None else refs
        receptor["component_rules"][category] = copy.deepcopy(dict(source[category]))
    return out


def bind_component_rules(
    protocol: Mapping[str, Any], refs: Mapping[str, Mapping[str, str]]
) -> dict[str, Any]:
    """Return a copy of ``protocol`` whose referenced component rules are ``refs``."""
    out = copy.deepcopy(dict(protocol))
    receptor = out["preparation"]["receptor"]
    for category, reference in refs.items():
        receptor["component_rules"][category] = copy.deepcopy(dict(reference))
    return out


def with_bound_rule(
    protocol: Mapping[str, Any],
    rules: Mapping[tuple[str, str], Any],
    category: str,
    raw: Any,
    *,
    rule_id: str | None = None,
    rule_version: str | None = None,
) -> tuple[dict[str, Any], dict[tuple[str, str], Any]]:
    """Bind exact ``raw`` bytes to one category and re-hash its protocol reference.

    The new reference uses ``rule_id``/``rule_version`` when given, else the existing
    reference's identity, and its ``content_sha256`` always equals SHA-256 of ``raw``. This
    lets a test reach later rule checks (strict JSON, schema, identity, duplicates) without
    stopping at the hash check.
    """
    existing = protocol["preparation"]["receptor"]["component_rules"][category]
    if rule_id is None:
        rule_id = (
            existing["rule_id"]
            if isinstance(existing, Mapping)
            else DEFAULT_RULE_IDS[category]
        )
    if rule_version is None:
        rule_version = (
            existing["rule_version"]
            if isinstance(existing, Mapping)
            else DEFAULT_RULE_VERSION
        )
    out_protocol = copy.deepcopy(dict(protocol))
    out_rules = dict(rules)
    out_protocol["preparation"]["receptor"]["component_rules"][category] = {
        "rule_id": rule_id,
        "rule_version": rule_version,
        "content_sha256": hashlib.sha256(raw).hexdigest(),
    }
    out_rules[(rule_id, rule_version)] = raw
    return out_protocol, out_rules


def component_inputs() -> dict[str, Any]:
    """Return fresh keyword arguments for ``decide_components`` on the default fixture."""
    return {
        "pdb_id": PDB_ID,
        "accession": ACCESSION,
        "assembly_id": ASSEMBLY_ID,
        "receptor_id": RECEPTOR_ID,
        "protocol": component_protocol(),
        "rule_bytes": rule_bytes(),
        "component_classes": component_classes(),
        "control_comp_id": CONTROL_COMP_ID,
        "control_label_asym_id": CONTROL_LABEL_ASYM_ID,
    }


def replace_residue(
    spec: ComponentSpec,
    label_asym_id: str,
    match_auth_seq_num: int | str,
    **changes: Any,
) -> ComponentSpec:
    """Return ``spec`` with the one matching residue replaced by ``changes``."""
    matches = [
        index
        for index, residue in enumerate(spec.residues)
        if residue.label_asym_id == label_asym_id
        and str(residue.auth_seq_num) == str(match_auth_seq_num)
    ]
    if len(matches) != 1:
        raise ValueError(
            f"expected one residue at {label_asym_id}/{match_auth_seq_num}, "
            f"found {len(matches)}"
        )
    residues = list(spec.residues)
    residues[matches[0]] = replace(residues[matches[0]], **changes)
    return replace(spec, residues=tuple(residues))


def _q(value: object) -> str:
    text = str(value)
    if (
        text
        and not any(char.isspace() for char in text)
        and not text.startswith(("_", "#", ";", "'", '"'))
        and text.lower() not in ("loop_", "stop_", "global_")
        and not text.lower().startswith(("data_", "save_"))
    ):
        return text
    return "'" + text + "'"


def _loop(tags: list[str], rows: list[list[object]]) -> str:
    lines = ["loop_", *tags]
    lines.extend(" ".join(_q(cell) for cell in row) for row in rows)
    lines.append("#")
    return "\n".join(lines) + "\n"


def _is_protein(entity: Entity | None) -> bool:
    return entity is not None and entity.type.startswith("polypeptide")


def _gen_rows(spec: ComponentSpec) -> tuple[tuple[str, str, str], ...]:
    if spec.gen_rows is not None:
        return spec.gen_rows
    return ((spec.assembly_id, "1", ",".join(_all_labels(spec))),)


def mmcif_text(spec: ComponentSpec = COMPONENT_BASE) -> str:
    """Return deterministic synthetic mmCIF text for ``spec``."""
    entities_by_id = {entity.id: entity for entity in spec.entities}
    chunks = [
        f"data_{spec.cif_block or spec.pdb_id}\n#\n",
        f"_entry.id {_q(spec.pdb_id)}\n#\n",
    ]
    chunks.append(
        _loop(
            ["_entity.id", "_entity.type", "_entity.pdbx_description"],
            [[entity.id, entity.type, entity.description] for entity in spec.entities],
        )
    )
    if not spec.omit_struct_asym:
        struct_rows: list[list[object]] = [
            [chain.label_asym_id, chain.entity_id, "?"] for chain in spec.protein_chains
        ]
        seen_labels = {chain.label_asym_id for chain in spec.protein_chains}
        for residue in spec.residues:
            if residue.label_asym_id in seen_labels:
                continue
            seen_labels.add(residue.label_asym_id)
            struct_rows.append([residue.label_asym_id, residue.entity_id, "?"])
        chunks.append(
            _loop(
                ["_struct_asym.id", "_struct_asym.entity_id", "_struct_asym.details"],
                struct_rows,
            )
        )

    polymer_entities = [entity for entity in spec.entities if _is_protein(entity)]
    if polymer_entities:
        entity_poly_rows = []
        for entity in polymer_entities:
            chain = next(
                (item for item in spec.protein_chains if item.entity_id == entity.id),
                None,
            )
            residues = () if chain is None else chain.residues
            sequence = "".join(_ONE_LETTER.get(residue, "X") for residue in residues)
            entity_poly_rows.append([entity.id, entity.type, sequence])
        chunks.append(
            _loop(
                [
                    "_entity_poly.entity_id",
                    "_entity_poly.type",
                    "_entity_poly.pdbx_seq_one_letter_code_can",
                ],
                entity_poly_rows,
            )
        )

    scheme_rows: list[list[object]] = []
    for chain in spec.protein_chains:
        if not _is_protein(entities_by_id.get(chain.entity_id)):
            continue
        for seq_id, residue in enumerate(chain.residues, 1):
            scheme_rows.append(
                [
                    chain.label_asym_id,
                    chain.entity_id,
                    str(seq_id),
                    residue,
                    str(seq_id),
                    str(seq_id),
                    chain.auth_asym_id,
                    "?",
                ]
            )
    if scheme_rows:
        chunks.append(
            _loop(
                [
                    "_pdbx_poly_seq_scheme.asym_id",
                    "_pdbx_poly_seq_scheme.entity_id",
                    "_pdbx_poly_seq_scheme.seq_id",
                    "_pdbx_poly_seq_scheme.mon_id",
                    "_pdbx_poly_seq_scheme.pdb_seq_num",
                    "_pdbx_poly_seq_scheme.auth_seq_num",
                    "_pdbx_poly_seq_scheme.pdb_strand_id",
                    "_pdbx_poly_seq_scheme.pdb_ins_code",
                ],
                scheme_rows,
            )
        )

    gen_rows = _gen_rows(spec)
    protein_labels = {chain.label_asym_id for chain in spec.protein_chains}
    listed_protein = {
        label.strip()
        for assembly_id, _expression, asym_list in gen_rows
        if assembly_id == spec.assembly_id
        for label in asym_list.split(",")
        if label.strip() in protein_labels
    }
    if not spec.omit_assembly:
        chunks.append(
            _loop(
                [
                    "_pdbx_struct_assembly.id",
                    "_pdbx_struct_assembly.details",
                    "_pdbx_struct_assembly.method_details",
                    "_pdbx_struct_assembly.oligomeric_details",
                    "_pdbx_struct_assembly.oligomeric_count",
                ],
                [
                    [
                        spec.assembly_id,
                        spec.assembly_details,
                        "?",
                        "global",
                        str(len(listed_protein)),
                    ]
                ],
            )
        )
    if not spec.omit_gen:
        chunks.append(
            _loop(
                [
                    "_pdbx_struct_assembly_gen.assembly_id",
                    "_pdbx_struct_assembly_gen.oper_expression",
                    "_pdbx_struct_assembly_gen.asym_id_list",
                ],
                [list(row) for row in gen_rows],
            )
        )
    if not spec.omit_oper_list:
        chunks.append(
            _loop(
                [
                    "_pdbx_struct_oper_list.id",
                    "_pdbx_struct_oper_list.type",
                    "_pdbx_struct_oper_list.name",
                    "_pdbx_struct_oper_list.symmetry_operation",
                ],
                [list(row) for row in spec.oper_list],
            )
        )

    atom_rows: list[list[object]] = []
    serial = 0
    for chain in spec.protein_chains:
        if not _is_protein(entities_by_id.get(chain.entity_id)):
            continue
        for seq_id, residue in enumerate(chain.residues, 1):
            serial += 1
            row: list[object] = [
                "ATOM",
                str(serial),
                "C",
                "CA",
                ".",
                residue,
                chain.label_asym_id,
                chain.entity_id,
                str(seq_id),
                "?",
                f"{serial}.000",
                f"{serial * 2}.000",
                f"{serial * 3}.000",
                "1.00",
                str(seq_id),
                chain.auth_asym_id,
            ]
            if spec.emit_model_column:
                row.append(str(chain.model))
            atom_rows.append(row)

    residues = spec.residues[::-1] if spec.reverse_non_protein else spec.residues
    for residue in residues:
        for atom_index in range(1, residue.atoms + 1):
            serial += 1
            row = [
                "HETATM",
                str(serial),
                "C",
                f"A{atom_index}",
                ".",
                residue.comp_id,
                residue.label_asym_id,
                residue.entity_id,
                ".",
                residue.ins_code or "?",
                f"{serial}.000",
                f"{serial * 2}.000",
                f"{serial * 3}.000",
                "1.00",
                str(residue.auth_seq_num),
                residue.auth_asym_id,
            ]
            if spec.emit_model_column:
                row.append("1")
            atom_rows.append(row)

    atom_tags = [
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
    ]
    if spec.emit_model_column:
        atom_tags.append("_atom_site.pdbx_PDB_model_num")
    chunks.append(_loop(atom_tags, atom_rows))
    return "".join(chunks)


def frozen_directory(
    tmp_path: Path,
    spec: ComponentSpec = COMPONENT_BASE,
    *,
    accession: str | None = None,
    name: str = "acquisition",
) -> Path:
    """Write a complete frozen acquisition for ``spec`` and return its directory."""
    target_accession = accession or spec.accession
    receptor_spec = _receptor_support.spec(
        pdb_id=spec.pdb_id,
        accession=target_accession,
    )
    out = Path(tmp_path) / name
    routes = {
        ("GET", _mmcif_url(spec.pdb_id)): _reply(
            mmcif_text(spec).encode("utf-8"),
            headers={"last-modified": "L"},
        ),
        ("GET", _entry_url(spec.pdb_id)): _reply(
            _receptor_support.entry_text(receptor_spec).encode("utf-8")
        ),
        ("GET", _uniprot_url(target_accession)): _reply(
            _receptor_support.uniprot_text(receptor_spec).encode("utf-8"),
            headers={"x-uniprot-release": "2026_04"},
        ),
    }
    result = _acquire(
        [(spec.pdb_id, target_accession)],
        out,
        fetcher=_FakeFetcher(
            routes,
            graphql=lambda _pdb_id: _reply(
                _receptor_support.graphql_text(receptor_spec).encode("utf-8")
            ),
        ),
        now=_FakeClock(),
        acquisition_id="20261224T000000Z_componenttest",
    )
    assert result.record["status"] == "complete", result.record["warnings"]
    return out


def structure_path(directory: Path, pdb_id: str = PDB_ID) -> Path:
    """Return the one frozen mmCIF path of ``pdb_id`` below ``directory``."""
    matches = sorted(Path(directory).rglob(f"{pdb_id}.cif"))
    if len(matches) != 1:
        raise ValueError(f"expected one {pdb_id}.cif below {directory}, found {len(matches)}")
    return matches[0]


def sync_structure_bytes(directory: Path, raw: bytes) -> None:
    """Replace the frozen mmCIF bytes and update the acquisition record hashes."""
    record_path = Path(directory) / "acquisition_record.json"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    replaced = 0
    for request in record["requests"]:
        if request["role"] == "structure_mmcif":
            path = Path(directory) / request["frozen_file"]
            path.write_bytes(raw)
            request["bytes"] = len(raw)
            request["sha256"] = hashlib.sha256(raw).hexdigest()
            replaced += 1
            break
    if replaced != 1:
        raise ValueError("acquisition record has no structure_mmcif request")
    record_path.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
