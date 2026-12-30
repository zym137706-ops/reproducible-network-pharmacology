"""Synthetic frozen acquisitions and rule payloads for M3.4.4 residue-decision tests.

Everything written here is synthetic. The frozen directories are produced through the real
``rnp.acquire`` path with fake fetchers and clocks, so the acquisition record and file hashes
are genuine verified bytes. Nothing here reads a real structure or touches the network.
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
from rnp.docking.components import decide_components as _decide_components
from rnp.receptors.model import ONE_LETTER as _ONE_LETTER
from rnp.receptors.quality import _SIDE

__all__ = [
    "ACCESSION",
    "ASSEMBLY_ID",
    "BASE_SPEC",
    "CONTROL_COMP_ID",
    "CONTROL_LABEL_ASYM_ID",
    "PDB_ID",
    "RECEPTOR_ID",
    "ProteinResidue",
    "ResidueSpec",
    "canonical_json_bytes",
    "component_classes",
    "component_rule_documents",
    "default_inputs",
    "frozen_directory",
    "mmcif_text",
    "residue_protocol",
    "residue_rule_documents",
    "rule_bytes",
    "structure_path",
    "sync_structure_bytes",
    "with_bound_rule",
    "with_modified_policy",
    "with_residue_changes",
]

PDB_ID = "9ZZZ"
ACCESSION = "P00918"
ASSEMBLY_ID = "1"
RECEPTOR_ID = "REC-0123456789ab"
CONTROL_COMP_ID = "LIG"
CONTROL_LABEL_ASYM_ID = "L"
RULE_VERSION = "2000.1-synthetic"


@dataclass(frozen=True)
class ProteinResidue:
    """One synthetic polymer residue with explicit author and entity locators."""

    label_asym_id: str
    auth_asym_id: str
    entity_id: str
    comp_id: str
    entity_seq_id: int
    auth_seq_num: int
    ins_code: str = ""
    omit_atoms: tuple[str, ...] = ()
    extra_atoms: tuple[tuple[str, str], ...] = ()
    altloc_atoms: tuple[tuple[str, str, str], ...] | None = None


@dataclass(frozen=True)
class ResidueSpec:
    """The complete synthetic polymer-residue specification for one frozen structure."""

    residues: tuple[ProteinResidue, ...]


_SER_ALTLOC_ATOMS = (
    ("N", "", "N"),
    ("CA", "", "C"),
    ("C", "", "C"),
    ("O", "", "O"),
    ("CB", "", "C"),
    ("OG", "A", "O"),
    ("OG", "B", "O"),
)


BASE_SPEC = ResidueSpec(
    residues=(
        ProteinResidue("A", "A", "1", "ALA", 1, 1),
        ProteinResidue("A", "A", "1", "TYR", 2, 2),
        ProteinResidue("A", "A", "1", "HIS", 3, 3),
        ProteinResidue("A", "A", "1", "CYS", 4, 4),
        ProteinResidue(
            "A",
            "A",
            "1",
            "SER",
            5,
            5,
            altloc_atoms=_SER_ALTLOC_ATOMS,
        ),
        ProteinResidue("A", "A", "1", "GLY", 6, 6),
        ProteinResidue("B", "B", "1", "ALA", 1, 11),
        ProteinResidue("B", "B", "1", "VAL", 2, 12),
        ProteinResidue("B", "B", "1", "MET", 3, 13),
    )
)


@dataclass(frozen=True)
class _NonPolymerInstance:
    label_asym_id: str
    auth_asym_id: str
    comp_id: str
    auth_seq_num: int
    entity_id: str
    atoms: tuple[tuple[str, str, str], ...]


_NON_POLYMER_INSTANCES = (
    _NonPolymerInstance(
        "L",
        "C",
        "LIG",
        100,
        "2",
        (("C1", "", "C"), ("O1", "", "O")),
    ),
    _NonPolymerInstance("L2", "C2", "LIG", 101, "3", (("C1", "", "C"),)),
    _NonPolymerInstance("W", "W", "HOH", 201, "4", (("O", "", "O"),)),
    _NonPolymerInstance("M", "M", "ZN", 202, "5", (("ZN", "", "ZN"),)),
    _NonPolymerInstance(
        "K",
        "K",
        "COF",
        301,
        "6",
        (("C1", "", "C"), ("O1", "", "O")),
    ),
)

_COFACTOR_RULE_DOCUMENT: dict[str, Any] = {
    "schema_version": "1.0",
    "rule_id": "synthetic-component-cofactor",
    "rule_version": RULE_VERSION,
    "category": "cofactor",
    "comp_id_rules": [
        {
            "comp_id": "COF",
            "decision": "kept",
            "reason": "cofactor retained by synthetic rule",
            "critical": True,
            "template": "COF-T",
        }
    ],
    "instance_rules": [],
}

_RESIDUE_RULE_DOCUMENTS: dict[str, dict[str, Any]] = {
    "alternate_location": {
        "schema_version": "1.0",
        "rule_id": "residue-altloc",
        "rule_version": RULE_VERSION,
        "domain": "alternate_location",
        "templates": [],
        "comp_id_rules": [],
        "instance_rules": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 5,
                "comp_id": "SER",
                "selected_altloc": "A",
            }
        ],
    },
    "protonation": {
        "schema_version": "1.0",
        "rule_id": "residue-protonation",
        "rule_version": RULE_VERSION,
        "domain": "protonation",
        "templates": [
            {
                "template_id": "ALA-T",
                "comp_id": "ALA",
                "heavy_atoms": ["N", "CA", "C", "O", "CB"],
            },
            {
                "template_id": "HIE-T",
                "comp_id": "HIS",
                "heavy_atoms": [
                    "N",
                    "CA",
                    "C",
                    "O",
                    "CB",
                    "CG",
                    "ND1",
                    "CD2",
                    "CE1",
                    "NE2",
                ],
            },
            {
                "template_id": "CYS-T",
                "comp_id": "CYS",
                "heavy_atoms": ["CB", "SG"],
            },
            {
                "template_id": "GLY-T",
                "comp_id": "GLY",
                "heavy_atoms": ["N", "CA", "C", "O"],
            },
            {
                "template_id": "MET-T",
                "comp_id": "MET",
                "heavy_atoms": ["N", "CA", "C", "O", "CB", "CG", "SD", "CE"],
            },
            {
                "template_id": "COF-T",
                "comp_id": "COF",
                "heavy_atoms": ["C1", "O1"],
            },
        ],
        "comp_id_rules": [{"comp_id": "HIS", "template": "HIE-T"}],
        "instance_rules": [
            {
                "label_asym_id": "A",
                "entity_seq_id": 1,
                "comp_id": "ALA",
                "template": "ALA-T",
            },
            {
                "label_asym_id": "A",
                "entity_seq_id": 3,
                "comp_id": "HIS",
                "template": "HIE-T",
            },
            {
                "label_asym_id": "A",
                "entity_seq_id": 4,
                "comp_id": "CYS",
                "template": "CYS-T",
            },
            {
                "label_asym_id": "A",
                "entity_seq_id": 6,
                "comp_id": "GLY",
                "template": "GLY-T",
            },
            {
                "label_asym_id": "B",
                "entity_seq_id": 1,
                "comp_id": "ALA",
                "template": "ALA-T",
            },
            {
                "label_asym_id": "B",
                "entity_seq_id": 3,
                "comp_id": "MET",
                "template": "MET-T",
            },
        ],
    },
    "modified_residue": {
        "schema_version": "1.0",
        "rule_id": "residue-modified",
        "rule_version": RULE_VERSION,
        "domain": "modified_residue",
        "templates": [
            {
                "template_id": "MSE-T",
                "comp_id": "MSE",
                "heavy_atoms": ["CB", "SE"],
            }
        ],
        "comp_id_rules": [{"comp_id": "MSE", "template": "MSE-T"}],
        "instance_rules": [],
    },
}


def canonical_json_bytes(value: Any) -> bytes:
    """Encode ``value`` as deterministic canonical UTF-8 JSON bytes."""
    return json.dumps(
        value,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    ).encode("utf-8")


def _rule_reference(document: Mapping[str, Any]) -> dict[str, str]:
    raw = canonical_json_bytes(document)
    return {
        "rule_id": document["rule_id"],
        "rule_version": document["rule_version"],
        "content_sha256": hashlib.sha256(raw).hexdigest(),
    }


_COFACTOR_RULE_REF = _rule_reference(_COFACTOR_RULE_DOCUMENT)
_RESIDUE_RULE_REFS = {
    domain: _rule_reference(document)
    for domain, document in _RESIDUE_RULE_DOCUMENTS.items()
}
_MISSING_ATOM_RULE_REF = {
    "rule_id": "residue-missing-atom",
    "rule_version": RULE_VERSION,
    "content_sha256": hashlib.sha256(b"synthetic-missing-atom-policy").hexdigest(),
}


def component_classes() -> dict[str, str]:
    """Return a fresh default ``comp_id -> category`` mapping for the synthetic fixture."""
    return {"HOH": "water", "ZN": "metal", "COF": "cofactor", "LIG": "other_ligand"}


def component_rule_documents() -> dict[str, dict[str, Any]]:
    """Return fresh copies of the synthetic component rule documents."""
    return {"cofactor": copy.deepcopy(_COFACTOR_RULE_DOCUMENT)}


def residue_rule_documents() -> dict[str, dict[str, Any]]:
    """Return fresh copies of the three synthetic residue rule documents."""
    return copy.deepcopy(_RESIDUE_RULE_DOCUMENTS)


def rule_bytes() -> dict[tuple[str, str], bytes]:
    """Return fresh exact rule bytes for the component and residue rule documents."""
    documents = [
        _COFACTOR_RULE_DOCUMENT,
        *(_RESIDUE_RULE_DOCUMENTS[domain] for domain in sorted(_RESIDUE_RULE_DOCUMENTS)),
    ]
    return {
        (document["rule_id"], document["rule_version"]): canonical_json_bytes(document)
        for document in documents
    }


def with_bound_rule(
    protocol: Mapping[str, Any],
    rule_bytes: Mapping[tuple[str, str], bytes],
    slot: str,
    raw: bytes,
) -> tuple[dict[str, Any], dict[tuple[str, str], bytes]]:
    """Bind exact ``raw`` bytes to one residue or cofactor rule slot."""
    if slot in ("alternate_location", "protonation", "modified_residue"):
        rule_key = f"{slot}_rule"
    elif slot == "cofactor":
        rule_key = None
    else:
        raise ValueError(f"unknown residue rule slot {slot!r}")

    metadata = json.loads(raw.decode("utf-8"))
    reference = {
        "rule_id": metadata["rule_id"],
        "rule_version": metadata["rule_version"],
        "content_sha256": hashlib.sha256(raw).hexdigest(),
    }
    out_protocol = copy.deepcopy(dict(protocol))
    out_rules = copy.deepcopy(dict(rule_bytes))
    receptor = out_protocol["preparation"]["receptor"]
    if rule_key is None:
        receptor["component_rules"]["cofactor"] = reference
    else:
        receptor[rule_key] = reference
    out_rules[(metadata["rule_id"], metadata["rule_version"])] = raw
    return out_protocol, out_rules


def residue_protocol(**policy_overrides: Any) -> dict[str, Any]:
    """Return a fresh full-assembly protocol bound to the synthetic residue rules."""
    protocol = _full_assembly_protocol()
    receptor = protocol["preparation"]["receptor"]
    original_component_refs = copy.deepcopy(receptor["component_rules"])
    receptor.update(
        {
            "protein_chain_policy": "all_assembly_protein_chains",
            "water_policy": "remove_all",
            "metal_policy": "remove_all",
            "cofactor_policy": "explicit_per_component",
            "other_ligand_policy": "remove_all",
            "component_rules": {
                "water": None,
                "metal": None,
                "cofactor": copy.deepcopy(_COFACTOR_RULE_REF),
                "other_ligand": None,
            },
            "alternate_location_policy": "explicit_per_residue",
            "alternate_location_rule": copy.deepcopy(
                _RESIDUE_RULE_REFS["alternate_location"]
            ),
            "missing_atom_policy": "block",
            "missing_atom_rule": None,
            "protonation_policy": "explicit_per_residue",
            "protonation_rule": copy.deepcopy(_RESIDUE_RULE_REFS["protonation"]),
            "modified_residue_policy": "block",
            "modified_residue_rule": None,
        }
    )
    for key, value in policy_overrides.items():
        receptor[key] = copy.deepcopy(value)

    rules = receptor["component_rules"]
    if isinstance(rules, dict) and "component_rules" not in policy_overrides:
        for category in ("water", "metal", "cofactor", "other_ligand"):
            policy_key = f"{category}_policy"
            if policy_key not in policy_overrides:
                continue
            if receptor[policy_key] != "explicit_per_component":
                rules[category] = None
            elif category == "cofactor":
                rules[category] = copy.deepcopy(_COFACTOR_RULE_REF)
            else:
                rules[category] = copy.deepcopy(original_component_refs[category])

    if (
        "alternate_location_policy" in policy_overrides
        and "alternate_location_rule" not in policy_overrides
    ):
        receptor["alternate_location_rule"] = (
            copy.deepcopy(_RESIDUE_RULE_REFS["alternate_location"])
            if receptor["alternate_location_policy"] == "explicit_per_residue"
            else None
        )
    if "missing_atom_policy" in policy_overrides and "missing_atom_rule" not in policy_overrides:
        receptor["missing_atom_rule"] = (
            copy.deepcopy(_MISSING_ATOM_RULE_REF)
            if receptor["missing_atom_policy"] == "explicit_deletion_only"
            else None
        )
    if "protonation_policy" in policy_overrides and "protonation_rule" not in policy_overrides:
        receptor["protonation_rule"] = copy.deepcopy(_RESIDUE_RULE_REFS["protonation"])
    if (
        "modified_residue_policy" in policy_overrides
        and "modified_residue_rule" not in policy_overrides
    ):
        receptor["modified_residue_rule"] = (
            copy.deepcopy(_RESIDUE_RULE_REFS["modified_residue"])
            if receptor["modified_residue_policy"] == "explicit_template_only"
            else None
        )
    return protocol


def with_modified_policy(
    protocol: Mapping[str, Any], policy: str = "explicit_template_only"
) -> dict[str, Any]:
    """Return a copy whose modified-residue policy and bound reference stay consistent."""
    out = copy.deepcopy(dict(protocol))
    receptor = out["preparation"]["receptor"]
    receptor["modified_residue_policy"] = policy
    receptor["modified_residue_rule"] = (
        copy.deepcopy(_RESIDUE_RULE_REFS["modified_residue"])
        if policy == "explicit_template_only"
        else None
    )
    return out


def with_residue_changes(
    spec: ResidueSpec,
    label_asym_id: str,
    entity_seq_id: int,
    **changes: Any,
) -> ResidueSpec:
    """Return ``spec`` with the one matching residue replaced by ``changes``."""
    matches = [
        index
        for index, residue in enumerate(spec.residues)
        if residue.label_asym_id == label_asym_id
        and residue.entity_seq_id == entity_seq_id
    ]
    if len(matches) != 1:
        raise ValueError(
            f"expected one residue at {label_asym_id}/{entity_seq_id}, found {len(matches)}"
        )
    residues = list(spec.residues)
    residues[matches[0]] = replace(residues[matches[0]], **changes)
    return replace(spec, residues=tuple(residues))


def _residue_atoms(residue: ProteinResidue) -> tuple[tuple[str, str, str], ...]:
    if residue.altloc_atoms is not None:
        return tuple(residue.altloc_atoms)
    side = _SIDE.get(residue.comp_id)
    if side is None:
        atoms: list[tuple[str, str, str]] = []
    else:
        names = ("N", "CA", "C", "O", *side.split())
        atoms = [(name, "", name[0].upper()) for name in names]
        if residue.comp_id == "CYS":
            atoms.append(("HG", "", "H"))
        omitted = set(residue.omit_atoms)
        atoms = [atom for atom in atoms if atom[0] not in omitted]
    atoms.extend((name, "", element) for name, element in residue.extra_atoms)
    return tuple(atoms)


def _all_labels(spec: ResidueSpec) -> tuple[str, ...]:
    labels: list[str] = []
    for residue in spec.residues:
        if residue.label_asym_id not in labels:
            labels.append(residue.label_asym_id)
    for instance in _NON_POLYMER_INSTANCES:
        if instance.label_asym_id not in labels:
            labels.append(instance.label_asym_id)
    return tuple(labels)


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


def _polymer_sequences(spec: ResidueSpec) -> list[list[object]]:
    polymer_entities: list[str] = []
    for residue in spec.residues:
        if residue.entity_id not in polymer_entities:
            polymer_entities.append(residue.entity_id)
    rows: list[list[object]] = []
    for entity_id in polymer_entities:
        first_label = next(
            residue.label_asym_id
            for residue in spec.residues
            if residue.entity_id == entity_id
        )
        sequence = "".join(
            _ONE_LETTER.get(residue.comp_id, "X")
            for residue in spec.residues
            if residue.entity_id == entity_id
            and residue.label_asym_id == first_label
        )
        rows.append([entity_id, "polypeptide(L)", sequence])
    return rows


def mmcif_text(spec: ResidueSpec = BASE_SPEC) -> str:
    """Return deterministic synthetic mmCIF text for ``spec``."""
    labels = _all_labels(spec)
    entities: list[list[object]] = [
        ["1", "polypeptide(L)", "synthetic protein"],
        *(
            [instance.entity_id, "non-polymer", f"synthetic {instance.comp_id}"]
            for instance in _NON_POLYMER_INSTANCES
        ),
    ]
    chunks = [
        f"data_{PDB_ID}\n#\n",
        f"_entry.id {_q(PDB_ID)}\n#\n",
        _loop(
            ["_entity.id", "_entity.type", "_entity.pdbx_description"],
            entities,
        ),
    ]

    struct_rows: list[list[object]] = []
    seen_labels: set[str] = set()
    for residue in spec.residues:
        if residue.label_asym_id not in seen_labels:
            seen_labels.add(residue.label_asym_id)
            struct_rows.append([residue.label_asym_id, residue.entity_id, "?"])
    for instance in _NON_POLYMER_INSTANCES:
        if instance.label_asym_id not in seen_labels:
            seen_labels.add(instance.label_asym_id)
            struct_rows.append([instance.label_asym_id, instance.entity_id, "?"])
    chunks.append(
        _loop(
            ["_struct_asym.id", "_struct_asym.entity_id", "_struct_asym.details"],
            struct_rows,
        )
    )
    chunks.append(
        _loop(
            [
                "_entity_poly.entity_id",
                "_entity_poly.type",
                "_entity_poly.pdbx_seq_one_letter_code_can",
            ],
            _polymer_sequences(spec),
        )
    )

    scheme_rows = [
        [
            residue.label_asym_id,
            residue.entity_id,
            str(residue.entity_seq_id),
            residue.comp_id,
            str(residue.auth_seq_num),
            str(residue.auth_seq_num),
            residue.auth_asym_id,
            residue.ins_code or "?",
        ]
        for residue in spec.residues
    ]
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
    protein_label_count = len({residue.label_asym_id for residue in spec.residues})
    chunks.append(
        _loop(
            [
                "_pdbx_struct_assembly.id",
                "_pdbx_struct_assembly.details",
                "_pdbx_struct_assembly.method_details",
                "_pdbx_struct_assembly.oligomeric_details",
                "_pdbx_struct_assembly.oligomeric_count",
            ],
            [[ASSEMBLY_ID, "synthetic assembly", "?", "dimeric", str(protein_label_count)]],
        )
    )
    chunks.append(
        _loop(
            [
                "_pdbx_struct_assembly_gen.assembly_id",
                "_pdbx_struct_assembly_gen.oper_expression",
                "_pdbx_struct_assembly_gen.asym_id_list",
            ],
            [[ASSEMBLY_ID, "1", ",".join(labels)]],
        )
    )
    chunks.append(
        _loop(
            [
                "_pdbx_struct_oper_list.id",
                "_pdbx_struct_oper_list.type",
                "_pdbx_struct_oper_list.name",
                "_pdbx_struct_oper_list.symmetry_operation",
            ],
            [["1", "identity operation", "1_555", "x,y,z"]],
        )
    )

    atom_rows: list[list[object]] = []
    serial = 0
    for residue in spec.residues:
        for atom_name, alt_id, element in _residue_atoms(residue):
            serial += 1
            atom_rows.append(
                [
                    "ATOM",
                    str(serial),
                    atom_name,
                    element,
                    alt_id or ".",
                    residue.comp_id,
                    residue.label_asym_id,
                    residue.entity_id,
                    str(residue.entity_seq_id),
                    residue.auth_asym_id,
                    str(residue.auth_seq_num),
                    residue.ins_code or "?",
                    "1",
                    f"{serial}.000",
                    f"{serial * 2}.000",
                    f"{serial * 3}.000",
                    "1.00",
                ]
            )
    for instance in _NON_POLYMER_INSTANCES:
        for atom_name, alt_id, element in instance.atoms:
            serial += 1
            atom_rows.append(
                [
                    "HETATM",
                    str(serial),
                    atom_name,
                    element,
                    alt_id or ".",
                    instance.comp_id,
                    instance.label_asym_id,
                    instance.entity_id,
                    ".",
                    instance.auth_asym_id,
                    str(instance.auth_seq_num),
                    "?",
                    "1",
                    f"{serial}.000",
                    f"{serial * 2}.000",
                    f"{serial * 3}.000",
                    "1.00",
                ]
            )

    atom_tags = [
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.label_atom_id",
        "_atom_site.type_symbol",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_entity_id",
        "_atom_site.label_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.pdbx_PDB_model_num",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
    ]
    chunks.append(_loop(atom_tags, atom_rows))
    return "".join(chunks)


def frozen_directory(tmp_path: Path, spec: ResidueSpec = BASE_SPEC) -> Path:
    """Write a complete frozen acquisition for ``spec`` and return its directory."""
    receptor_spec = _receptor_support.spec(pdb_id=PDB_ID, accession=ACCESSION)
    out = Path(tmp_path) / "acquisition"
    routes = {
        ("GET", _mmcif_url(PDB_ID)): _reply(
            mmcif_text(spec).encode("utf-8"),
            headers={"last-modified": "L"},
        ),
        ("GET", _entry_url(PDB_ID)): _reply(
            _receptor_support.entry_text(receptor_spec).encode("utf-8")
        ),
        ("GET", _uniprot_url(ACCESSION)): _reply(
            _receptor_support.uniprot_text(receptor_spec).encode("utf-8"),
            headers={"x-uniprot-release": "2026_04"},
        ),
    }
    result = _acquire(
        [(PDB_ID, ACCESSION)],
        out,
        fetcher=_FakeFetcher(
            routes,
            graphql=lambda _pdb_id: _reply(
                _receptor_support.graphql_text(receptor_spec).encode("utf-8")
            ),
        ),
        now=_FakeClock(),
        acquisition_id="20261224T000000Z_residuetest",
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


def default_inputs(directory: Path, **overrides: Any) -> dict[str, Any]:
    """Return default ``decide_residues`` keywords with a replayed component candidate."""
    protocol = residue_protocol()
    rules = rule_bytes()
    classes = component_classes()
    component_result = _decide_components(
        directory,
        pdb_id=PDB_ID,
        accession=ACCESSION,
        assembly_id=ASSEMBLY_ID,
        receptor_id=RECEPTOR_ID,
        protocol=protocol,
        rule_bytes=rules,
        component_classes=classes,
        control_comp_id=CONTROL_COMP_ID,
        control_label_asym_id=CONTROL_LABEL_ASYM_ID,
    )
    assert component_result.status == "decided", component_result.problems
    inputs: dict[str, Any] = {
        "pdb_id": PDB_ID,
        "accession": ACCESSION,
        "assembly_id": ASSEMBLY_ID,
        "receptor_id": RECEPTOR_ID,
        "protocol": protocol,
        "rule_bytes": rules,
        "component_classes": classes,
        "control_comp_id": CONTROL_COMP_ID,
        "control_label_asym_id": CONTROL_LABEL_ASYM_ID,
        "component_candidate": copy.deepcopy(component_result.record),
    }
    inputs.update(overrides)
    return inputs
