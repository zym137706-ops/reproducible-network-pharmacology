"""Synthetic frozen acquisitions for deterministic mmCIF assembly-enumeration tests.

The fixture writes only synthetic records through the real ``rnp acquire`` path with a fake
fetcher. Nothing here reads a real structure or touches the network.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import receptor_support as _receptor_support
from acquire_support import FakeClock as _FakeClock
from acquire_support import FakeFetcher as _FakeFetcher
from acquire_support import entry_url as _entry_url
from acquire_support import mmcif_url as _mmcif_url
from acquire_support import reply as _reply
from acquire_support import uniprot_url as _uniprot_url

from rnp.acquire import acquire as _acquire

__all__ = [
    "PROTEIN",
    "Entity",
    "Chain",
    "AssemblySpec",
    "BASE",
    "mmcif_text",
    "frozen_directory",
]

PROTEIN = "polypeptide(L)"


@dataclass(frozen=True)
class Entity:
    id: str
    type: str
    description: str = "synthetic entity"


@dataclass(frozen=True)
class Chain:
    label_asym_id: str
    entity_id: str
    auth_asym_id: str
    residues: tuple[str, ...] = ("ALA", "GLY")
    with_coordinates: bool = True
    model: int = 1


@dataclass(frozen=True)
class AssemblySpec:
    pdb_id: str = "9ZZZ"
    accession: str = "P00918"
    entities: tuple[Entity, ...] = (Entity("1", PROTEIN), Entity("2", "non-polymer"))
    chains: tuple[Chain, ...] = (
        Chain("A", "1", "A"),
        Chain("B", "1", "B"),
        Chain("L", "2", "C", residues=("LIG",)),
    )
    assembly_id: str = "1"
    assembly_details: str = "monomeric"
    gen_rows: tuple[tuple[str, str, str], ...] = (("1", "1", "A,B,L"),)
    oper_list: tuple[tuple[str, str, str, str], ...] = (
        ("1", "identity operation", "1_555", "x,y,z"),
    )
    emit_model_column: bool = True
    omit_assembly: bool = False
    omit_gen: bool = False
    omit_oper_list: bool = False
    omit_struct_asym: bool = False
    cif_block: str | None = None


BASE = AssemblySpec()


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


def mmcif_text(spec: AssemblySpec = BASE) -> str:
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
        chunks.append(
            _loop(
                ["_struct_asym.id", "_struct_asym.entity_id", "_struct_asym.details"],
                [
                    [chain.label_asym_id, chain.entity_id, "?"]
                    for chain in spec.chains
                ],
            )
        )

    polymer_entities = [
        entity for entity in spec.entities if _is_protein(entity)
    ]
    if polymer_entities:
        entity_poly_rows = []
        for entity in polymer_entities:
            chain = next(
                (item for item in spec.chains if item.entity_id == entity.id),
                None,
            )
            residues = () if chain is None else chain.residues
            sequence = "".join(
                _receptor_support.THREE.get(residue, "X") for residue in residues
            )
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
    for chain in spec.chains:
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

    protein_labels = {
        chain.label_asym_id
        for chain in spec.chains
        if _is_protein(entities_by_id.get(chain.entity_id))
    }
    listed_labels = {
        label.strip()
        for assembly_id, _expression, asym_list in spec.gen_rows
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
                        str(len(listed_labels)),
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
                [list(row) for row in spec.gen_rows],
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
    for chain in spec.chains:
        if not chain.with_coordinates:
            continue
        if _is_protein(entities_by_id.get(chain.entity_id)):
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
        else:
            for residue in chain.residues:
                serial += 1
                row = [
                    "HETATM",
                    str(serial),
                    "C",
                    residue,
                    ".",
                    residue,
                    chain.label_asym_id,
                    chain.entity_id,
                    ".",
                    "?",
                    f"{serial}.000",
                    f"{serial * 2}.000",
                    f"{serial * 3}.000",
                    "1.00",
                    ".",
                    chain.auth_asym_id,
                ]
                if spec.emit_model_column:
                    row.append(str(chain.model))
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
    tmp_path,
    spec: AssemblySpec = BASE,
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
        acquisition_id="20261224T000000Z_receptortest",
    )
    assert result.record["status"] == "complete", result.record["warnings"]
    return out
