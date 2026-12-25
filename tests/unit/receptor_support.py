"""Synthetic frozen records and acquisition directories for the receptor tests.

The reference sequence is the one-letter alphabet in order, the construct is a short made-up
chain with a three-residue tag, an insertion code, a modified residue, an unobserved residue and
a residue with alternate locations. ``Spec`` holds what the four frozen files say; ``spec()``
replaces fields of the default and ``freeze()`` writes a complete acquisition directory through
``rnp acquire`` with a fake fetcher, so tests use the same frozen files and record the command
writes. Nothing here touches the network or describes a real structure.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from acquire_support import (
    FakeClock,
    FakeFetcher,
    entry_url,
    mmcif_url,
    reply,
    uniprot_url,
)

from rnp.acquire import acquire
from rnp.receptors.model import ONE_LETTER

PDB_ID = "9ZZZ"
ACCESSION = "P00918"
PAIR_ONE = "PAIR-0000000000a1"
PAIR_TWO = "PAIR-0000000000a2"
REFERENCE = "ACDEFGHIKLMNPQRSTVWY"
THREE = {letter: name for name, letter in ONE_LETTER.items()}
DEFAULT_LETTERS = "GSG" + REFERENCE[3:]
_names = ["GLY", "SER", "GLY", *(THREE[letter] for letter in REFERENCE[3:])]
_names[15] = "SEP"  # entity residue 16, reference position 16 (SER): a modified residue
DEFAULT_NAMES = tuple(_names)
DEFAULT_NUMBERING = (
    *((101 + offset, "") for offset in range(9)),
    (109, "A"),
    *((110 + offset, "") for offset in range(10)),
)
DEFAULT_REGIONS = ((4, 4, 17),)
DEFAULT_LIGANDS = (("LIG", "synthetic ligand", ("A",)),)
DEFAULT_ASSEMBLIES = (("1", "monomeric", 1, True),)


@dataclass(frozen=True)
class Spec:
    """What the four frozen records say; every field has a value that makes a fitting entry."""

    pdb_id: str = PDB_ID
    accession: str = ACCESSION
    reference: str = REFERENCE
    reviewed: bool = True
    uniprot_organism: str = "Homo sapiens"
    taxon_id: int = 9606
    isoform_number: str = "2"
    isoform_edits: tuple[tuple[int, int, str], ...] = ()
    names: tuple[str, ...] = DEFAULT_NAMES
    letters: str = DEFAULT_LETTERS
    numbering: tuple[tuple[int, str], ...] = DEFAULT_NUMBERING
    label_chain: str = "A"
    auth_chain: str = "A"
    extra_chains: tuple[tuple[str, str], ...] = ()
    description: str = "Synthetic protein"
    missing_atoms: tuple[int, ...] = (12,)
    zero_occupancy: tuple[int, ...] = ()
    alternates: tuple[int, ...] = (5,)
    unobs_listed: tuple[int, ...] | None = (12,)
    mmcif_ref: bool = True
    mmcif_accession: str | None = None
    mmcif_isoform: str = "?"
    mmcif_regions: tuple[tuple[int, int, int], ...] = DEFAULT_REGIONS
    mmcif_diffs: tuple[tuple[str, str], ...] = ()
    typed_diffs: tuple[tuple[str, str, int, int, str], ...] = ()
    mmcif_organism: str | None = "Homo sapiens"
    rcsb_ref: bool = True
    rcsb_accession: str | None = None
    rcsb_isoform: str | None = None
    rcsb_regions: tuple[tuple[int, int, int], ...] = DEFAULT_REGIONS
    rcsb_mutation_count: int | None = 0
    rcsb_organism: str | None = "Homo sapiens"
    rcsb_sequence: str | None = None
    rcsb_numbering: tuple[str, ...] | None = None
    ligands: tuple[tuple[str, str, tuple[str, ...]], ...] = DEFAULT_LIGANDS
    assemblies: tuple[tuple[str, str, int | None, bool], ...] = DEFAULT_ASSEMBLIES
    title: str = "Synthetic entry"
    method: str = "X-RAY DIFFRACTION"
    resolution: float | None = 1.8
    release_date: str = "2026-01-02T00:00:00Z"
    revision_date: str = "2026-03-04T00:00:00Z"
    omit_polymer_entity: bool = False
    graphql_id: str | None = None
    entry_id: str | None = None
    cif_block: str | None = None

    @property
    def chains(self) -> tuple[tuple[str, str], ...]:
        return ((self.label_chain, self.auth_chain), *self.extra_chains)

    @property
    def unobserved(self) -> tuple[int, ...]:
        return tuple(sorted(set(self.missing_atoms) | set(self.zero_occupancy)))

    @property
    def author_labels(self) -> tuple[str, ...]:
        return tuple(f"{number}{ins}" for number, ins in self.numbering)


BASE = Spec()


def spec(**changes: Any) -> Spec:
    """The default spec with the named fields replaced."""
    return replace(BASE, **changes)


def _q(value: Any) -> str:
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


def _loop(tags: list[str], rows: list[list[Any]]) -> str:
    lines = ["loop_", *tags]
    lines.extend(" ".join(_q(cell) for cell in row) for row in rows)
    lines.append("#")
    return "\n".join(lines) + "\n"


def cif_text(spec: Spec) -> str:
    """The mmCIF text of the spec's one polymer entity."""
    chunks = [f"data_{spec.cif_block or spec.pdb_id}\n#"]
    chunks.append(f"_struct.title {_q(spec.title)}\n#")
    chunks.append(
        _loop(
            ["_entity.id", "_entity.type", "_entity.pdbx_description"],
            [["1", "polymer", spec.description]],
        )
    )
    chunks.append(
        _loop(
            [
                "_entity_poly.entity_id",
                "_entity_poly.type",
                "_entity_poly.pdbx_seq_one_letter_code_can",
            ],
            [["1", "polypeptide(L)", spec.letters]],
        )
    )
    chunks.append(
        _loop(
            ["_entity_poly_seq.entity_id", "_entity_poly_seq.num", "_entity_poly_seq.mon_id"],
            [["1", str(number), name] for number, name in enumerate(spec.names, 1)],
        )
    )
    scheme = []
    for label, auth in spec.chains:
        for seq_id, ((number, ins), _name) in enumerate(
            zip(spec.numbering, spec.names, strict=True), 1
        ):
            scheme.append([label, "1", str(seq_id), str(number), str(number), auth, ins or "?"])
    chunks.append(
        _loop(
            [
                "_pdbx_poly_seq_scheme.asym_id",
                "_pdbx_poly_seq_scheme.entity_id",
                "_pdbx_poly_seq_scheme.seq_id",
                "_pdbx_poly_seq_scheme.pdb_seq_num",
                "_pdbx_poly_seq_scheme.auth_seq_num",
                "_pdbx_poly_seq_scheme.pdb_strand_id",
                "_pdbx_poly_seq_scheme.pdb_ins_code",
            ],
            scheme,
        )
    )
    if spec.mmcif_ref:
        accession = spec.mmcif_accession if spec.mmcif_accession is not None else spec.accession
        chunks.append(
            _loop(
                [
                    "_struct_ref.id",
                    "_struct_ref.db_name",
                    "_struct_ref.db_code",
                    "_struct_ref.pdbx_db_accession",
                    "_struct_ref.pdbx_db_isoform",
                    "_struct_ref.entity_id",
                ],
                [["1", "UNP", accession, accession, spec.mmcif_isoform, "1"]],
            )
        )
        align_id = 0
        alignments = []
        for _label, auth in spec.chains:
            for begin, reference, length in spec.mmcif_regions:
                align_id += 1
                alignments.append(
                    [
                        str(align_id),
                        "1",
                        auth,
                        str(begin),
                        str(begin + length - 1),
                        str(reference),
                        str(reference + length - 1),
                    ]
                )
        if alignments:
            chunks.append(
                _loop(
                    [
                        "_struct_ref_seq.align_id",
                        "_struct_ref_seq.ref_id",
                        "_struct_ref_seq.pdbx_strand_id",
                        "_struct_ref_seq.seq_align_beg",
                        "_struct_ref_seq.seq_align_end",
                        "_struct_ref_seq.db_align_beg",
                        "_struct_ref_seq.db_align_end",
                    ],
                    alignments,
                )
            )
        if spec.typed_diffs:
            chunks.append(
                _loop(
                    [
                        "_struct_ref_seq_dif.align_id",
                        "_struct_ref_seq_dif.mon_id",
                        "_struct_ref_seq_dif.db_mon_id",
                        "_struct_ref_seq_dif.seq_num",
                        "_struct_ref_seq_dif.pdbx_seq_db_seq_num",
                        "_struct_ref_seq_dif.details",
                    ],
                    [["1", *row] for row in spec.typed_diffs],
                )
            )
        elif spec.mmcif_diffs:
            chunks.append(
                _loop(
                    [
                        "_struct_ref_seq_dif.align_id",
                        "_struct_ref_seq_dif.mon_id",
                        "_struct_ref_seq_dif.db_mon_id",
                    ],
                    [["1", mon_id, db_mon_id] for mon_id, db_mon_id in spec.mmcif_diffs],
                )
            )
    if spec.mmcif_organism is not None:
        chunks.append(
            _loop(
                ["_entity_src_gen.entity_id", "_entity_src_gen.pdbx_gene_src_scientific_name"],
                [["1", spec.mmcif_organism]],
            )
        )
    chunks.append(_loop(["_exptl.method"], [[spec.method]]))
    if spec.resolution is not None:
        chunks.append(_loop(["_refine.ls_d_res_high"], [[spec.resolution]]))
    chunks.append(
        _loop(
            [
                "_pdbx_struct_assembly.id",
                "_pdbx_struct_assembly.oligomeric_details",
                "_pdbx_struct_assembly.oligomeric_count",
            ],
            [
                [ident, details, "?" if count is None else str(count)]
                for ident, details, count, _includes in spec.assemblies
            ],
        )
    )
    labels = ",".join(label for label, _auth in spec.chains)
    chunks.append(
        _loop(
            ["_pdbx_struct_assembly_gen.assembly_id", "_pdbx_struct_assembly_gen.asym_id_list"],
            [[ident, labels if includes else "Z"] for ident, _d, _c, includes in spec.assemblies],
        )
    )
    if spec.unobs_listed is not None:
        rows = [
            [label, auth, str(seq_id)]
            for label, auth in spec.chains
            for seq_id in spec.unobs_listed
        ]
        if rows:
            chunks.append(
                _loop(
                    [
                        "_pdbx_unobs_or_zero_occ_residues.label_asym_id",
                        "_pdbx_unobs_or_zero_occ_residues.auth_asym_id",
                        "_pdbx_unobs_or_zero_occ_residues.label_seq_id",
                    ],
                    rows,
                )
            )
    atoms = []
    serial = 0
    for label, auth in spec.chains:
        for seq_id, ((number, ins), name) in enumerate(
            zip(spec.numbering, spec.names, strict=True), 1
        ):
            if seq_id in spec.missing_atoms:
                continue
            alternates = ("A", "B") if seq_id in spec.alternates else (".",)
            for alt in alternates:
                serial += 1
                occupancy = (
                    "0.50"
                    if seq_id in spec.alternates
                    else ("0.00" if seq_id in spec.zero_occupancy else "1.00")
                )
                atoms.append(
                    [
                        "ATOM",
                        str(serial),
                        alt,
                        name,
                        label,
                        str(seq_id),
                        ins or "?",
                        occupancy,
                        str(number),
                        auth,
                    ]
                )
    chunks.append(
        _loop(
            [
                "_atom_site.group_PDB",
                "_atom_site.id",
                "_atom_site.label_alt_id",
                "_atom_site.label_comp_id",
                "_atom_site.label_asym_id",
                "_atom_site.label_seq_id",
                "_atom_site.pdbx_PDB_ins_code",
                "_atom_site.occupancy",
                "_atom_site.auth_seq_id",
                "_atom_site.auth_asym_id",
            ],
            atoms,
        )
    )
    return "\n".join(chunks)


def uniprot_text(spec: Spec) -> str:
    """The UniProt JSON of the spec's accession, with an isoform when it has edits."""
    features = []
    for number, (start, end, replacement) in enumerate(spec.isoform_edits, 1):
        features.append(
            {
                "type": "Alternative sequence",
                "featureId": f"VSP_{number:06d}",
                "location": {
                    "start": {"value": start, "modifier": "EXACT"},
                    "end": {"value": end, "modifier": "EXACT"},
                },
                "alternativeSequence": {
                    "originalSequence": spec.reference[start - 1 : end],
                    "alternativeSequences": [replacement],
                },
                "description": f"in isoform {spec.isoform_number}",
            }
        )
    entry: dict[str, Any] = {
        "entryType": (
            "UniProtKB reviewed (Swiss-Prot)" if spec.reviewed else "UniProtKB unreviewed (TrEMBL)"
        ),
        "primaryAccession": spec.accession,
        "organism": {"scientificName": spec.uniprot_organism, "taxonId": spec.taxon_id},
        "sequence": {
            "value": spec.reference,
            "length": len(spec.reference),
            "molWeight": 1000,
            "crc64": "0",
            "md5": "0" * 32,
        },
        "features": features,
    }
    if features:
        entry["comments"] = [
            {
                "commentType": "ALTERNATIVE PRODUCTS",
                "isoforms": [
                    {
                        "name": {"value": f"Isoform {spec.isoform_number}"},
                        "isoformIds": [f"{spec.accession}-{spec.isoform_number}"],
                        "sequenceIds": [feature["featureId"] for feature in features],
                    }
                ],
            }
        ]
    return json.dumps(entry)


def graphql_text(spec: Spec) -> str:
    """The RCSB GraphQL answer of the spec's entry."""
    accession = spec.rcsb_accession if spec.rcsb_accession is not None else spec.accession
    sequence = spec.rcsb_sequence if spec.rcsb_sequence is not None else spec.letters
    numbering = spec.rcsb_numbering if spec.rcsb_numbering is not None else spec.author_labels
    instances = [
        {
            "rcsb_polymer_entity_instance_container_identifiers": {
                "entity_id": "1",
                "auth_asym_id": auth,
                "asym_id": label,
                "auth_to_entity_poly_seq_mapping": list(numbering),
            }
        }
        for label, auth in spec.chains
    ]
    identifiers = {
        "entity_id": "1",
        "auth_asym_ids": sorted({auth for _label, auth in spec.chains}),
        "asym_ids": [label for label, _auth in spec.chains],
        "reference_sequence_identifiers": (
            [
                {
                    "database_name": "UniProt",
                    "database_accession": accession,
                    "database_isoform": spec.rcsb_isoform,
                    "entity_sequence_coverage": 0.85,
                    "reference_sequence_coverage": 0.85,
                }
            ]
            if spec.rcsb_ref
            else []
        ),
    }
    align = None
    if spec.rcsb_ref and spec.rcsb_regions:
        align = [
            {
                "reference_database_name": "UniProt",
                "reference_database_accession": accession,
                "provenance_source": "SIFTS",
                "aligned_regions": [
                    {"entity_beg_seq_id": begin, "ref_beg_seq_id": reference, "length": length}
                    for begin, reference, length in spec.rcsb_regions
                ],
            }
        ]
    polymer = {
        "rcsb_polymer_entity_container_identifiers": identifiers,
        "rcsb_polymer_entity": {"pdbx_description": spec.description},
        "entity_poly": {
            "pdbx_seq_one_letter_code_can": sequence,
            "rcsb_mutation_count": spec.rcsb_mutation_count,
            "rcsb_sample_sequence_length": len(sequence),
        },
        "rcsb_polymer_entity_align": align,
        "rcsb_entity_source_organism": (
            [{"ncbi_taxonomy_id": spec.taxon_id, "ncbi_scientific_name": spec.rcsb_organism}]
            if spec.rcsb_organism is not None
            else []
        ),
        "polymer_entity_instances": instances,
    }
    nonpoly = [
        {
            "pdbx_entity_nonpoly": {"comp_id": comp, "name": name},
            "rcsb_nonpolymer_entity_container_identifiers": {
                "entity_id": str(index),
                "auth_asym_ids": list(chains),
                "asym_ids": list(chains),
                "nonpolymer_comp_id": comp,
            },
        }
        for index, (comp, name, chains) in enumerate(spec.ligands, 2)
    ]
    entry = {
        "rcsb_id": spec.graphql_id or spec.pdb_id,
        "struct": {"title": spec.title},
        "exptl": [{"method": spec.method}],
        "rcsb_entry_info": {
            "resolution_combined": [] if spec.resolution is None else [spec.resolution]
        },
        "rcsb_accession_info": {
            "initial_release_date": spec.release_date,
            "revision_date": spec.revision_date,
        },
        "polymer_entities": [] if spec.omit_polymer_entity else [polymer],
        "nonpolymer_entities": nonpoly,
        "assemblies": [
            {
                "rcsb_id": f"{spec.pdb_id}-{ident}",
                "pdbx_struct_assembly": {
                    "id": ident,
                    "oligomeric_details": details,
                    "oligomeric_count": count,
                },
            }
            for ident, details, count, _includes in spec.assemblies
        ],
    }
    return json.dumps({"data": {"entries": [entry]}})


def entry_text(spec: Spec) -> str:
    """The RCSB entry JSON of the spec's entry."""
    return json.dumps({"rcsb_id": spec.entry_id or spec.pdb_id, "struct": {"title": spec.title}})


def fetcher(*specs: Spec, fail: tuple[str, ...] = ()) -> FakeFetcher:
    """A fake fetcher that answers the four requests of every spec; roles in ``fail`` answer 503."""
    routes = {}
    answers = {}
    for item in specs:
        routes[("GET", mmcif_url(item.pdb_id))] = (
            reply(b"", 503)
            if "structure" in fail
            else reply(cif_text(item).encode("utf-8"), headers={"last-modified": "L"})
        )
        routes[("GET", entry_url(item.pdb_id))] = (
            reply(b"", 503) if "rcsb_entry" in fail else reply(entry_text(item).encode("utf-8"))
        )
        routes[("GET", uniprot_url(item.accession))] = (
            reply(b"", 503)
            if "uniprot" in fail
            else reply(uniprot_text(item).encode("utf-8"), headers={"x-uniprot-release": "2026_04"})
        )
        answers[item.pdb_id] = (
            reply(b"", 503) if "rcsb_graphql" in fail else reply(graphql_text(item).encode("utf-8"))
        )
    return FakeFetcher(routes, graphql=lambda pdb_id: answers[pdb_id])


def freeze(
    tmp_path: Path,
    *specs: Spec,
    name: str = "acquisition",
    fail: tuple[str, ...] = (),
) -> Path:
    """Write an acquisition directory through ``rnp acquire`` and return its path."""
    out = tmp_path / name
    result = acquire(
        [(item.pdb_id, item.accession) for item in specs],
        out,
        fetcher=fetcher(*specs, fail=fail),
        now=FakeClock(),
        acquisition_id="20261224T000000Z_receptortest",
    )
    if not fail:
        assert result.record["status"] == "complete", result.record["warnings"]
    return out
