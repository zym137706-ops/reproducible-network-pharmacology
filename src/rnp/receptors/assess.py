"""Offline receptor assessment: one record and one residue map per requested chain (M2).

For each request the library takes one chain of a frozen PDB entry, describes it residue by
residue, aligns it to the UniProt sequence of the pair's target and compares what it derived
with what the frozen files declare. It reports and never admits: without a recorded G10
decision a receptor is ``needs_review``, or ``not_applicable`` when its species or target is
not the pair's. Nothing is written and no residue is modelled.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass
from operator import attrgetter
from typing import Any

from ..acquire.endpoints import is_uniprot_accession
from ..errors import InputError, SchemaViolation
from ..pairs.model import SPECIES
from ..structures.model import schema_problems
from ..structures.submissions import species_label
from .differences import classify, compare
from .frozen import FrozenFiles, open_acquisition
from .mapping import (
    Chain,
    Entity,
    align,
    chain_of,
    describe_alignment,
    enhance_alignment,
    observed_ranges,
    polymer_entities,
    residue_map_rows,
    scheme_chains,
    unobserved_declaration,
)
from .mmcif import Block, missing
from .model import (
    CHECK_CODES,
    CHECK_NAMES,
    CHECK_VALUES,
    IDENTITY_CODES,
    ISSUE_CODES,
    RULE_VERSION,
    SITE_CODES,
    STATUSES,
    Assessment,
    ReceptorRequest,
    normalize_request,
    ranges,
    receptor_id,
    sequence_sha256,
    split_accession,
)
from .uniprot import functional_changes, isoform_sequence, uniprot_facts

_UNIPROT_DATABASES = ("UNP", "UNIPROT")
_ORGANISM_CATEGORIES = (
    ("entity_src_gen", "pdbx_gene_src_scientific_name"),
    ("entity_src_nat", "organism_scientific_name"),
    ("pdbx_entity_src_syn", "organism_scientific_name"),
)
_LISTED = 4


@dataclass(frozen=True)
class _Declared:
    """What one frozen source states about the entity's UniProt reference."""

    source: str
    accessions: tuple[str, ...] = ()
    isoform: str | None = None
    source_organism: str | None = None
    regions: tuple[dict[str, int], ...] = ()
    mutation_count: int | None = None
    differences: tuple[dict[str, Any], ...] = ()
    sequence: str | None = None
    numbering: tuple[str, ...] | None = None

    def states_reference(self) -> bool:
        """True when the source says anything the record keeps under ``declarations``."""
        return bool(
            self.accessions
            or self.isoform is not None
            or self.source_organism is not None
            or self.regions
            or self.mutation_count is not None
        )

    def as_record(self) -> dict[str, Any]:
        return {
            "source": self.source,
            "accessions": list(self.accessions),
            "isoform": self.isoform,
            "source_organism": self.source_organism,
            "regions": [dict(region) for region in self.regions],
            "mutation_count": self.mutation_count,
        }


def assess(requests: Sequence[ReceptorRequest], directory, *, species: str) -> Assessment:
    """Assess every requested receptor from one frozen acquisition directory."""
    if species not in SPECIES:
        raise InputError(
            f"unsupported species {species!r}", details=[f"supported: {', '.join(SPECIES)}"]
        )
    wanted = [normalize_request(request) for request in requests]
    seen: set[tuple[str, str, str, str]] = set()
    for request in wanted:
        key = (request.pair_id, request.pdb_id, request.chain, request.target_uniprot)
        if key in seen:
            raise InputError("the same receptor is requested twice", details=[" ".join(key)])
        seen.add(key)
    if not wanted:
        return Assessment([], [], summarize([]))
    acquisition = open_acquisition(directory)
    frozen: dict[tuple[str, str], FrozenFiles] = {}
    records: list[dict[str, Any]] = []
    rows: list[dict[str, str]] = []
    order = attrgetter("pair_id", "pdb_id", "chain", "target_uniprot")
    for request in sorted(wanted, key=order):
        key = (request.pdb_id, split_accession(request.target_uniprot)[0])
        if key not in frozen:
            frozen[key] = acquisition.item(*key)
        record, mapped = _assess(request, frozen[key], species)
        records.append(record)
        rows.extend(mapped)
    for record in records:
        problems = schema_problems("receptor_record", record)
        if problems:
            raise SchemaViolation(
                f"the receptor record {record['receptor_id']} built by rnp does not satisfy "
                "its schema",
                details=problems,
            )
    for row in rows:
        problems = schema_problems("residue_map_row", row)
        if problems:
            raise SchemaViolation(
                "a residue map row built by rnp does not satisfy its schema", details=problems
            )
    return Assessment(records, rows, summarize(records, len(rows)))


def _assess(request: ReceptorRequest, frozen: FrozenFiles, species: str) -> tuple[dict, list]:
    block = frozen.mmcif
    pdb_id = frozen.pdb_id
    where = f"{pdb_id} chain {request.chain}"
    entities = polymer_entities(block, pdb_id)
    by_id = {entity.entity_id: entity for entity in entities}
    chains = scheme_chains(block)
    hits = sorted(
        label
        for label, (entity_id, auth) in chains.items()
        if auth == request.chain and entity_id in by_id
    )
    if not hits:
        available = sorted(
            f"{auth} (entity {entity_id})"
            for entity_id, auth in chains.values()
            if entity_id in by_id
        )
        raise InputError(
            f"{pdb_id}: chain {request.chain!r} is not a protein chain of the entry; "
            "rnp does not substitute another chain",
            details=[f"protein chains of the entry: {', '.join(available) or 'none'}"],
        )
    if len(hits) > 1:
        raise InputError(
            f"{pdb_id}: author chain {request.chain!r} names {len(hits)} chains of the entry "
            f"(label asym ids {', '.join(hits)}); the request cannot say which one is meant"
        )
    entity = by_id[chains[hits[0]][0]]
    chain = chain_of(block, entity, hits[0], where)

    base, isoform_number = split_accession(request.target_uniprot)
    facts = uniprot_facts(frozen.uniprot, base)
    reference = facts["sequence"]
    if isoform_number:
        built = isoform_sequence(frozen.uniprot, base, isoform_number, reference)
        if built is None:
            raise InputError(
                f"{where}: the frozen UniProt record of {base} does not describe the sequence "
                f"of isoform {base}-{isoform_number}"
            )
        reference = built[0]
    baseline = align(chain.sequence, reference)
    pairing, method = enhance_alignment(chain.sequence, reference, baseline)
    if not any(
        position is not None and reference[position - 1] == residue.letter
        for residue, position in zip(chain.residues, pairing, strict=True)
    ):
        raise InputError(
            f"{where}: no residue of the chain equals the {request.target_uniprot} residue it "
            "would be paired with; the chain is not this sequence"
        )
    described, relations = describe_alignment(chain, reference, pairing)
    covered = {position for position, _ in relations if position is not None}
    declared = _declarations(block, frozen.graphql, entity, chain)

    checks: dict[str, str] = {}
    codes: set[str] = set()
    notes: list[str] = []

    # --- species -------------------------------------------------------------------------------
    label = species_label(species)
    expected_taxon = {"Homo_sapiens": 9606, "Mus_musculus": 10090}[species]
    taxon = facts["ncbi_taxonomy_id"]
    if facts["organism"] == label and taxon in (None, expected_taxon):
        checks["species"] = "consistent"
    else:
        checks["species"] = "mismatch"
        if facts["organism"] != label:
            notes.append(f"species: the pair is for {label}, UniProt {base} is {facts['organism']}")
        if taxon is not None and taxon != expected_taxon:
            notes.append(f"species: UniProt {base} taxonId {taxon}, expected {expected_taxon}")

    # --- target --------------------------------------------------------------------------------
    naming = [item for item in declared if item.accessions]
    naming_here = [item for item in naming if base in item.accessions]
    if not naming:
        checks["target"] = "undeclared"
        notes.append(
            f"target: no frozen record names a UniProt accession for entity {entity.entity_id}"
        )
    elif not naming_here:
        checks["target"] = "mismatch"
        notes.append(
            "target: "
            + _join(f"{item.source} names {_list(item.accessions)}" for item in naming)
            + f"; the pair targets {base}"
        )
    elif len(naming_here) != len(naming):
        checks["target"] = "conflict"
        notes.append(
            "target: "
            + _join(f"{item.source} names {_list(item.accessions)}" for item in naming)
            + f"; the pair targets {base}"
        )
    else:
        checks["target"] = "declared"

    # --- isoform -------------------------------------------------------------------------------
    stated = [(item.source, item.isoform) for item in declared if item.isoform is not None]
    conflicting = len({value for _, value in stated}) > 1
    if isoform_number or conflicting:
        if not conflicting and any(value == isoform_number for _, value in stated):
            checks["isoform"] = "consistent"
        elif stated:
            checks["isoform"] = "differs"
            notes.append(
                "isoform: the pair targets "
                + f"{request.target_uniprot}; "
                + _join(
                    f"{source} declares {base + ('-' + value if value else '')}"
                    for source, value in stated
                )
            )
        else:
            checks["isoform"] = "undeclared"
            notes.append(
                f"isoform: the pair targets {base}-{isoform_number}; no frozen record states "
                "which isoform the chain is"
            )
    else:
        others = [(source, value) for source, value in stated if value]
        shared = True
        for source, number in others:
            built = isoform_sequence(frozen.uniprot, base, number, facts["sequence"])
            if built is None:
                shared = False
                notes.append(
                    f"isoform: {source} declares isoform {base}-{number}; the frozen UniProt "
                    "record does not describe its sequence"
                )
                continue
            touched = [
                (first, last)
                for first, last in built[1]
                if any(first <= position <= last for position in covered)
            ]
            if touched:
                shared = False
                notes.append(
                    f"isoform: {source} declares isoform {base}-{number}, which differs from "
                    f"the canonical sequence at {_runs(touched)}, inside the construct"
                )
        if shared and others:
            checks["isoform"] = "consistent"
            notes.append(
                "isoform: "
                + _join(f"{source} declares isoform {base}-{number}" for source, number in others)
                + "; those isoforms differ from the canonical sequence only outside the construct"
            )
        else:
            checks["isoform"] = "differs" if others else "consistent"

    # --- source organism -----------------------------------------------------------------------
    organisms = sorted({item.source_organism for item in declared if item.source_organism})
    if not organisms:
        checks["source_organism"] = "undeclared"
    elif organisms == [facts["organism"]]:
        checks["source_organism"] = "consistent"
    else:
        checks["source_organism"] = "differs"
        notes.append(
            f"source organism: the entry declares {_list(organisms)}, UniProt {base} is "
            f"{facts['organism']}"
        )

    # --- sequence, as RCSB states it -----------------------------------------------------------
    rcsb = next((item for item in declared if item.source == "rcsb"), None)
    if rcsb is None or rcsb.sequence is None:
        checks["sequence"] = "undeclared"
    elif rcsb.sequence == entity.letters:
        checks["sequence"] = "consistent"
    else:
        checks["sequence"] = "differs"
        first = next(
            (
                position
                for position, (left, right) in enumerate(
                    zip(entity.letters + " ", rcsb.sequence + " ", strict=False), 1
                )
                if left != right
            ),
            1,
        )
        notes.append(
            f"sequence: the RCSB entity sequence differs from the mmCIF sequence at residue "
            f"{first} "
            f"(mmCIF {len(entity.letters)}, RCSB {len(rcsb.sequence)} residues)"
        )

    # --- alignment, against every declared region ---------------------------------------------
    region_sources = [item for item in declared if item.regions]
    if not region_sources:
        checks["alignment"] = "undeclared"
    else:
        wrong: dict[tuple[int, int], str] = {}
        for item in region_sources:
            for region in item.regions:
                for offset in range(region["length"]):
                    seq_id = region["entity_beg_seq_id"] + offset
                    position = region["uniprot_beg"] + offset
                    if seq_id > len(chain.residues) or pairing[seq_id - 1] != position:
                        wrong.setdefault((seq_id, position), item.source)
                        break
        if wrong:
            checks["alignment"] = "differs"
            for (seq_id, position), source in sorted(wrong.items()):
                notes.append(
                    f"alignment: {source} pairs entity residue {seq_id} with UniProt {position}; "
                    f"the sequences give {pairing[seq_id - 1] if seq_id <= len(pairing) else None}"
                )
        else:
            checks["alignment"] = "consistent"

    # --- mutation count -----------------------------------------------------------------------
    mmcif = next((item for item in declared if item.source == "mmcif"), None)
    differences = list(mmcif.differences) if mmcif else []
    derived = described["substitution_count"]
    baseline_segments = described["segments"]
    if pairing != baseline:
        baseline_segments = describe_alignment(chain, reference, baseline)[0]["segments"]
    incomplete = method == "ambiguous" or checks["alignment"] == "differs"
    checks["mutation_count"], warnings = compare(
        differences, described["substitutions"], rcsb.mutation_count if rcsb else None, incomplete
    )
    notes.extend(warnings)
    unresolved = []
    if incomplete:
        unresolved.append("ambiguous or disputed reference alignment")
    if any(d["kind"] == "unclassified" for d in differences):
        unresolved.append("unclassified construct difference")
    if derived and checks["mutation_count"] == "undeclared":
        unresolved.append("unexplained sequence substitution")
    functional, uncertain = functional_changes(
        frozen.uniprot, described["substitutions"], reference != facts["sequence"]
    )
    if uncertain:
        unresolved.append("unresolved functional feature coordinates")
    construct_review = {
        "alignment_status": method,
        "baseline_segments": baseline_segments,
        "differences": differences,
        "conflict_count": sum(d["kind"] == "sequence_conflict" for d in differences),
        "functional_substitutions": functional,
        "unresolved": unresolved,
    }

    # --- numbering, as RCSB states it ---------------------------------------------------------
    if rcsb is None or rcsb.numbering is None:
        checks["numbering"] = "undeclared"
    else:
        written = tuple(residue.auth_label for residue in chain.residues)
        if rcsb.numbering == written:
            checks["numbering"] = "consistent"
        else:
            checks["numbering"] = "differs"
            first = next(
                (
                    position
                    for position, (left, right) in enumerate(
                        zip(written + ("",), rcsb.numbering + ("",), strict=False), 1
                    )
                    if left != right
                ),
                1,
            )
            notes.append(
                f"numbering: RCSB numbers entity residue {first} {rcsb.numbering[first - 1]!r}, "
                f"the mmCIF says {written[first - 1]!r}"
            )

    # --- observation, against the entry's own list --------------------------------------------
    listed = unobserved_declaration(block, chain.label_asym_id)
    unobserved = {residue.seq_id for residue in chain.residues if not residue.observed}
    if listed is None:
        checks["observation"] = "undeclared"
    elif listed == unobserved:
        checks["observation"] = "consistent"
    else:
        checks["observation"] = "differs"
        notes.append(
            f"observation: the entry lists residues {_runs(ranges(listed))} as unobserved or "
            f"at zero occupancy; the coordinates lack {_runs(observed_ranges(chain)) or 'none'}"
        )

    # --- the declared site --------------------------------------------------------------------
    site_codes: set[str] = set()
    if not request.site:
        site = None
        checks["site"] = "not_declared"
    else:
        residues = []
        for wanted_residue in sorted(
            request.site, key=lambda item: (item.auth_seq_num, item.ins_code)
        ):
            residue = chain.at(wanted_residue.auth_seq_num, wanted_residue.ins_code)
            if residue is None:
                site_codes.add(SITE_CODES["not_in_chain"])
                notes.append(
                    f"site: residue {wanted_residue.auth_seq_num}{wanted_residue.ins_code} is not "
                    f"in chain {chain.auth_asym_id} of {pdb_id}; rnp does not add it"
                )
                residues.append(
                    {
                        "auth_seq_num": wanted_residue.auth_seq_num,
                        "ins_code": wanted_residue.ins_code,
                        "declared_residue": wanted_residue.residue,
                        "status": "not_in_chain",
                        "seq_id": None,
                        "uniprot_position": None,
                        "residue": "",
                        "name_matches": None,
                    }
                )
                continue
            position = pairing[residue.seq_id - 1]
            name_matches = not wanted_residue.residue or wanted_residue.residue == residue.name
            if not residue.observed:
                site_codes.add(SITE_CODES["unobserved"])
                notes.append(
                    f"site: residue {residue.auth_label} ({residue.name}, entity residue "
                    f"{residue.seq_id}) has no coordinates in chain {chain.label_asym_id}"
                )
            if not name_matches:
                site_codes.add(SITE_CODES["name"])
                notes.append(
                    f"site: residue {residue.auth_label} was declared as {wanted_residue.residue}, "
                    f"the chain has {residue.name}"
                )
            residues.append(
                {
                    "auth_seq_num": wanted_residue.auth_seq_num,
                    "ins_code": wanted_residue.ins_code,
                    "declared_residue": wanted_residue.residue,
                    "status": "observed" if residue.observed else "unobserved",
                    "seq_id": residue.seq_id,
                    "uniprot_position": position,
                    "residue": residue.name,
                    "name_matches": name_matches,
                }
            )
        site = {"status": "attention" if site_codes else "observed", "residues": residues}
        checks["site"] = site["status"]

    codes.update(site_codes)
    for check, code_by_value in CHECK_CODES.items():
        if code_by_value.get(checks[check]):
            codes.add(code_by_value[checks[check]])
    if derived:
        codes.add("substitutions_present")
        notes.append(
            "substitutions: "
            + _join(
                f"{item['pdb_residue']} {item['auth_seq_num']}{item['ins_code']} (entity residue "
                f"{item['entity_seq_id']}) for UniProt {item['uniprot_position']} "
                f"{item['uniprot_residue']}"
                for item in described["substitutions"][:_LISTED]
            )
            + (f" and {derived - _LISTED} more" if derived > _LISTED else "")
        )
    if any(
        run["location"] in ("n_terminal", "c_terminal") for run in described["entity_insertions"]
    ):
        codes.add("terminal_extension")
    if any(run["location"] == "internal" for run in described["entity_insertions"]):
        codes.add("internal_insertion")
    for run in described["entity_insertions"]:
        notes.append(
            f"construct: entity residues {run['beg_seq_id']}-{run['end_seq_id']} "
            f"({run['sequence']}) are paired with no {request.target_uniprot} residue "
            f"({run['location']})"
        )
    codes.add("no_decision_recorded")
    status = "not_applicable" if codes & set(IDENTITY_CODES) else "needs_review"

    identifier = receptor_id(
        pdb_id=pdb_id,
        entity_id=entity.entity_id,
        label_asym_id=chain.label_asym_id,
        target_uniprot=request.target_uniprot,
    )
    record = {
        "schema_version": "1.0",
        "receptor_id": identifier,
        "pair_id": request.pair_id,
        "target_uniprot": request.target_uniprot,
        "species": species,
        "acquisition": {
            "acquisition_id": frozen.acquisition_id,
            "record_sha256": frozen.record_sha256,
            "files": {
                name: dict(frozen.files[name])
                for name in ("structure", "uniprot", "rcsb_entry", "rcsb_graphql")
            },
        },
        "entry": _entry(block, frozen),
        "chain": {
            "entity_id": entity.entity_id,
            "label_asym_id": chain.label_asym_id,
            "auth_asym_id": chain.auth_asym_id,
            "description": entity.description,
            "sequence_length": len(entity.letters),
            "sequence_sha256": entity.sequence_sha256,
            "copies": sorted(
                label for label, (entity_id, _) in chains.items() if entity_id == entity.entity_id
            ),
        },
        "assemblies": _assemblies(block, chain.label_asym_id),
        "ligands": _ligands(frozen.graphql),
        "reference": {
            "uniprot_accession": base,
            "sequence_id": request.target_uniprot,
            "reviewed": facts["reviewed"],
            "organism": facts["organism"],
            "ncbi_taxonomy_id": facts["ncbi_taxonomy_id"],
            "sequence_length": len(reference),
            "sequence_sha256": sequence_sha256(reference),
        },
        "declarations": [item.as_record() for item in declared if item.states_reference()],
        "construct_review": construct_review,
        "alignment": described,
        "observation": {
            "observed_residues": sum(residue.observed for residue in chain.residues),
            "unobserved": [
                {"beg_seq_id": first, "end_seq_id": last} for first, last in observed_ranges(chain)
            ],
            "alternate_location_residues": chain.alternate_locations,
        },
        "site": site,
        "checks": {check: checks[check] for check in CHECK_NAMES},
        "eligibility_status": status,
        "issue_codes": sorted(codes),
        "notes": notes,
        "decision_source": "not_recorded",
        "decision_ref": "",
        "rules_version": "",
        "reviewer": "",
        "reason_codes": [],
    }
    return record, residue_map_rows(
        receptor=identifier,
        pair=request.pair_id,
        pdb_id=pdb_id,
        chain=chain,
        reference=reference,
        relations=relations,
    )


def _declarations(
    block: Block, graphql: dict[str, Any], entity: Entity, chain: Chain
) -> list[_Declared]:
    """What the mmCIF file and the RCSB record declare about this entity, in that order."""
    found = []
    mmcif = _mmcif_declaration(block, entity, chain)
    if mmcif is not None:
        found.append(mmcif)
    rcsb = _rcsb_declaration(graphql, entity, chain)
    if rcsb is not None:
        found.append(rcsb)
    return found


def _isoform_of(value: Any, accession: str) -> str | None:
    """'' for a declared canonical sequence, the isoform number, or None when nothing is stated."""
    if not isinstance(value, str) or missing(value.strip()):
        return None
    text = value.strip().upper()
    if text == accession:
        return ""
    if text.startswith(accession + "-") and text[len(accession) + 1 :].isdigit():
        return text[len(accession) + 1 :]
    return None


def _integer(value: Any) -> int | None:
    if isinstance(value, bool) or not isinstance(value, int):
        return None
    return value


def _mm_number(value: str) -> int | None:
    text = value.strip()
    return int(text) if text.lstrip("-").isdigit() else None


def _mmcif_declaration(block: Block, entity: Entity, chain: Chain) -> _Declared | None:
    references: list[tuple[str, str, str | None]] = []
    for row in block.rows("struct_ref"):
        if row["db_name"].strip().upper() not in _UNIPROT_DATABASES:
            continue
        if entity.entity_id not in [part.strip() for part in row["entity_id"].split(",")]:
            continue
        accession = row["pdbx_db_accession"].strip().upper()
        if not is_uniprot_accession(accession):
            continue
        references.append(
            (row["id"].strip(), accession, _isoform_of(row["pdbx_db_isoform"], accession))
        )
    if not references:
        return None
    regions: list[dict[str, int]] = []
    align_ids: set[str] = set()
    for row in block.rows("struct_ref_seq"):
        if row["ref_id"].strip() not in {reference[0] for reference in references}:
            continue
        if row["pdbx_strand_id"].strip() != chain.auth_asym_id:
            continue
        align_ids.add(row["align_id"].strip())
        region = _mmcif_region(row, chain)
        if region is not None:
            regions.append(region)
    differences = classify(block, align_ids)
    mutations = sum(d["kind"] == "engineered_mutation" for d in differences)
    organism = None
    for category, tag in _ORGANISM_CATEGORIES:
        for row in block.rows(category):
            if row["entity_id"].strip() == entity.entity_id and not missing(row.get(tag, "?")):
                organism = row[tag].strip()
                break
        if organism is not None:
            break
    return _Declared(
        source="mmcif",
        accessions=tuple(sorted({accession for _, accession, _ in references})),
        isoform=next((isoform for _, _, isoform in references if isoform is not None), None),
        source_organism=organism,
        regions=tuple(regions),
        mutation_count=mutations,
        differences=tuple(differences),
    )


def _mmcif_region(row: dict[str, str], chain: Chain) -> dict[str, int] | None:
    """A ``_struct_ref_seq`` alignment as an entity-numbered region, or None if unreadable."""
    reference = _mm_number(row.get("db_align_beg", "?"))
    begin, end = (
        _mm_number(row.get("seq_align_beg", "?")),
        _mm_number(row.get("seq_align_end", "?")),
    )
    if reference and begin and end and 1 <= begin <= end <= len(chain.residues):
        return {"entity_beg_seq_id": begin, "uniprot_beg": reference, "length": end - begin + 1}
    # Older files give the aligned range in author numbering.
    begin, end = (
        _mm_number(row.get("pdbx_seq_align_beg", "?")),
        _mm_number(row.get("pdbx_seq_align_end", "?")),
    )
    if reference and begin and end:
        first = chain.at(begin, _ins_code(row.get("pdbx_seq_align_beg_ins_code")))
        last = chain.at(end, _ins_code(row.get("pdbx_seq_align_end_ins_code")))
        if first is not None and last is not None and first.seq_id <= last.seq_id:
            return {
                "entity_beg_seq_id": first.seq_id,
                "uniprot_beg": reference,
                "length": last.seq_id - first.seq_id + 1,
            }
    return None


def _ins_code(value: str | None) -> str:
    return "" if value is None or missing(value) else value.strip()


def _rcsb_declaration(graphql: dict[str, Any], entity: Entity, chain: Chain) -> _Declared | None:
    """What the frozen GraphQL record states about the entity and about this instance of it."""
    for polymer in graphql.get("polymer_entities") or []:
        if not isinstance(polymer, dict):
            continue
        identifiers = polymer.get("rcsb_polymer_entity_container_identifiers") or {}
        if str(identifiers.get("entity_id")) != entity.entity_id:
            continue
        accessions: set[str] = set()
        isoform = None
        for item in identifiers.get("reference_sequence_identifiers") or []:
            if not isinstance(item, dict) or item.get("database_name") != "UniProt":
                continue
            accession = str(item.get("database_accession") or "").strip().upper()
            if not is_uniprot_accession(accession):
                continue
            accessions.add(accession)
            if isoform is None:
                isoform = _isoform_of(item.get("database_isoform"), accession)
        regions: list[dict[str, int]] = []
        for item in polymer.get("rcsb_polymer_entity_align") or []:
            if not isinstance(item, dict) or item.get("reference_database_name") != "UniProt":
                continue
            accession = str(item.get("reference_database_accession") or "").strip().upper()
            if not is_uniprot_accession(accession):
                continue
            accessions.add(accession)
            for region in item.get("aligned_regions") or []:
                if not isinstance(region, dict):
                    continue
                begin = _integer(region.get("entity_beg_seq_id"))
                reference = _integer(region.get("ref_beg_seq_id"))
                length = _integer(region.get("length"))
                if begin and reference and length and min(begin, reference, length) >= 1:
                    regions.append(
                        {"entity_beg_seq_id": begin, "uniprot_beg": reference, "length": length}
                    )
        organisms = polymer.get("rcsb_entity_source_organism") or []
        organism = next(
            (
                str(item["ncbi_scientific_name"]).strip()
                for item in organisms
                if isinstance(item, dict) and str(item.get("ncbi_scientific_name") or "").strip()
            ),
            None,
        )
        entity_poly = polymer.get("entity_poly") or {}
        declared = _Declared(
            source="rcsb",
            accessions=tuple(sorted(accessions)),
            isoform=isoform,
            source_organism=organism,
            regions=tuple(regions),
            mutation_count=_integer(entity_poly.get("rcsb_mutation_count"))
            if isinstance(entity_poly, dict)
            else None,
            sequence=(
                "".join(str(entity_poly.get("pdbx_seq_one_letter_code_can")).split())
                if isinstance(entity_poly, dict)
                and isinstance(entity_poly.get("pdbx_seq_one_letter_code_can"), str)
                else None
            ),
            numbering=None,
        )
        for instance in polymer.get("polymer_entity_instances") or []:
            identifiers = (
                instance.get("rcsb_polymer_entity_instance_container_identifiers")
                if isinstance(instance, dict)
                else None
            ) or {}
            if identifiers.get("asym_id") == chain.label_asym_id:
                mapping = identifiers.get("auth_to_entity_poly_seq_mapping")
                if isinstance(mapping, list):
                    declared = _Declared(
                        **{**declared.__dict__, "numbering": tuple(str(item) for item in mapping)}
                    )
        return declared
    return None


def _entry(block: Block, frozen: FrozenFiles) -> dict[str, Any]:
    methods: list[str] = []
    for row in block.rows("exptl"):
        method = row.get("method", "").strip()
        if method and not missing(method) and method not in methods:
            methods.append(method)
    if not methods:
        raise InputError(f"{frozen.pdb_id}: the mmCIF file states no experimental method")
    title = block.value("struct", "title")
    information = frozen.graphql.get("rcsb_accession_info") or {}
    return {
        "pdb_id": frozen.pdb_id,
        "title": (title or "").strip(),
        "methods": methods,
        "resolution_angstrom": _resolution(block),
        "initial_release_date": _date(information.get("initial_release_date")),
        "revision_date": _date(information.get("revision_date")),
    }


def _resolution(block: Block) -> float | None:
    for category, tag in (("refine", "ls_d_res_high"), ("reflns", "d_resolution_high")):
        values = []
        for row in block.rows(category):
            try:
                value = float(row.get(tag, "?"))
            except ValueError:
                continue
            if value > 0:
                values.append(value)
        if values:
            return min(values)
    return None


def _date(value: Any) -> str | None:
    if not isinstance(value, str) or len(value) < 10 or value[4] != "-" or value[7] != "-":
        return None
    text = value[:10]
    return text if text.replace("-", "").isdigit() else None


def _assemblies(block: Block, label_asym_id: str) -> list[dict[str, Any]]:
    members: dict[str, set[str]] = {}
    for row in block.rows("pdbx_struct_assembly_gen"):
        members.setdefault(row["assembly_id"].strip(), set()).update(
            row["asym_id_list"].replace(",", " ").split()
        )
    assemblies = []
    for row in block.rows("pdbx_struct_assembly"):
        identifier = row["id"].strip()
        count = _mm_number(row.get("oligomeric_count", "?"))
        assemblies.append(
            {
                "id": identifier,
                "oligomeric_details": ""
                if missing(row.get("oligomeric_details", "?"))
                else row["oligomeric_details"].strip(),
                "oligomeric_count": count if count and count >= 1 else None,
                "includes_chain": label_asym_id in members.get(identifier, set()),
            }
        )
    return sorted(assemblies, key=lambda item: (len(item["id"]), item["id"]))


def _ligands(graphql: dict[str, Any]) -> list[dict[str, Any]]:
    ligands = []
    for item in graphql.get("nonpolymer_entities") or []:
        if not isinstance(item, dict):
            continue
        identifiers = item.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        described = item.get("pdbx_entity_nonpoly") or {}
        comp_id = str(
            identifiers.get("nonpolymer_comp_id") or described.get("comp_id") or ""
        ).strip()
        chains = sorted(
            {
                str(auth)
                for auth in identifiers.get("auth_asym_ids") or []
                if isinstance(auth, str) and auth.strip()
            }
        )
        if not comp_id or comp_id.upper() == "HOH" or not chains:
            continue
        ligands.append(
            {
                "comp_id": comp_id,
                "name": str(described.get("name") or "").strip(),
                "auth_asym_ids": chains,
            }
        )
    return sorted(ligands, key=lambda item: item["comp_id"])


def summarize(records: Sequence[dict[str, Any]], rows: int = 0) -> dict[str, Any]:
    """Counts over the records, in a fixed key order."""
    statuses = Counter(record["eligibility_status"] for record in records)
    checks = {check: {value: 0 for value in CHECK_VALUES[check]} for check in CHECK_NAMES}
    issues: Counter = Counter(code for record in records for code in record["issue_codes"])
    for record in records:
        for check in CHECK_NAMES:
            checks[check][record["checks"][check]] += 1
    sites = Counter(record["checks"]["site"] for record in records if record["site"] is not None)
    return {
        "receptors": len(records),
        "pairs": len({record["pair_id"] for record in records}),
        "entries": len({record["entry"]["pdb_id"] for record in records}),
        "statuses": {status: statuses.get(status, 0) for status in STATUSES},
        "checks": checks,
        "issue_counts": {code: issues.get(code, 0) for code in ISSUE_CODES},
        "sites": {
            "declared": sum(sites.values()),
            "observed": sites.get("observed", 0),
            "attention": sites.get("attention", 0),
        },
        "residue_map_rows": rows,
        "rules_version": RULE_VERSION,
    }


def _list(items) -> str:
    items = [str(item) for item in items]
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def _join(parts) -> str:
    parts = list(parts)
    return parts[0] if len(parts) == 1 else "; ".join(parts[:-1]) + " and " + parts[-1]


def _runs(ranges) -> str:
    listed = [f"{first}-{last}" if first != last else str(first) for first, last in ranges]
    return ", ".join(listed) or "none"
