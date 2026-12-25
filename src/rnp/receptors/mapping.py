"""Residues of one chain: entity sequence, author numbering, coordinates, UniProt alignment.

Everything here works on one parsed mmCIF block and one reference sequence. A chain is described
residue by residue; nothing is ever added to it: a residue of the entity sequence that has no
coordinates stays in the description as unobserved.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import isfinite
from typing import Any

from ..errors import InputError
from .mmcif import Block, missing
from .model import ONE_LETTER, UNKNOWN_LETTER, ranges, sequence_sha256

#: Scores of the alignment: a paired identical residue, a paired different residue and a
#: residue paired with nothing. Gaps before the first and after the last pair are free.
MATCH, MISMATCH, GAP = 2, -2, -1
_DIAG, _UP, _LEFT = 1, 2, 3
_ZERO, _ONE = "0", "1"
_RECOVERY_MIN_TAIL = 24
_RECOVERY_MIN_DELETION = 40
_RECOVERY_ANCHOR = 8
_RECOVERY_MIN_IDENTITY = 0.80
_STANDARD_RESIDUES = frozenset(ONE_LETTER.values())


@dataclass(frozen=True)
class Residue:
    """One residue of the entity sequence of one chain."""

    seq_id: int
    name: str
    letter: str
    auth_seq_num: int
    ins_code: str
    observed: bool

    @property
    def auth_label(self) -> str:
        """The residue as an author writes it, insertion code included: ``105A``."""
        return f"{self.auth_seq_num}{self.ins_code}"


@dataclass(frozen=True)
class Entity:
    """One polymer entity: the sequence every copy of it shares."""

    entity_id: str
    description: str
    names: tuple[str, ...]
    letters: str

    @property
    def sequence_sha256(self) -> str:
        return sequence_sha256(self.letters)


@dataclass(frozen=True)
class Chain:
    """One instance of an entity: its residues with author numbering and coordinates."""

    entity: Entity
    label_asym_id: str
    auth_asym_id: str
    residues: tuple[Residue, ...]
    alternate_locations: int

    @property
    def sequence(self) -> str:
        return "".join(residue.letter for residue in self.residues)

    def at(self, auth_seq_num: int, ins_code: str = "") -> Residue | None:
        """The residue with this author number and insertion code, or None."""
        for residue in self.residues:
            if residue.auth_seq_num == auth_seq_num and (
                residue.ins_code.upper() == ins_code.upper()
            ):
                return residue
        return None


@dataclass
class _Seen:
    """What the coordinate rows say about one residue."""

    numbers: set[tuple[int | None, str, str]] = field(default_factory=set)
    alternates: set[str] = field(default_factory=set)
    positive: bool = False


def _integer(value: str) -> int | None:
    try:
        return int(value)
    except ValueError:
        return None


def _label(number: int | None, ins_code: str) -> str:
    return ("?" if number is None else str(number)) + ins_code


def polymer_entities(block: Block, where: str) -> list[Entity]:
    """The protein entities of the entry, in entity-id order."""
    descriptions = {
        row["id"].strip(): row.get("pdbx_description", "").strip() for row in block.rows("entity")
    }
    sequence_rows = block.rows("entity_poly_seq")
    entities = []
    for row in block.rows("entity_poly"):
        if not row.get("type", "").strip().lower().startswith("polypeptide"):
            continue
        entity_id = row["entity_id"].strip()
        sequence = sorted(
            (item for item in sequence_rows if item["entity_id"] == entity_id),
            key=lambda item: _integer(item["num"]) or 0,
        )
        if not sequence or [_integer(item["num"]) for item in sequence] != list(
            range(1, len(sequence) + 1)
        ):
            raise InputError(
                f"{where}: _entity_poly_seq of entity {entity_id} is not numbered "
                f"1..{len(sequence)}"
            )
        names = tuple(item["mon_id"].strip().upper() for item in sequence)
        letters = [ONE_LETTER.get(name, UNKNOWN_LETTER) for name in names]
        declared = row.get("pdbx_seq_one_letter_code_can", "")
        if not missing(declared):
            declared = "".join(declared.split())
            if len(declared) != len(names) or any(
                letter != letters[position]
                for position, letter in enumerate(declared)
                if names[position] in ONE_LETTER
            ):
                raise InputError(
                    f"{where}: _entity_poly and _entity_poly_seq disagree on the sequence "
                    f"of entity {entity_id}"
                )
            letters = list(declared)
        entities.append(Entity(entity_id, descriptions.get(entity_id, ""), names, "".join(letters)))
    return sorted(entities, key=lambda entity: int(entity.entity_id))


def scheme_chains(block: Block) -> dict[str, tuple[str, str]]:
    """Label asym id to (entity id, author chain id), for every chain of the numbering scheme."""
    chains: dict[str, tuple[str, str]] = {}
    for row in block.rows("pdbx_poly_seq_scheme"):
        label = row["asym_id"].strip()
        facts = (row["entity_id"].strip(), row["pdb_strand_id"].strip())
        if chains.setdefault(label, facts) != facts:
            raise InputError(
                f"_pdbx_poly_seq_scheme: chain {label} names two entities or author chains"
            )
    return chains


def _observations(block: Block, chain: str, entity: Entity, where: str) -> dict[int, _Seen]:
    """Check atom identities before crediting positive occupancy to an entity residue."""
    found: dict[int, _Seen] = {}
    if "atom_site" not in block.loops:
        return found
    try:
        rows = block.columns(
            "atom_site",
            "label_alt_id",
            "label_comp_id",
            "label_asym_id",
            "label_seq_id",
            "pdbx_pdb_ins_code",
            "occupancy",
            "auth_seq_id",
            "auth_asym_id",
        )
    except ValueError as error:
        raise InputError(f"{where}: missing _atom_site column: {error}") from error
    for index, row in enumerate(rows, 1):
        alt, name, label, seq_id, ins_code, occupancy, auth, auth_asym = row
        if label != chain:
            continue
        position = _integer(seq_id)
        location = f"{where}: _atom_site row {index}, residue {seq_id}"
        if position is None or not 1 <= position <= len(entity.names):
            raise InputError(f"{location}: invalid label_seq_id")
        expected = entity.names[position - 1]
        if missing(name) or name.strip().upper() != expected:
            raise InputError(f"{location}: label_comp_id {name!r} disagrees with {expected}")
        seen = found.setdefault(position, _Seen())
        seen.numbers.add(
            (
                None if missing(auth) else _integer(auth),
                "" if missing(ins_code) else ins_code.strip(),
                auth_asym,
            )
        )
        if not missing(alt):
            seen.alternates.add(alt)
        if missing(occupancy):
            continue
        try:
            value = float(occupancy)
        except ValueError as error:
            raise InputError(f"{location}: invalid occupancy {occupancy!r}") from error
        if not isfinite(value) or value < 0:
            raise InputError(f"{location}: invalid occupancy {occupancy!r}")
        seen.positive |= value > 0
    return found


def chain_of(block: Block, entity: Entity, label_asym_id: str, where: str) -> Chain:
    """Describe one chain from the numbering scheme and the coordinates of the block."""
    rows = sorted(
        (
            row
            for row in block.rows("pdbx_poly_seq_scheme")
            if row["asym_id"].strip() == label_asym_id
        ),
        key=lambda row: _integer(row["seq_id"]) or 0,
    )
    if not rows or [_integer(row["seq_id"]) for row in rows] != list(
        range(1, len(entity.names) + 1)
    ):
        first = rows[0]["seq_id"].strip() if rows else "?"
        last = rows[-1]["seq_id"].strip() if rows else "?"
        raise InputError(
            f"{where}: _pdbx_poly_seq_scheme numbers chain {label_asym_id} {first}..{last} "
            f"for an entity of {len(entity.names)} residues"
        )
    auth_ids = {row["pdb_strand_id"].strip() for row in rows} - {"", "?", "."}
    if len(auth_ids) != 1:
        raise InputError(f"{where}: chain {label_asym_id} has no single author chain id")
    auth_asym_id = next(iter(auth_ids))
    seen = _observations(block, label_asym_id, entity, where)
    residues: list[Residue] = []
    numbers: set[tuple[int, str]] = set()
    for row in rows:
        seq_id = _integer(row["seq_id"])
        ins_code = "" if missing(row["pdb_ins_code"]) else row["pdb_ins_code"].strip()
        pdb_number = None if missing(row["pdb_seq_num"]) else _integer(row["pdb_seq_num"])
        auth_number = None if missing(row["auth_seq_num"]) else _integer(row["auth_seq_num"])
        if pdb_number is not None and auth_number is not None and pdb_number != auth_number:
            raise InputError(
                f"{where}: residue {seq_id} of chain {label_asym_id} is numbered {pdb_number} "
                f"in pdb_seq_num and {auth_number} in auth_seq_num"
            )
        if auth_number is not None:
            number = auth_number
        elif pdb_number is not None:
            number = pdb_number
        else:
            raise InputError(
                f"{where}: _pdbx_poly_seq_scheme residue {seq_id} of chain {label_asym_id} "
                "has no author number"
            )
        if (number, ins_code) in numbers:
            raise InputError(
                f"{where}: chain {label_asym_id} numbers two residues {number}{ins_code}"
            )
        numbers.add((number, ins_code))
        coordinates = seen.get(seq_id)
        if coordinates is not None and coordinates.numbers != {(number, ins_code, auth_asym_id)}:
            if len(coordinates.numbers) != 1:
                listed = ", ".join(sorted(_label(*item[:2]) for item in coordinates.numbers))
                raise InputError(
                    f"{where}: _atom_site numbers residue {seq_id} of chain {label_asym_id} "
                    f"in several ways: {listed}"
                )
            written = _label(*next(iter(coordinates.numbers))[:2])
            raise InputError(
                f"{where}: residue {seq_id} of chain {label_asym_id} is {written} in _atom_site "
                f"but {number}{ins_code} in _pdbx_poly_seq_scheme"
            )
        residues.append(
            Residue(
                seq_id=seq_id,
                name=entity.names[seq_id - 1],
                letter=entity.letters[seq_id - 1],
                auth_seq_num=number,
                ins_code=ins_code,
                observed=coordinates.positive if coordinates is not None else False,
            )
        )
    return Chain(
        entity=entity,
        label_asym_id=label_asym_id,
        auth_asym_id=auth_asym_id,
        residues=tuple(residues),
        alternate_locations=sum(1 for item in seen.values() if len(item.alternates) > 1),
    )


def unobserved_declaration(block: Block, label_asym_id: str) -> set[int] | None:
    """Residues the entry lists as unobserved or at zero occupancy, or None when it lists none."""
    if not block.has("pdbx_unobs_or_zero_occ_residues"):
        return None
    listed = set()
    for row in block.rows("pdbx_unobs_or_zero_occ_residues"):
        if row["label_asym_id"].strip() == label_asym_id:
            position = _integer(row["label_seq_id"])
            if position is not None:
                listed.add(position)
    return listed


def align(entity: str, reference: str) -> list[int | None]:
    """Align the entity sequence to the reference sequence.

    One optimal alignment under the scores above (Needleman–Wunsch, free end gaps), found the
    same way every time: when moves score the same the diagonal one is taken first, then a skip
    of the entity residue. The result gives, per entity residue, the reference position it is
    paired with or None.
    """
    rows, columns = len(entity), len(reference)
    if not rows or not columns:
        raise InputError("cannot align an empty sequence")
    ways: list[bytearray] = []
    previous = [0] * (columns + 1)
    best_score, end = 0, (0, 0)
    for i, letter in enumerate(entity, 1):
        current = [0] * (columns + 1)
        row = bytearray(columns + 1)
        diagonal = 0
        for column in range(1, columns + 1):
            best = diagonal + (MATCH if reference[column - 1] == letter else MISMATCH)
            way = _DIAG
            up = previous[column] + GAP
            if up > best:
                best, way = up, _UP
            left = current[column - 1] + GAP
            if left > best:
                best, way = left, _LEFT
            diagonal = previous[column]
            current[column] = best
            row[column] = way
            if best > best_score:
                best_score, end = best, (i, column)
        ways.append(row)
        previous = current
    pairing: list[int | None] = [None] * rows
    i, j = end
    while i and j:
        way = ways[i - 1][j]
        if way == _DIAG:
            pairing[i - 1] = j
            i, j = i - 1, j - 1
        elif way == _UP:
            i -= 1
        else:
            j -= 1
    return pairing


def _kmer_counts(sequence: str, width: int) -> dict[str, int]:
    counts: dict[str, int] = {}
    for start in range(len(sequence) - width + 1):
        kmer = sequence[start : start + width]
        if any(residue not in _STANDARD_RESIDUES for residue in kmer):
            continue
        counts[kmer] = counts.get(kmer, 0) + 1
    return counts


def enhance_alignment(
    entity: str, reference: str, baseline: list[int | None]
) -> tuple[list[int | None], str]:
    """Conservatively recover an anchor-supported tail after one obvious long deletion.

    The linear-gap baseline is never altered. Recovery is considered only when it leaves a suffix
    of at least 24 entity residues unpaired and a candidate starts after at least 40 unpaired
    reference residues. A candidate is a monotonic diagonal segment with matching endpoints, at
    least 80% identity and an exact 8-canonical-residue anchor unique in both sequences. Only the
    twenty standard amino-acid letters count as matches or anchors. One uniquely best anchored
    candidate is returned as ``recovered``. Equal-score placements, or a plausible placement
    without a unique anchor, preserve the baseline and return ``ambiguous``.
    """
    if not entity or not reference:
        raise InputError("cannot align an empty sequence")
    if len(baseline) != len(entity):
        raise InputError(
            f"baseline has {len(baseline)} positions for an entity sequence of {len(entity)}"
        )
    previous = 0
    for index, position in enumerate(baseline, 1):
        if position is None:
            continue
        if isinstance(position, bool) or not isinstance(position, int):
            raise InputError(f"baseline position {index} is not an integer or None")
        if not 1 <= position <= len(reference):
            raise InputError(
                f"baseline position {index} ({position}) is outside reference length "
                f"{len(reference)}"
            )
        if position <= previous:
            raise InputError(f"baseline is not monotonic at entity position {index}")
        previous = position

    paired = [index for index, position in enumerate(baseline) if position is not None]
    if not paired:
        return list(baseline), "baseline"
    last_entity = paired[-1]
    last_reference = baseline[last_entity]
    assert last_reference is not None
    tail_start = last_entity + 1
    tail_length = len(entity) - tail_start
    if tail_length < _RECOVERY_MIN_TAIL:
        return list(baseline), "baseline"

    first_reference = last_reference + _RECOVERY_MIN_DELETION
    minimum_count = _RECOVERY_MIN_TAIL
    if len(reference) - first_reference < minimum_count:
        return list(baseline), "baseline"

    entity_kmers = _kmer_counts(entity, _RECOVERY_ANCHOR)
    reference_kmers = _kmer_counts(reference, _RECOVERY_ANCHOR)
    minimum_shift = first_reference - len(entity) + minimum_count
    maximum_shift = len(reference) - tail_start - minimum_count
    candidates: list[tuple[int, int, int, int, bool]] = []
    for shift in range(minimum_shift, maximum_shift + 1):
        begin = max(0, first_reference - tail_start - shift)
        end = min(tail_length, len(reference) - tail_start - shift)
        if end - begin < minimum_count:
            continue
        aligned = [
            entity[tail_start + offset] in _STANDARD_RESIDUES
            and entity[tail_start + offset] == reference[tail_start + offset + shift]
            for offset in range(begin, end)
        ]
        low = 0
        while low < len(aligned) and not aligned[low]:
            low += 1
        high = len(aligned)
        while high > low and not aligned[high - 1]:
            high -= 1
        if high - low < minimum_count:
            continue
        segment = aligned[low:high]
        matches = sum(segment)
        length = len(segment)
        if matches / length < _RECOVERY_MIN_IDENTITY:
            continue
        segment_start = begin + low
        segment_end = begin + high
        anchored = False
        for offset in range(segment_start, segment_end - _RECOVERY_ANCHOR + 1):
            kmer = entity[tail_start + offset : tail_start + offset + _RECOVERY_ANCHOR]
            reference_start = tail_start + offset + shift
            if (
                entity_kmers.get(kmer) == 1
                and reference_kmers.get(kmer) == 1
                and reference[reference_start : reference_start + _RECOVERY_ANCHOR] == kmer
            ):
                anchored = True
                break
        score = 2 * matches - 2 * (length - matches)
        candidates.append((score, shift, segment_start, segment_end, anchored))

    if not candidates:
        return list(baseline), "baseline"
    best_score = max(candidate[0] for candidate in candidates)
    best = [candidate for candidate in candidates if candidate[0] == best_score]
    if len(best) != 1 or not best[0][4]:
        return list(baseline), "ambiguous"

    _, shift, segment_start, segment_end, _ = best[0]
    recovered = list(baseline)
    for offset in range(segment_start, segment_end):
        position = tail_start + offset + shift + 1
        if recovered[tail_start + offset] is None:
            recovered[tail_start + offset] = position
    return recovered, "recovered"


def _location(first: int, last: int, low: int, high: int) -> str:
    """Where a run of unpaired positions lies: before the first pair, after the last, or between."""
    if last < low:
        return "n_terminal"
    if first > high:
        return "c_terminal"
    return "internal"


def describe_alignment(
    chain: Chain, reference: str, pairing: list[int | None]
) -> tuple[dict[str, Any], list[tuple[int | None, str]]]:
    """The alignment as the receptor record states it, and per residue (position, relation)."""
    segments: list[dict[str, int]] = []
    substitutions: list[dict[str, Any]] = []
    relations: list[tuple[int | None, str]] = []
    paired: list[tuple[int, int]] = []
    for residue in chain.residues:
        position = pairing[residue.seq_id - 1]
        if position is None:
            relations.append((None, "entity_only"))
            continue
        other = reference[position - 1]
        same = other == residue.letter
        relations.append((position, "match" if same else "substitution"))
        paired.append((residue.seq_id, position))
        if not same:
            substitutions.append(
                {
                    "entity_seq_id": residue.seq_id,
                    "auth_seq_num": residue.auth_seq_num,
                    "ins_code": residue.ins_code,
                    "pdb_residue": residue.name,
                    "uniprot_position": position,
                    "uniprot_residue": other,
                }
            )
        last = segments[-1] if segments else None
        if (
            last
            and residue.seq_id == last["entity_beg_seq_id"] + last["length"]
            and position == last["uniprot_beg"] + last["length"]
        ):
            last["length"] += 1
        else:
            segments.append(
                {"entity_beg_seq_id": residue.seq_id, "uniprot_beg": position, "length": 1}
            )
    entity_low, entity_high = paired[0][0], paired[-1][0]
    reference_low, reference_high = paired[0][1], paired[-1][1]
    insertions = [
        {
            "beg_seq_id": first,
            "end_seq_id": last,
            "location": _location(first, last, entity_low, entity_high),
            "sequence": chain.sequence[first - 1 : last],
        }
        for first, last in ranges(
            residue.seq_id for residue in chain.residues if pairing[residue.seq_id - 1] is None
        )
    ]
    covered = {position for _, position in paired}
    absent = [
        {
            "beg": first,
            "end": last,
            "location": _location(first, last, reference_low, reference_high),
        }
        for first, last in ranges(set(range(1, len(reference) + 1)) - covered)
    ]
    described = {
        "segments": segments,
        "substitutions": substitutions,
        "substitution_count": len(substitutions),
        "entity_insertions": insertions,
        "uniprot_absent": absent,
        "aligned_entity_residues": len(paired),
        "covered_reference_positions": len(covered),
    }
    return described, relations


def residue_map_rows(
    *,
    receptor: str,
    pair: str,
    pdb_id: str,
    chain: Chain,
    reference: str,
    relations: list[tuple[int | None, str]],
) -> list[dict[str, str]]:
    """One row per residue of the chain, in sequence order."""
    rows = []
    for residue, (position, relation) in zip(chain.residues, relations, strict=True):
        rows.append(
            {
                "receptor_id": receptor,
                "pair_id": pair,
                "pdb_id": pdb_id,
                "entity_id": chain.entity.entity_id,
                "label_asym_id": chain.label_asym_id,
                "auth_asym_id": chain.auth_asym_id,
                "seq_id": str(residue.seq_id),
                "residue": residue.name,
                "auth_seq_num": str(residue.auth_seq_num),
                "ins_code": residue.ins_code,
                "observed": "true" if residue.observed else "false",
                "uniprot_position": "" if position is None else str(position),
                "uniprot_residue": "" if position is None else reference[position - 1],
                "relation": relation,
            }
        )
    return rows


def observed_ranges(chain: Chain) -> list[tuple[int, int]]:
    """The runs of entity residues that have no coordinates."""
    return ranges(residue.seq_id for residue in chain.residues if not residue.observed)
