"""Conservative G10 checks in the deposited coordinate frame, without repairing atoms."""

from __future__ import annotations

import math
import re
from collections import Counter, defaultdict
from itertools import combinations, product

from .frozen import FrozenFiles
from .mmcif import missing

VERSION = "g10-local-3"

# Conservative project list of control component IDs excluded by control policy. This is a
# project policy set, not a chemical classification.
ADDITIVES = frozenset({"EDO", "AKR", "B3P", "GOL", "SO4", "PEG", "DMS", "MPD", "TRS", "PO4"})

# Standard non-terminal heavy atoms. OXT may also be present.
_SIDE = {
    "ALA": "CB",
    "ARG": "CB CG CD NE CZ NH1 NH2",
    "ASN": "CB CG OD1 ND2",
    "ASP": "CB CG OD1 OD2",
    "CYS": "CB SG",
    "GLN": "CB CG CD OE1 NE2",
    "GLU": "CB CG CD OE1 OE2",
    "GLY": "",
    "HIS": "CB CG ND1 CD2 CE1 NE2",
    "ILE": "CB CG1 CG2 CD1",
    "LEU": "CB CG CD1 CD2",
    "LYS": "CB CG CD CE NZ",
    "MET": "CB CG SD CE",
    "PHE": "CB CG CD1 CD2 CE1 CE2 CZ",
    "PRO": "CB CG CD",
    "SER": "CB OG",
    "THR": "CB OG1 CG2",
    "TRP": "CB CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR": "CB CG CD1 CD2 CE1 CE2 CZ OH",
    "VAL": "CB CG1 CG2",
}


def _formula(formula: str) -> Counter:
    elements = Counter()
    for token in formula.upper().split():
        match = re.fullmatch(r"([A-Z]{1,2})([0-9]{0,5})", token)
        if not match:
            return Counter()
        element, count = match.groups()
        if element not in {"H", "D"}:
            elements[element] += int(count or "1")
    return elements


def _assembly(record, block, assembly, chain, ligand):
    if not any(a["id"] == assembly and a["includes_chain"] for a in record["assemblies"]):
        return set()
    # A common rigid operation preserves distances. Never mix symmetry copies.
    groups = [r for r in block.rows("pdbx_struct_assembly_gen") if r["assembly_id"] == assembly]
    operators = {r.get("oper_expression", "") for r in groups}
    if len(operators) != 1 or not re.fullmatch(r"[0-9]+|\([0-9]+\)", operators.pop()):
        return set()
    members = {x.strip() for r in groups for x in r["asym_id_list"].split(",")}
    return members if {chain, ligand} <= members else set()


def _control(frozen, comp, label, author):
    entities = frozen.graphql.get("nonpolymer_entities") or []
    ids = [
        e.get("rcsb_nonpolymer_entity_container_identifiers") or {}
        for e in entities
        if isinstance(e, dict)
    ]
    linked = [i for i in ids if isinstance(i.get("asym_ids"), list) and label in i["asym_ids"]]
    if (
        len(linked) != 1
        or linked[0].get("nonpolymer_comp_id") != comp
        or not isinstance(linked[0].get("auth_asym_ids"), list)
        or author not in linked[0]["auth_asym_ids"]
    ):
        return Counter()
    for bond in frozen.mmcif.rows("struct_conn"):
        if label in (bond.get("ptnr1_label_asym_id"), bond.get("ptnr2_label_asym_id")):
            if bond.get("conn_type_id", "").lower() not in {"hydrog", "saltbr"}:
                return Counter()
    components = [r for r in frozen.mmcif.rows("chem_comp") if r["id"] == comp]
    if len(components) != 1 or components[0].get("type", "").upper() != "NON-POLYMER":
        return Counter()
    return _formula(components[0].get("formula", ""))


def _coordinates(rows, chain, positions, ligand, comp, members, findings):
    site = defaultdict(dict)
    control = {}
    elements = Counter()
    instances = set()
    environment = []
    chain_contacts = []
    control_points = []
    for index, row in enumerate(rows, 1):
        label = row["label_asym_id"]
        if label not in members:
            continue
        seq = row["label_seq_id"]
        at_site = label == chain and seq in positions
        selected = at_site or label == ligand
        element = row.get("type_symbol", "").upper()
        if element in {"H", "D"}:
            continue
        name = row.get("label_atom_id", "").upper()
        if not name or missing(name) or not element or missing(element):
            findings.add(f"_atom_site row {index}: missing atom name or element")
            continue
        if row.get("pdbx_pdb_model_num", "1") != "1":
            findings.add("multiple or unsupported coordinate models")
            continue
        try:
            occ = float(row["occupancy"])
            xyz = tuple(float(row["cartn_" + axis]) for axis in "xyz")
            if not all(math.isfinite(x) for x in (*xyz, occ)) or not 0 <= occ <= 1:
                raise ValueError
        except (ValueError, KeyError):
            findings.add(f"_atom_site row {index}: invalid coordinates or occupancy")
            continue
        if label == chain and occ > 0:
            try:
                seq_id = int(seq)
            except (TypeError, ValueError):
                seq_id = None
            if seq_id is not None:
                chain_contacts.append((seq_id, name, xyz))
        if label == ligand and occ > 0:
            control_points.append(xyz)
        if not selected:
            if occ > 0:
                environment.append((label, seq, name, xyz))
            continue
        if occ != 1 or not missing(row["label_alt_id"]):
            findings.add(f"_atom_site row {index}: partial occupancy or alternate location")
            continue
        if at_site:
            if name[0] != element:
                findings.add(f"_atom_site row {index}: unexpected site atom element")
            atoms = site[seq]
        else:
            if (
                row["label_comp_id"] != comp
                or row.get("group_pdb") != "HETATM"
                or not missing(seq)
                or missing(row["auth_seq_id"])
            ):
                findings.add(f"_atom_site row {index}: ambiguous control instance")
            instances.add((row["auth_asym_id"], row["auth_seq_id"], row["pdbx_pdb_ins_code"]))
            elements[element] += 1
            atoms = control
        if name in atoms:
            findings.add(f"_atom_site row {index}: duplicate atom {name}")
        atoms[name] = xyz
    return site, control, control_points, chain_contacts, elements, instances, environment


def verify_local(record: dict, mapping: dict, decision: dict, frozen: FrozenFiles) -> dict:
    """Audit the declared site and native control under researcher-specified distance bounds."""
    report = dict(
        status="blocked",
        findings=[],
        geometry_status="not_run",
        site_heavy_atoms=None,
        control_heavy_atoms=None,
        closest_contact_angstrom=None,
        closest_environment_angstrom=None,
        contact_seq_ids=[],
        omitted_seq_ids=[],
    )
    findings = set()
    construct = record.get("construct_review")
    if construct is None:
        findings.add("construct review missing; rerun receptors check")
    else:
        findings.update(construct["unresolved"])
        for position in construct["functional_substitutions"]:
            findings.add(f"substitution at functional UniProt position {position}")
    checks = record["checks"]
    if checks["target"] != "declared" or checks["isoform"] != "consistent":
        findings.add("target or isoform is unresolved")
    for key in (
        "source_organism",
        "sequence",
        "alignment",
        "mutation_count",
        "numbering",
        "observation",
    ):
        if checks[key] == "differs":
            findings.add(f"unresolved {key} discrepancy")
    entry = record["entry"]
    if (
        "X-RAY DIFFRACTION" not in entry["methods"]
        or not entry["resolution_angstrom"]
        or not math.isfinite(entry["resolution_angstrom"])
    ):
        findings.add("requires X-ray diffraction with reported resolution")
    if checks["site"] != "observed":
        findings.add("site absent, unobserved or inconsistent")
    positions = {}
    for residue in (record["site"] or {}).get("residues", []):
        seq = str(residue["seq_id"])
        row = mapping.get(seq)
        if not row or row["relation"] != "match" or row["observed"] != "true":
            findings.add(
                f"site residue {residue['auth_seq_num']}{residue['ins_code']} is not a mapped match"
            )
        else:
            positions[seq] = row["residue"]
    chain = record["chain"]["label_asym_id"]
    ligand = decision["control_label_asym_id"]
    comp = decision["control_comp_id"]
    members = _assembly(record, frozen.mmcif, decision["assembly_id"], chain, ligand)
    if not members or ligand == chain:
        findings.add("receptor and control need distinct labels in one supported assembly")
    if decision["control_kind"] != "noncovalent_small_molecule":
        findings.add("unsupported control kind")
    if comp.strip().upper() in ADDITIVES:
        findings.add(f"control {comp} is excluded by control policy")
    low, high = (float(decision[k]) for k in ("clash_min_angstrom", "contact_max_angstrom"))
    if not all(math.isfinite(x) for x in (low, high)) or not 0 < low < high:
        findings.add("require 0 < clash_min_angstrom < contact_max_angstrom")
    if findings:
        report["findings"] = sorted(findings)
        return report
    report["geometry_status"] = "inspected"
    site, control, control_points, chain_contacts, elements, instances, environment = _coordinates(
        frozen.mmcif.rows("atom_site"), chain, positions, ligand, comp, members, findings
    )
    pocket = [(seq, name, xyz) for seq, atoms in site.items() for name, xyz in atoms.items()]
    report.update(site_heavy_atoms=len(pocket), control_heavy_atoms=len(control))
    for seq, name in positions.items():
        if name not in _SIDE:
            findings.add(f"unsupported site residue {name} at seq_id {seq}")
            continue
        expected = {"CA", "N", "C", "O", *_SIDE[name].split()}
        absent = expected - site[seq].keys()
        if absent:
            findings.add(f"seq_id {seq} missing atoms: {', '.join(sorted(absent))}")
        if site[seq].keys() - expected - {"OXT"}:
            findings.add(f"seq_id {seq} has unexpected atoms")
    author = next(iter(instances))[0] if len(instances) == 1 else ""
    formula = _control(frozen, comp, ligand, author)
    if (
        not author
        or missing(author)
        or not formula["C"]
        or formula != elements
        or not any(
            item["comp_id"] == comp and author in item["auth_asym_ids"]
            for item in record["ligands"]
        )
    ):
        findings.add("control identity, noncovalent status or heavy-atom formula not verified")

    declared = set()
    for seq in positions:
        try:
            declared.add(int(seq))
        except (TypeError, ValueError):
            pass
    if chain_contacts and control_points:
        contacts = {
            seq_id
            for seq_id, _name, xyz in chain_contacts
            if any(math.dist(xyz, point) <= high for point in control_points)
        }
        omitted = contacts - declared
        report["contact_seq_ids"] = sorted(contacts)
        report["omitted_seq_ids"] = sorted(omitted)
        if omitted:
            findings.add(
                "declared site omits contacting residue seq_id(s): "
                + ", ".join(str(seq_id) for seq_id in sorted(omitted))
            )
    if not pocket or not control:
        findings.add("missing site or control coordinates")
    if pocket and control:
        contact = min(math.dist(p, q) for (_, _, p), q in product(pocket, control.values()))
        report["closest_contact_angstrom"] = contact
        if not math.isfinite(contact) or contact > high:
            findings.add("control outside site contact limit")
        if contact < low:
            findings.add("control clashes with site")

    # Exempt intra-residue bonds and the peptide C-N link across adjacent positions.
    def peptide(s, a, t, b):
        return (s + 1 == t and a == "C" and b == "N") or (t + 1 == s and a == "N" and b == "C")

    distances = (
        math.dist(p, q)
        for (seq, a, p), (label, other, b, q) in product(pocket, environment)
        if not (
            label == chain
            and other.isdigit()
            and seq.isdigit()
            and peptide(int(seq), a, int(other), b)
        )
    )
    internal = (
        math.dist(p, q)
        for (s, a, p), (t, b, q) in combinations(pocket, 2)
        if s != t and not (s.isdigit() and t.isdigit() and peptide(int(s), a, int(t), b))
    )
    external = (math.dist(p, q) for p, (_, _, _, q) in product(control.values(), environment))
    nearest = min(
        (
            x
            for x in (min(d, default=None) for d in (distances, internal, external))
            if x is not None
        ),
        default=None,
    )
    report["closest_environment_angstrom"] = nearest
    if nearest is not None and nearest < low:
        findings.add("local heavy-atom clash")
    if len(set(control.values())) != len(control) or any(
        len(set(atoms.values())) != len(atoms) for atoms in site.values()
    ):
        findings.add("coincident atoms")
    report["findings"] = sorted(findings)
    report["status"] = "blocked" if findings else "passed"
    return report
