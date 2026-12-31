"""Synthetic fixtures for M3.4.5 receptor dual-output (PDBQT + PDB) tests.

Everything here is synthetic: the frozen acquisition is built through the real ``rnp.acquire``
path with fake fetchers and clocks (via ``dock_residue_support``), the mmCIF coordinates are
generated from embedded Meeko template geometries so Meeko's offline template matcher can
accept them, and the offline receptor template bundle binds Meeko's locally installed
``residue_chem_templates.json`` (never a network resource). None of this is a scientific
decision or real receptor preparation.

This module imports cleanly without Meeko: Meeko/RDKit imports happen ONLY inside the
functions that need the optional ``dock`` extra.
"""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
from typing import Any

import dock_residue_support as fx

from rnp.docking.components import decide_components as _decide_components
from rnp.docking.residues import decide_residues as _decide_residues

__all__ = [
    "bind_template_protocol",
    "bundle_bytes",
    "default_inputs",
    "recomputed_inputs",
    "receptor_bundle_document",
    "realistic_frozen_directory",
    "sample_bundle_document",
]

_BUNDLE_RULE_ID = "synthetic-receptor-template"
_BUNDLE_RULE_VERSION = "2000.1-synthetic"
_MEEKO_VERSION = "0.9.0"
_COF_TEMPLATE: dict[str, Any] = {
    "smiles": "C([H])([H])([H])O[H]",
    "atom_name": ["C1", "HC11", "HC12", "HC13", "O1", "HO1"],
    "link_labels": {},
}
_MEEKO_TEMPLATE_KEYS = (
    "ALA",
    "TYR",
    "SER",
    "GLY",
    "CYS",
    "VAL",
    "MET",
    "HIE",
    "HID",
    "HOH",
    "ZN",
)
#: Protein ``comp_id`` -> template key used to embed synthetic coordinates for that residue.
_PROTEIN_TEMPLATE_FOR_COMP: dict[str, str] = {
    "ALA": "ALA",
    "TYR": "TYR",
    "HIS": "HIE",
    "CYS": "CYS",
    "SER": "SER",
    "GLY": "GLY",
    "VAL": "VAL",
    "MET": "MET",
}
_SAMPLE_PADDERS: dict[str, Any] = {
    "N-term": {
        "rxn_smarts": (
            "[C:1](=[O:2])[C:3][N:4]>>[C:1](=[O:2])[C:3][N:4][C:11](=[O:12])[C:13]"
        ),
        "adjacent_res_smarts": "[C:11](=[O:12])[C:13][N]",
        "auto_blunt": True,
    },
    "C-term": {
        "rxn_smarts": (
            "[C:1](=[O:2])[C:3][N:4]>>[C:11][N:12][C:1](=[O:2])[C:3][N:4]"
        ),
        "adjacent_res_smarts": "[C](=O)[C:11][N:12]",
        "auto_blunt": True,
    },
}


def _bundle_base() -> dict[str, Any]:
    return {
        "schema_version": "1.0",
        "rule_id": _BUNDLE_RULE_ID,
        "rule_version": _BUNDLE_RULE_VERSION,
        "meeko_version": _MEEKO_VERSION,
        "mk_prep": {
            "merge_these_atom_types": ["H"],
            "charge_model": "gasteiger",
            "compute_charges": True,
        },
    }


def sample_bundle_document() -> dict[str, Any]:
    """Return a schema-valid minimal bundle built with stdlib only (no Meeko needed).

    Its one custom explicit-hydrogen template ``XXA`` is a synthetic fixture used only for
    pure schema validation; it is never run through Meeko.
    """
    document = _bundle_base()
    document.update(
        {
            "template_map": [{"template_id": "XXA-T", "meeko_key": "XXA"}],
            "comp_id_templates": [{"comp_id": "XXA", "meeko_key": "XXA"}],
            "residue_templates": {
                "XXA": {
                    "smiles": "C([H])([H])([H])O[H]",
                    "atom_name": ["C1", "HC11", "HC12", "HC13", "O1", "HO1"],
                    "link_labels": {},
                }
            },
            "padders": copy.deepcopy(_SAMPLE_PADDERS),
        }
    )
    return document


def _meeko_raw_templates() -> dict[str, Any]:
    """Load Meeko's locally installed residue template catalog (lazy Meeko import)."""
    import meeko  # noqa: PLC0415 - lazy optional dependency

    path = Path(meeko.__file__).resolve().parent / "data" / "residue_chem_templates.json"
    return json.loads(path.read_text(encoding="utf-8"))


def receptor_bundle_document() -> dict[str, Any]:
    """Return the full synthetic bundle for the default fixture (requires Meeko locally)."""
    raw = _meeko_raw_templates()
    templates: dict[str, Any] = {}
    for key in _MEEKO_TEMPLATE_KEYS:
        if key not in raw["residue_templates"]:
            raise RuntimeError(
                f"Meeko local residue_chem_templates.json has no template {key!r}"
            )
        entry = raw["residue_templates"][key]
        templates[key] = {
            "smiles": entry["smiles"],
            "atom_name": list(entry["atom_name"]),
            "link_labels": dict(entry["link_labels"]),
        }
    templates["COFX"] = copy.deepcopy(_COF_TEMPLATE)
    document = _bundle_base()
    document.update(
        {
            "template_map": [
                {"template_id": "ALA-T", "meeko_key": "ALA"},
                {"template_id": "HIE-T", "meeko_key": "HIE"},
                {"template_id": "CYS-T", "meeko_key": "CYS"},
                {"template_id": "GLY-T", "meeko_key": "GLY"},
                {"template_id": "MET-T", "meeko_key": "MET"},
                {"template_id": "COF-T", "meeko_key": "COFX"},
            ],
            "comp_id_templates": [
                {"comp_id": "ALA", "meeko_key": "ALA"},
                {"comp_id": "TYR", "meeko_key": "TYR"},
                {"comp_id": "HIS", "meeko_key": "HIE"},
                {"comp_id": "CYS", "meeko_key": "CYS"},
                {"comp_id": "SER", "meeko_key": "SER"},
                {"comp_id": "GLY", "meeko_key": "GLY"},
                {"comp_id": "VAL", "meeko_key": "VAL"},
                {"comp_id": "MET", "meeko_key": "MET"},
                {"comp_id": "HOH", "meeko_key": "HOH"},
                {"comp_id": "ZN", "meeko_key": "ZN"},
            ],
            "residue_templates": templates,
            "padders": copy.deepcopy(raw["padders"]),
        }
    )
    return document


def bundle_bytes(bundle: dict[str, Any] | None = None) -> bytes:
    """Return canonical JSON bytes for ``bundle`` (default: the Meeko-backed bundle)."""
    document = receptor_bundle_document() if bundle is None else bundle
    return fx.canonical_json_bytes(document)


def _installed_rdkit_version() -> str:
    from rnp.structures import chem  # noqa: PLC0415 - lazy optional dependency

    return chem.toolkit_version()


def bind_template_protocol(
    protocol: dict[str, Any],
    bundle: dict[str, Any],
    raw: bytes,
) -> tuple[dict[str, Any], bytes]:
    """Bind ``raw`` bundle bytes to a copy of ``protocol`` and lock tool versions."""
    out = copy.deepcopy(dict(protocol))
    receptor = out["preparation"]["receptor"]
    receptor["receptor_template_rule"] = {
        "rule_id": bundle["rule_id"],
        "rule_version": bundle["rule_version"],
        "content_sha256": hashlib.sha256(raw).hexdigest(),
    }
    out["tool_versions"]["rdkit"]["version"] = _installed_rdkit_version()
    out["tool_versions"]["meeko"]["version"] = _MEEKO_VERSION
    return out, raw


def _embedded_positions() -> dict[str, dict[str, tuple[float, float, float]]]:
    """Embed each needed Meeko template once and return atom_name -> heavy/all coords."""
    from meeko import ResidueChemTemplates  # noqa: PLC0415 - lazy optional dependency
    from rdkit import Chem  # noqa: PLC0415 - lazy optional dependency
    from rdkit.Chem import AllChem  # noqa: PLC0415 - lazy optional dependency

    raw = _meeko_raw_templates()
    residue_templates = {
        key: copy.deepcopy(raw["residue_templates"][key]) for key in _MEEKO_TEMPLATE_KEYS
    }
    residue_templates["COFX"] = copy.deepcopy(_COF_TEMPLATE)
    closed = ResidueChemTemplates.from_dict(
        {
            "residue_templates": residue_templates,
            "padders": copy.deepcopy(raw["padders"]),
            "ambiguous": {},
        }
    )
    positions: dict[str, dict[str, tuple[float, float, float]]] = {}
    for key in (*_MEEKO_TEMPLATE_KEYS, "COFX"):
        template = closed.residue_templates[key]
        molecule = Chem.Mol(template.mol)
        if molecule.GetNumAtoms() > 1:
            result = AllChem.EmbedMolecule(molecule, randomSeed=42)
            if result != 0:
                result = AllChem.EmbedMolecule(molecule, randomSeed=42, useRandomCoords=True)
            if result != 0:
                raise RuntimeError(f"RDKit could not embed synthetic template {key!r}")
            try:
                AllChem.MMFFOptimizeMolecule(molecule)
            except Exception:  # noqa: BLE001 - geometry is a fixture detail only
                pass
        elif molecule.GetNumAtoms() == 1:
            conformer = Chem.Conformer(1)
            conformer.SetAtomPosition(0, (0.0, 0.0, 0.0))
            molecule.AddConformer(conformer)
        conformer = molecule.GetConformer()
        table: dict[str, tuple[float, float, float]] = {}
        for index, atom_name in enumerate(template.atom_names):
            point = conformer.GetAtomPosition(index)
            table[str(atom_name)] = (float(point.x), float(point.y), float(point.z))
        positions[key] = table
    return positions


def _offset_atoms(
    table: dict[str, tuple[float, float, float]],
    offset: tuple[float, float, float],
) -> dict[str, tuple[float, float, float]]:
    return {
        name: (x + offset[0], y + offset[1], z + offset[2])
        for name, (x, y, z) in table.items()
    }


def _atom_positions_by_residue(
    spec: fx.ResidueSpec,
) -> tuple[
    dict[tuple[str, int], tuple[dict[str, tuple[float, float, float]], str]],
    dict[str, tuple[float, float, float]],
]:
    embedded = _embedded_positions()
    chain_order: list[str] = []
    for residue in spec.residues:
        if residue.label_asym_id not in chain_order:
            chain_order.append(residue.label_asym_id)
    per_chain_index: dict[str, int] = {}
    by_locator: dict[
        tuple[str, int], tuple[dict[str, tuple[float, float, float]], str]
    ] = {}
    for residue in spec.residues:
        chain_index = chain_order.index(residue.label_asym_id)
        index_in_chain = per_chain_index.get(residue.label_asym_id, 0)
        per_chain_index[residue.label_asym_id] = index_in_chain + 1
        offset = (index_in_chain * 8.0, chain_index * 30.0, 0.0)
        template_key = _PROTEIN_TEMPLATE_FOR_COMP.get(residue.comp_id, residue.comp_id)
        table = embedded.get(template_key)
        if table is None:
            # A residue with no matching template in this fixture: place deterministic atoms.
            names = [
                name
                for name, _alt, _element in (
                    residue.altloc_atoms
                    if residue.altloc_atoms is not None
                    else ()
                )
            ]
            table = {name: (0.0, 0.0, 0.0) for name in names}
        by_locator[(residue.label_asym_id, residue.entity_seq_id)] = (
            _offset_atoms(table, offset),
            template_key,
        )
    cofactor_table = _offset_atoms(embedded["COFX"], (120.0, 120.0, 120.0))
    return by_locator, cofactor_table


def _fallback_position(
    table: dict[str, tuple[float, float, float]],
    atom_name: str,
) -> tuple[float, float, float]:
    if atom_name in table:
        return table[atom_name]
    anchor = table.get("CA", table.get("CB", (0.0, 0.0, 0.0)))
    return (anchor[0] + 1.6, anchor[1] + 1.6, anchor[2] + 1.6)


def realistic_frozen_directory(
    tmp_path: Path,
    spec: fx.ResidueSpec = fx.BASE_SPEC,
) -> Path:
    """Build a frozen acquisition with embedded 3D Meeko-template coordinates.

    Each polymer residue is translated to an isolated offset (8 A apart within a chain,
    30 A between chains) and COF is translated far away, so Meeko sees isolated monomers
    with clean template geometry and no accidental inter-residue distance bonds.
    """
    directory = fx.frozen_directory(tmp_path, spec=spec)
    by_locator, cofactor_table = _atom_positions_by_residue(spec)
    lines = fx.mmcif_text(spec).splitlines()
    header_start = next(
        index for index, line in enumerate(lines) if line.startswith("_atom_site.")
    )
    tags: list[str] = []
    cursor = header_start
    while cursor < len(lines) and lines[cursor].startswith("_atom_site."):
        tags.append(lines[cursor])
        cursor += 1
    idx = {tag: tags.index(tag) for tag in tags}
    i_atom = idx["_atom_site.label_atom_id"]
    i_comp = idx["_atom_site.label_comp_id"]
    i_asym = idx["_atom_site.label_asym_id"]
    i_seq = idx["_atom_site.label_seq_id"]
    i_alt = idx["_atom_site.label_alt_id"]
    i_x = idx["_atom_site.Cartn_x"]
    i_y = idx["_atom_site.Cartn_y"]
    i_z = idx["_atom_site.Cartn_z"]

    while cursor < len(lines) and not lines[cursor].startswith("#"):
        line = lines[cursor]
        parts = line.split(" ")
        if len(parts) != len(tags):
            raise RuntimeError(
                f"unexpected synthetic mmCIF row width at line {cursor + 1}: {line!r}"
            )
        label_asym = parts[i_asym]
        comp_id = parts[i_comp]
        atom_name = parts[i_atom]
        alt_id = parts[i_alt]
        if alt_id == ".":
            alt_id = ""
        seq_token = parts[i_seq]
        if seq_token not in (".", "?") and (label_asym, int(seq_token)) in by_locator:
            table, _template_key = by_locator[(label_asym, int(seq_token))]
            x, y, z = _fallback_position(table, atom_name)
            if comp_id == "SER" and atom_name == "OG" and alt_id == "B":
                x += 0.8
            parts[i_x] = f"{x:.3f}"
            parts[i_y] = f"{y:.3f}"
            parts[i_z] = f"{z:.3f}"
        elif comp_id == "COF":
            x, y, z = _fallback_position(cofactor_table, atom_name)
            parts[i_x] = f"{x:.3f}"
            parts[i_y] = f"{y:.3f}"
            parts[i_z] = f"{z:.3f}"
        lines[cursor] = " ".join(parts)
        cursor += 1
    new_text = "\n".join(lines) + "\n"
    fx.sync_structure_bytes(directory, new_text.encode("utf-8"))
    return directory


def recomputed_inputs(
    directory: Path,
    protocol: dict[str, Any],
    rule_bytes: dict[tuple[str, str], bytes],
    template_bytes: bytes,
) -> tuple[dict[str, Any], Any, Any]:
    """Recompute both upstream candidates for ``protocol`` and return kwargs + results.

    Neither candidate is ever reused across a protocol edit: both ``decide_components`` and
    ``decide_residues`` run fresh against the same frozen directory and protocol.
    """
    component_result = _decide_components(
        directory,
        pdb_id=fx.PDB_ID,
        accession=fx.ACCESSION,
        assembly_id=fx.ASSEMBLY_ID,
        receptor_id=fx.RECEPTOR_ID,
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=fx.component_classes(),
        control_comp_id=fx.CONTROL_COMP_ID,
        control_label_asym_id=fx.CONTROL_LABEL_ASYM_ID,
    )
    residue_result = _decide_residues(
        directory,
        pdb_id=fx.PDB_ID,
        accession=fx.ACCESSION,
        assembly_id=fx.ASSEMBLY_ID,
        receptor_id=fx.RECEPTOR_ID,
        protocol=protocol,
        rule_bytes=rule_bytes,
        component_classes=fx.component_classes(),
        control_comp_id=fx.CONTROL_COMP_ID,
        control_label_asym_id=fx.CONTROL_LABEL_ASYM_ID,
        component_candidate=component_result.record,
    )
    inputs: dict[str, Any] = {
        "pdb_id": fx.PDB_ID,
        "accession": fx.ACCESSION,
        "assembly_id": fx.ASSEMBLY_ID,
        "receptor_id": fx.RECEPTOR_ID,
        "protocol": protocol,
        "rule_bytes": rule_bytes,
        "component_classes": fx.component_classes(),
        "control_comp_id": fx.CONTROL_COMP_ID,
        "control_label_asym_id": fx.CONTROL_LABEL_ASYM_ID,
        "component_candidate": component_result.record,
        "residue_candidate": residue_result.record,
        "template_bytes": template_bytes,
    }
    return inputs, component_result, residue_result


def default_inputs(
    directory: Path,
    *,
    bundle: dict[str, Any] | None = None,
    protocol_overrides: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Return default ``prepare_receptor`` keyword arguments for ``directory``."""
    document = receptor_bundle_document() if bundle is None else bundle
    raw = bundle_bytes(document)
    protocol = fx.residue_protocol(**(protocol_overrides or {}))
    protocol, template_bytes = bind_template_protocol(protocol, document, raw)
    rules = fx.rule_bytes()
    inputs, component_result, residue_result = recomputed_inputs(
        directory, protocol, rules, template_bytes
    )
    assert component_result.status == "decided", (
        f"default component fixture must be decided: {component_result.problems}"
    )
    assert residue_result.status == "decided", (
        f"default residue fixture must be decided: {residue_result.problems}"
    )
    return inputs
