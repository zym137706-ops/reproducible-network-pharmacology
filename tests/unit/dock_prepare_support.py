"""Offline synthetic G10 inputs for dock prepare. No scientific review or G11 approval."""

import json
from pathlib import Path

import dock_receptor_outputs_support as rx
import dock_residue_support as fx
import pairs_support as pairs
import pytest
import receptor_support as support
from test_pairs_review import prepare as prepare_pairs
from test_receptor_review import EVIDENCE_FILE, FIELDS, evidence_document
from test_receptors_cli import COLUMNS

from rnp.cli import main
from rnp.io.tables import read_table, write_table
from rnp.provenance import sha256_file, write_json
from rnp.structures import chem

_CONTROL = """_chem_comp.id LIG
_chem_comp.type non-polymer
_chem_comp.formula 'C H4 O'
#
loop_
_chem_comp_atom.comp_id
_chem_comp_atom.atom_id
_chem_comp_atom.type_symbol
_chem_comp_atom.charge
LIG C1 C 0
LIG O1 O 0
#
loop_
_chem_comp_bond.comp_id
_chem_comp_bond.atom_id_1
_chem_comp_bond.atom_id_2
_chem_comp_bond.value_order
_chem_comp_bond.pdbx_aromatic_flag
LIG C1 O1 SING N
#
"""


def _acquisition(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    # Keep one polymer chain so the sequence, numbering and reference all agree.
    chain = tuple(r for r in fx.BASE_SPEC.residues if r.label_asym_id == "A")
    source = rx.realistic_frozen_directory(tmp_path / "geometry", fx.ResidueSpec(chain))
    geometry = fx.structure_path(source).read_text(encoding="utf8")
    regions = ((1, 1, len(chain)),)
    spec = support.spec(
        names=tuple(r.comp_id for r in chain),
        letters="AYHCSG",
        reference="AYHCSG",
        numbering=tuple((r.auth_seq_num, r.ins_code) for r in chain),
        missing_atoms=(),
        unobs_listed=(),
        mmcif_regions=regions,
        rcsb_regions=regions,
        ligands=(("LIG", "synthetic control", ("L",)),),
    )
    # Combine the G10 reference annotations with the template atoms before acquisition.
    header = support.cif_text(spec).split("loop_\n_pdbx_struct_assembly.id")[0]
    entities = geometry.split("loop_\n_entity.id")[1].split("loop_\n_entity_poly.entity_id")[0]
    header = (
        header.split("loop_\n_entity.id")[0]
        + "loop_\n_entity.id"
        + entities
        + "loop_\n_entity_poly.entity_id"
        + header.split("loop_\n_entity_poly.entity_id")[1]
    )
    assembly = geometry.split("loop_\n_pdbx_struct_assembly.id")[1]
    lines = assembly.replace("dimeric", "monomeric").splitlines()
    for i, line in enumerate(lines):
        if line.startswith("HETATM ") and line.split()[6] == "L":
            fields = line.split()
            fields[9] = "L"
            fields[13:16] = ["0", "3" if fields[2] == "C1" else "4.43", "0"]
            lines[i] = " ".join(fields)
    cif = header + "loop_\n_pdbx_struct_assembly.id" + "\n".join(lines) + "\n" + _CONTROL
    with monkeypatch.context() as patch:
        patch.setattr(support, "cif_text", lambda _: cif)
        return support.freeze(tmp_path, spec)


def make_review(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, site="native_ligand"
) -> tuple[Path, Path, Path]:
    """Run nomination, both reviews and receptor check for one synthetic CCO pair."""
    with monkeypatch.context() as patch:
        # The default pair fixture uses invented keys that cannot replay through RDKit.
        patch.setattr(pairs, "Describer", lambda: chem.describe_smiles)
        patch.setattr(pairs, "TOOLKIT_VERSION", chem.toolkit_version())
        case = pairs.build(
            tmp_path,
            {"c1.csv": pairs.export(pairs.target("Synthetic", "CA2", fx.ACCESSION, "0.4"))},
            disease=("CA2",),
        )
    args, _, _ = prepare_pairs(case.config, case.run_dir)
    assert main(args) == 0
    review = case.run_dir / "pairs_review"
    table = review / "reviewed_pairs.tsv"
    (pair,) = read_table(table)
    acquisition = _acquisition(tmp_path, monkeypatch)
    requests = tmp_path / "requests.tsv"
    request = dict(
        pair_id=pair["pair_id"],
        reviewed_pairs_sha256=sha256_file(table),
        pdb_id=fx.PDB_ID,
        chain="A",
        site_residues="1:ALA",
    )
    write_table(requests, [request], COLUMNS)
    config = ["--config", str(case.config)]
    assert (
        main(
            [
                "receptors",
                "check",
                *config,
                "--review",
                str(review),
                "--acquisition",
                str(acquisition),
                "--requests",
                str(requests),
            ]
        )
        == 0
    )
    root = case.run_dir / "receptors"
    records = root / "receptor_records.jsonl"
    row = dict(
        pair_id=pair["pair_id"],
        receptor_id=json.loads(records.read_text(encoding="utf8"))["receptor_id"],
        receptor_records_sha256=sha256_file(records),
        residue_map_sha256=sha256_file(root / "residue_map.tsv"),
        decision="include",
        reason_codes="",
        reviewer="fictional-9ZZZ-reviewer",
        rules_version="fictional-g10-v2",
        assembly_id=fx.ASSEMBLY_ID,
        pocket_id="9ZZZ-ALA1",
        site_evidence_type=site,
        site_evidence_refs="Synthetic 9ZZZ chain A ALA1 is beside LIG on label chain L.",
        local_quality_refs="Synthetic ALA1 has five heavy atoms at full occupancy.",
        control_comp_id=fx.CONTROL_COMP_ID,
        control_label_asym_id=fx.CONTROL_LABEL_ASYM_ID,
        control_role="native_reference",
        control_kind="noncovalent_small_molecule",
        control_rationale="Synthetic noncovalent LIG on L marks the ALA1 pocket.",
        clash_min_angstrom="1.1",
        contact_max_angstrom="4",
        evidence_file=EVIDENCE_FILE,
    )
    evidence = tmp_path / EVIDENCE_FILE
    write_json(
        evidence,
        evidence_document(
            row,
            site_assessment=row["site_evidence_refs"],
            local_quality_assessment=row["local_quality_refs"],
            control_assessment=row["control_rationale"],
        ),
    )
    row["evidence_sha256"] = sha256_file(evidence)
    decisions = tmp_path / "g10.tsv"
    write_table(decisions, [row], FIELDS)
    assert (
        main(
            [
                "receptors",
                "review",
                *config,
                "--receptors",
                str(root),
                "--decisions",
                str(decisions),
            ]
        )
        == 0
    )
    return case.config, case.run_dir / "receptors_review", acquisition
