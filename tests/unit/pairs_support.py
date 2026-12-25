"""Builders for the candidate-pair tests: exports, an HGNC table and the stage chain.

A case is an analysis built with the fakes of the other supports (no RDKit, no network): the
compounds stage with the fake describer, `rnp ingest stp --compounds` and `rnp intersect`, all on
synthetic exports. The accessions follow the UniProt syntax and the default genes are those of
the shared HGNC fixture; what a test adds is synthetic. Nothing here says anything about real
proteins, and the probabilities are made up.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from pathlib import Path

import yaml
from compounds_support import NAME_COLUMNS, STRUCTURE_COLUMNS, compound_row
from structures_support import (
    NOW,
    TOOLKIT_VERSION,
    Describer,
    log_row,
    write_export,
    write_log,
    write_tsv,
)

from rnp.analysis.compounds import run_compounds
from rnp.analysis.ingest import run_ingest
from rnp.analysis.intersect import run_intersect
from rnp.config import load_config
from rnp.io.tables import read_table
from rnp.normalize.hgnc import GeneMapper
from rnp.pairs import NominationInputs

HEADER = "Target,Common name,Uniprot ID,ChEMBL ID,Target Class,Probability*,Known actives (3D/2D)\n"
HGNC_COLUMNS = [
    "hgnc_id",
    "symbol",
    "status",
    "prev_symbol",
    "alias_symbol",
    "uniprot_ids",
    "entrez_id",
    "locus_group",
]
SMILES = ("CCO", "CCN", "CCC", "CCCC", "CCCO", "CCCN", "CCCCC")
DISEASE = ("TNF", "IL6", "PTGS2")


def target(
    name: str, common: str, uniprot: str, probability: str, *, known: str = "No", chembl: str = ""
) -> str:
    """One prediction row of an export; the row number it gets is its position plus two."""
    return f"{name},{common},{uniprot},{chembl},X,{probability},{known}\n"


def export(*rows: str) -> str:
    return HEADER + "".join(rows)


def hgnc_row(
    hgnc_id: str, symbol: str, *, uniprot: str, alias: str = "", prev: str = "", entrez: str = "1"
) -> dict[str, str]:
    return {
        "hgnc_id": hgnc_id,
        "symbol": symbol,
        "status": "Approved",
        "prev_symbol": prev,
        "alias_symbol": alias,
        "uniprot_ids": uniprot,
        "entrez_id": entrez,
        "locus_group": "protein-coding gene",
    }


DEFAULT_HGNC = [
    hgnc_row("HGNC:1383", "CA2", uniprot="P00918", entrez="760"),
    hgnc_row("HGNC:3467", "ESR1", uniprot="P03372", entrez="2099"),
    hgnc_row("HGNC:11892", "TNF", uniprot="P01375", alias="TNFA|TNF-alpha", entrez="7124"),
    hgnc_row("HGNC:9604", "PTGS2", uniprot="P35354", alias="COX2|COX-2", entrez="5743"),
    hgnc_row("HGNC:6018", "IL6", uniprot="P05231", alias="IFNB2|BSF2", entrez="3569"),
]
#: The same table with a second accession listed for PTGS2: one gene, two protein records.
TWO_PROTEIN_HGNC = [
    hgnc_row("HGNC:9604", "PTGS2", uniprot="P35354|P35355", alias="COX2|COX-2", entrez="5743")
    if row["symbol"] == "PTGS2"
    else row
    for row in DEFAULT_HGNC
]

#: The canonical record of PTGS2, then a second protein record of the same gene under its alias.
PTGS2_TWO_RECORDS = (
    target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.1987", known="Yes"),
    target("Prostaglandin G/H synthase 2", "COX-2", "P35355", "0.15"),
)
PTGS2_TWO_RECORDS_REVERSED = tuple(reversed(PTGS2_TWO_RECORDS))

#: Three exports for the traceability tests: CA2 and TNF, IL6, ESR1 and PTGS2. Of these TNF, IL6
#: and PTGS2 are in the default disease list.
EXPORTS_FOR_TRACEABILITY = {
    "c1.csv": export(
        target("Carbonic anhydrase II", "CA2", "P00918", "0.4231"),
        target("Tumor necrosis factor", "TNF", "P01375", "0.2744"),
    ),
    "c2.csv": export(target("Interleukin-6", "IL6", "P05231", "0.2")),
    "c3.csv": export(
        target("Estrogen receptor alpha", "ESR1", "P03372", "0.3512"),
        target("Prostaglandin G/H synthase 2", "PTGS2", "P35354", "0.1987"),
    ),
}


@dataclass(frozen=True)
class Case:
    """One analysis: its config, the compounds stage, the ingest run, the intersection."""

    config: Path
    root: Path
    compounds: Path | None
    run_dir: Path
    intersect: Path

    @property
    def species(self) -> str:
        return load_config(self.config).data["species"]

    def mapper(self) -> GeneMapper:
        return GeneMapper(self.root / "inputs" / "hgnc.tsv")

    def table(self, path: Path) -> list[dict[str, str]]:
        return read_table(path) if path.is_file() else []

    def inputs(self, **tables) -> NominationInputs:
        """The nomination inputs as the stages wrote them; a keyword replaces or adds a table."""
        known = {
            "targets": self.table(self.run_dir / "targets.tsv"),
            "compounds": self.table(self.run_dir / "compounds_registered.tsv"),
            "edges": self.table(self.intersect / "edges.tsv"),
            "exclusions": self.table(self.intersect / "target_exclusions.tsv"),
            "intersection_genes": self.table(self.intersect / "intersection_genes.tsv"),
            "species": self.species,
            "compound_structures": (
                self.table(self.compounds / "compound_structures.tsv")
                if self.compounds
                else None
            ),
            "submission_log": (
                self.table(self.root / "inputs" / "log.tsv") if self.compounds else None
            ),
        }
        unknown = set(tables) - set(NominationInputs.__dataclass_fields__)
        assert not unknown, f"not nomination inputs: {sorted(unknown)}"
        return NominationInputs(**{**known, **tables})


def build(
    tmp_path: Path,
    exports: dict[str, str],
    *,
    hgnc: Sequence[dict[str, str]] | None = None,
    disease: Sequence[str] = DISEASE,
    structures: bool = True,
    groups: dict[str, str] | None = None,
    logged: Sequence[str] | None = None,
    species: str = "Homo_sapiens",
) -> Case:
    """Write the exports and inputs, run the stages and return the case.

    Compound `Compound <n>` is bound to the n-th export, with structure number n. In structure
    mode every export gets a verified submission-log row unless `logged` names the ones that do.
    Without structures nothing of entry A runs: the name-only v0.1 chain.
    """
    inputs = tmp_path / "inputs"
    names = list(exports)
    digests = {name: write_export(inputs / "stp", name, text) for name, text in exports.items()}
    logged = set(names) if logged is None else set(logged)
    columns = STRUCTURE_COLUMNS if structures else NAME_COLUMNS
    rows = []
    log = []
    for number, name in enumerate(names, start=1):
        smiles = SMILES[(number - 1) % len(SMILES)]
        group = (groups or {}).get(name, "all")
        if structures:
            rows.append(compound_row(number, smiles, group=group, stp_file=name))
            if name in logged:
                log.append(
                    log_row(number, digests[name], stp_file=name, submitted_structure=smiles)
                )
        else:
            rows.append({"name": f"Compound {number}", "group": group, "stp_file": name})
    write_tsv(
        inputs / "compounds.tsv",
        columns,
        [{key: row.get(key, "") for key in columns} for row in rows],
    )
    if structures:
        write_log(inputs / "log.tsv", log)
    hgnc_path = write_tsv(inputs / "hgnc.tsv", HGNC_COLUMNS, list(hgnc or DEFAULT_HGNC))
    disease_path = inputs / "disease.txt"
    disease_path.write_text("\n".join(disease) + "\n", encoding="utf-8")
    data = {
        "project": "pairs-fixture",
        "species": species,
        "inputs": {
            "compounds": str(inputs / "compounds.tsv"),
            "stp_dir": str(inputs / "stp"),
            "disease_genes": str(disease_path),
            "hgnc_map": str(hgnc_path),
        },
        "thresholds": {"stp_probability": 0.10},
        "enrichment": {"engine": "r", "gene_sets": "GO_BP"},
        "network": {"disease_label": "Fixture disease"},
        "outputs": {"dir": str(tmp_path / "results")},
    }
    if structures:
        data["inputs"]["submission_log"] = str(inputs / "log.tsv")
    config_path = tmp_path / "run.yaml"
    config_path.write_text(yaml.safe_dump(data, sort_keys=False), encoding="utf-8")
    config = load_config(config_path)

    compounds = None
    if structures:
        summary = run_compounds(
            config,
            run_id="s",
            now=lambda: NOW,
            describe=Describer(),
            toolkit_version=lambda: TOOLKIT_VERSION,
        )
        compounds = Path(summary["run_dir"])
    run = run_ingest(config, run_id="i1", compounds=compounds)
    run_dir = Path(run["run_dir"])
    run_intersect(config, run_dir / "targets.tsv", run_dir / "intersect")
    return Case(config_path, tmp_path, compounds, run_dir, run_dir / "intersect")


def snapshot(root: Path) -> dict[str, bytes]:
    """Every file under `root` as {relative path: bytes}."""
    return {
        path.relative_to(root).as_posix(): path.read_bytes()
        for path in sorted(root.rglob("*"))
        if path.is_file()
    }


def metabolite_map(
    compound_id: str, metabolite_id: str, name: str, stp_file: str
) -> dict[str, str]:
    """One row of metabolite_compound_map.tsv."""
    return {
        "metabolite_id": metabolite_id,
        "compound_id": compound_id,
        "name": name,
        "stp_file": stp_file,
    }


def occurrence(feature_id: str, metabolite_id: str, name: str, **fields: str) -> dict[str, str]:
    """One accepted occurrence of a metabolite in metabolites_registered.tsv.

    The mass triple is that of the metabolites tests (gallic acid, C7H6O5, [M-H]-); the feature
    is synthetic.
    """
    row = {
        "feature_id": feature_id,
        "metabolite_id": metabolite_id,
        "name": name,
        "pubchem_cid": "",
        "inchikey": "",
        "formula": "C7H6O5",
        "mz": "169.014246824609",
        "adduct": "[M-H]-",
        "charge": "-1",
        "ion_mode": "negative",
        "neutral_mass": "170.02152329123",
        "rt_seconds": "120.5",
        "msi_level": "2",
        "intensity": "1000.5",
        "sample_group": "ctrl",
        "source_record_id": "SRC-" + feature_id,
        "feature_status": "accepted",
        "issue_codes": "",
    }
    row.update(fields)
    return row
