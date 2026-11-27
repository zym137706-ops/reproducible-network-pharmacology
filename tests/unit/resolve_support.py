"""Shared helpers for the structures-resolve tests.

FakePubChem answers the three PUG REST URL shapes that
``rnp.metabolites.pubchem`` builds, entirely in memory. InChIKeys, formulas
and exact masses are derived live from the record SMILES with the RDKit
toolkit, so every fake stays self-consistent with the rows a test registers.
"""

from __future__ import annotations

import json
import urllib.parse
from dataclasses import dataclass, field
from pathlib import Path

from metabolites_support import feature_row, write_config, write_features

from rnp.acquire.transport import FetchResponse
from rnp.config import load_config
from rnp.metabolites import mass
from rnp.metabolites.adducts import load_adducts, mz_from_neutral_mass
from rnp.metabolites.resolve_stage import run_structures_resolve
from rnp.metabolites.stage import run_metabolites_import
from rnp.structures import chem

FIXED_NOW = "2026-01-15T12:00:00Z"

NOT_FOUND_BODY = json.dumps(
    {
        "Fault": {
            "Code": "PUGREST.NotFound",
            "Message": "No record found",
            "Details": ["No record found"],
        }
    },
    sort_keys=True,
).encode("utf-8")

GALLIC_SMILES = "C1=C(C=C(C(=C1O)O)O)C(=O)O"
CAFFEIC_SMILES = "C1=CC(=C(C=C1C=CC(=O)O)O)O"


def record(cid: int, smiles: str, title: str) -> dict:
    """A PubChem-like record whose identifiers RDKit derives from ``smiles``."""
    info = chem.describe_smiles(smiles)
    return {
        "cid": int(cid),
        "title": title,
        "inchikey": info.inchikey,
        "smiles": smiles,
        "connectivity_smiles": smiles,
        "formula": info.formula,
        "mono": mass.mass_text(mass.neutral_mass(smiles)),
    }


GALLIC = record(370, GALLIC_SMILES, "Gallic acid")
CAFFEIC = record(689043, CAFFEIC_SMILES, "Caffeic acid")


@dataclass
class FakePubChem:
    """The three PUG REST views as one in-memory lookup.

    ``records`` answers /cid/{n}/property, ``names`` maps a name to the CIDs
    of /name/{name}/cids and ``keys`` maps a full InChIKey to CIDs (derived
    from ``records`` when not given). ``error`` makes every request raise.
    """

    records: list
    names: dict
    keys: dict | None = None
    error: Exception | None = None
    requests: list = field(default_factory=list)

    def __post_init__(self) -> None:
        if self.keys is None:
            grouped: dict = {}
            for entry in self.records:
                grouped.setdefault(entry["inchikey"], []).append(entry["cid"])
            self.keys = grouped
        self.bodies = {entry["cid"]: self._property_body(entry) for entry in self.records}

    def _property_body(self, entry: dict) -> bytes:
        properties = {
            "CID": entry["cid"],
            "Title": entry["title"],
            "InChIKey": entry["inchikey"],
            "MolecularFormula": entry["formula"],
            "MonoisotopicMass": entry["mono"],
            "SMILES": entry["smiles"],
            "ConnectivitySMILES": entry["connectivity_smiles"],
        }
        payload = {"PropertyTable": {"Properties": [properties]}}
        return json.dumps(payload, sort_keys=True).encode("utf-8")

    def fetcher(self, request) -> FetchResponse:
        self.requests.append(request.url)
        if self.error is not None:
            raise self.error
        path = urllib.parse.unquote(urllib.parse.urlsplit(request.url).path)
        segments = path.split("/")
        body = None
        if len(segments) >= 6 and segments[-3] == "property":
            body = self.bodies.get(int(segments[-4]))
        elif len(segments) >= 4 and segments[-2] == "cids":
            kind, term = segments[-4], segments[-3]
            table = self.names if kind == "name" else self.keys
            payload = {"IdentifierList": {"CID": table.get(term, [])}}
            body = json.dumps(payload, sort_keys=True).encode("utf-8")
        if body is None:
            return FetchResponse(
                status=404,
                headers={"content-type": "application/json"},
                body=NOT_FOUND_BODY,
            )
        return FetchResponse(status=200, headers={"content-type": "application/json"}, body=body)


def matched_row(
    feature_id: str, name: str, entry: dict, *, adduct: str = "[M-H]-", **overrides: str
) -> dict:
    """A feature row whose m/z matches the record mass through ``adduct``."""
    definition = load_adducts().get(adduct)
    if definition is None:
        raise ValueError(f"matched_row only takes adducts known to rules/adducts.yaml: {adduct}")
    neutral = mass.mass_text(mass.neutral_mass(entry["smiles"]))
    fields: dict[str, str] = {
        "formula": entry["formula"],
        "mz": str(mz_from_neutral_mass(neutral, definition)),
        "adduct": adduct,
        "charge": str(definition.charge),
        "ion_mode": definition.ion_mode,
    }
    fields.update(overrides)
    return feature_row(feature_id, name, **fields)


def stage(tmp_path: Path, rows: list, *, run_id: str = "r1"):
    """Import ``rows`` and return (config, metabolites stage directory)."""
    features = write_features(tmp_path, rows)
    config = load_config(write_config(tmp_path, features))
    summary = run_metabolites_import(config, run_id=run_id)
    return config, Path(summary["run_dir"])


def config_only(tmp_path: Path, rows: list, *, block: str):
    """A config (no import run) whose YAML carries an extra ``block``."""
    features = write_features(tmp_path, rows)
    path = write_config(tmp_path, features)
    text = path.read_text(encoding="utf-8")
    if not text.endswith("\n"):
        text += "\n"
    path.write_text(text + block, encoding="utf-8")
    return load_config(path)


class FakeClock:
    """A clock that advances by a fixed tick on every read."""

    def __init__(self, tick: float = 10.0) -> None:
        self.tick = tick
        self.value = 0.0

    def __call__(self) -> float:
        self.value += self.tick
        return self.value


class NoSleep:
    """Records every throttling sleep instead of waiting."""

    def __init__(self) -> None:
        self.waits: list = []

    def __call__(self, seconds: float) -> None:
        self.waits.append(seconds)


def run_resolve(config, metabolites_dir: Path, fake: FakePubChem, *, run_id: str = "r1",
                force: bool = False, clock: FakeClock | None = None):
    """Run the structures stage against ``fake`` with frozen time and no waits."""
    sleep = NoSleep()
    summary = run_structures_resolve(
        config,
        metabolites_dir=metabolites_dir,
        run_id=run_id,
        force=force,
        fetcher=fake.fetcher,
        now=lambda: FIXED_NOW,
        clock=clock or FakeClock(),
        sleep=sleep,
    )
    return summary, sleep
