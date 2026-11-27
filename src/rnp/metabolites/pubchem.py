"""PubChem PUG REST lookups for ``rnp structures resolve`` (ADR-0006).

This module knows what a PubChem PUG REST request looks like and how to read
its answers. It never opens a connection of its own: every request goes
through the ``fetcher`` of :mod:`rnp.acquire.transport` (``urllib_fetcher``
in production, a fake in the unit tests), so the lookup logic is tested
offline. Requests are serial and spaced by at least ``MIN_INTERVAL_SECONDS``
(five per second), and every response body, a "not found" fault included, is
frozen under the cache directory before it is interpreted: the audit points at
the exact bytes a decision was based on.

Only property names that PUG REST still serves are requested. The older
``CanonicalSMILES`` and ``IsomericSMILES`` names are dropped silently by the
service (docs/pubchem-structure-review-2026-10-27.md), so asking for them
would yield empty cells instead of an error.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import time
from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import quote

from .. import __version__
from ..acquire.transport import (
    DEFAULT_TIMEOUT,
    FetchRequest,
    NetworkError,
    check_url,
    urllib_fetcher,
)
from ..errors import RnpError
from ..provenance import utc_now_iso

SERVICE = "PubChem PUG REST"
ROOT_URL = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
USER_AGENT = (
    f"rnp-resolve/{__version__} "
    "(+https://github.com/zym137706-ops/reproducible-network-pharmacology)"
)
MIN_INTERVAL_SECONDS = 0.2

#: The property fields every compound record carries, in request order.
PROPERTY_FIELDS = (
    "Title",
    "InChIKey",
    "MolecularFormula",
    "MonoisotopicMass",
    "SMILES",
    "ConnectivitySMILES",
)

_INCHIKEY = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")


def extended_path(path: Path) -> Path:
    """\\\\?\\-prefix an absolute Windows path that risks the MAX_PATH limit."""
    text = str(path)
    if os.name == "nt" and len(text) >= 248 and not text.startswith("\\\\?\\"):
        return Path("\\\\?\\" + text)
    return path


class LookupUnavailable(RnpError):
    """A PubChem request could not be made or did not answer as expected.

    The stage resolves every identity in memory before it writes anything, so
    nothing from the run exists on disk and the command exits 1.
    """

    exit_code = 1


class IntegrityError(RnpError):
    """``--verify`` found that a stage no longer matches its audit."""

    exit_code = 1


@dataclass(frozen=True)
class Retrieval:
    """One request: what was asked, when, and which bytes came back."""

    retrieval_id: str
    kind: str
    url: str
    retrieved_at: str
    http_status: int
    outcome: str
    sha256: str
    size: int
    cache_file: str

    def as_audit(self) -> dict[str, object]:
        return {
            "retrieval_id": self.retrieval_id,
            "kind": self.kind,
            "url": self.url,
            "retrieved_at": self.retrieved_at,
            "http_status": self.http_status,
            "outcome": self.outcome,
            "sha256": self.sha256,
            "size": self.size,
            "cache_file": self.cache_file,
        }


@dataclass(frozen=True)
class CompoundRecord:
    """The one property record PUG REST returns for a CID.

    ``pubchem_monoisotopic_mass`` is kept for the audit only: the mass
    reconciliation always uses the mass RDKit computes from ``smiles``.
    """

    cid: int
    title: str
    inchikey: str
    smiles: str
    connectivity_smiles: str
    formula: str
    pubchem_monoisotopic_mass: str


def property_url(cid: int) -> str:
    """URL of the property record of one CID."""
    return f"{ROOT_URL}/cid/{int(cid)}/property/{','.join(PROPERTY_FIELDS)}/JSON"


def name_cids_url(name: str) -> str:
    """URL that lists the CIDs PubChem associates with a name."""
    return f"{ROOT_URL}/name/{quote(name, safe='')}/cids/JSON"


def inchikey_cids_url(inchikey: str) -> str:
    """URL that lists the CIDs PubChem associates with a full InChIKey."""
    return f"{ROOT_URL}/inchikey/{quote(inchikey, safe='')}/cids/JSON"


def _text(value: object) -> str:
    return "" if value is None else str(value).strip()


def _decode(body: bytes) -> str:
    return body[:300].decode("utf-8", errors="replace") or "empty body"


def _parse_json(body: bytes) -> object:
    try:
        return json.loads(body.decode("utf-8"))
    except (UnicodeDecodeError, ValueError):
        return None


def classify_response(status: int, body: bytes, url: str) -> tuple[str, object]:
    """Map one HTTP answer to ``("ok" | "not_found", payload)``.

    Anything a decision must not rest on raises :class:`LookupUnavailable`:
    an unexpected status, a body that is not JSON, or a JSON fault delivered
    with HTTP 200.
    """
    payload = _parse_json(body)
    fault = payload.get("Fault") if isinstance(payload, dict) else None
    if status == 404 and isinstance(fault, dict) and fault.get("Code") == "PUGREST.NotFound":
        return "not_found", payload
    if status != 200:
        raise LookupUnavailable(
            f"PubChem answered HTTP {status}: {url}", details=[_decode(body)]
        )
    if not isinstance(payload, dict):
        raise LookupUnavailable(
            f"PubChem answered HTTP 200 with something other than a JSON object: {url}",
            details=[_decode(body)],
        )
    if "Fault" in payload:
        code = fault.get("Code") if isinstance(fault, dict) else None
        message = fault.get("Message") if isinstance(fault, dict) else None
        raise LookupUnavailable(
            f"PubChem reported a fault for {url}", details=[f"{code}: {message}"]
        )
    return "ok", payload


def parse_property(payload: object, cid: int) -> CompoundRecord:
    """Read exactly one property record that echoes ``cid``."""
    table = payload.get("PropertyTable") if isinstance(payload, dict) else None
    properties = table.get("Properties") if isinstance(table, dict) else None
    if not isinstance(properties, list) or len(properties) != 1:
        raise LookupUnavailable(
            f"PubChem returned {len(properties) if isinstance(properties, list) else 0}"
            f" property records for CID {cid}, expected exactly one"
        )
    entry = properties[0]
    if not isinstance(entry, dict) or entry.get("CID") != cid:
        raise LookupUnavailable(f"PubChem did not echo CID {cid} in its property record")
    record = CompoundRecord(
        cid=cid,
        title=_text(entry.get("Title")),
        inchikey=_text(entry.get("InChIKey")),
        smiles=_text(entry.get("SMILES")),
        connectivity_smiles=_text(entry.get("ConnectivitySMILES")),
        formula=_text(entry.get("MolecularFormula")),
        pubchem_monoisotopic_mass=_text(entry.get("MonoisotopicMass")),
    )
    if not _INCHIKEY.match(record.inchikey) or not record.smiles or not record.formula:
        raise LookupUnavailable(
            f"the PubChem property record of CID {cid} lacks InChIKey, SMILES or MolecularFormula"
        )
    return record


def parse_cids(payload: object, url: str) -> list[int]:
    """Read the ascending, de-duplicated CID list of a ``cids`` answer."""
    listing = payload.get("IdentifierList") if isinstance(payload, dict) else None
    cids = listing.get("CID") if isinstance(listing, dict) else None
    if not isinstance(cids, list) or not all(
        isinstance(cid, int) and not isinstance(cid, bool) and cid > 0 for cid in cids
    ):
        raise LookupUnavailable(f"PubChem returned no CID list for {url}")
    return sorted(set(cids))


class PubChemClient:
    """Serial, rate-limited PUG REST access through an injected fetcher.

    Every response body is frozen at ``<cache_dir>/<kind>/<sha256(url)>/
    <sha256(body)>.json`` before it is read. The cache is write-only here: a
    rerun asks PubChem again, so the audit of each run names the bytes that
    run saw. ``retrievals`` lists every request in the order it was made.
    """

    def __init__(
        self,
        *,
        cache_dir: Path,
        fetcher=urllib_fetcher,
        user_agent: str = USER_AGENT,
        timeout: float = DEFAULT_TIMEOUT,
        min_interval: float = MIN_INTERVAL_SECONDS,
        now: Callable[[], str] = utc_now_iso,
        clock: Callable[[], float] = time.monotonic,
        sleep: Callable[[float], None] = time.sleep,
    ) -> None:
        self.cache_dir = Path(cache_dir)
        self.user_agent = user_agent
        self.timeout = timeout
        self.min_interval = min_interval
        self.retrievals: list[Retrieval] = []
        self._fetcher = fetcher
        self._now = now
        self._clock = clock
        self._sleep = sleep
        self._last_request_at: float | None = None

    def cid_properties(self, cid: int) -> tuple[CompoundRecord, str]:
        """Fetch the property record of one CID; a missing CID is an error."""
        outcome, payload, retrieval = self._get("cid_property", property_url(cid))
        if outcome != "ok":
            raise LookupUnavailable(
                f"PubChem has no compound with CID {cid}",
                details=[f"HTTP {retrieval.http_status}: {retrieval.url}"],
            )
        return parse_property(payload, cid), retrieval.retrieval_id

    def name_cids(self, name: str) -> tuple[list[int], str]:
        """List the CIDs PubChem associates with a name (empty when unknown)."""
        return self._cids("name_cids", name_cids_url(name))

    def inchikey_cids(self, inchikey: str) -> tuple[list[int], str]:
        """List the CIDs PubChem associates with a full InChIKey."""
        return self._cids("inchikey_cids", inchikey_cids_url(inchikey))

    def _cids(self, kind: str, url: str) -> tuple[list[int], str]:
        outcome, payload, retrieval = self._get(kind, url)
        if outcome != "ok":
            return [], retrieval.retrieval_id
        return parse_cids(payload, url), retrieval.retrieval_id

    def _get(self, kind: str, url: str) -> tuple[str, object, Retrieval]:
        check_url(url)
        self._throttle()
        request = FetchRequest(
            method="GET",
            url=url,
            headers={"User-Agent": self.user_agent, "Accept": "application/json"},
            body=None,
            timeout=self.timeout,
        )
        try:
            response = self._fetcher(request)
        except (NetworkError, OSError) as error:
            raise LookupUnavailable(
                f"PubChem request failed: {url}",
                details=[f"{type(error).__name__}: {error}"],
            ) from error
        outcome, payload = classify_response(response.status, response.body, url)
        retrieval = Retrieval(
            retrieval_id=f"R{len(self.retrievals) + 1:04d}",
            kind=kind,
            url=url,
            retrieved_at=self._now(),
            http_status=response.status,
            outcome=outcome,
            sha256=hashlib.sha256(response.body).hexdigest(),
            size=len(response.body),
            cache_file=self._freeze(kind, url, response.body),
        )
        self.retrievals.append(retrieval)
        return outcome, payload, retrieval

    def _throttle(self) -> None:
        if self._last_request_at is not None:
            wait = self._last_request_at + self.min_interval - self._clock()
            if wait > 0:
                self._sleep(wait)
        self._last_request_at = self._clock()

    def _freeze(self, kind: str, url: str, body: bytes) -> str:
        """Write the body once, content-addressed; return its relative path."""
        url_key = hashlib.sha256(url.encode("utf-8")).hexdigest()
        body_key = hashlib.sha256(body).hexdigest()
        relative = Path(kind) / url_key / f"{body_key}.json"
        target = self.cache_dir / relative
        if not extended_path(target).exists():
            extended_path(target.parent).mkdir(parents=True, exist_ok=True)
            temporary = target.with_name(f"{target.name}.{os.getpid()}.part")
            extended_path(temporary).write_bytes(body)
            os.replace(extended_path(temporary), extended_path(target))
        return relative.as_posix()


