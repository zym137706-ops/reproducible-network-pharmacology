# ADR 0006 — PubChem structure resolution boundary

- Status: accepted; the host whitelist change is implemented; the `rnp structures resolve` library
  and command are pending (later slices)
- Date: 2026-11-20
- Relates to: [ADR-0005](0005-structure-acquisition-boundary.md) (decision 2, endpoint list),
  [upstream design](../upstream.md) §9 (entry B), [data licenses](../data-licenses.md)

## Context

The metabolomics entry (upstream design §9) imports untargeted LC-MS feature tables into
audited identities and occurrences. A later stage, `rnp structures resolve`, must turn the
explicit identifiers carried by that import (PubChem CID, InChIKey, and — least trustworthy —
the metabolite name) into candidate chemical structures with a recorded mass-reconciliation
verdict. PubChem is the designated public source for those candidate structures
([data licenses](../data-licenses.md): PubChem/NCBI terms, attribution required).

ADR-0005 fixes the set of hosts any Python code in this repository may contact and states that
adding a host requires amending that ADR. PubChem's PUG-REST API is served from
`pubchem.ncbi.nlm.nih.gov`, which is not in that list, so the resolver cannot be built without
this amendment. The metabolites import stage itself (`rnp metabolites import`) is purely local:
it never contacts PubChem, and no schema or library written for it does.

## Decision

1. **`pubchem.ncbi.nlm.nih.gov` becomes the fourth allowed host.** The `ALLOWED_HOSTS` tuple in
   `src/rnp/acquire/transport.py` gains it as the endpoint used by structure resolution. The
   transport rules are unchanged: HTTPS only, no ports, no userinfo, no redirects followed, every
   response (including error statuses) returned to the caller as data. The error text keeps citing
   "ADR-0005" because ADR-0006 only extends the ADR-0005 endpoint policy, it does not replace it.
2. **One networking module, unchanged.** The resolver reuses `rnp.acquire.transport` (fetcher
   injectable, so resolver tests run offline with a fake transport). No module other than
   `rnp.acquire` may import a networking library; the guard test keeps enforcing this and its
   host-list assertions are updated in the same change as this ADR.
3. **Explicit identifiers only, never silent name guesses.** Resolution candidates are looked up
   by CID or InChIKey when supplied; a name-only lookup at MSI level 4 is recorded as
   `msi4_not_attempted` and never produces a structure. A name lookup is the last-priority
   fallback for lower MSI levels, its candidates are all reported (an ambiguous set is
   `ambiguous_structure`, not a silent first hit), and every lookup that produced a candidate is
   traceable in the resolution audit. The structure registry itself is still written only by
   `rnp ingest compounds`; `rnp structures resolve` proposes draft rows and never edits the
   registry.
4. **Responses are frozen and hashed; the cache stays local.** Every PubChem response body is
   stored under `resolve.cache_dir` (default `data/cache/pubchem/`) together with its SHA-256 and
   retrieval time in the resolution audit. The cache is reproducible input, not research output:
   it is git-ignored and re-derivable. Offline verification re-checks the frozen bytes without
   contacting the network.
5. **Attribution is recorded where the data lands.** `docs/data-licenses.md` keeps the PubChem/NCBI
   row; fixtures derived from PubChem records (the public metabolomics examples) record their
   source records in `docs/metabolite-fixture-provenance.md`.
6. **Failure stays explicit.** A non-2xx response, an unknown CID, an InChIKey with no PubChem
   hit, or a mass reconciliation outside the configured tolerance is reported per occurrence and
   drives the exit-code contract of the resolve command (0 complete / 2 nothing written /
   3 partial or quarantined / 1 internal), the same contract as every other stage.

## Alternatives considered

1. **Reuse the RCSB/UniProt endpoints.** Rejected: they do not serve small-molecule structure
   data; the resolver would query the wrong data domain.
2. **Scrape the PubChem web UI.** Rejected: form replay and scraping are non-goals
   ([architecture.md](../architecture.md) §2); PUG-REST is the documented public API.
3. **A PubChem client library as a new dependency.** Rejected for now: the transport needs are the
   same GET-and-freeze pattern ADR-0005 already implemented, and a new dependency would carry its
   own networking module into the guard surface.

## Consequences

- The core has four allowed hosts; CI and the offline unit tests stay network-free because the
  resolver receives its transport and its cached or faked responses from the caller.
- A change at PubChem shows up as drift when the frozen response is re-verified offline, as with
  the RCSB and UniProt records.
- The resolver command, its schemas (reserved in the metabolites schemas) and the STP bridging
  fixtures are separate later slices; this ADR changes only the endpoint policy and its guard.
