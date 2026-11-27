# Metabolomics fixture provenance

The entry B fixtures in `examples/metabolomics/fixtures/` are **synthetic feature
tables built around real public compound identifiers**. No research data is
involved, and the tables carry no wall-clock time.

## Where each value comes from

- `metabolites_identity.tsv` freezes, per compound, the PubChem CID, InChIKey,
  canonical SMILES, molecular formula and monoisotopic mass as returned by the
  PubChem PUG REST property endpoint (`/rest/pug/compound/cid/<CID>/property/`)
  in a single fetch on **2026-11-27**. Each of the twelve compounds resolved to
  exactly one first-hit CID on that fetch; the table records the fetch date in the
  `fetched` column. The compounds are common dietary/organic acids and flavonoids
  (gallic, caffeic, ferulic, p-coumaric, vanillic, chlorogenic acid, quercetin,
  kaempferol, catechin, lactic, acetic, succinic acid) chosen so the fixture covers
  every branch of the entry B stages: multi-adduct identities, identities across
  sample groups, explicit CID and InChIKey rows, MSI level 4 with and without an
  explicit identifier, and rows that sit inside or outside the mass tolerance.
- `features_public.tsv` is **derived, not observed**: every row is built by
  converting the frozen neutral mass with the shipped `rules/adducts.yaml` (the same
  code `rnp metabolites import` uses), then applying a fixed ppm offset per row
  (+2 ppm by default; f005 at +30 ppm and f012 at -30 ppm on purpose so the resolve
  stage has mass mismatches to report). Retention times and intensities are
  synthetic constants; `source_record_id` values are `demo-NNN`; `evidence_refs` is
  empty. Nothing in the file pretends to come from a real instrument run.
- `negative/` contains nine deliberately broken tables, each with the expected
  exit code in `expected_exit.txt`; `tests/unit/test_metabolomics_fixtures.py`
  asserts both the happy path and every negative exit code.

## Reproducing the fixtures

```bash
uv run python scripts/build_metabolomics_fixtures.py
```

The script needs no network: it reads only the frozen constants inside itself and
rewrites the same bytes. The PubChem responses used for the one-time fetch are not
committed (`data/cache/` stays ignored).

## Licensing

PubChem molecular identifiers carry no restrictions from NCBI (see
`docs/data-licenses.md`); the fixtures commit identifiers only — no spectra, no
vendor annotations, and no claim of measurement. Cite PubChem when reusing the
identity table.
