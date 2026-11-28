# Synthetic network-figures fixture

This fixture is **adapter-only**. It checks that frozen `rnp network` tables can be
normalized into an `rcy3-network-drafts` manifest without Cytoscape or R.

It is not a scientific example and the reference `.cys` is a placeholder, not a
Cytoscape session. Use a real reference session for rendering.

## Layout

```text
network/all/          CTD fixture: 5 nodes, 4 edges, 2 compounds, 1 disease
ppi/                  optional audited PPI fixture: 3 nodes, 2 edges
reference/            PLACEHOLDER.cys (not renderable)
expected/manifest.tsv illustrative manifest with relative paths
```

## Try the adapter

From the repository root:

```bash
uv run python scripts/prepare_rcy3_manifest.py \
  --network-dir examples/network-figures/network \
  --ppi-nodes examples/network-figures/ppi/nodes.tsv \
  --ppi-edges examples/network-figures/ppi/edges.tsv \
  --reference-cys examples/network-figures/reference/PLACEHOLDER.cys \
  --out /tmp/rnp-network-figures
```

The output contains `manifest.tsv`, `manifest_audit.json`, and normalized tables.
The manifest includes an explicit `type_map` and `cyrest_host`/`cyrest_port`; change
them with the adapter flags rather than editing the renderer. The default CyREST
address is local and is not needed for these adapter-only checks.

## What is intentionally synthetic

- compound names are public exemplars, not a study result;
- the disease label is literally `Fixture disease`;
- `PLACEHOLDER.cys` only satisfies the path contract; the real renderer needs a
  genuine Cytoscape session;
- the PPI edges are illustrative `functional` associations, not physical PPI.

See `docs/network-figures.md` for the contract and acceptance criteria.
