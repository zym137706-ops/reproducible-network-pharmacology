# Third-party notices

`reproducible-network-pharmacology` (RNP) is licensed under the MIT License. The MIT License
covers RNP's own code; third-party software remains under its respective license.

RNP does not vendor or bundle third-party code in the repository, wheel or sdist. Optional Python
dependencies are declared in `pyproject.toml`, pinned in `uv.lock`, and installed independently by
the user from upstream package indexes. The summary below records the confirmed Q11 dependency set
for the unreleased M3.3.1 slice. It does not replace the license texts and notices shipped by each
upstream project.

## Confirmed optional dependencies (Q11)

| Extra and requirement | Component | Upstream license | Source and notice boundary |
|---|---|---|---|
| `chem`: `rdkit>=2026.3.1,<2027`; `dock` reuses this range | RDKit | BSD-3-Clause | <https://github.com/rdkit/rdkit> and <https://pypi.org/project/rdkit/>. Not bundled. |
| `dock` (`Python >=3.12`): `meeko==0.9.0` | Meeko 0.9.0 | LGPL-2.1 in the upstream `License` field and `LICENSE`; the upstream classifier declares LGPLv2+ | <https://github.com/forlilab/meeko> and <https://pypi.org/project/meeko/>. Not bundled. The `meeko/_prody` directory is derived from ProDy v2.6.1 and carries its own MIT `LICENSE` and provenance `README.md`; see below. |
| `dock` (`Python >=3.12`): `scipy==1.18.1` | SciPy | BSD-3-Clause | <https://github.com/scipy/scipy> and <https://pypi.org/project/scipy/>. Not bundled. |
| `dock` (`Python >=3.12`): `gemmi==0.7.5` | Gemmi | MPL-2.0 | <https://github.com/project-gemmi/gemmi> and <https://pypi.org/project/gemmi/>. Not bundled. |
| `dock` (`Python >=3.12`): `tqdm==4.70.2` | tqdm | MPL-2.0 AND MIT | <https://github.com/tqdm/tqdm> and <https://pypi.org/project/tqdm/>. Not bundled. |

### Meeko and ProDy

Meeko 0.9.0 keeps its upstream license declarations unchanged: the package metadata `License`
field and top-level `LICENSE` state LGPL-2.1, while the Trove classifier says GNU Lesser General
Public License v2 or later (LGPLv2+). Both statements are recorded here without resolving the
difference.

The Meeko 0.9.0 wheel also contains `meeko/_prody`, a trimmed copy of PDB/mmCIF parsing code
derived from ProDy v2.6.1 (commit `f83690d5e1b93bce04c04c6561cb55fe1ba26a6c`). Upstream states
that this directory is distributed under ProDy's MIT License. Its `meeko/_prody/LICENSE` carries
the ProDy copyright and MIT permission notice, and `README.md` documents the provenance and local
changes. When redistributing Meeko, retain these upstream notices and comply with the applicable
LGPL-2.1 obligations for Meeko and the MIT notice for the ProDy-derived files.

### Other upstream notice boundaries

- SciPy's PyPI license metadata notes that binary wheels can bundle other components such as
  OpenBLAS/LAPACK and toolchain runtime libraries under their own licenses. RNP does not distribute
  SciPy wheels; any redistribution must follow the notices shipped in the relevant wheel.
- Gemmi is under MPL-2.0. RNP declares and installs the upstream package but does not copy or modify
  Gemmi source files.
- tqdm is recorded by upstream metadata as MPL-2.0 AND MIT. Its upstream `LICENCE` file contains
  the MIT text and an MPL-2.0 exception notice; keep the full upstream notice when redistributing.

## Stage and distribution boundary

- Q11-A to Q11-E were confirmed on 2026-12-27 for the unreleased M3.3.1 dependency and licensing
  slice. The `dock` extra carries a `Python >=3.12` marker; the formal target is Linux/WSL2 x86_64
  CPython 3.12, and Windows is exploratory only.
- RNP currently has no `rnp dock *` command and performs no docking execution or real-system
  preparation. This notice records dependency and licensing decisions only; acceptance results are
  not recorded here.
- `vina` is not part of the `dock` extra and is not pinned or introduced in this stage. M4 should
  prefer Vina Python bindings in principle, with its dependency and acceptance recorded separately.
- Anyone redistributing a bundled environment, container or installation containing third-party
  packages must satisfy the applicable upstream licenses independently. RNP's MIT License does not
  relicense those packages.

See [docs/software-licenses.md](docs/software-licenses.md) for the detailed dependency record.
