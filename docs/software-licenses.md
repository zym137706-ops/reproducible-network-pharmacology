# Software licenses

Updated 2026-12-27. This page records optional Python software dependencies and the Q11 decision
(confirmed 2026-12-27) for the unreleased M3.3.1 dependency and licensing slice. It covers software
only. Data source terms are recorded in `docs/data-licenses.md`, and third-party notices are
summarized in [THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md).

## Project license and distribution boundary

- RNP code remains under the MIT License (`LICENSE`).
- Third-party packages are not vendored into the repository, wheel or sdist. They are declared in
  `pyproject.toml`, pinned in `uv.lock`, and installed separately from upstream package indexes.
- The optional `dock` extra is gated by a `Python >=3.12` marker. Default installation, default CI
  and the core package's existing Python support range are unchanged.
- The formal target for `dock` is Linux/WSL2 x86_64 CPython 3.12. Windows is exploratory only and
  does not extend the formal support promise.
- The Q11 dependency stack uses Meeko 0.9.0, RDKit over the existing `chem` range, SciPy 1.18.1,
  Gemmi 0.7.5 and tqdm 4.70.2. The exact RDKit version comes from the locked environment.

## Dependency record

License fields, classifiers and license files were checked on 2026-12-27 against the upstream
package metadata and, for Meeko 0.9.0, its PyPI wheel and sdist.

| Extra and requirement | Component | License declared upstream | Notes | Upstream source |
|---|---|---|---|---|
| `chem`: `rdkit>=2026.3.1,<2027`; `dock` reuses this range | RDKit | BSD-3-Clause | Existing optional structure toolkit; the `dock` extra uses the same range with the `Python >=3.12` marker. Not bundled. | <https://github.com/rdkit/rdkit> |
| `dock` (`Python >=3.12`): `meeko==0.9.0` | Meeko 0.9.0 | LGPL-2.1 in `License` and `LICENSE`; classifier declares LGPLv2+ | Keeps the upstream declaration difference. Wheel contains `meeko/_prody`, derived from ProDy v2.6.1 under MIT. Not bundled. | <https://github.com/forlilab/meeko> |
| `dock` (`Python >=3.12`): `scipy==1.18.1` | SciPy | BSD-3-Clause | Binary wheels can bundle additional components under their own licenses. Not bundled. | <https://github.com/scipy/scipy> |
| `dock` (`Python >=3.12`): `gemmi==0.7.5` | Gemmi | MPL-2.0 | File-level copyleft. RNP does not copy or modify Gemmi source files. Not bundled. | <https://github.com/project-gemmi/gemmi> |
| `dock` (`Python >=3.12`): `tqdm==4.70.2` | tqdm | MPL-2.0 AND MIT | Upstream metadata and `LICENCE` both retain the MIT and MPL-2.0 notices. Not bundled. | <https://github.com/tqdm/tqdm> |

## Package notes

### RDKit

RDKit is installed through the existing `chem` extra or through the `dock` extra under the same
`rdkit>=2026.3.1,<2027` range. The exact version is fixed by `uv.lock`. Upstream metadata declares
BSD-3-Clause.

### Meeko 0.9.0 and ProDy MIT

Meeko 0.9.0's package metadata `License` field and top-level `LICENSE` state LGPL-2.1, while its
classifier declares GNU Lesser General Public License v2 or later (LGPLv2+). The upstream
declaration difference is preserved rather than normalized to a single license string.

The Meeko 0.9.0 wheel and sdist contain `meeko/_prody`, a trimmed copy of ProDy v2.6.1 (tag
`v2.6.1`, commit `f83690d5e1b93bce04c04c6561cb55fe1ba26a6c`) for PDB and mmCIF parsing. Upstream
states that the code in `meeko/_prody` is distributed under ProDy's MIT License. That directory
includes its own `LICENSE` with the ProDy copyright and MIT notice and a `README.md` documenting
provenance and local changes. Keep both the Meeko LGPL-2.1 notice and the ProDy MIT notice when
redistributing Meeko. RNP does not redistribute Meeko or ProDy code.

### SciPy 1.18.1

SciPy is declared under BSD-3-Clause. Its PyPI license metadata notes that binary distributions can
bundle additional software such as OpenBLAS/LAPACK and GCC runtime libraries under their own
licenses. RNP does not distribute SciPy wheels. Any redistribution of an environment containing
SciPy should follow the notices supplied with the specific upstream distribution.

### Gemmi 0.7.5

Gemmi is declared under MPL-2.0. RNP only declares and installs the upstream package and does not
modify or redistribute Gemmi source files.

### tqdm 4.70.2

Upstream metadata declares `MPL-2.0 AND MIT`. The wheel's `LICENCE` file contains the MIT text and
an MPL-2.0 exception notice. Keep the upstream notice intact when redistributing tqdm.

## Not included in this stage

Vina is not added to the `dock` extra, is not pinned, and is not a dependency of this slice. M4
should prefer the Vina Python binding in principle, with a separate dependency, license and
acceptance record. No Vina execution capability is added here.

## M3.3.1 stage boundary

Q11-A to Q11-E were confirmed for the unreleased M3.3.1 dependency, licensing and schema-hardening
slice. The stage also hardens protocol and mapping contracts. Synthetic compatibility
checks are recorded in the project plan. M3.6 adds the synthetic-only
`rnp dock prepare` command without changing dependencies or licenses. Docking execution
and real-system preparation remain outside this scope. Q1-Q10 and any other G11 items remain open. Third-party packages stay under
their own upstream terms and are not covered by RNP's MIT License.
