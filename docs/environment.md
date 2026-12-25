# Verified environment

Updated 2026-11-02 for the published v0.1.0 release. **Linux CI is the verified case
environment. Windows is not verified** because of a native R exit (`0xC0000005`) that is still open;
the non-zero exit guard stays in place.

Updated 2026-11-17: the install and CI sections below also cover the optional `chem` extra (RDKit) and the CI
steps added since v0.1.0. The evidence table is the v0.1.0 evidence; it has not been re-run for v0.2.0.

Updated 2026-12-25: the Bash restore path requires R 4.5.2. `scripts/restore_r.sh`
handles the R/renv bootstrap, target path, and delegation to `scripts/restore_r.R`.
The standalone R file restores, repairs, and verifies `renv.build.lock` before restoring
the unchanged 121-package `renv.lock`, then repairs and jointly verifies all 123 packages
in the target main library. `VennDiagram` 1.8.2 is pinned separately by `renv.venn.lock`
and installed into that same library by `scripts/restore_venn.R`. The evidence table below
remains historical.

## Authoritative status

| Environment | Result | Status |
|---|---|---|
| Linux GitHub Actions (current `main` run; see README badge) | `renv::restore` from `renv.lock`; Python 3.10/3.11/3.12 tests and full synthetic enrich→report quickstart passed; current run linked in the release record | **verified for machinery** |
| Local Linux Docker (2026-10-28) | final candidate commit `49c86ee`; source hash `fc6784e6…`; image tag `bioconductor/bioconductor_docker:RELEASE_3_22`, index/`.Id` `sha256:e341…`, platform `linux/amd64`, manifest `sha256:67ab…`, config `sha256:7da6…`; both RA thresholds + independent checker complete; expected counts unchanged | **verified for the final case candidate** |
| Linux GitHub Actions (historical, run 39415883483) | `renv::restore`; 4/4 jobs success; synthetic quickstart | historical **verified for machinery** |
| Local Linux Docker (2026-10-22) | clean-clone `2dc3947`; `case-source-hash-v2` combined `67e57b00…`; both RA thresholds + checker complete | historical |
| Windows local working tree | 138 passed once (4 min 25 s) | one non-reproducible pass; not a stable Windows result |
| Windows host / isolated library (Codex, commit `0cf3584`) | 119 passed, 11 failed; R subprocess exit `3221225477` (`0xC0000005`) even when status/results looked normal | **unverified / blocked** |

The RA case was computed locally in Linux Docker. STP/CTD permission is confirmed for the requested
public non-profit scope, and the complete case package is published as the v0.1.0 release asset; local
computation is not a public release. See `examples/demo/CASE-FREEZE.yaml` and
`docs/public-candidate-reproduction-2026-10-28.md`.

## Install R 4.5.2, restore the locks, select the library

Python:

```bash
uv sync --locked --extra dev
# or, with RDKit for the structure mode (rdkit>=2026.3.1,<2027, locked in uv.lock):
uv sync --locked --extra dev --extra chem
```

RDKit is an optional extra: `import rnp` never imports it, and `rnp ingest compounds` on a table with a `smiles`
column (and `scripts/case_run.py --log`) stops with an error that names the extra when it is missing. Name-only
mode and the v0.1 commands need no RDKit. The Linux CI jobs install the extra and the test job sets
`RNP_REQUIRE_CHEM=1`, so the RDKit tests cannot be skipped there.

R (Linux/macOS, Bash):

```bash
# system build dependencies for igraph/curl/xml/graphics packages
sudo apt-get install -y libglpk-dev libcurl4-openssl-dev libxml2-dev libssl-dev \
  libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
  libpng-dev libtiff5-dev libjpeg-dev libzstd-dev libbz2-dev liblzma-dev

# exact R 4.5.2 is required; optional argument selects an isolated library
scripts/restore_r.sh
# or: scripts/restore_r.sh /abs/path/rlib
```

The Bash restore entry point (`scripts/restore_r.sh`) requires exactly R 4.5.2,
bootstraps `renv` when needed, resolves an optional explicit library path, and invokes
`scripts/restore_r.R`. It then requires the R process to report an absolute `R_LIBRARY`
path before printing the library selection. Restore logic lives in the standalone R file
because a Linux empty-library run showed that passing a long inline `Rscript -e` program
could be truncated by platform argv limits.

`scripts/restore_r.R` runs in three stages against the target main library:

1. Restore `renv.build.lock` to pin only the `LinkingTo` dependencies `BH` 1.87.0-1 and
   `cpp11` 0.5.5, then repair and verify both packages before any core package compiles.
   This prevents `BiocParallel` 1.44.0 from compiling its Boost 1.87 compatibility patch
   against newer, incompatible `BH` headers.
2. Restore the unchanged 121-package `renv.lock` into the same library.
3. Check all 123 packages declared across `renv.build.lock` and `renv.lock`, repair any
   missing or mismatched package at its exact locked version, and jointly verify all 123.

Verification checks the installed `DESCRIPTION` package name and exact version for each
package, then requires `find.package(name, lib.loc = target)` to resolve to the target
main library. A same-name package in another `.libPaths()` entry cannot satisfy the check.
Missing or wrong-version packages in the target main library are repaired with the exact
locked version and re-verified. If verification still fails, the restore fails without
selecting a library.

Windows PowerShell (separate entry point):

```powershell
.\scripts\restore_r.ps1
# or: .\scripts\restore_r.ps1 -Library C:\path\to\rlib
```

The exact-version, build-lock and 123-package main-library repair and verification
contract above applies to the Bash restore path (`scripts/restore_r.sh` plus
`scripts/restore_r.R`). `scripts/restore_r.ps1` is a separate Windows entry point that
still restores `renv.lock` only.

Library selection rules:

1. Use an explicit isolated library path or the project `renv/library` resolved by the
   restore script. `scripts/restore_r.sh` prints the actual absolute library path, and
   only that target main library is accepted for the 123-package verification.
2. For Python subprocesses, export the **same** absolute library printed by the restore
   script so `Rscript` sees it: `export R_LIBS=/abs/path/rlib` (Bash) or
   `$env:R_LIBS = "C:\path\to\rlib"` (Windows).
3. Never point `R_LIBS` at the host user library and call it a clean environment.
4. Verify before running:

```bash
Rscript -e '.libPaths(); packageVersion("clusterProfiler"); packageVersion("DOSE"); packageVersion("org.Hs.eg.db")'
```

The lock (`renv.lock`) records R 4.5.2 and 121 packages, including clusterProfiler 4.18.4,
DOSE 4.4.0, org.Hs.eg.db 3.22.0, GO.db 3.22.0, AnnotationDbi 1.72.0 and jsonlite 2.0.0. It was
generated **after** the clean-library tests, not from an unverified/failed library.

### Optional Venn plots

`VennDiagram` 1.8.2 is pinned separately by `renv.venn.lock` and is not part of the
121-package core lock. Restore the main library first, export the absolute path printed by
`scripts/restore_r.sh` as `R_LIBS`, then install the supplement into that same main library:

```bash
bash scripts/restore_r.sh /abs/path/rlib
export R_LIBS=/abs/path/rlib
Rscript scripts/restore_venn.R "$R_LIBS"
```

`scripts/restore_venn.R` likewise requires exactly R 4.5.2 and checks the R version
declared by both `renv.venn.lock` and `renv.lock`. It first checks that the core logging
dependencies `formatR`, `lambda.r`, `futile.options` and `futile.logger` are installed at
their exact core-lock versions in the target main library. It then installs
`VennDiagram` 1.8.2 into that same library, leaving unrelated packages in place, and
verifies the installed version plus both the `find.package` and loaded-namespace paths.
Other `.libPaths()` entries cannot satisfy these checks. Install the supplement before
running the full suite with R available; the enrichment engine alone does not need it.

### Observed empty-library restore failure on Linux

The first restore attempt into an empty Linux library failed. Two distinct causes were
identified:

- `BiocParallel` 1.44.0 contains a Boost 1.87 compatibility patch that does not compile
  against the newer system `BH` 1.93 headers. This is why `renv.build.lock` pins
  `BH` 1.87.0-1 before the core lock is restored.
- When `stringi` was built from source, compilation found ICU 79.1 headers while runtime
  loaded ICU 78, leaving `_ZTIN6icu_798ByteSinkE` unresolved. Source builds require ICU
  development headers and runtime libraries from the same ICU build.

These notes preserve the observed failure and the prerequisites derived from it.

### Windows restore notes

When `stringi` is built from source on Windows, ICU development headers and ICU libraries
must come from a matching ICU build. A second local restore into a fresh Windows library
also failed while source-building `curl` (its bundled download hit a GitHub SSL error
under the local proxy). That is a Windows network/build limitation. Historical Linux CI
runs remain clean-restore evidence for the earlier core-lock path, not for the new
build-lock and empty-library contract.

## Windows native exit: observed, not suppressed

Codex reproduced the real process status on commit `0cf3584` with
`RNP_RSCRIPT=<R_HOME>\bin\Rscript.exe` and `R_LIBS=<rlib>`:

- R subprocess exit `3221225477` (`0xC0000005`) while `enrichment_meta.json` said `status=ok` and
  result files were written;
- also reproduced with `--vanilla`, `LC_ALL=C`, `LANG=C`, and nonexistent `R_LIBS_USER`/`R_LIBS_SITE`;
- all 121 locked package versions matched the library;
- 11 R-dependent tests failed, all because the process did not exit cleanly.

The earlier red `'select()' returned 1:1 mapping...` output is stderr display, not the cause. The
wrapper now treats every non-zero status as authoritative: `2` remains input/background error, other
statuses become an external-tool/partial failure (exit 3), and exit 0 without meta is rejected.
`tests/unit/test_enrich_wrapper.py` covers rc=1/137 with a normal-looking meta.

Windows root cause is **not fixed** in this round. Do not use Windows to claim a verified case; do
not relax the exit-code check. Use Linux CI for case computation.

## Reproduction commands

```powershell
cd <repo>
uv sync --locked --extra dev
.\scripts\restore_r.ps1 -Library <rlib>
$env:R_LIBS = "<rlib>"
$env:RNP_RSCRIPT = "<R_HOME>\bin\Rscript.exe"
uv run ruff check .
uv run pytest -q
```

On Linux CI the same steps are used with `scripts/restore_r.sh` and `R_LIBS` exported to the
restored library. The Windows run above is expected to remain blocked by the native exit until the
root cause is fixed; keep the failures visible.

## GitHub Actions

- `lint-test`: Ubuntu, Python 3.10/3.11/3.12, `uv sync --locked --extra dev --extra chem`, `RNP_REQUIRE_CHEM=1`.
- `r-contract`: Ubuntu, R 4.5.2 pinned by `setup-r`; **calls
  `bash scripts/restore_r.sh "$RUNNER_TEMP/rlib"`**, which delegates to
  `scripts/restore_r.R` to restore, repair, and jointly verify all 123 build-lock and
  core-lock packages in the target main library. CI exports
  the exact absolute path it prints as `R_LIBS`, runs
  `Rscript scripts/restore_venn.R "$R_LIBS"` to add `VennDiagram` 1.8.2 to that same
  library, checks the exact R version and first `.libPaths()` entry in both direct and
  Python-launched R, then runs the Venn rendering test, live bridge/enrichment/report
  tests, the full quickstart and the portable case entry on synthetic inputs (plain, with
  a submission log, with a submission log and a selection, and refusing a wrong submitted
  structure). The CI path uses the same restore scripts documented for users.

CI records the observed R versions in `enrichment_meta.json` on every run; `renv.lock` is the
declared version set.
