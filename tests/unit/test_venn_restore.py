"""Lock contracts and offline failure cases for the optional Venn restore."""

import json
import os
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[2]
MAIN_LOCK = ROOT / "renv.lock"
VENN_LOCK = ROOT / "renv.venn.lock"
BUILD_LOCK = ROOT / "renv.build.lock"
RESTORE_SH = ROOT / "scripts" / "restore_r.sh"
RESTORE_R = ROOT / "scripts" / "restore_r.R"
RESTORE_SCRIPT = ROOT / "scripts" / "restore_venn.R"
WORKFLOW = ROOT / ".github" / "workflows" / "ci.yml"
EXPECTED_R_VERSION = "4.5.2"
RSCRIPT = os.environ.get("RNP_RSCRIPT") or shutil.which("Rscript")
needs_rscript = pytest.mark.skipif(RSCRIPT is None, reason="Rscript not available")


def _lock_data(path: Path) -> dict:
    data = json.loads(path.read_text(encoding="utf-8"))
    assert isinstance(data, dict) and isinstance(data.get("Packages"), dict)
    return data


def _packages(path: Path) -> dict[str, dict[str, str]]:
    return _lock_data(path)["Packages"]


def _write_fake_package(library: Path, name: str, version: str) -> None:
    package = library / name
    package.mkdir(parents=True)
    (package / "DESCRIPTION").write_text(
        f"Package: {name}\nVersion: {version}\n",
        encoding="ascii",
    )


def _run_r_function(script: Path, body: str, env: dict[str, str] | None = None):
    merged = dict(os.environ)
    merged["RNP_TEST_R_SCRIPT"] = str(script)
    if env:
        merged.update(env)
    return subprocess.run(
        [RSCRIPT, "-e", body],
        cwd=ROOT,
        env=merged,
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )


def _run_library_verifier(
    tmp_path: Path,
    library: Path,
    expected: dict[str, str],
    shadow: Path | None = None,
):
    expected_entries = ", ".join(
        f'"{name}" = list(Package = "{name}", Version = "{version}", '
        'Source = "Repository", Repository = "CRAN")'
        for name, version in expected.items()
    )
    body = (
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        f"expected <- list({expected_entries})\n"
        'shadow <- Sys.getenv("RNP_TEST_SHADOW")\n'
        "if (nzchar(shadow)) .libPaths(c(shadow, .libPaths()))\n"
        'verify_library(Sys.getenv("RNP_TEST_LIBRARY"), expected)\n'
    )
    harness = tmp_path / "run-verifier.R"
    harness.write_text(body, encoding="utf-8")
    env = {
        "RNP_TEST_R_SCRIPT": str(RESTORE_R),
        "RNP_TEST_LIBRARY": str(library),
        "RNP_TEST_SHADOW": str(shadow) if shadow else "",
    }
    return subprocess.run(
        [RSCRIPT, str(harness)],
        cwd=ROOT,
        env={**os.environ, **env},
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )


def test_main_lock_keeps_121_packages_without_venn_diagram() -> None:
    packages = _packages(MAIN_LOCK)
    assert len(packages) == 121 and "VennDiagram" not in packages


@pytest.mark.parametrize("path", [MAIN_LOCK, VENN_LOCK, BUILD_LOCK])
def test_all_locks_require_r_4_5_2(path: Path) -> None:
    assert _lock_data(path)["R"]["Version"] == EXPECTED_R_VERSION


def test_venn_lock_has_only_the_exact_venn_diagram_pin() -> None:
    packages = _packages(VENN_LOCK)
    assert set(packages) == {"VennDiagram"}
    record = packages["VennDiagram"]
    assert record.get("Package") == "VennDiagram"
    assert record.get("Version") == "1.8.2"


def test_build_lock_pins_only_bh_and_cpp11() -> None:
    packages = _packages(BUILD_LOCK)
    assert set(packages) == {"BH", "cpp11"}
    for name, version in (("BH", "1.87.0-1"), ("cpp11", "0.5.5")):
        assert packages[name].get("Package") == name
        assert packages[name].get("Version") == version


def test_main_lock_references_build_packages_through_linking_to() -> None:
    linked = {
        str(requirement).split(maxsplit=1)[0]
        for package in _packages(MAIN_LOCK).values()
        for requirement in package.get("LinkingTo", [])
    }
    assert {"BH", "cpp11"} <= linked


def test_three_locks_have_disjoint_package_sets() -> None:
    main = set(_packages(MAIN_LOCK))
    venn = set(_packages(VENN_LOCK))
    build = set(_packages(BUILD_LOCK))
    assert main.isdisjoint(venn)
    assert main.isdisjoint(build)
    assert venn.isdisjoint(build)


def test_restore_scripts_require_exact_r_and_verify_target_library() -> None:
    shell = RESTORE_SH.read_text(encoding="utf-8")
    restore = RESTORE_R.read_text(encoding="utf-8")
    venn = RESTORE_SCRIPT.read_text(encoding="utf-8")
    assert f'expected <- "{EXPECTED_R_VERSION}"' in shell
    assert f'EXPECTED_R_VERSION <- "{EXPECTED_R_VERSION}"' in restore
    assert "getRversion()" in shell
    assert "getRversion()" in restore
    assert 'do.call(renv::restore, c(args, list(lockfile = "renv.build.lock")))' in restore
    assert 'do.call(renv::restore, c(args, list(lockfile = "renv.lock")))' in restore
    assert 'read_expected(c("renv.build.lock", "renv.lock"), expected_r)' in restore
    assert "issues <- library_issues(resolved, expected)" in restore
    assert "repair_library(resolved, expected, issues)" in restore
    assert "verify_library(resolved, expected)" in restore
    assert "renv::install(" in restore
    assert 'packages = paste0(name, "@", version)' in restore
    assert "rebuild = TRUE" in restore
    assert "dependencies = FALSE" in restore
    assert "prompt = FALSE" in restore
    assert "find.package(name, lib.loc = lib, quiet = TRUE)" in restore
    assert "if (sys.nframe() == 0L) main()" in restore
    assert f'EXPECTED_R_VERSION <- "{EXPECTED_R_VERSION}"' in venn
    assert "require_r_version()" in venn
    assert "verify_installed_package(lib, name, version)" in venn
    assert 'verify_installed_package(lib, "VennDiagram"' in venn


def test_restore_shell_delegates_restore_body_to_r_file() -> None:
    shell = RESTORE_SH.read_text(encoding="utf-8")
    assert '"$RSCRIPT" scripts/restore_r.R' in shell
    assert "RNP_LIBRARY_CHECK_BEGIN" not in shell
    assert "library_issues <- function" not in shell
    assert "verify_library <- function" not in shell
    assert "read_expected <- function" not in shell
    assert "repair_library <- function" not in shell
    assert "renv::restore(" not in shell


def test_build_lock_is_repaired_and_verified_before_main_restore() -> None:
    restore = RESTORE_R.read_text(encoding="utf-8")
    ordered_markers = [
        'build_expected <- read_expected("renv.build.lock", expected_r)',
        'do.call(renv::restore, c(args, list(lockfile = "renv.build.lock")))',
        "build_issues <- library_issues(resolved, build_expected)",
        "repair_library(resolved, build_expected, build_issues)",
        "verify_library(resolved, build_expected)",
        'do.call(renv::restore, c(args, list(lockfile = "renv.lock")))',
        'expected <- read_expected(c("renv.build.lock", "renv.lock"), expected_r)',
        "issues <- library_issues(resolved, expected)",
        "repair_library(resolved, expected, issues)",
        "verify_library(resolved, expected)",
    ]
    positions = [restore.index(marker) for marker in ordered_markers]
    assert positions == sorted(positions)
    assert len(set(positions)) == len(positions)


def test_ci_pins_r_4_5_2_and_uses_shared_restore_validation() -> None:
    workflow = WORKFLOW.read_text(encoding="utf-8")
    assert f'r-version: "{EXPECTED_R_VERSION}"' in workflow
    assert 'bash scripts/restore_r.sh "$RUNNER_TEMP/rlib"' in workflow
    assert 'Rscript scripts/restore_venn.R "$R_LIBS"' in workflow
    assert "getRversion()" in workflow and EXPECTED_R_VERSION in workflow
    assert "normalizePath(.libPaths()[1], mustWork = TRUE)" in workflow


@needs_rscript
def test_restore_verifier_accepts_exact_target_library_pins(tmp_path: Path) -> None:
    library = tmp_path / "target"
    _write_fake_package(library, "BH", "1.87.0-1")
    _write_fake_package(library, "cpp11", "0.5.5")
    completed = _run_library_verifier(
        tmp_path,
        library,
        {"BH": "1.87.0-1", "cpp11": "0.5.5"},
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "verified 2 packages" in completed.stdout


@needs_rscript
def test_restore_verifier_rejects_missing_even_when_other_libpath_has_it(
    tmp_path: Path,
) -> None:
    library = tmp_path / "target"
    shadow = tmp_path / "shadow"
    _write_fake_package(library, "BH", "1.87.0-1")
    _write_fake_package(shadow, "cpp11", "0.5.5")
    completed = _run_library_verifier(
        tmp_path,
        library,
        {"BH": "1.87.0-1", "cpp11": "0.5.5"},
        shadow=shadow,
    )
    message = completed.stdout + completed.stderr
    assert completed.returncode != 0
    assert "cpp11 0.5.5: missing from" in message


@needs_rscript
def test_restore_verifier_rejects_wrong_version_even_when_other_libpath_matches(
    tmp_path: Path,
) -> None:
    library = tmp_path / "target"
    shadow = tmp_path / "shadow"
    _write_fake_package(library, "BH", "1.87.0-1")
    _write_fake_package(library, "cpp11", "0.5.4")
    _write_fake_package(shadow, "cpp11", "0.5.5")
    completed = _run_library_verifier(
        tmp_path,
        library,
        {"BH": "1.87.0-1", "cpp11": "0.5.5"},
        shadow=shadow,
    )
    message = completed.stdout + completed.stderr
    assert completed.returncode != 0
    assert "cpp11 expected 0.5.5; found 0.5.4" in message


@needs_rscript
def test_restore_lock_reader_covers_build_and_main_locks(
    tmp_path: Path,
) -> None:
    check = _run_r_function(
        Path(tmp_path / "check-renv.R"),
        'if (!requireNamespace("renv", quietly = TRUE)) quit(status = 77)',
    )
    if check.returncode == 77:
        pytest.skip("renv is not available in the local R library")

    harness = tmp_path / "read-locks.R"
    harness.write_text(
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        f'build <- read_expected("renv.build.lock", "{EXPECTED_R_VERSION}")\n'
        'stopifnot(length(build) == 2L, setequal(names(build), c("BH", "cpp11")))\n'
        f'expected <- read_expected(c("renv.build.lock", "renv.lock"), "{EXPECTED_R_VERSION}")\n'
        "stopifnot(length(expected) == 123L)\n"
        'stopifnot(identical(expected[["BH"]]$Version, "1.87.0-1"))\n'
        'stopifnot(identical(expected[["BH"]]$Source, "Repository"))\n'
        'stopifnot(identical(expected[["cpp11"]]$Version, "0.5.5"))\n'
        'stopifnot(identical(expected[["BiocGenerics"]]$Source, "Bioconductor"))\n'
        'stopifnot(identical(expected[["BiocGenerics"]]$Repository, '
        '"https://bioc-release.r-universe.dev"))\n'
        'stopifnot(identical(expected[["GO.db"]]$Repository, ""))\n'
        'stopifnot(identical(attr(expected, "bioconductor_version"), "3.22"))\n'
        'stopifnot(identical(attr(expected, "repositories")[["CRAN"]], '
        '"https://cloud.r-project.org"))\n'
        'stopifnot(!"VennDiagram" %in% names(expected))\n'
        'cat("LOCK_COUNT=", length(expected), "\\n", sep = "")\n',
        encoding="utf-8",
    )
    completed = subprocess.run(
        [RSCRIPT, str(harness)],
        cwd=ROOT,
        env={**os.environ, "RNP_TEST_R_SCRIPT": str(RESTORE_R)},
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "LOCK_COUNT=123" in completed.stdout


@needs_rscript
def test_repair_repository_choices_cover_locked_sources(tmp_path: Path) -> None:
    body = r"""source(Sys.getenv("RNP_TEST_R_SCRIPT"))
repositories <- c(CRAN = "https://cloud.r-project.org")
bioc <- repositories_for_package(
  "BiocGenerics",
  list(
    Package = "BiocGenerics",
    Version = "0.56.0",
    Source = "Bioconductor",
    Repository = "https://bioc-release.r-universe.dev"
  ),
  repositories,
  "3.22"
)
stopifnot(identical(
  unname(bioc[["Locked"]]),
  "https://bioc-release.r-universe.dev"
))
stopifnot(identical(
  unname(bioc[["BioCsoft"]]),
  "https://bioconductor.org/packages/3.22/bioc"
))
stopifnot(identical(
  unname(bioc[["BioCann"]]),
  "https://bioconductor.org/packages/3.22/data/annotation"
))
stopifnot(identical(unname(bioc[["CRAN"]]), "https://cloud.r-project.org"))

annotation <- repositories_for_package(
  "GO.db",
  list(
    Package = "GO.db",
    Version = "3.22.0",
    Source = "Bioconductor",
    Repository = ""
  ),
  repositories,
  "3.22"
)
stopifnot(!("Locked" %in% names(annotation)))
stopifnot(identical(
  unname(annotation[["BioCann"]]),
  "https://bioconductor.org/packages/3.22/data/annotation"
))

cran <- repositories_for_package(
  "cpp11",
  list(
    Package = "cpp11",
    Version = "0.5.5",
    Source = "Repository",
    Repository = "CRAN"
  ),
  repositories,
  NULL
)
stopifnot(identical(unname(cran), "https://cloud.r-project.org"))
cat("REPOSITORY_CHOICES_OK\n")
"""
    completed = _run_r_function(RESTORE_R, body)
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "REPOSITORY_CHOICES_OK" in completed.stdout


@needs_rscript
def test_repair_installs_exact_pin_when_shadow_library_has_it(tmp_path: Path) -> None:
    check = _run_r_function(
        Path(tmp_path / "check-renv.R"),
        'if (!requireNamespace("renv", quietly = TRUE)) quit(status = 77)',
    )
    if check.returncode == 77:
        pytest.skip("renv is not available in the local R library")

    repair_root = tmp_path / "repair-root"
    harness = tmp_path / "run-repair.R"
    harness.write_text(
        r"""source(Sys.getenv("RNP_TEST_R_SCRIPT"))
root <- Sys.getenv("RNP_TEST_REPAIR_ROOT")
dir.create(root)
pkg <- file.path(root, "rnpfixture")
dir.create(file.path(pkg, "R"), recursive = TRUE)
writeLines(
  c(
    "Package: rnpfixture",
    "Version: 1.2.3",
    "Title: Restore Repair Fixture",
    "Description: Local source package for restore repair tests.",
    "License: MIT",
    "Encoding: UTF-8",
    "NeedsCompilation: no"
  ),
  file.path(pkg, "DESCRIPTION")
)
writeLines("export(hello)", file.path(pkg, "NAMESPACE"))
writeLines("hello <- function() 'ok'", file.path(pkg, "R", "hello.R"))

repo <- file.path(root, "repo")
contrib <- file.path(repo, "src", "contrib")
dir.create(contrib, recursive = TRUE)
old <- setwd(root)
tarball <- file.path(contrib, "rnpfixture_1.2.3.tar.gz")
utils::tar(
  tarball,
  files = "rnpfixture",
  compression = "gzip",
  tar = "internal"
)
tools::write_PACKAGES(contrib, type = "source")
setwd(old)
repo_path <- normalizePath(repo, winslash = "/", mustWork = TRUE)
repo_url <- if (.Platform$OS.type == "windows") {
  paste0("file:///", repo_path)
} else {
  paste0("file://", repo_path)
}

shadow <- file.path(root, "shadow")
target <- file.path(root, "target")
project <- file.path(root, "project")
dir.create(shadow)
dir.create(target)
dir.create(project)
options(pkgType = "source")
options(renv.config.pak.enabled = FALSE)
Sys.setenv(RENV_PATHS_CACHE = file.path(root, "cache"))
utils::install.packages(
  "rnpfixture",
  lib = shadow,
  repos = c(TEST = repo_url),
  type = "source",
  quiet = TRUE
)
stopifnot(identical(
  as.character(packageVersion("rnpfixture", lib.loc = shadow)),
  "1.2.3"
))
.libPaths(c(shadow, .libPaths()))
stopifnot(!dir.exists(file.path(target, "rnpfixture")))

expected <- list(
  rnpfixture = list(
    Package = "rnpfixture",
    Version = "1.2.3",
    Source = "Repository",
    Repository = repo_url
  )
)
attr(expected, "repositories") <- c(
  CRAN = "https://cloud.r-project.org",
  TEST = repo_url
)
issues <- library_issues(target, expected)
stopifnot(
  length(issues) == 1L,
  grepl("missing from", unname(issues), fixed = TRUE)
)
setwd(project)
repair_library(target, expected, issues)
verify_library(target, expected)
stopifnot(file.exists(file.path(target, "rnpfixture", "DESCRIPTION")))
installed <- read.dcf(
  file.path(target, "rnpfixture", "DESCRIPTION"),
  fields = "Version"
)[1, 1]
stopifnot(identical(unname(installed), "1.2.3"))
stopifnot(length(library_issues(target, expected)) == 0L)
cat("REPAIR_OK\n")
""",
        encoding="utf-8",
    )
    completed = subprocess.run(
        [RSCRIPT, str(harness)],
        cwd=ROOT,
        env={
            **os.environ,
            "RNP_TEST_R_SCRIPT": str(RESTORE_R),
            "RNP_TEST_REPAIR_ROOT": str(repair_root),
        },
        capture_output=True,
        text=True,
        errors="replace",
        timeout=120,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "REPAIR_OK" in completed.stdout
    stopifnot_message = "repairing rnpfixture 1.2.3 into"
    assert stopifnot_message in completed.stdout
    assert (repair_root / "target" / "rnpfixture" / "DESCRIPTION").is_file()


@needs_rscript
def test_venn_helpers_enforce_r_version_and_target_library(tmp_path: Path) -> None:
    version_check = _run_r_function(
        RESTORE_SCRIPT,
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        'error <- tryCatch({require_r_version("4.5.2", "4.5.1"); NULL}, '
        "error = conditionMessage)\n"
        'stopifnot(!is.null(error), grepl("4.5.2", error, fixed = TRUE))\n'
        'require_r_version("4.5.2", "4.5.2")\n'
        'cat("VERSION_CHECK_OK\\n")\n',
    )
    assert version_check.returncode == 0, version_check.stdout + version_check.stderr
    assert "VERSION_CHECK_OK" in version_check.stdout

    library = tmp_path / "target"
    shadow = tmp_path / "shadow"
    _write_fake_package(library, "formatR", "1.14")
    _write_fake_package(shadow, "lambda.r", "1.2.6")
    body = (
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        'shadow <- Sys.getenv("RNP_TEST_SHADOW")\n'
        ".libPaths(c(shadow, .libPaths()))\n"
        "error <- tryCatch("
        'verify_installed_package(Sys.getenv("RNP_TEST_LIBRARY"), "lambda.r", '
        '"1.2.6", load_namespace = FALSE), error = conditionMessage)\n'
        'stopifnot(!is.null(error), grepl("missing main-library package", error, fixed = TRUE))\n'
        'cat("LIBRARY_ISOLATION_OK\\n")\n'
    )
    isolation = _run_r_function(
        RESTORE_SCRIPT,
        body,
        env={
            "RNP_TEST_LIBRARY": str(library),
            "RNP_TEST_SHADOW": str(shadow),
        },
    )
    assert isolation.returncode == 0, isolation.stdout + isolation.stderr
    assert "LIBRARY_ISOLATION_OK" in isolation.stdout


@needs_rscript
def test_venn_helper_rejects_wrong_version_even_when_shadow_matches(
    tmp_path: Path,
) -> None:
    library = tmp_path / "target"
    shadow = tmp_path / "shadow"
    _write_fake_package(library, "formatR", "1.13")
    _write_fake_package(shadow, "formatR", "1.14")
    body = (
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        'shadow <- Sys.getenv("RNP_TEST_SHADOW")\n'
        ".libPaths(c(shadow, .libPaths()))\n"
        "error <- tryCatch("
        'verify_installed_package(Sys.getenv("RNP_TEST_LIBRARY"), "formatR", '
        '"1.14", load_namespace = FALSE), error = conditionMessage)\n'
        'stopifnot(!is.null(error), grepl("expected formatR 1.14", error, fixed = TRUE))\n'
        'cat("VERSION_ISOLATION_OK\\n")\n'
    )
    completed = _run_r_function(
        RESTORE_SCRIPT,
        body,
        env={
            "RNP_TEST_LIBRARY": str(library),
            "RNP_TEST_SHADOW": str(shadow),
        },
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "VERSION_ISOLATION_OK" in completed.stdout


@needs_rscript
def test_restore_r_can_be_sourced_without_running_main(tmp_path: Path) -> None:
    body = (
        'source(Sys.getenv("RNP_TEST_R_SCRIPT"))\n'
        "stopifnot(is.function(library_issues), is.function(verify_library))\n"
        "stopifnot(is.function(read_expected), is.function(repair_library))\n"
        'stopifnot(is.function(repositories_for_package), is.function(main))\n'
        'cat("SOURCE_ONLY_OK\\n")\n'
    )
    completed = subprocess.run(
        [RSCRIPT, "-e", body],
        cwd=tmp_path,
        env={**os.environ, "RNP_TEST_R_SCRIPT": str(RESTORE_R)},
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )
    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "SOURCE_ONLY_OK" in completed.stdout


@needs_rscript
def test_restore_r_runs_directly_without_inline_argument_truncation(
    tmp_path: Path,
) -> None:
    proxy_keys = ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")
    env = {
        **os.environ,
        **dict.fromkeys(proxy_keys, "http://127.0.0.1:9"),
        "RENV_PATHS_ROOT": str(tmp_path / "renv-cache"),
    }
    env.pop("RENV_LIBRARY", None)
    completed = subprocess.run(
        [RSCRIPT, str(RESTORE_R)],
        cwd=tmp_path,
        env=env,
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )
    message = f"{completed.stdout}\n{completed.stderr}".lower()
    assert completed.returncode != 0
    assert "argument list truncated" not in message
    assert any(
        token in message
        for token in (
            f"r {EXPECTED_R_VERSION} is required",
            "renv.build.lock",
            "there is no package called",
            "failed to load renv",
        )
    )


def _run_error(*args: str) -> tuple[int, str]:
    proxy_keys = ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY")
    env = {**os.environ, **dict.fromkeys(proxy_keys, "http://127.0.0.1:9")}
    done = subprocess.run(
        [RSCRIPT, str(RESTORE_SCRIPT), *args],
        cwd=ROOT,
        env=env,
        capture_output=True,
        text=True,
        errors="replace",
        timeout=30,
    )
    return done.returncode, f"{done.stdout}\n{done.stderr}".lower()


@needs_rscript
@pytest.mark.parametrize(
    ("args", "tokens"),
    [
        ((), ("usage", "argument", "library")),
        (("relative-lib",), ("absolute",)),
        (None, ("not exist", "not found", "missing", "no such")),
    ],
)
def test_restore_rejects_invalid_library(args, tokens, tmp_path: Path) -> None:
    args = (str(tmp_path / "does-not-exist"),) if args is None else args
    code, message = _run_error(*args)
    assert code != 0 and any(token in message for token in tokens)


@needs_rscript
def test_restore_rejects_wrong_r_version_at_cli(tmp_path: Path) -> None:
    version = subprocess.run(
        [RSCRIPT, "-e", "cat(as.character(getRversion()))"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    if version == EXPECTED_R_VERSION:
        pytest.skip("local R matches the required version; mismatch is covered by helper test")
    library = tmp_path / "library"
    library.mkdir()
    code, message = _run_error(str(library))
    assert code != 0
    assert f"r {EXPECTED_R_VERSION} is required" in message
