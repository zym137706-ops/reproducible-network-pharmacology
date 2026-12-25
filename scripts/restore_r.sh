#!/usr/bin/env bash
# Explicit R bootstrap + lock restore + library selection.
#
# Usage:
#   scripts/restore_r.sh                 # restore into the renv project library
#   scripts/restore_r.sh /abs/path/lib   # restore into an explicit isolated library
#
# Set RSCRIPT to override the Rscript executable. Every Rscript call is checked;
# a failure exits non-zero before any success instructions are printed.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
RSCRIPT="${RSCRIPT:-Rscript}"
EXPECTED_R_VERSION="4.5.2"

if ! command -v "$RSCRIPT" >/dev/null 2>&1; then
  echo "error: Rscript not found; install R $EXPECTED_R_VERSION or set RSCRIPT" >&2
  exit 2
fi

# 1. Require R 4.5.2 and bootstrap renv; `set -e` makes a non-zero status fatal.
"$RSCRIPT" -e '
expected <- "4.5.2"
actual <- as.character(getRversion())
if (!identical(actual, expected)) {
  stop("R ", expected, " is required; found ", actual, call. = FALSE)
}
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://cloud.r-project.org")
  if (!requireNamespace("renv", quietly = TRUE)) {
    stop("renv bootstrap failed", call. = FALSE)
  }
}
'

# 2. Resolve the target. Explicit paths are absolutized; the default target is
#    resolved by renv after restore (never guessed here).
unset RENV_LIBRARY || true
if [ "$#" -ge 1 ] && [ -n "${1:-}" ]; then
  mkdir -p "$1"
  RENV_LIBRARY="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
  export RENV_LIBRARY
fi

# 3. Run the restore implementation from a file to avoid platform argv limits.
RESTORE_OUTPUT="$("$RSCRIPT" scripts/restore_r.R)" || {
  printf '%s\n' "$RESTORE_OUTPUT" >&2
  echo "error: renv restore failed; no library was selected" >&2
  exit 1
}

LIBRARY="$(printf '%s\n' "$RESTORE_OUTPUT" | sed -n 's/^R_LIBRARY=//p' | tail -n 1)"
if [ -z "$LIBRARY" ]; then
  echo "error: restore did not report an R_LIBRARY path" >&2
  exit 1
fi
case "$LIBRARY" in
  /*) ;;
  *)
    echo "error: restore reported a non-absolute R library path: '$LIBRARY'" >&2
    exit 1
    ;;
esac

echo
echo "Use this exact library for Python R subprocesses:"
echo "  export R_LIBS=\"$LIBRARY\""
echo "  export RNP_RSCRIPT=\"$(command -v "$RSCRIPT")\""
echo "R_LIBS=$LIBRARY"
