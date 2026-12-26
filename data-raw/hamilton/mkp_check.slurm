#!/bin/bash
#SBATCH --job-name=mkp-check
#SBATCH --partition=shared
#SBATCH --time=0:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=/nobackup/pjjg18/mkp-study/logs/mkp_check_%j.out
#SBATCH --error=/nobackup/pjjg18/mkp-study/logs/mkp_check_%j.err

# CI-style R CMD check + testthat (including slow detailed-balance tests).
# Usage:
#   scp MkPrime_0.0.0.9000.tar.gz hamilton:/nobackup/pjjg18/mkp-study/
#   sbatch mkp_check.slurm

module load r/4.5.1 gcc/14.2
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKPRIME_SLOW_TESTS=true

STUDY=/nobackup/pjjg18/mkp-study
LIB=$STUDY/lib
TARBALL=$STUDY/MkPrime_0.0.0.9000.tar.gz

mkdir -p "$LIB" "$STUDY/logs"

# A library of its own, so that the check neither replaces the build the
# production arrays load nor tests that build when its own install fails.
# $LIB supplies the dependencies.
CHECK_LIB=$(mktemp -d)
SRC_DIR=$(mktemp -d)
trap 'rm -rf "$CHECK_LIB" "$SRC_DIR"' EXIT

# R_LIBS carries the library path to R's own subprocesses.
SET_LIBS="
.libPaths(c('$CHECK_LIB', '$LIB', .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform\$path.sep))
"

echo "=== Installing MkPrime from tarball ==="
Rscript -e "$SET_LIBS
status <- system2(file.path(R.home('bin'), 'R'),
  c('CMD', 'INSTALL', '--library=$CHECK_LIB', shQuote('$TARBALL')))
if (status != 0L) quit(status = 1L)
d <- packageDescription('MkPrime', lib.loc = '$CHECK_LIB')
cat('Installed:', d\$Version, 'RemoteSha:',
    if (is.null(d\$RemoteSha)) 'NONE' else d\$RemoteSha, '\\n')
" || exit 1

echo ""
echo "=== Unpacking source for test files ==="
tar -xzf "$TARBALL" -C "$SRC_DIR" || exit 1
TEST_DIR="$SRC_DIR/MkPrime/tests/testthat"

echo ""
echo "=== Running testthat (MKPRIME_SLOW_TESTS=true) ==="
Rscript -e "$SET_LIBS
library(testthat)
library(MkPrime, lib.loc = '$CHECK_LIB')
cat('MKPRIME_SLOW_TESTS =', Sys.getenv('MKPRIME_SLOW_TESTS'), '\n')
results <- test_dir('$TEST_DIR', package = 'MkPrime', reporter = 'summary', stop_on_failure = FALSE)
df <- as.data.frame(results)
cat(sprintf('\nTotal: %d passed, %d failed, %d errored, %d skipped\n',
            sum(df\$passed), sum(df\$failed), sum(df\$error), sum(df\$skipped)))
q(status = as.integer(!nrow(df) || any(df\$failed > 0) || any(df\$error)))
"
# Capture immediately: `$?` is the status of the LAST command run, so the
# intervening `rm` and `echo` both overwrote it and the reported "exit N" was
# always 0. The script's own status is its last command's too, and there is no
# `set -e`, so a failing test suite recorded COMPLETED in sacct (#101).
rc=$?

echo ""
echo "=== Done (exit $rc) ==="
exit $rc
