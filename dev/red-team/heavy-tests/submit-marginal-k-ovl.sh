#!/bin/bash
#SBATCH --job-name=rt-mk-ovl
#SBATCH --partition=shared
#SBATCH --time=12:00:00
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --gres=tmp:4G
#SBATCH --output=/nobackup/%u/mkp-study/red-team/logs/mk-ovl_%j.out
#SBATCH --error=/nobackup/%u/mkp-study/red-team/logs/mk-ovl_%j.err
#
# PR-C / plan §7.2 (Rung 2) — Hamilton posterior-overlap test:
# sampled_k vs marginal_k geometric arm. By Rao-Blackwell the two modes target
# the SAME marginal posterior on (tree_length, rate_log_sd, p); this driver runs
# chains on the same datasets across a 2x2 (nTip x nChar) grid x N_REP and tests each
# marginal's mean and sd for equivalence. A cell/param short of its ESS target is
# INCONCLUSIVE; the gate PASSes only with no difference found and at least half of
# each param's cells conclusive at each tree size.
#
# One task: the driver runs the 16-cell grid side by side, one cell per CPU, and
# saves each cell as it finishes. BUDGET: a pilot sets each chain's length, up to
# 2 million iterations; expect 1-2.5 hours a cell, or about 5 at that cap. The
# weighted moves (MARGINAL_K_OVL_EXTRA) take far longer per iteration: time one
# cell first, then raise --time and MARGINAL_K_OVL_MAXHOURS together.
# A FAIL is a real difference between the arms, or a chain that has not mixed.
#
# PRE-BUILD ON THE LOGIN NODE first (feedback_pkgload_prebuild) — the driver
# pkgload::load_all()s the in-tree build; the guard below refuses to recompile.
#
# Submit (runs in parallel with the sampled_k SBC arrays):
#   sbatch submit-marginal-k-ovl.sh

set -euo pipefail

module load r/4.5.1
module load gcc/14.2 || true

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

PROJECT=/nobackup/${USER}/mkp-study
RT=${PROJECT}/red-team
SRC=${RT}/mkp-source
export R_LIBS_USER="${RT}/lib:${PROJECT}/lib"
export R_LIBS="${RT}/lib:${PROJECT}/lib"

mkdir -p "${RT}/logs"

# ---- Stale-/missing-.so guard: never recompile under a scheduled job -------
SO="${SRC}/src/MkPrime.so"
if [ ! -f "${SO}" ]; then
  echo "[ovl] MkPrime.so MISSING — pre-build on the login node first; refusing to run."
  exit 1
fi
if find "${SRC}/src" \( -name '*.cpp' -o -name '*.h' -o -name '*.hpp' \) -newer "${SO}" | grep -q .; then
  echo "[ovl] STALE .so vs src — refusing to recompile under sbatch; pre-build on the login node first."
  exit 1
fi

echo "[$(date)] marginal-k posterior-overlap (T-OVL) job ${SLURM_JOB_ID}"
echo "  TMPDIR=${TMPDIR}  R_LIBS=${R_LIBS}  SRC=${SRC}"

cd "${SRC}"

# The driver exits non-zero unless it passed: still print its verdict.
status=0
Rscript "${SRC}/dev/red-team/heavy-tests/marginal-k/T-OVL-sampled-vs-marginal.R" ||
  status=$?

echo "[$(date)] marginal-k T-OVL complete"
# The driver names its verdict for the move schedule it ran.
TAG="${MARGINAL_K_OVL_EXTRA:-gated}"
TAG="${TAG//,/+}"
VERDICT="${SRC}/dev/red-team/heavy-tests/marginal-k/T-OVL-${TAG}-verdict.txt"
echo "--- $(basename "${VERDICT}") ---"
cat "${VERDICT}"
exit ${status}
