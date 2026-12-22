#!/bin/bash
#SBATCH --job-name=mkp-mk-tlshrink
#SBATCH --partition=shared
#SBATCH --time=08:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --array=0-259
#SBATCH --output=/nobackup/pjjg18/mkp-study/logs/mk_tlshrink_%A_%a.out
#SBATCH --error=/nobackup/pjjg18/mkp-study/logs/mk_tlshrink_%A_%a.err

module load r/4.5.1 gcc/14.2
# In-tree script, refreshed by `git archive | scp | extract` plus a `.sha` file
# (`git rev-parse HEAD > ${SRC}/.sha`); never an out-of-tree copy (#500).
SRC=${MKP_SRC:-/nobackup/pjjg18/mkp-study/red-team/mkp-source}
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

TREE=$(( SLURM_ARRAY_TASK_ID / 10 + 1 ))
REP=$(( SLURM_ARRAY_TASK_ID % 10 + 1 ))

DATA_ROOT=/nobackup/pjjg18/mkprime-files/tree-inference
OUT_DIR=/nobackup/pjjg18/mkp-study/results

Rscript "${SRC}/data-raw/hamilton/run_one.R" \
  "$TREE" "$REP" "$DATA_ROOT" "$OUT_DIR" mk_tlshrink
