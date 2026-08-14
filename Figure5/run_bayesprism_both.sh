#!/usr/bin/env bash
# Run BayesPrism run.prism for LUAD then LUSC (NCORES=32), sequential, per-cancer logs + markers.
set -uo pipefail
CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
PROJECT_ROOT="${LUNGCANCER_ROOT:-$HOME/LungCancer}"
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate r46
cd "$PROJECT_ROOT/singleCell/Analysis"
export NCORES=32 RUN=1
for CA in LUAD LUSC; do
  echo "[$(date +%F_%T)] START $CA NCORES=$NCORES"
  CANCER=$CA Rscript 02_bayesprism_deconv.R > bayesprism_${CA}.log 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -f bayesprism_${CA}/fractions.csv ]; then
    echo "[$(date +%F_%T)] $CA DONE rc=$rc fractions.csv OK"
  else
    echo "[$(date +%F_%T)] $CA FAILED rc=$rc (see bayesprism_${CA}.log)"
  fi
done
echo ALL_DONE_BAYESPRISM
