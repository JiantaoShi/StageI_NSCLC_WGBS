#!/usr/bin/env bash
set -uo pipefail
CONDA_BASE="${CONDA_BASE:-$HOME/miniconda3}"
PROJECT_ROOT="${LUNGCANCER_ROOT:-$HOME/LungCancer}"
source "$CONDA_BASE/etc/profile.d/conda.sh"
conda activate r46
cd "$PROJECT_ROOT/singleCell/Analysis"
export NCORES=32
for CA in LUAD LUSC; do
  echo "[$(date +%F_%T)] START $CA"
  CANCER=$CA Rscript 05a_epidish_celldmc.R > celldmc_${CA}.log 2>&1
  rc=$?
  if [ $rc -eq 0 ] && [ -f methyl_intrinsic_${CA}/${CA}_CellDMC_perprobe.tsv ]; then
    echo "[$(date +%F_%T)] $CA DONE rc=$rc"
  else
    echo "[$(date +%F_%T)] $CA FAILED rc=$rc"
  fi
done
echo ALL_DONE_CELLDMC
