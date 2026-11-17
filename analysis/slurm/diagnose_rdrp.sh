#!/usr/bin/env bash
#SBATCH --job-name=diag_rdrp
#SBATCH --partition=shared
#SBATCH --cpus-per-task=4
#SBATCH --time=60
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=amy.fitzpatrick@ucd.ie
#SBATCH --output=<benchmark_dir>/logs/diag_rdrp_%j.out
set -uo pipefail
export PATH=<calicityper_dir>_env/bin:$PATH
export XDG_CACHE_HOME=<scratch_dir>/.cache
cd <calicityper_dir>
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
python scripts/diagnose_sapovirus_rdrp.py
echo "### DONE $(date)"
