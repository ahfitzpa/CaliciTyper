#!/usr/bin/env bash
#SBATCH --job-name=zhao_check
#SBATCH --partition=shared
#SBATCH --cpus-per-task=2
#SBATCH --time=30
#SBATCH --output=<benchmark_dir>/logs/zhao_check_%j.out
set -uo pipefail
export PATH=<calicityper_dir>_env/bin:$PATH
export XDG_CACHE_HOME=<scratch_dir>/.cache
cd <calicityper_dir>
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
python scripts/check_against_zhao_tables.py
echo "### exit $? $(date)"
