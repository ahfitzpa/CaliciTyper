#!/usr/bin/env bash
#SBATCH --job-name=logo_novel
#SBATCH --partition=shared
#SBATCH --cpus-per-task=8
#SBATCH --time=120
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=amy.fitzpatrick@ucd.ie
#SBATCH --output=<benchmark_dir>/logs/logo_novel_%j.out
set -uo pipefail
export PATH=<calicityper_dir>_env/bin:$PATH
export XDG_CACHE_HOME=<scratch_dir>/.cache
cd <calicityper_dir>
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
python scripts/logo_novelty.py --out results/logo_novelty.csv
echo "### DONE $(date)"
