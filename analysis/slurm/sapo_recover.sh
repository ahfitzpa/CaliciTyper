#!/usr/bin/env bash
#SBATCH --job-name=sapo_recover
#SBATCH --partition=shared
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --output=<benchmark_dir>/logs/sapo_recover_%j.out
#SBATCH --mail-user=amy.fitzpatrick@ucd.ie
#SBATCH --mail-type=END,FAIL
set -uo pipefail
export PATH=<calicityper_dir>_env/bin:$PATH
export PYTHONPATH=<calicityper_dir>
export PYTHONUNBUFFERED=1
cd <calicityper_dir>
B=<benchmark_dir>/sapovirus_build
echo "### host $(hostname) $(date)"
python scripts/recover_sapovirus_rdrp.py \
    --genbank "$B/sapovirus.gb" --out-dir "$B/recovery"
echo "### DONE $(date)"
