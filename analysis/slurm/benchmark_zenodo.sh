#!/usr/bin/env bash
#SBATCH --job-name=zen_bench
#SBATCH --partition=shared
#SBATCH --cpus-per-task=16
#SBATCH --time=180
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=amy.fitzpatrick@ucd.ie
#SBATCH --output=<benchmark_dir>/logs/zen_bench_%j.out
set -uo pipefail
export PATH=<calicityper_dir>_env/bin:$PATH
export XDG_CACHE_HOME=<scratch_dir>/.cache
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
cd <calicityper_dir>
echo "### host $(hostname) $(date) | commit $(git rev-parse --short HEAD)"
python scripts/benchmark_zenodo_amplicons.py \
  --data-dir <benchmark_dir>/zenodo_7271067 \
  --out-dir results/benchmark_zenodo --threads "${SLURM_CPUS_PER_TASK:-16}"
echo "### DONE $(date)"
