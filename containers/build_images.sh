#!/bin/bash
#SBATCH --job-name=cal_build
#SBATCH --output=logs/build_%j.log
#SBATCH --error=logs/build_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=03:00:00
#
# Build calicityper-tools.sif then calicityper.sif from the repo root.
set -uo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")/..}"
mkdir -p logs containers/cache

# Load your site's Apptainer/Singularity module if required, e.g.:
# module load apptainer

BUILD_TMP="${TMPDIR:-/tmp}"
export APPTAINER_TMPDIR="${APPTAINER_TMPDIR:-${BUILD_TMP}/apptainer-${SLURM_JOB_ID:-$$}}"
export APPTAINER_CACHEDIR="${APPTAINER_CACHEDIR:-${BUILD_TMP}/apptainer-cache-${USER}}"
mkdir -p "$APPTAINER_TMPDIR" "$APPTAINER_CACHEDIR"
trap 'rm -rf "$APPTAINER_TMPDIR"' EXIT

echo "[build] $(date): $(apptainer --version)"
status=0
for def in calicityper-tools calicityper; do
    echo "[build] $(date): $def"
    apptainer build --force "$def.sif" "containers/$def.def"
    rc=$?
    echo "[build] $(date): $def exit $rc"
    [ $rc -eq 0 ] || { status=1; break; }
done

if [ $status -eq 0 ]; then
    for def in calicityper-tools calicityper; do
        echo "[build] test $def.sif"
        apptainer test "$def.sif" || status=1
    done
    ls -lh calicityper-tools.sif calicityper.sif
fi
echo "[build] $(date): done, status $status"
exit $status
