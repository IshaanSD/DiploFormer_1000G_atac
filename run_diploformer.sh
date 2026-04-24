#!/usr/bin/env bash
# Run DiploFormer GVL preparation (P5). Requires preprocess.nf to have completed.
#
# Usage:
#   bash run_diploformer.sh [slurm|local] [nextflow options...]
#   bash run_diploformer.sh slurm --gvl_run_name maf05 --min_maf_gvl 0.05
#   bash run_diploformer.sh slurm --snps_only_gvl true --gvl_run_name snps_only

set -euo pipefail

PROFILE="${1:-slurm}"
shift || true

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIXI="${HOME}/.pixi/bin/pixi"

WORKDIR=$(awk -F"['\"]" '/^workDir:/ {print $2; exit}' "${SCRIPT_DIR}/params.yaml")
if [ -z "${WORKDIR}" ]; then
    echo "Could not read workDir from params.yaml" >&2
    exit 1
fi

if [ ! -d "${SCRIPT_DIR}/.pixi/envs/default" ]; then
    echo "Installing pixi environment..."
    "${PIXI}" install --manifest-path "${SCRIPT_DIR}/pixi.toml"
fi

echo "Running diploformer.nf with profile: ${PROFILE}"
echo "workDir: ${WORKDIR}"
mkdir -p "${WORKDIR}/.nf_sessions/diploformer"
cd "${WORKDIR}/.nf_sessions/diploformer"
nextflow run "${SCRIPT_DIR}/diploformer.nf" \
    -profile "${PROFILE}" \
    -resume \
    -work-dir "${WORKDIR}/.nextflow_work/diploformer" \
    -params-file "${SCRIPT_DIR}/params.yaml" \
    "$@"
