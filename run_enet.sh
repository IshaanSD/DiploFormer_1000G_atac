#!/usr/bin/env bash
# Run ElasticNet fitting (P4). Requires preprocess.nf to have completed.
#
# Usage:
#   bash run_enet.sh [slurm|local] [nextflow options...]
#   bash run_enet.sh slurm --enet_run_name l1r0.9 --l1_ratio 0.9
#   bash run_enet.sh slurm --min_maf 0.05 --enet_run_name maf05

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

echo "Running enet.nf with profile: ${PROFILE}"
echo "workDir: ${WORKDIR}"
mkdir -p "${WORKDIR}/.nf_sessions/enet"
cd "${WORKDIR}/.nf_sessions/enet"
nextflow run "${SCRIPT_DIR}/enet.nf" \
    -profile "${PROFILE}" \
    -resume \
    -work-dir "${WORKDIR}/.nextflow_work/enet" \
    -params-file "${SCRIPT_DIR}/params.yaml" \
    "$@"
