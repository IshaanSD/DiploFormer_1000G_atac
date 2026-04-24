#!/usr/bin/env bash
# Run shared preprocessing (P1 filter_peaks, P2 extract_cis_variants, P3 preprocess_phenotype).
# Must complete before running run_enet.sh or run_diploformer.sh.
#
# Usage:
#   bash run_preprocess.sh [slurm|local] [nextflow options...]
#   bash run_preprocess.sh slurm --enformer_filter true

set -euo pipefail

PROFILE="${1:-slurm}"
shift || true

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIXI="${HOME}/.pixi/bin/pixi"

# workDir is the data root (outputs + Nextflow session/work dirs). Read from params.yaml
# so it stays single-sourced.
WORKDIR=$(awk -F"['\"]" '/^workDir:/ {print $2; exit}' "${SCRIPT_DIR}/params.yaml")
if [ -z "${WORKDIR}" ]; then
    echo "Could not read workDir from params.yaml" >&2
    exit 1
fi

if [ ! -d "${SCRIPT_DIR}/.pixi/envs/default" ]; then
    echo "Installing pixi environment..."
    "${PIXI}" install --manifest-path "${SCRIPT_DIR}/pixi.toml"
fi

echo "Running preprocess.nf with profile: ${PROFILE}"
echo "workDir: ${WORKDIR}"
mkdir -p "${WORKDIR}/.nf_sessions/preprocess"
cd "${WORKDIR}/.nf_sessions/preprocess"
nextflow run "${SCRIPT_DIR}/preprocess.nf" \
    -profile "${PROFILE}" \
    -resume \
    -work-dir "${WORKDIR}/.nextflow_work/preprocess" \
    -params-file "${SCRIPT_DIR}/params.yaml" \
    "$@"
