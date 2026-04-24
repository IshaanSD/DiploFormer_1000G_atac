#!/usr/bin/env bash
# DiploFormer 1000G ATAC – convenience run script
# Usage:
#   bash run.sh                   # full SLURM run (default)
#   bash run.sh local             # local run (for testing)
#   bash run.sh slurm             # explicit SLURM run
#
# The -resume flag is always passed; Nextflow skips completed processes.
# Override any parameter on the command line, e.g.:
#   bash run.sh slurm --enformer_filter true

set -euo pipefail

PROFILE="${1:-slurm}"
shift || true  # remaining args forwarded to nextflow

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PIXI="${HOME}/.pixi/bin/pixi"

# Install the pixi environment if not already done
if [ ! -d "${SCRIPT_DIR}/.pixi/envs/default" ]; then
    echo "Installing pixi environment (first run may take a few minutes)..."
    "${PIXI}" install --manifest-path "${SCRIPT_DIR}/pixi.toml"
fi

echo "Running DiploFormer pipeline with profile: ${PROFILE}"
echo "Working directory: ${SCRIPT_DIR}"

nextflow run "${SCRIPT_DIR}/main.nf" \
    -profile "${PROFILE}" \
    -resume \
    -params-file "${SCRIPT_DIR}/params.yaml" \
    "$@"
