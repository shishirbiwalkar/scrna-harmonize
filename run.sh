#!/usr/bin/env bash
#build images and run kidney scRNA/snRNA harmonization pipeline
#usage: bash run.sh [--skip-build] [--samplesheet path/to/sheet.csv]

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SKIP_BUILD=false
SAMPLESHEET="${SCRIPT_DIR}/assets/samplesheet.csv"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --skip-build)  SKIP_BUILD=true ; shift ;;
        --samplesheet) SAMPLESHEET="$2"; shift 2 ;;
        *) echo "#unknown arg: $1"; exit 1 ;;
    esac
done

cd "${SCRIPT_DIR}"

if [[ "${SKIP_BUILD}" = false ]]; then
    echo "#building scrna-seurat image (may take 20-40 min first time)"
    docker build \
        -f containers/Dockerfile.seurat \
        -t scrna-seurat:latest \
        .

    echo "#building scrna-sceasy image"
    docker build \
        -f containers/Dockerfile.sceasy \
        -t scrna-sceasy:latest \
        .
fi

echo "#validating nextflow config"
nextflow config -profile docker

echo "#launching pipeline"
nextflow run main.nf \
    -profile docker \
    --samplesheet "${SAMPLESHEET}" \
    --outdir results \
    -resume
