#!/usr/bin/env bash
#download GEO supplementary files for GSE159115 (scRNA) and GSE171306 (snRNA)
#uses curl; works on macOS and Linux
#usage: bash fetch_geo.sh [output_dir]

set -euo pipefail

OUTDIR="${1:-geo_data}"
mkdir -p "${OUTDIR}/GSE159115" "${OUTDIR}/GSE171306"

GEO_FTP="https://ftp.ncbi.nlm.nih.gov/geo/series"

fetch_series() {
    local gse="$1"
    local dir="$2"
    local url="$3"
    echo "#fetching file list for ${gse}"
    #get directory listing then extract .gz filenames
    curl -fsSL "${url}/" \
        | grep -oE 'href="[^"]+\.(gz|tar|h5)"' \
        | sed 's/href="//;s/"//' \
        | while IFS= read -r fname; do
            dest="${dir}/${fname}"
            if [ -f "${dest}" ]; then
                echo "#skip (exists): ${fname}"
            else
                echo "#downloading: ${fname}"
                curl -fL --progress-bar -o "${dest}" "${url}/${fname}"
            fi
        done
}

fetch_series \
    GSE159115 \
    "${OUTDIR}/GSE159115" \
    "${GEO_FTP}/GSE159nnn/GSE159115/suppl"

fetch_series \
    GSE171306 \
    "${OUTDIR}/GSE171306" \
    "${GEO_FTP}/GSE171nnn/GSE171306/suppl"

echo "#done -> ${OUTDIR}"
echo "#next: extract archives and update assets/samplesheet.csv"
