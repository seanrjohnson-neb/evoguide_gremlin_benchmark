#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [[ $# -gt 1 || ( $# == 1 && $1 != --report-only ) ]]; then
    echo "usage: ./run.sh [--report-only]" >&2
    exit 2
fi

mkdir -p results paper
image="containers/sh3-$(sha256sum containers/evoguide.def | cut -c1-12)"
if [[ ! -d "$image" ]]; then
    build=(apptainer build --sandbox)
    if ! command -v newuidmap >/dev/null; then
        build=(unshare -r -m "${build[@]}")
    fi
    [[ ! -e "$image.partial" ]] || { echo "Unfinished build: $image.partial" >&2; exit 1; }
    "${build[@]}" "$image.partial" containers/evoguide.def
    mv "$image.partial" "$image"
fi
exec_in_image=(apptainer exec --cleanenv --bind "$PWD:$PWD" --pwd "$PWD"
               --env OMP_NUM_THREADS=6,OPENBLAS_NUM_THREADS=6 "$image")

if [[ $# == 0 ]]; then
    gzip -dc reference/SH3_FAMSA_alignment.fasta.gz > results/SH3_FAMSA_alignment.fasta
    echo 'cf60139d1496ee25ce8c14c5132b29f6811cbe31dfe50f76de0ed8834099c761  results/SH3_FAMSA_alignment.fasta' | sha256sum -c -
    "${exec_in_image[@]}" evoguide-coevo results/SH3_FAMSA_alignment.fasta \
        --outdir results/dashboard --gap-cutoff 0.65 --eff-cutoff 0.8 \
        --opt-iter 100 --min-sep 0 --no-filter-on-ref --generate-pairwise --couplings full
fi
"${exec_in_image[@]}" python scripts/report.py
