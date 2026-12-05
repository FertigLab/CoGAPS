#!/usr/bin/env bash
set -euo pipefail

if [ "$#" -ne 1 ]; then
    echo "Usage: bash tests/nextflow/test_equivalence.sh output-directory" >&2
    exit 2
fi

repo=$(git rev-parse --show-toplevel)
mkdir -p "$1"
base=$(cd "$1" && pwd)
if [ -e "$base/mtx" ] || [ -e "$base/rds" ]; then
    echo "Output directories already exist in $base" >&2
    exit 1
fi

cd "$base"
for mode in mtx rds; do
    convert=true
    if [ "$mode" = rds ]; then
        convert=false
    fi
    nextflow run "$repo/main.nf" -c "$repo/nextflow.config" \
        -c "$repo/tests/nextflow/equivalence.config" -profile docker \
        --input "$repo/tests/nextflow" --outdir "$base/$mode" \
        --npatterns 3 --niterations 20 --seed 42 \
        --min_nnz_in_rows 0 --min_nnz_in_cols 0 --n_top_genes 100 \
        --convert_to_mtx "$convert" --max_memory 8.GB --max_cpus 2 \
        -ansi-log false
done

docker run --rm \
    -v "$base:/results:ro" \
    -v "$repo/tests/nextflow/compare_results.R:/compare_results.R:ro" \
    ghcr.io/fertiglab/cogaps:master Rscript /compare_results.R /results
