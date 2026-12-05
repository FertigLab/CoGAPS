<img src="https://user-images.githubusercontent.com/25310425/169565420-56958b50-29a2-4032-afb3-08447577d074.png" width="150">

[![R build status](https://github.com/FertigLab/CoGAPS/workflows/r-build-check/badge.svg)](https://github.com/FertigLab/CoGAPS/actions?workflow=r-build-check)
[![nf-test](https://github.com/FertigLab/CoGAPS/actions/workflows/nf-test.yml/badge.svg?branch=nextflow)](https://github.com/FertigLab/CoGAPS/actions/workflows/nf-test.yml)

# CoGAPS

[![Bioc](https://bioconductor.org/images/logo_bioconductor.gif)](https://bioconductor.org/packages/CoGAPS)
[![downloads](https://bioconductor.org/shields/downloads/release/CoGAPS.svg)](http://bioconductor.org/packages/stats/bioc/CoGAPS/)

Coordinated Gene Activity in Pattern Sets (CoGAPS) implements a Bayesian MCMC matrix factorization algorithm, GAPS, and links it to gene set statistic methods to infer biological process activity. It can be used to perform sparse matrix factorization on any data, and when this data represents biomolecules, to do gene set analysis.

# Installing CoGAPS

Via Bioconductor:

```
install.packages("BiocManager")
BiocManager::install("FertigLab/CoGAPS")
```

The most up-to-date version of *CoGAPS* can be installed directly from the
*FertigLab* Github Repository:

```
devtools::install_github("FertigLab/CoGAPS")
```

# Using CoGAPS

Follow the vignette [here](https://github.com/FertigLab/CoGAPS/blob/master/vignettes/CoGAPS.Rmd) and available as static html [here](https://rpubs.com/jeanettejohnson/1018399)

# Run as nextflow pipeline
The example below will attempt running CoGAPS with number of patterns 3 and 4 on every `.rds` and `.h5ad` file in the input folder (`tests/nextflow`).
```
nextflow run main.nf --input tests/nextflow --outdir out -c nextflow.config -profile docker --max_memory 10GB --npatterns 3,4
```

Supported CLI params and their defaults are:

    npatterns = "5"
    niterations = 100
    seed = 42
    sparse = 0
    convert_to_mtx = true
    distributed = "null"
    nsets = 1
    max_memory = '128.GB'
    max_cpus = 8
    max_time = '72.h'
    n_top_genes = 5000
    nthreads = 1
    asynchronous_updates = 0
    container = 'ghcr.io/fertiglab/cogaps:master'

The `--container` parameter controls which CoGAPS Docker image is used for the `COGAPS`, `COGAPS_PREPROCESS`, and `COGAPS_RDS2MTX` processes. Override it to pin a specific version, e.g. `--container ghcr.io/fertiglab/cogaps:sha-abc1234`.

By default the preprocessed matrix is converted to `data.mtx`, with ordered
gene and cell names in `genes.txt` and `barcodes.txt` (one name per line), and
its path is passed to CoGAPS. Missing names are generated as `Gene_1`, ... or
`Sample_1`, ...; names containing line breaks or NA are not supported. Use
`--convert_to_mtx false` to skip conversion and use the original RDS route,
which converts the preprocessed matrix to a dense R matrix. Pipeline inputs
remain `.h5ad` and `.rds`; `.mtx` is an intermediate format.

MTX input does not enable sparse optimization: set `--sparse 1` separately
when appropriate. Conversion adds its own time and memory costs, and
distributed workers may read the file multiple times. The converter requires
finite, non-negative numeric values. Matrix Market is a text format, so
identical results are not guaranteed for every dataset.

To run the RDS-to-MTX integration and seeded-equivalence tests locally, install
CoGAPS, Matrix, testthat and Nextflow, then run from the repository root:

```
Rscript -e 'testthat::test_file("tests/nextflow/test_mtx_workflow.R", stop_on_failure=TRUE)'
```

To run the end-to-end GIST pipeline tests with Docker, install nf-test and run
`nf-test test --ci`. The Docker profile, including the nf-test GitHub action,
uses the default `ghcr.io/fertiglab/cogaps:master` image; it does not build the
current checkout's CoGAPS package. Use `nf-test test --ci --profile test_local`
to run with locally installed R dependencies instead of containers.
To compare complete pipeline results between the RDS and MTX routes using the
same Docker image, run `bash tests/nextflow/test_equivalence.sh <empty-output-directory>`.
This compares result matrices, their names, and sampler diagnostics for both
GIST fixtures; timing and input-path metadata are excluded.
