library(testthat)
library(CoGAPS)

workflow <- normalizePath("rds2mtx.nf", mustWork=TRUE)
config <- normalizePath("rds2mtx.config", mustWork=TRUE)

convertToMtx <- function(data, directory)
{
    runDir <- tempfile(tmpdir=directory)
    dir.create(runDir)
    inputDir <- file.path(runDir, "input")
    outputDir <- file.path(runDir, "output")
    dir.create(inputDir)
    saveRDS(data, file.path(inputDir, "fixture.rds"))
    oldDir <- setwd(runDir)
    on.exit(setwd(oldDir))
    output <- suppressWarnings(system2("nextflow", c("run", shQuote(workflow),
        "-c", shQuote(config), "--input", shQuote(inputDir),
        "--outdir", shQuote(outputDir), "-ansi-log", "false"),
        stdout=TRUE, stderr=TRUE))
    status <- attr(output, "status")
    if (!is.null(status) && status != 0)
        stop(paste(output, collapse="\n"))
    mtx <- file.path(outputDir, "fixture", "data.mtx")
    genes <- file.path(outputDir, "fixture", "genes.txt")
    barcodes <- file.path(outputDir, "fixture", "barcodes.txt")
    list(mtx=mtx, names=list(readLines(genes, encoding="UTF-8"),
        readLines(barcodes, encoding="UTF-8")))
}

test_that("RDS to MTX preserves values, orientation, and names", {
    skip_if_not_installed("Matrix")
    dir <- tempfile()
    dir.create(dir)
    on.exit(unlink(dir, recursive=TRUE))

    x <- matrix(c(0, 1.25, 0, 2e-8, 3.75, 0), 2, 3,
        dimnames=list(c("gene A", "g\u00e8ne B"), c("cell 1", "", "cell 3")))
    for (input in list(x, Matrix::Matrix(x, sparse=TRUE), unname(x))) {
        converted <- convertToMtx(input, dir)
        expect_equal(as.matrix(Matrix::readMM(converted$mtx)), unname(x),
            tolerance=1e-14)
        expectedNames <- list(rownames(input), colnames(input))
        if (is.null(expectedNames[[1]]))
            expectedNames[[1]] <- paste0("Gene_", seq_len(nrow(input)))
        if (is.null(expectedNames[[2]]))
            expectedNames[[2]] <- paste0("Sample_", seq_len(ncol(input)))
        expect_identical(converted$names, expectedNames)
        expect_match(readLines(converted$mtx, n=1),
            "^%%MatrixMarket matrix coordinate real general$")
    }

    symmetric <- Matrix::forceSymmetric(Matrix::Matrix(
        matrix(c(1, 2, 2, 3), 2), sparse=TRUE))
    converted <- convertToMtx(symmetric, dir)
    expect_equal(as.matrix(Matrix::readMM(converted$mtx)), as.matrix(symmetric))
    expect_match(readLines(converted$mtx, n=1),
        "^%%MatrixMarket matrix coordinate real general$")

    x[1, 1] <- -1
    expect_error(convertToMtx(x, dir), "finite, non-negative")
    x[1, 1] <- NA_real_
    expect_error(convertToMtx(x, dir), "finite, non-negative")
    x[1, 1] <- 1
    rownames(x)[1] <- "bad\ngene"
    expect_error(convertToMtx(x, dir), "line breaks")
    rownames(x)[1] <- NA_character_
    expect_error(convertToMtx(x, dir), "line breaks")
})

test_that("MTX and matrix inputs produce the same seeded results", {
    skip_if_not_installed("Matrix")
    dir <- tempfile()
    dir.create(dir)
    on.exit(unlink(dir, recursive=TRUE))
    data(GIST)
    x <- GIST.matrix[1:200, ]
    converted <- convertToMtx(Matrix::Matrix(x, sparse=TRUE), dir)

    for (sparse in c(FALSE, TRUE)) {
        for (distributed in c(FALSE, TRUE)) {
            params <- CogapsParams(nPatterns=2, nIterations=60, seed=42,
                sparseOptimization=sparse,
                distributed=if (distributed) "genome-wide" else NULL)
            if (distributed)
                params <- setDistributedParams(params, nSets=2)
            matrixResult <- suppressWarnings(CoGAPS(x, params=params,
                BPPARAM=BiocParallel::SerialParam(), messages=FALSE,
                outputFrequency=0))
            mtxResult <- CoGAPS(converted$mtx, params=params,
                BPPARAM=BiocParallel::SerialParam(), messages=FALSE,
                outputFrequency=0, geneNames=converted$names[[1]],
                sampleNames=converted$names[[2]])
            for (slotName in c("featureLoadings", "sampleFactors",
                               "loadingStdDev", "factorStdDev"))
                expect_identical(slot(matrixResult, slotName), slot(mtxResult, slotName))
            if (!distributed)
                for (name in c("chisq", "atomsA", "atomsP"))
                    expect_identical(matrixResult@metadata[[name]],
                        mtxResult@metadata[[name]])
        }
    }
})
