args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1)
    stop("Usage: Rscript compare_results.R results-directory")

library(CoGAPS)

resultPath <- function(mode, id)
{
    paths <- Sys.glob(file.path(args[1], mode, id, "*", "cogapsResult.rds"))
    if (length(paths) != 1)
        stop("Expected exactly one result for ", mode, "/", id, "; found ", length(paths))
    paths[[1]]
}

for (id in c("gist-h5ad", "gist-rds")) {
    rds <- readRDS(resultPath("rds", id))
    mtx <- readRDS(resultPath("mtx", id))
    if (!is(rds, "CogapsResult") || !is(mtx, "CogapsResult"))
        stop(id, ": expected CogapsResult objects")

    for (name in c("featureLoadings", "loadingStdDev", "sampleFactors", "factorStdDev")) {
        a <- slot(rds, name)
        b <- slot(mtx, name)
        expected <- if (name %in% c("featureLoadings", "loadingStdDev")) c(100L, 3L) else c(9L, 3L)
        if (!is.matrix(a) || !is.numeric(a) || !identical(dim(a), expected) ||
            is.null(rownames(a)) || is.null(colnames(a)) || any(!is.finite(a)))
            stop(id, ": invalid ", name, " in RDS result")
        if (!identical(a, b))
            stop(id, ": ", name, " differs between RDS and MTX results")
    }

    for (name in c("chisq", "atomsA", "atomsP")) {
        if (is.null(rds@metadata[[name]]) || !identical(rds@metadata[[name]], mtx@metadata[[name]]))
            stop(id, ": diagnostic ", name, " is missing or differs")
    }
    message(id, ": RDS and MTX results match")
}
