args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4)
    stop("Usage: Rscript rdsToMtx.R input.rds data.mtx genes.txt barcodes.txt")

data <- readRDS(args[1])
if (!((is.matrix(data) && is.numeric(data)) ||
      methods::is(data, "dMatrix") || methods::is(data, "iMatrix")))
    stop("Input must be a numeric matrix or Matrix object")

dimNames <- list(rownames(data), colnames(data))
if (is.null(dimNames[[1]]))
    dimNames[[1]] <- paste0("Gene_", seq_len(nrow(data)))
if (is.null(dimNames[[2]]))
    dimNames[[2]] <- paste0("Sample_", seq_len(ncol(data)))
if (any(vapply(dimNames, function(names)
    anyNA(names) || any(grepl("[\r\n]", names)), logical(1))))
    stop("Gene and sample names must not contain NA or line breaks")
data <- methods::as(Matrix::Matrix(data, sparse=TRUE), "generalMatrix")
data <- methods::as(data, "dMatrix")
data <- methods::as(data, "CsparseMatrix")
if (any(!is.finite(data@x)) || any(data@x < 0))
    stop("Input must contain only finite, non-negative values")

writeGeneralMtx <- function(data, path)
{
    output <- file(path, open="wt")
    on.exit(close(output))
    writeLines("%%MatrixMarket matrix coordinate real general", output)
    writeLines(sprintf("%d %d %d", nrow(data), ncol(data), length(data@x)), output)
    for (col in seq_len(ncol(data))) {
        start <- data@p[col] + 1L
        end <- data@p[col + 1L]
        if (start > end)
            next
        idx <- seq.int(start, end)
        values <- gsub("e+", "e", sprintf("%.17g", data@x[idx]), fixed=TRUE)
        writeLines(sprintf("%d %d %s", data@i[idx] + 1L, col, values), output)
    }
}
writeGeneralMtx(data, args[2])
writeLines(enc2utf8(dimNames[[1]]), args[3], useBytes=TRUE)
writeLines(enc2utf8(dimNames[[2]]), args[4], useBytes=TRUE)
