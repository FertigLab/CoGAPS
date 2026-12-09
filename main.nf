process COGAPS {
  tag "$prefix"
  label 'process_high'
  label 'process_long'
  container params.container

  input:
    tuple val(meta), path(data_files), val(cparams)

  output:
    tuple val(meta), path("${prefix}/cogapsResult.rds"), emit: cogapsResult
    path  "versions.yml",                                emit: versions
    path  "${prefix}/params.yml",                        emit: cogaps_params

  script:
  mode = [cparams.sparse, cparams.distributed, cparams.nsets,
          cparams.nthreads, cparams.asynchronous_updates].join('').md5().substring(0,6)
  if (params.convert_to_mtx.toString().toLowerCase() == 'true')
    mode = [mode, 'mtx'].join('').md5().substring(0,6)
  prefix = task.ext.prefix ?: "${meta.id}/${cparams.niterations}-${cparams.npatterns}-${mode}"
  all_params = groovy.json.JsonOutput.toJson(cparams)
  """
  mkdir -p "${prefix}"
  Rscript -e 'library("CoGAPS");
      input_file <- "${data_files[0]}";
      input_format <- tools::file_ext(input_file);
      if (input_format == "rds") {
        sparse <- readRDS(input_file);
        data <- as.matrix(sparse);
        dim_names <- NULL;
      } else if (input_format == "mtx") {
        data <- input_file;
        input_dir <- dirname(input_file);
        dim_names <- list(
          readLines(file.path(input_dir, "genes.txt"), encoding="UTF-8"),
          readLines(file.path(input_dir, "barcodes.txt"), encoding="UTF-8"));
      } else {
        stop("Unsupported CoGAPS input file: ", input_file);
      };
      #avoid errors with distributed params
      dist_param <- NULL;
      if(!("$cparams.distributed" %in% c("null", "none", ""))){
        dist_param <- "$cparams.distributed"};
      params <- CogapsParams(seed=$cparams.seed,
                             nIterations = $cparams.niterations,
                             nPatterns = $cparams.npatterns,
                             sparseOptimization = as.logical($cparams.sparse),
                             distributed=dist_param);
      if (!is.null(dim_names)) {
        if (!is.null(dim_names[[1]])) params <- setParam(params, "geneNames", dim_names[[1]]);
        if (!is.null(dim_names[[2]])) params <- setParam(params, "sampleNames", dim_names[[2]]);
      };
      if (!(is.null(dist_param))){
        nsets <- $cparams.nsets;
        allow_cpus <- as.numeric($task.cpus);
        if( allow_cpus < 2){
          stop("Error: distributed mode requires at least 2 cpus")
        }
        if (nsets > allow_cpus){
          message("Warning: nsets is greater than available cpus. Setting nsets to ", allow_cpus);
        } 
        params <- setDistributedParams(params, nSets = min(nsets,allow_cpus));
      };
      cogapsResult <- CoGAPS(data = data, params = params,
                             nThreads = $cparams.nthreads,
                             asynchronousUpdates = as.logical($cparams.asynchronous_updates),
                             outputFrequency = 100);
      saveRDS(cogapsResult, file = "${prefix}/cogapsResult.rds")'

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        CoGAPS: \$(Rscript -e 'print(packageVersion("CoGAPS"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS

  echo '${all_params}' > "${prefix}/params.yml"
  """

  stub:
  mode = [cparams.sparse, cparams.distributed, cparams.nsets,
          cparams.nthreads, cparams.asynchronous_updates].join('').md5().substring(0,6)
  if (params.convert_to_mtx.toString().toLowerCase() == 'true')
    mode = [mode, 'mtx'].join('').md5().substring(0,6)
  prefix = task.ext.prefix ?: "${meta.id}/${cparams.niterations}-${cparams.npatterns}-${mode}"
  all_params = groovy.json.JsonOutput.toJson(cparams)
  """
  mkdir -p "${prefix}"
  touch "${prefix}/cogapsResult.rds"
  echo '${all_params}' > "${prefix}/params.yml"
  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        CoGAPS: \$(Rscript -e 'print(packageVersion("CoGAPS"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """

}

process COGAPS_RDS2MTX {
  tag "$meta.id"
  label 'process_medium'
  container params.container

  input:
    tuple val(meta), path(data)

  output:
    tuple val(meta), path("${prefix}/data.mtx"), path("${prefix}/genes.txt"), path("${prefix}/barcodes.txt"), emit: mtx
    path "versions.yml", emit: versions

  script:
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir -p "${prefix}"
  Rscript - <<'RSCRIPT'
  data <- readRDS("${data}")
  if (!((is.matrix(data) && is.numeric(data)) ||
        methods::is(data, "dMatrix") || methods::is(data, "iMatrix")))
      stop("Input must be a numeric matrix or Matrix object")

  dimNames <- list(rownames(data), colnames(data))
  if (is.null(dimNames[[1]]))
      dimNames[[1]] <- paste0("Gene_", seq_len(nrow(data)))
  if (is.null(dimNames[[2]]))
      dimNames[[2]] <- paste0("Sample_", seq_len(ncol(data)))
  if (any(vapply(dimNames, function(names)
      anyNA(names) || any(grepl("[\\r\\n]", names)), logical(1))))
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
          values <- format(data@x[idx], scientific=FALSE, digits=17,
              trim=TRUE, decimal.mark=".")
          writeLines(sprintf("%d %d %s", data@i[idx] + 1L, col, values), output)
      }
  }
  writeGeneralMtx(data, "${prefix}/data.mtx")
  writeLines(enc2utf8(dimNames[[1]]), "${prefix}/genes.txt", useBytes=TRUE)
  writeLines(enc2utf8(dimNames[[2]]), "${prefix}/barcodes.txt", useBytes=TRUE)
  RSCRIPT

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        Matrix: \$(Rscript -e 'print(packageVersion("Matrix"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """

  stub:
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir -p "${prefix}"
  touch "${prefix}/data.mtx" "${prefix}/genes.txt" "${prefix}/barcodes.txt" versions.yml
  """
}

process COGAPS_TENX2DGC {
  tag "$meta.id"
  label 'process_low'
  container 'docker.io/satijalab/seurat:5.0.0'

  input:
      tuple val(meta), path(data) 
  output:
      tuple val(meta), path("${prefix}/dgCMatrix.rds"), emit: dgCMatrix
      path "versions.yml"                             , emit: versions


  script:
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir "${prefix}"

  Rscript -e 'res <- Seurat::Read10X("$data/filtered_feature_bc_matrix/");
              saveRDS(res, file="${prefix}/dgCMatrix.rds")';

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seurat: \$(Rscript -e 'print(packageVersion("Seurat"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """

  stub:
  prefix = task.ext.prefix ?: "${meta.id}"

  """
  mkdir "${prefix}"
  touch "${prefix}/dgCMatrix.rds"

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        seurat: \$(Rscript -e 'print(packageVersion("Seurat"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """
}

process COGAPS_ADATA2DGC {
  tag "$meta.id"
  label 'process_medium'
  container 'docker.io/satijalab/seurat:5.0.0'

  input:
      tuple val(meta), path(data) 
  output:
      tuple val(meta), path("${prefix}/dgCMatrix.rds"), emit: dgCMatrix
      path "versions.yml"                             , emit: versions

  script:
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir "${prefix}"
  Rscript -e 'message("Reading", "$data");
              f <- hdf5r::h5file(filename = "$data", mode="r");
              enctype <- hdf5r::h5attributes(f[["X/"]])[["encoding-type"]];

              i <- hdf5r::readDataSet(f[["X/indices"]]);
              p <- hdf5r::readDataSet(f[["X/indptr"]]);
              x <- hdf5r::readDataSet(f[["X/data"]]);
              var_index <- hdf5r::h5attr(f[["var"]], "_index");
              obs_index <- hdf5r::h5attr(f[["obs"]], "_index");
              var <- hdf5r::readDataSet(f[[paste0("var/", var_index)]]);
              obs <- hdf5r::readDataSet(f[[paste0("obs/", obs_index)]]);

              message("Got", enctype, " ", length(var), "x", length(obs));

              if(enctype=="csr_matrix"){
                dimnames <- list(var, obs)
                transpose <- FALSE
              } else if (enctype=="csc_matrix"){
                dimnames <- list(obs, var)
                transpose <- TRUE
              } else {
                stop("Unknown encoding type")
              };
              message("Creating dgCMatrix");
              res <- Matrix::sparseMatrix(i=i, p=p, x=x, dims=lengths(dimnames),
                                          dimnames=dimnames, index1=FALSE, repr="C");

              if(transpose){
                res <- Matrix::t(res)
              }; 
              message("Saving dgCMatrix");
              saveRDS(res, file="${prefix}/dgCMatrix.rds")';

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hdf5r: \$(Rscript -e 'print(packageVersion("hdf5r"))' | awk '{print \$2}')
        Matrix: \$(Rscript -e 'print(packageVersion("Matrix"))' | awk '{print \$2}')
        Seurat: \$(Rscript -e 'print(packageVersion("Seurat"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """

  stub:
  def args = task.ext.args ?: ''
  prefix = task.ext.prefix ?: "${meta.id}"

  """
  mkdir "${prefix}"
  touch "${prefix}/dgCMatrix.rds"
  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hdf5r: \$(Rscript -e 'print(packageVersion("hdf5r"))' | awk '{print \$2}')
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """
}

process COGAPS_PREPROCESS {
  tag "$prefix"
  label 'process_medium'
  container params.container

  input:
    tuple val(meta), path(dgCMatrix)

  output:
    tuple val(meta), path("${prefix}/dgCMatrix.rds"),    emit: dgCMatrix
    path  "versions.yml",                                emit: versions

  script:
  def args = task.ext.args ?: ''
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir -p "${prefix}"
  Rscript -e 'library("Matrix");
      library("sparseMatrixStats")
      sparse <- readRDS("$dgCMatrix");

      #sparsity is
      message("sparsity: ", sum(sparse==0)/ (nrow(sparse)*ncol(sparse)));

      #drop rows with high zero counts
      message("dropping rows with <", ${params.min_nnz_in_rows}, " non-zero entries");
      nz <- rowSums(sparse != 0);
      sparse <- sparse[nz >= ${params.min_nnz_in_rows},];
      message("filtered to ", nrow(sparse), " columns of ", length(nz));

      #drop columns with high zero counts
      message("dropping columns with <", ${params.min_nnz_in_cols}, " non-zero entries");
      nz <- colSums(sparse != 0);
      sparse <- sparse[,nz >= ${params.min_nnz_in_cols}];
      message("filtered to ", ncol(sparse), " rows of ", length(nz));

      #resulting sparsity is
      message("sparsity: ", sum(sparse==0)/ (nrow(sparse)*ncol(sparse)));

      #select top N genes
      message("finding top ", ${params.n_top_genes}, " genes");
      vars <- rowVars(sparse);
      ngenes <- min(length(vars),${params.n_top_genes});
      top_genes <- order(vars, decreasing=TRUE)[1:ngenes];
      sparse <- sparse[top_genes,];
      message("selected top ", length(top_genes), " genes of ", length(vars));

      saveRDS(sparse, file = "${prefix}/dgCMatrix.rds")'

  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """

  stub:
  def args = task.ext.args ?: ''
  prefix = task.ext.prefix ?: "${meta.id}"
  """
  mkdir "${prefix}"
  touch "${prefix}/dgCMatrix.rds"
  cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(Rscript -e 'print(packageVersion("base"))' | awk '{print \$2}')
  END_VERSIONS
  """
}


//example workflow
workflow {
  def convertToMtx = params.convert_to_mtx.toString().toLowerCase()
  if (!(convertToMtx in ['true', 'false']))
    error "convert_to_mtx must be true or false"

  // input is either a samplesheet (CSV with columns sample,file) or a folder
  // that is searched for .h5ad and .rds files
  if (params.input.toString().toLowerCase().endsWith('.csv')) {
    ch_samples = channel.fromPath(params.input, checkIfExists: true)
      .splitCsv(header: true)
      .map { row ->
        if (!row.sample?.trim() || !row.file?.trim())
          error "Samplesheet rows need both 'sample' and 'file': ${row}"
        def f = file(row.file.trim(), checkIfExists: true)
        def name = f.getName().toLowerCase()
        if (!(name.endsWith('.h5ad') || name.endsWith('.rds')))
          error "Unsupported input for sample '${row.sample}': ${f} (expected .h5ad or .rds)"
        def sampleId = row.sample.trim()
        if (!(sampleId ==~ /[A-Za-z0-9._-]+/) || (sampleId in ['.', '..']) || sampleId.startsWith('-'))
          error "Invalid sample name '${sampleId}': use letters, digits, '.', '_' or '-'; no leading '-' or standalone '.'/'..'"
        tuple([id: sampleId], f)
      }
      .groupTuple()
      .map { meta, files ->
        if (files.size() != 1)
          error "Duplicate sample name in samplesheet: ${meta.id}"
        tuple(meta, files[0])
      }
      .branch { meta, f ->
        h5ad: f.getName().toLowerCase().endsWith('.h5ad')
        rds:  true
      }
    ch_adata = ch_samples.h5ad
    ch_rds   = ch_samples.rds
  } else {
    ch_adata = channel.fromPath("${params.input}/**.h5ad")
      .map {it -> tuple([id:it.getName().replace('.', '-')], it)}

    ch_rds = channel.fromPath("${params.input}/**.rds")
      .map {it -> tuple([id:it.getName().replace('.', '-')], it)}
  }

  //make a channel with desired pattern number
  def patterns = params.npatterns.split(',').collect {it -> it.toInteger() }
  ch_patterns = channel.from(patterns)

  //example channel with cparams
  ch_fixed_params = channel.of([seed: params.seed,
                                niterations: params.niterations, 
                                sparse: params.sparse, 
                                distributed: params.distributed, 
                                nsets:params.nsets, 
                                nthreads: params.nthreads, 
                                asynchronous_updates: params.asynchronous_updates])

  ch_cparams = ch_patterns
    .combine(ch_fixed_params)
    .map {it -> tuple([npatterns:it[0],
                       seed:it[1].seed,
                       niterations:it[1].niterations,
                       sparse:it[1].sparse,
                       distributed:it[1].distributed,
                       nsets:it[1].nsets,
                       nthreads:it[1].nthreads,
                       asynchronous_updates:it[1].asynchronous_updates]) }

  // convert adata to dgCMatrix
  COGAPS_ADATA2DGC(ch_adata)

  // preprocess dgCMatrix
  ch_preprocess = COGAPS_ADATA2DGC.out.dgCMatrix
    .map {it -> tuple(it[0], it[1]) }

  ch_preprocess = ch_preprocess.mix(ch_rds)
  
  COGAPS_PREPROCESS(ch_preprocess)

  // ch_cogaps_input of converted adatas and rdses
  if (convertToMtx == 'true') {
    COGAPS_RDS2MTX(COGAPS_PREPROCESS.out.dgCMatrix)
    ch_input = COGAPS_RDS2MTX.out.mtx
      .map { meta, data, genes, barcodes -> tuple(meta, [data, genes, barcodes]) }
  } else {
    ch_input = COGAPS_PREPROCESS.out.dgCMatrix
      .map { meta, data -> tuple(meta, [data]) }
  }

  // combine the two channels as input to CoGAPS
  ch_input = ch_input.combine(ch_cparams)

  COGAPS(ch_input)
}

//example:
//nextflow run main.nf --input tests/nextflow --outdir out -c nextflow.config -profile docker --max_memory 10GB --max_cpus 8
