#' Extract Impulse-curve time series for selected genes
#'
#' @param temporal A `trace_temporal` object.
#' @param genes Gene symbols to extract.
#' @param n_points Number of equally spaced fitted time points.
#' @return A `trace_series` object with genes in rows and ordered time points in
#'   columns.
#' @export
infer_impulse_series <- function(temporal, genes, n_points = 100) {
  if (!inherits(temporal, "trace_temporal")) .trace_abort("'temporal' must be a trace_temporal object.")
  .trace_require("ImpulseDE2", "Impulse-curve extraction")
  genes <- unique(genes)
  fits <- ImpulseDE2::get_lsModelFits(obj = temporal$object)$case
  missing <- setdiff(genes, names(fits))
  if (length(missing)) .trace_abort(paste0("No impulse fits for: ", paste(missing, collapse = ", ")))
  time_range <- range(ImpulseDE2::get_dfAnnotationProc(obj = temporal$object)$Time)
  time <- seq(time_range[1L], time_range[2L], length.out = n_points)
  values <- matrix(NA_real_, nrow = length(genes), ncol = length(time),
                   dimnames = list(genes, as.character(time)))
  for (gene in genes) {
    parameters <- fits[[gene]]$lsImpulseFit$vecImpulseParam
    values[gene, ] <- eval_impulse(parameters, time)
  }
  structure(list(values = values, time = time, mode = "impulse",
                 pseudotime = NULL, object = NULL), class = "trace_series")
}

#' Infer supervised pseudotime and order expression profiles
#'
#' @param data A `trace_data` object.
#' @param genes Gene symbols to retain in the returned expression matrix.
#' @param min_tpm Minimum TPM used for psupertime gene filtering.
#' @param min_samples Minimum samples above `min_tpm`.
#' @param keep_object Whether to return the complete psupertime object.
#' @return A `trace_series` object ordered by increasing supervised pseudotime.
#' @export
infer_psupertime_series <- function(data, genes, min_tpm = 5, min_samples = 3,
                                    keep_object = FALSE) {
  if (!inherits(data, "trace_data")) .trace_abort("'data' must be a trace_data object.")
  .trace_require("SingleCellExperiment", "supervised pseudotime inference")
  .trace_require("psupertime", "supervised pseudotime inference")
  expression <- data$expression_tpm
  keep <- rowSums(expression > min_tpm) >= min_samples
  filtered <- expression[keep, , drop = FALSE]
  if (!nrow(filtered)) .trace_abort("No genes passed the psupertime expression filter.")
  metadata <- data.frame(sample_id = data$metadata$sample_id,
                         stage = data$metadata$stage,
                         Time = data$metadata$time,
                         row.names = data$metadata$sample_id,
                         stringsAsFactors = FALSE)
  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = filtered, logcounts = log2(filtered + 1)),
    colData = metadata)
  model <- psupertime::psupertime(sce, metadata$Time, sel_genes = "all")
  projection <- model$proj_dt
  if (!all(c("cell_id", "psuper") %in% colnames(projection))) {
    .trace_abort("The psupertime result does not contain 'cell_id' and 'psuper' columns.")
  }
  projection <- projection[order(projection$psuper), , drop = FALSE]
  genes <- intersect(unique(genes), rownames(expression))
  if (!length(genes)) .trace_abort("None of the requested genes are present in the expression matrix.")
  values <- expression[genes, projection$cell_id, drop = FALSE]
  structure(list(values = values, time = projection$psuper, mode = "psupertime",
                 pseudotime = projection, object = if (keep_object) model else NULL),
            class = "trace_series")
}

.trace_standard_pairs <- function(edges) {
  if (!is.data.frame(edges)) .trace_abort("'edges' must be a data frame.")
  if (all(c("Regulon", "TFs") %in% colnames(edges))) {
    pairs <- data.frame(regulon = edges$Regulon, target = edges$TFs, stringsAsFactors = FALSE)
  } else if (all(c("regulon", "target") %in% colnames(edges))) {
    pairs <- data.frame(regulon = edges$regulon, target = edges$target, stringsAsFactors = FALSE)
  } else if (all(c("from", "to") %in% colnames(edges))) {
    pairs <- data.frame(regulon = edges$from, target = edges$to, stringsAsFactors = FALSE)
  } else {
    .trace_abort("Edge columns must be Regulon/TFs, regulon/target, or from/to.")
  }
  unique(pairs)
}

#' Test directed TF pairs for Granger-causal temporal prediction
#'
#' @param series A `trace_series` object or a genes-by-ordered-samples numeric
#'   matrix.
#' @param edges Directed TF pairs represented in the prioritized network.
#' @param max_lag Maximum lag evaluated by AIC.
#' @param p_cutoff Significance cutoff.
#' @param p_adjust Multiple-testing adjustment method passed to `p.adjust()`;
#'   `none` reproduces the nominal-P-value demo analysis.
#' @return A data frame of Granger-test statistics. These values describe
#'   temporal predictive relationships and are not standalone evidence of direct
#'   physical regulation.
#' @export
test_granger_network <- function(series, edges, max_lag, p_cutoff = 0.05,
                                 p_adjust = c("none", "BH", "bonferroni", "holm")) {
  .trace_require("vars", "lag-order selection")
  .trace_require("lmtest", "Granger-causality testing")
  p_adjust <- match.arg(p_adjust)
  values <- if (inherits(series, "trace_series")) series$values else series
  if (is.data.frame(values)) values <- as.matrix(values)
  if (!is.matrix(values) || !is.numeric(values) || is.null(rownames(values))) {
    .trace_abort("'series' must provide a numeric genes-by-time matrix with gene row names.")
  }
  if (length(max_lag) != 1L || !is.finite(max_lag) || max_lag < 1) .trace_abort("'max_lag' must be a positive integer.")
  max_lag <- as.integer(max_lag)
  pairs <- .trace_standard_pairs(edges)
  results <- vector("list", nrow(pairs))

  for (i in seq_len(nrow(pairs))) {
    regulator <- as.character(pairs$regulon[i])
    target <- as.character(pairs$target[i])
    if (!regulator %in% rownames(values) || !target %in% rownames(values)) {
      results[[i]] <- data.frame(regulon = regulator, target = target, lag = NA_integer_,
                                 Df = NA_real_, Fval = NA_real_, Pval = NA_real_,
                                 cor = NA_real_, status = "missing_gene", stringsAsFactors = FALSE)
      next
    }
    X <- as.numeric(values[regulator, ])
    Y <- as.numeric(values[target, ])
    correlation <- stats::cor(X, Y)
    data_matrix <- cbind(X, Y)
    best_lag <- 0L
    best_aic <- Inf
    for (lag in seq_len(max_lag)) {
      aic <- tryCatch({
        model <- vars::VAR(data_matrix, p = lag)
        stats::AIC(model)
      }, error = function(e) NA_real_)
      if (is.finite(aic) && aic < best_aic) {
        best_aic <- aic
        best_lag <- lag
      }
    }
    test <- if (best_lag > 0L) tryCatch(lmtest::grangertest(Y ~ X, order = best_lag), error = function(e) NULL) else NULL
    if (is.null(test)) {
      results[[i]] <- data.frame(regulon = regulator, target = target, lag = best_lag,
                                 Df = NA_real_, Fval = NA_real_, Pval = NA_real_, cor = correlation,
                                 status = "test_failed", stringsAsFactors = FALSE)
    } else {
      results[[i]] <- data.frame(regulon = regulator, target = target, lag = best_lag,
                                 Df = test$Df[2L], Fval = test[2L, 3L], Pval = test[2L, 4L],
                                 cor = correlation, status = "ok", stringsAsFactors = FALSE)
    }
  }
  output <- do.call(rbind, results)
  output$Pval.adj <- if (p_adjust == "none") output$Pval else stats::p.adjust(output$Pval, method = p_adjust)
  output$strength <- -log10(output$Pval.adj)
  output$significant <- is.finite(output$Pval.adj) & output$Pval.adj < p_cutoff
  rownames(output) <- NULL
  output
}
