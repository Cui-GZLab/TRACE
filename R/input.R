#' Construct and validate TRACE input data
#'
#' @param expression_tpm Numeric gene-by-sample TPM matrix.
#' @param regulon_auc Numeric regulon-by-sample activity matrix.
#' @param sample_metadata A data frame containing sample identifiers and stages.
#'   Recognized columns include `sample_id`/`Sample`, `stage`/`Stage`, and
#'   `time`/`Time`. If no sample column is supplied, row names are used.
#' @param regulon_targets A data frame with regulator/regulon, target TF, and
#'   support-frequency columns. Standard names are `Regulon`, `TFs`, `Freq`.
#' @param tf_catalog Character vector of transcription-factor gene symbols, or a
#'   data frame whose first column contains these symbols.
#' @param stage_regulons Optional named list of stage-specific regulon target
#'   genes, as produced by the original pySCENIC processing workflow.
#' @param stages Ordered character vector of developmental stages.
#' @return An object of class `trace_data`. Samples are grouped by stage while
#'   retaining expression-matrix order within each stage.
#' @export
trace_data <- function(expression_tpm, regulon_auc, sample_metadata,
                       regulon_targets, tf_catalog, stage_regulons = NULL,
                       stages = trace_default_stages()) {
  expression_tpm <- .trace_matrix(expression_tpm, "expression_tpm")
  regulon_auc <- .trace_matrix(regulon_auc, "regulon_auc")
  if (!is.data.frame(sample_metadata)) .trace_abort("'sample_metadata' must be a data frame.")
  if (length(stages) < 2L || anyDuplicated(stages)) .trace_abort("'stages' must contain at least two unique ordered labels.")
  stages <- as.character(stages)

  sample_column <- .trace_column(sample_metadata, c("sample_id", "Sample", "sample"), required = FALSE)
  sample_id <- if (is.null(sample_column)) rownames(sample_metadata) else as.character(sample_metadata[[sample_column]])
  if (is.null(sample_id) || any(!nzchar(sample_id))) .trace_abort("Sample identifiers must be supplied in metadata or as row names.")
  stage_column <- .trace_column(sample_metadata, c("stage", "Stage"))
  stage <- as.character(sample_metadata[[stage_column]])
  time_column <- .trace_column(sample_metadata, c("time", "Time"), required = FALSE)
  time <- if (is.null(time_column)) match(stage, stages) else as.numeric(sample_metadata[[time_column]])
  metadata <- data.frame(sample_id = sample_id, stage = stage, time = time,
                         stringsAsFactors = FALSE, check.names = FALSE)
  if (anyDuplicated(metadata$sample_id)) .trace_abort("Duplicated sample identifiers in 'sample_metadata'.")
  if (any(!metadata$stage %in% stages)) {
    unknown <- unique(metadata$stage[!metadata$stage %in% stages])
    metadata <- metadata[metadata$stage %in% stages, , drop = FALSE]
    if (!nrow(metadata)) .trace_abort(paste0("No metadata stages match 'stages'. Unknown labels include: ", paste(utils::head(unknown), collapse = ", ")))
  }

  common <- Reduce(intersect, list(colnames(expression_tpm), colnames(regulon_auc), metadata$sample_id))
  # Preserve expression-matrix order within each stage, matching the reference
  # workflow. Alphabetical sample reordering can alter numerical optimization.
  common <- colnames(expression_tpm)[colnames(expression_tpm) %in% common]
  if (!length(common)) .trace_abort("No shared samples among expression, AUC, and metadata inputs.")
  metadata <- metadata[match(common, metadata$sample_id), , drop = FALSE]
  metadata <- metadata[order(match(metadata$stage, stages), method = "radix"), , drop = FALSE]
  common <- metadata$sample_id
  rownames(metadata) <- common
  expression_tpm <- expression_tpm[, common, drop = FALSE]
  regulon_auc <- regulon_auc[, common, drop = FALSE]

  if (!is.data.frame(regulon_targets)) .trace_abort("'regulon_targets' must be a data frame.")
  regulon_column <- .trace_column(regulon_targets, c("Regulon", "regulon", "regulator", "TF"))
  target_column <- .trace_column(regulon_targets, c("TFs", "target", "Target", "gene"))
  frequency_column <- .trace_column(regulon_targets, c("Freq", "frequency", "support_frequency"))
  targets <- data.frame(Regulon = as.character(regulon_targets[[regulon_column]]),
                        TFs = as.character(regulon_targets[[target_column]]),
                        Freq = as.numeric(regulon_targets[[frequency_column]]),
                        stringsAsFactors = FALSE)
  if (any(!nzchar(targets$Regulon)) || any(!nzchar(targets$TFs)) || any(!is.finite(targets$Freq))) {
    .trace_abort("'regulon_targets' contains invalid regulator, target, or frequency values.")
  }

  if (is.data.frame(tf_catalog) || is.matrix(tf_catalog)) tf_catalog <- tf_catalog[[1L]]
  tf_catalog <- unique(as.character(tf_catalog))
  if (!length(tf_catalog) || any(!nzchar(tf_catalog))) .trace_abort("'tf_catalog' must contain TF gene symbols.")
  if (!is.null(stage_regulons) && (!is.list(stage_regulons) || is.null(names(stage_regulons)))) {
    .trace_abort("'stage_regulons' must be a named list or NULL.")
  }

  structure(list(expression_tpm = expression_tpm,
                 regulon_auc = regulon_auc,
                 metadata = metadata,
                 regulon_targets = targets,
                 tf_catalog = tf_catalog,
                 stage_regulons = stage_regulons,
                 stages = stages), class = "trace_data")
}

#' @export
print.trace_data <- function(x, ...) {
  cat("TRACE input data\n")
  cat(sprintf("  Genes: %d; regulons: %d; samples: %d; stages: %d\n",
              nrow(x$expression_tpm), nrow(x$regulon_auc), ncol(x$expression_tpm), length(x$stages)))
  cat("  Stages:", paste(x$stages, collapse = ", "), "\n")
  invisible(x)
}
