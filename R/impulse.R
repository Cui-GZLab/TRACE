#' Evaluate an ImpulseDE2 impulse model
#'
#' @param parameters Six impulse-model parameters in ImpulseDE2 order.
#' @param timepoints Numeric time points at which to evaluate the model.
#' @return A numeric vector of fitted values.
#' @export
eval_impulse <- function(parameters, timepoints) {
  if (length(parameters) != 6L) .trace_abort("'parameters' must contain six impulse-model values.")
  value <- vapply(timepoints, function(t) {
    (1 / parameters[3L]) *
      (parameters[2L] + (parameters[3L] - parameters[2L]) *
         (1 / (1 + exp(-parameters[1L] * (t - parameters[5L]))))) *
      (parameters[4L] + (parameters[3L] - parameters[4L]) *
         (1 / (1 + exp(parameters[1L] * (t - parameters[6L])))))
  }, numeric(1))
  value[value < 10^(-10)] <- 10^(-10)
  value
}

#' Fit temporal expression dynamics with ImpulseDE2
#'
#' @param data A `trace_data` object.
#' @param adjusted_p_cutoff Adjusted P-value cutoff for dynamic genes.
#' @param min_value Minimum transformed expression used for gene filtering.
#' @param min_samples Minimum number of samples above `min_value`.
#' @param n_cores Number of processes passed to ImpulseDE2.
#' @param impulse_result Optional existing ImpulseDE2 result object, used to skip
#'   refitting while applying the same downstream filters.
#' @return A `trace_temporal` object.
#' @export
fit_temporal_dynamics <- function(data, adjusted_p_cutoff = 0.001,
                                  min_value = 10, min_samples = 5,
                                  n_cores = 1, impulse_result = NULL) {
  if (!inherits(data, "trace_data")) .trace_abort("'data' must be a trace_data object.")
  .trace_require("ImpulseDE2", "temporal modelling")
  log_expression <- log1p(data$expression_tpm)
  counts <- round(log_expression * 10)
  keep <- rowSums(counts > min_value) >= min_samples
  counts <- counts[keep, , drop = FALSE]
  if (!nrow(counts)) .trace_abort("No genes passed the transformed-expression filter.")
  annotation <- data.frame(Stage = data$metadata$stage,
                           Sample = data$metadata$sample_id,
                           Time = data$metadata$time,
                           Condition = "case",
                           stringsAsFactors = FALSE,
                           row.names = data$metadata$sample_id)

  if (is.null(impulse_result)) {
    impulse_result <- ImpulseDE2::runImpulseDE2(
      matCountData = as.matrix(counts),
      dfAnnotation = annotation,
      boolCaseCtrl = FALSE,
      vecConfounders = NULL,
      scaNProc = n_cores)
  }
  results <- impulse_result@dfImpulseDE2Results
  significant <- results[is.finite(results$padj) & results$padj < adjusted_p_cutoff, , drop = FALSE]
  dynamic_tfs <- intersect(significant$Gene, data$tf_catalog)
  structure(list(object = impulse_result,
                 results = results,
                 significant_genes = significant$Gene,
                 dynamic_tfs = dynamic_tfs,
                 log_expression = log_expression,
                 counts = counts,
                 annotation = annotation,
                 stages = data$stages,
                 parameters = list(adjusted_p_cutoff = adjusted_p_cutoff,
                                   min_value = min_value,
                                   min_samples = min_samples)), class = "trace_temporal")
}

.trace_auc_for_tf <- function(auc, metadata, tf, stage, stages) {
  stage_index <- match(stage, stages)
  source_stage <- if (stage_index == length(stages)) stages[stage_index - 1L] else stage
  prefix <- paste0(tf, "__", source_stage)
  rows <- which(startsWith(rownames(auc), prefix))
  if (length(rows) != 1L) return(0)
  samples <- metadata$sample_id[metadata$stage == stage]
  if (!length(samples)) return(0)
  mean(auc[rows, samples, drop = TRUE])
}

#' Summarize fitted TF expression, temporal change, and regulon activity
#'
#' @param temporal A `trace_temporal` object returned by
#'   `fit_temporal_dynamics()`.
#' @param data The matching `trace_data` object.
#' @param fit_density Number of fitted points per developmental stage.
#' @param slope_window Half-width of the local window used for slope fitting.
#' @param expression_window Half-width of the local expression-averaging window.
#' @return A data frame with `Gene`, `Stage`, `Exp.ave`, `Auc.ave`, and `Change`.
#' @export
summarize_dynamic_tfs <- function(temporal, data, fit_density = 10,
                                  slope_window = 0.5, expression_window = 0.2) {
  if (!inherits(temporal, "trace_temporal") || !inherits(data, "trace_data")) {
    .trace_abort("'temporal' and 'data' must be trace_temporal and trace_data objects.")
  }
  .trace_require("ImpulseDE2", "impulse-curve extraction")
  genes <- temporal$dynamic_tfs
  if (!length(genes)) .trace_abort("No dynamic transcription factors were identified.")
  stages <- data$stages
  time_range <- range(ImpulseDE2::get_dfAnnotationProc(obj = temporal$object)$Time)
  fit_time <- seq(time_range[1L], time_range[2L], length.out = fit_density * length(stages))
  model_fits <- ImpulseDE2::get_lsModelFits(obj = temporal$object)$case
  output <- vector("list", length(genes))

  for (gene_index in seq_along(genes)) {
    gene <- genes[gene_index]
    parameters <- model_fits[[gene]]$lsImpulseFit$vecImpulseParam
    if (is.null(parameters)) .trace_abort(sprintf("No case impulse fit was found for TF '%s'.", gene))
    fitted <- eval_impulse(parameters, fit_time) / 10
    rows <- vector("list", length(stages))
    for (stage_index in seq_along(stages)) {
      stage <- stages[stage_index]
      t <- stage_index
      slope_data <- fitted[fit_time > t - slope_window & fit_time < t + slope_window]
      slope_time <- fit_time[fit_time > t - slope_window & fit_time < t + slope_window]
      slope <- if (length(slope_time) >= 2L) unname(stats::coef(stats::lm(slope_data ~ slope_time))[2L]) else NA_real_
      expression_value <- mean(fitted[fit_time > t - expression_window & fit_time < t + expression_window])
      rows[[stage_index]] <- data.frame(Gene = gene, Stage = stage,
                                        Exp.ave = expression_value,
                                        Auc.ave = .trace_auc_for_tf(data$regulon_auc, data$metadata, gene, stage, stages),
                                        Change = slope, stringsAsFactors = FALSE)
    }
    output[[gene_index]] <- do.call(rbind, rows)
  }
  do.call(rbind, output)
}
