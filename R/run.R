#' Run the complete TRACE workflow
#'
#' @param data A `trace_data` object.
#' @param alpha,beta,gamma Link-scoring parameters.
#' @param score_mode Formula used for the regulon-activity contribution.
#' @param top_n Number of perturbation-prioritized regulators per stage.
#' @param perturbation_mode Indexing behavior used for perturbation scoring;
#'   `demo` reproduces the reference scripts and `robust` handles incomplete
#'   target sets by their actual first-order target.
#' @param chain_set Complete chains used for frequency recalculation and
#'   perturbation scoring. `all` reproduces the supplied demo; `above_mean`
#'   restricts the analysis to chains scoring above the mean complete-chain score.
#' @param time_series Temporal representation used for Granger testing.
#' @param max_lag Maximum lag for AIC selection. Defaults to 24 for Impulse
#'   curves and `round(2 * mean(samples per stage))` for supervised pseudotime.
#' @param n_cores Processes passed to ImpulseDE2.
#' @param impulse_result Optional precomputed ImpulseDE2 result.
#' @param keep_intermediates Whether to retain large model, chain, and series
#'   objects in the returned object.
#' @return A `TRACEfit` object containing the prioritized regulators, candidate
#'   network, perturbation scores, and Granger-test results.
#' @export
run_TRACE <- function(data, alpha = 1, beta = 1, gamma = 10,
                      score_mode = c("power", "linear"), top_n = 5,
                      perturbation_mode = c("demo", "robust"),
                      chain_set = c("all", "above_mean"),
                      time_series = c("impulse", "psupertime"),
                      max_lag = NULL, n_cores = 1, impulse_result = NULL,
                      keep_intermediates = FALSE) {
  if (!inherits(data, "trace_data")) .trace_abort("'data' must be a trace_data object.")
  score_mode <- match.arg(score_mode)
  perturbation_mode <- match.arg(perturbation_mode)
  chain_set <- match.arg(chain_set)
  time_series <- match.arg(time_series)
  temporal <- fit_temporal_dynamics(data, n_cores = n_cores, impulse_result = impulse_result)
  dynamic_tfs <- summarize_dynamic_tfs(temporal, data)
  links <- build_regulon_links(dynamic_tfs, data, compatibility = perturbation_mode)
  scored_links <- score_regulon_links(links, alpha = alpha, beta = beta,
                                      gamma = gamma, score_mode = score_mode)
  chain_object <- build_dynamic_chains(scored_links, data$stages,
                                       compatibility = perturbation_mode)
  selected_chains <- if (chain_set == "all") chain_object$chains else chain_object$above_mean
  if (!nrow(selected_chains)) .trace_abort("No complete chains are available for perturbation scoring.")
  chain_frequencies <- recalculate_chain_frequencies(selected_chains, data$stages,
                                                      compatibility = perturbation_mode)
  perturbation <- calculate_perturbation(chain_frequencies, data$stages,
                                         compatibility = perturbation_mode)
  key_regulators <- select_key_regulators(perturbation, top_n = top_n, stages = data$stages,
                                          complete_only = perturbation_mode == "demo")
  key_edges <- select_key_edges(scored_links, key_regulators, data$stages)
  network_edges <- as_trace_edges(key_edges)
  genes <- unique(c(key_edges$Regulon, key_edges$TFs))
  if (!length(genes)) .trace_abort("No edges connect the prioritized regulators.")

  if (time_series == "impulse") {
    series <- infer_impulse_series(temporal, genes)
    if (is.null(max_lag)) max_lag <- 24L
  } else {
    series <- infer_psupertime_series(data, genes, keep_object = keep_intermediates)
    if (is.null(max_lag)) max_lag <- as.integer(round(2 * mean(table(data$metadata$stage))))
  }
  granger <- test_granger_network(series, key_edges, max_lag = max_lag)

  result <- list(dynamic_tfs = dynamic_tfs,
                 perturbation = perturbation,
                 key_regulators = key_regulators,
                 key_edges = key_edges,
                 network_edges = network_edges,
                 granger = granger,
                 mean_chain_score = chain_object$mean_score,
                 parameters = list(alpha = alpha, beta = beta, gamma = gamma,
                                   score_mode = score_mode, top_n = top_n,
                                   perturbation_mode = perturbation_mode,
                                   chain_set = chain_set, time_series = time_series,
                                   max_lag = max_lag, stages = data$stages),
                 session_info = utils::sessionInfo(),
                 call = match.call())
  if (keep_intermediates) {
    result$temporal <- temporal
    result$scored_links <- scored_links
    result$chains <- chain_object
    result$chain_frequencies <- chain_frequencies
    result$series <- series
  }
  class(result) <- "TRACEfit"
  result
}

#' @export
print.TRACEfit <- function(x, ...) {
  cat("TRACE model fit\n")
  cat(sprintf("  Stages: %d; prioritized regulators: %d; candidate edges: %d\n",
              length(x$parameters$stages), nrow(x$key_regulators), nrow(x$key_edges)))
  tested <- sum(x$granger$status == "ok")
  significant <- sum(x$granger$significant, na.rm = TRUE)
  cat(sprintf("  Granger-tested pairs: %d; significant pairs: %d\n", tested, significant))
  cat("  Time series:", x$parameters$time_series, "; score mode:", x$parameters$score_mode, "\n")
  invisible(x)
}

#' Export the principal TRACE result tables
#'
#' @param fit A `TRACEfit` object.
#' @param directory Output directory, created if necessary.
#' @param significant_only Whether to export only significant Granger edges.
#' @return Invisibly, the paths of the exported CSV files.
#' @export
export_trace_results <- function(fit, directory, significant_only = FALSE) {
  if (!inherits(fit, "TRACEfit")) .trace_abort("'fit' must be a TRACEfit object.")
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  granger <- if (significant_only) fit$granger[fit$granger$significant %in% TRUE, , drop = FALSE] else fit$granger
  paths <- file.path(directory, c("perturbation_scores.csv", "key_regulators.csv",
                                  "key_edges.csv", "network_edges.csv", "granger_results.csv"))
  utils::write.csv(fit$perturbation, paths[1L], row.names = FALSE)
  utils::write.csv(fit$key_regulators, paths[2L], row.names = FALSE)
  utils::write.csv(fit$key_edges, paths[3L], row.names = FALSE)
  utils::write.csv(fit$network_edges, paths[4L], row.names = FALSE)
  utils::write.csv(granger, paths[5L], row.names = FALSE)
  invisible(paths)
}
