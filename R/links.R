#' Build stage-adjacent regulon--TF candidate links
#'
#' @param dynamic_tfs TF-level summary returned by `summarize_dynamic_tfs()`.
#' @param data A matching `trace_data` object.
#' @param min_regulon_support Minimum support frequency for regulon--target
#'   annotation; the demo workflow uses `Freq > 1`.
#' @param compatibility `demo` preserves the reference script's merge and
#'   per-target ordering; `robust` retains the direct input-oriented ordering.
#' @return A data frame of candidate links and their temporal features.
#' @export
build_regulon_links <- function(dynamic_tfs, data, min_regulon_support = 1,
                                compatibility = c("demo", "robust")) {
  compatibility <- match.arg(compatibility)
  required <- c("Gene", "Stage", "Exp.ave", "Auc.ave", "Change")
  if (!is.data.frame(dynamic_tfs) || !all(required %in% colnames(dynamic_tfs))) {
    .trace_abort("'dynamic_tfs' must contain Gene, Stage, Exp.ave, Auc.ave, and Change columns.")
  }
  if (!inherits(data, "trace_data")) .trace_abort("'data' must be a trace_data object.")
  dynamic_tfs <- dynamic_tfs[is.finite(dynamic_tfs$Auc.ave) & dynamic_tfs$Auc.ave > 0, , drop = FALSE]
  targets <- data$regulon_targets[is.finite(data$regulon_targets$Freq) & data$regulon_targets$Freq > min_regulon_support, , drop = FALSE]
  stages <- data$stages
  output <- vector("list", length(stages) - 1L)

  for (i in seq_len(length(stages) - 1L)) {
    pre <- stages[i]
    nex <- stages[i + 1L]
    upstream <- dynamic_tfs[dynamic_tfs$Stage == pre, , drop = FALSE]
    downstream <- dynamic_tfs[dynamic_tfs$Stage == nex, , drop = FALSE]
    links <- targets[targets$Regulon %in% upstream$Gene & targets$TFs %in% downstream$Gene, , drop = FALSE]
    if (!nrow(links)) {
      output[[i]] <- NULL
      next
    }
    downstream_index <- match(links$TFs, downstream$Gene)
    upstream_index <- match(links$Regulon, upstream$Gene)
    links$pre <- pre
    links$nex <- nex
    links$Exp.ave <- downstream$Exp.ave[downstream_index]
    links$Auc.ave <- upstream$Auc.ave[upstream_index]
    links$Change <- downstream$Change[downstream_index]
    frequency <- table(links$TFs)
    links$Freq.tf <- as.integer(frequency[links$TFs])
    links <- links[order(links$TFs, links$Regulon, method = "radix"), , drop = FALSE]
    output[[i]] <- links[, c("Regulon", "Freq", "TFs", "Freq.tf", "pre", "nex",
                             "Exp.ave", "Auc.ave", "Change"), drop = FALSE]
  }
  output <- do.call(rbind, output)
  if (is.null(output) || !nrow(output)) .trace_abort("No candidate regulon--TF links passed the filters.")
  output$Exp.scale <- 0
  for (gene in unique(output$TFs)) {
    index <- output$TFs == gene
    output$Exp.scale[index] <- .trace_minmax(output$Exp.ave[index])
  }
  if (compatibility == "demo") {
    output <- do.call(rbind, lapply(unique(output$TFs), function(gene) output[output$TFs == gene, , drop = FALSE]))
  }
  rownames(output) <- NULL
  output[, c("Regulon", "Freq", "TFs", "Freq.tf", "pre", "nex", "Exp.ave",
             "Exp.scale", "Auc.ave", "Change")]
}

#' Score candidate links and select downstream targets
#'
#' @param links Candidate links returned by `build_regulon_links()`.
#' @param alpha Weight of absolute local temporal change.
#' @param beta Weight of min--max-scaled target expression.
#' @param gamma Regulon-activity parameter.
#' @param score_mode `power` reproduces the demo formula `gamma^AUC`;
#'   `linear` implements `gamma * AUC` as described in the Methods draft.
#' @param min_target_support Minimum number of upstream regulons supporting a TF.
#' @param n_targets Maximum number of targets retained per upstream regulon and
#'   stage transition.
#' @return The scored links with a logical `selected` column.
#' @export
score_regulon_links <- function(links, alpha = 1, beta = 1, gamma = 10,
                                score_mode = c("power", "linear"),
                                min_target_support = 2, n_targets = 2) {
  score_mode <- match.arg(score_mode)
  if (!is.data.frame(links) || !all(c("Regulon", "TFs", "Freq.tf", "pre", "nex", "Exp.scale", "Auc.ave", "Change") %in% colnames(links))) {
    .trace_abort("'links' does not contain the required candidate-link columns.")
  }
  links <- links[is.finite(links$Freq.tf) & links$Freq.tf >= min_target_support, , drop = FALSE]
  if (!nrow(links)) .trace_abort("No links remain after applying 'min_target_support'.")
  links$Change.adj <- pmax(abs(links$Change), 0.01)
  regulon_component <- if (score_mode == "power") gamma^links$Auc.ave else gamma * links$Auc.ave
  links$Score <- alpha * links$Change.adj + beta * links$Exp.scale + regulon_component
  links$selected <- FALSE
  group <- paste(links$pre, links$nex, links$Regulon, sep = "\r")
  for (current in unique(group)) {
    index <- which(group == current)
    index <- index[order(-links$Score[index], links$TFs[index], method = "radix")]
    retain <- if (length(index) >= 2L && links$Score[index[2L]] > 0) seq_len(min(n_targets, length(index))) else 1L
    links$selected[index[retain]] <- TRUE
  }
  rownames(links) <- NULL
  links
}

#' Recursively connect selected links into complete dynamic chains
#'
#' @param scored_links Output of `score_regulon_links()`.
#' @param stages Ordered developmental stages.
#' @param compatibility `demo` uses the reference script's sorted recursive
#'   merges; `robust` retains merge input order.
#' @return A `trace_chains` object containing all complete chains, chains with
#'   above-mean total scores, and the mean complete-chain score.
#' @export
build_dynamic_chains <- function(scored_links, stages,
                                 compatibility = c("demo", "robust")) {
  compatibility <- match.arg(compatibility)
  if (!is.data.frame(scored_links) || !"selected" %in% colnames(scored_links)) {
    .trace_abort("'scored_links' must be the output of score_regulon_links().")
  }
  selected <- scored_links[scored_links$selected, , drop = FALSE]
  features <- c("Exp.ave", "Change", "Auc.ave", "Freq.tf", "Exp.scale", "Change.adj", "Score")
  first <- selected[selected$pre == stages[1L] & selected$nex == stages[2L], , drop = FALSE]
  if (!nrow(first)) .trace_abort("No selected links are available for the first stage transition.")
  chains <- data.frame(first$Regulon, first$TFs, stringsAsFactors = FALSE)
  colnames(chains) <- stages[1:2]
  for (feature in features) chains[[paste0(feature, "_0")]] <- first[[feature]]

  if (length(stages) > 2L) {
    for (i in 2:(length(stages) - 1L)) {
      current <- selected[selected$pre == stages[i] & selected$nex == stages[i + 1L], , drop = FALSE]
      if (!nrow(current)) .trace_abort(sprintf("No selected links are available for transition %s -> %s.", stages[i], stages[i + 1L]))
      chains <- merge(chains, current, by.x = stages[i], by.y = "Regulon",
                      all = FALSE, sort = compatibility == "demo")
      if (!nrow(chains)) .trace_abort(sprintf("No complete chains remain after transition %s -> %s.", stages[i], stages[i + 1L]))
      chains[[stages[i + 1L]]] <- chains$TFs
      chains$TFs <- NULL
      chains$pre <- NULL
      chains$nex <- NULL
      for (feature in features) {
        chains[[paste0(feature, "_", i - 1L)]] <- chains[[feature]]
        chains[[feature]] <- NULL
      }
    }
  }
  score_columns <- grep("^Score_[0-9]+$", colnames(chains), value = TRUE)
  chains$Score.all <- rowSums(chains[, score_columns, drop = FALSE])
  mean_score <- mean(chains$Score.all, na.rm = TRUE)
  above_mean <- chains[is.finite(chains$Score.all) & chains$Score.all > mean_score, , drop = FALSE]
  rownames(chains) <- NULL
  rownames(above_mean) <- NULL
  structure(list(chains = chains, above_mean = above_mean, mean_score = mean_score,
                 stages = stages), class = "trace_chains")
}

#' Recalculate target frequencies across complete chains
#'
#' @param chains A chain data frame or a `trace_chains` object.
#' @param stages Ordered stage columns present in `chains`.
#' @param compatibility `demo` reproduces the sequential merges and resulting row
#'   order of the reference script; `robust` computes identical frequencies by
#'   direct lookup without making downstream results dependent on row order.
#' @return The input chains with full-chain and min--max-normalized target
#'   frequencies for every stage transition.
#' @export
recalculate_chain_frequencies <- function(chains, stages,
                                          compatibility = c("demo", "robust")) {
  compatibility <- match.arg(compatibility)
  if (inherits(chains, "trace_chains")) chains <- chains$chains
  if (!is.data.frame(chains) || !all(stages %in% colnames(chains))) {
    .trace_abort("'chains' must be a data frame containing every stage column.")
  }
  output <- chains
  for (i in seq_len(length(stages) - 1L)) {
    pair <- unique(chains[, stages[i:(i + 1L)], drop = FALSE])
    frequency <- table(pair[[stages[i + 1L]]])
    suffix <- i - 1L
    if (compatibility == "demo") {
      frequency_frame <- data.frame(target = names(frequency), value = as.numeric(frequency),
                                    stringsAsFactors = FALSE)
      colnames(frequency_frame) <- c(stages[i + 1L], paste0("Freq.tf.fullchain_", suffix))
      output <- merge(output, frequency_frame, by = stages[i + 1L])
    } else {
      values <- as.numeric(frequency[chains[[stages[i + 1L]]]])
      output[[paste0("Freq.tf.fullchain_", suffix)]] <- values
      output[[paste0("Norm.Freq.tf.fullchain_", suffix)]] <- .trace_minmax(values)
    }
  }
  if (compatibility == "demo") {
    for (i in seq_len(length(stages) - 1L)) {
      column <- paste0("Freq.tf.fullchain_", i - 1L)
      output[[paste0("Norm.", column)]] <- .trace_minmax(output[[column]])
    }
  }
  output
}
