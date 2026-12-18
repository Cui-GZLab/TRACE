#' Calculate first- and second-order in silico perturbation scores
#'
#' @param chain_frequencies Complete chains augmented by
#'   `recalculate_chain_frequencies()`.
#' @param stages Ordered developmental stages.
#' @param compatibility `demo` reproduces the original indexing behavior for
#'   incomplete two-by-two target sets and single-target regulators; `robust`
#'   assigns second-order contributions by their actual first-order target,
#'   always returns the available target for single-target regulators, and does
#'   not carry forward a previous target when importance is undefined.
#' @return A data frame containing stage, regulator, perturbation score, the
#'   highest-importance first-order target, and that target's importance.
#' @export
calculate_perturbation <- function(chain_frequencies, stages,
                                   compatibility = c("demo", "robust")) {
  compatibility <- match.arg(compatibility)
  if (!is.data.frame(chain_frequencies) || !all(stages %in% colnames(chain_frequencies))) {
    .trace_abort("'chain_frequencies' must contain every ordered stage column.")
  }
  if (length(stages) < 2L) .trace_abort("At least two stages are required.")
  results <- list()
  result_index <- 0L
  target <- NA_character_
  importance <- NA_real_
  last_transition <- length(stages) - 1L

  for (stage_index in seq_along(stages)) {
    stage <- stages[stage_index]
    regulators <- unique(chain_frequencies[[stage]])
    for (regulator in regulators) {
      subset <- chain_frequencies[chain_frequencies[[stage]] == regulator, , drop = FALSE]
      if (!nrow(subset)) next

      if (stage_index == length(stages)) {
        incoming <- stage_index - 2L
        frequency <- .trace_feature(subset, "Norm.Freq.tf.fullchain", incoming)[1L]
        expression <- .trace_feature(subset, "Exp.scale", incoming)[1L]
        score <- frequency * expression
        target <- "None"
        importance <- 0
      } else {
        leaving <- stage_index - 1L
        activity <- .trace_numeric_unique(.trace_feature(subset, "Auc.ave", leaving),
                                          paste(regulator, stage, "regulon activity"))
        incoming_frequency <- if (stage_index == 1L) 1 else {
          .trace_numeric_unique(.trace_feature(subset, "Norm.Freq.tf.fullchain", leaving - 1L),
                                paste(regulator, stage, "incoming frequency"))
        }
        alpha <- activity * incoming_frequency
        next_stage <- stages[stage_index + 1L]
        first <- unique(data.frame(
          target = subset[[next_stage]],
          expression = .trace_feature(subset, "Exp.scale", leaving),
          frequency = .trace_feature(subset, "Norm.Freq.tf.fullchain", leaving),
          stringsAsFactors = FALSE))
        first <- first[order(first$target, method = "radix"), , drop = FALSE]
        if (nrow(first) > 2L) first <- first[seq_len(2L), , drop = FALSE]
        first_contribution <- first$expression * first$frequency
        second_contribution <- rep(0, nrow(first))
        beta <- rep(0, nrow(first))

        if (leaving + 1L < last_transition) {
          following_stage <- stages[stage_index + 2L]
          target_activity <- .trace_feature(subset, "Auc.ave", leaving + 1L)
          for (j in seq_len(nrow(first))) {
            rows <- subset[[next_stage]] == first$target[j]
            activities <- unique(target_activity[rows])
            activities <- activities[is.finite(activities)]
            if (length(activities) != 1L) .trace_abort(sprintf("Could not determine target regulon activity for %s -> %s.", regulator, first$target[j]))
            beta[j] <- first$frequency[j] * activities[1L]
            second <- unique(data.frame(
              target = subset[[following_stage]][rows],
              expression = .trace_feature(subset, "Exp.scale", leaving + 1L)[rows],
              frequency = .trace_feature(subset, "Norm.Freq.tf.fullchain", leaving + 1L)[rows],
              stringsAsFactors = FALSE))
            second <- second[order(second$target, method = "radix"), , drop = FALSE]
            if (nrow(second) > 2L) second <- second[seq_len(2L), , drop = FALSE]
            second_contribution[j] <- sum(second$expression * second$frequency)
          }
          if (compatibility == "demo") {
            second_all <- unique(data.frame(
              first_target = subset[[next_stage]],
              second_target = subset[[following_stage]],
              expression = .trace_feature(subset, "Exp.scale", leaving + 1L),
              frequency = .trace_feature(subset, "Norm.Freq.tf.fullchain", leaving + 1L),
              stringsAsFactors = FALSE))
            second_all <- second_all[order(second_all$first_target, method = "radix"), , drop = FALSE]
            products <- second_all$expression * second_all$frequency
            if (nrow(first) == 1L) {
              second_contribution <- sum(products[1:2])
            } else if (nrow(second_all) == 4L) {
              second_contribution <- c(sum(products[1:2]), sum(products[3:4]))
            } else {
              second_contribution <- c(sum(products[1:2]), 0)
            }
          }
        }
        target_importance <- first_contribution + alpha * beta * second_contribution
        score <- alpha * sum(first_contribution) + alpha * sum(beta * second_contribution)
        if (compatibility == "demo") {
          second_importance <- if (length(target_importance) == 1L) 0 else target_importance[2L]
          comparison <- target_importance[1L] > second_importance
          # In the demo, scalar ifelse(NA, ...) performs no assignment. The
          # previous target and importance therefore remain in the loop.
          if (!is.na(comparison)) {
            if (comparison) {
              target <- first$target[1L]
              importance <- target_importance[1L]
            } else if (length(target_importance) == 1L) {
              target <- NA_character_
              importance <- 0
            } else {
              target <- first$target[2L]
              importance <- target_importance[2L]
            }
          }
        } else {
          best <- if (length(target_importance) == 1L) 1L else if (target_importance[1L] > target_importance[2L]) 1L else 2L
          target <- first$target[best]
          importance <- target_importance[best]
        }
      }
      result_index <- result_index + 1L
      results[[result_index]] <- data.frame(Stage = stage, TFs = regulator,
                                            perturb.score = score, Target1 = target,
                                            T1importance = importance,
                                            stringsAsFactors = FALSE)
    }
  }
  output <- do.call(rbind, results)
  output <- output[order(-output$perturb.score, output$Stage, output$TFs, method = "radix"), , drop = FALSE]
  rownames(output) <- NULL
  output
}

#' Select top-scoring regulators at each developmental stage
#'
#' @param perturbation Output of `calculate_perturbation()`.
#' @param top_n Number of regulators retained per stage.
#' @param stages Optional stage order used in the output.
#' @param complete_only Whether to remove perturbation rows containing missing
#'   values before ranking. This reproduces the original demo's `na.omit()` step.
#' @return A data frame of prioritized regulators.
#' @export
select_key_regulators <- function(perturbation, top_n = 5, stages = NULL,
                                  complete_only = FALSE) {
  required <- c("Stage", "TFs", "perturb.score", "Target1", "T1importance")
  if (!is.data.frame(perturbation) || !all(required %in% colnames(perturbation))) {
    .trace_abort("'perturbation' must be the output of calculate_perturbation().")
  }
  if (is.null(stages)) stages <- unique(perturbation$Stage)
  if (complete_only) perturbation <- perturbation[stats::complete.cases(perturbation), , drop = FALSE]
  output <- list()
  for (stage in stages) {
    current <- perturbation[perturbation$Stage == stage, , drop = FALSE]
    current <- current[order(-current$perturb.score, current$TFs, method = "radix"), , drop = FALSE]
    output[[stage]] <- utils::head(current, top_n)
  }
  output <- do.call(rbind, output)
  rownames(output) <- NULL
  output
}

#' Select candidate edges connecting prioritized regulators
#'
#' @param scored_links Output of `score_regulon_links()`; both selected and
#'   unselected candidate links are considered, matching the demo workflow.
#' @param key_regulators Output of `select_key_regulators()`.
#' @param stages Ordered developmental stages.
#' @return Candidate edges among the top regulators.
#' @export
select_key_edges <- function(scored_links, key_regulators, stages) {
  output <- vector("list", length(stages) - 1L)
  for (i in seq_len(length(stages) - 1L)) {
    pre <- stages[i]
    nex <- stages[i + 1L]
    upstream <- key_regulators$TFs[key_regulators$Stage == pre]
    downstream <- key_regulators$TFs[key_regulators$Stage == nex]
    output[[i]] <- scored_links[scored_links$pre == pre & scored_links$nex == nex &
                                  scored_links$Regulon %in% upstream & scored_links$TFs %in% downstream, , drop = FALSE]
  }
  output <- do.call(rbind, output)
  if (is.null(output)) output <- scored_links[0, , drop = FALSE]
  rownames(output) <- NULL
  output
}

#' Convert prioritized links to a standard network edge table
#'
#' @param edges Output of `select_key_edges()`.
#' @return A data frame with stage-resolved `from`, `to`, weight, direction, and
#'   the original regulator/target labels.
#' @export
as_trace_edges <- function(edges) {
  if (!nrow(edges)) return(data.frame(from = character(), to = character(), weight = numeric(),
                                      direction = character(), regulon = character(), target = character()))
  direction <- ifelse(abs(edges$Change) > 0.01, ifelse(edges$Change > 0.01, "UP", "DOWN"), "NOT")
  data.frame(from = paste0(edges$Regulon, "_", edges$pre),
             to = paste0(edges$TFs, "_", edges$nex),
             weight = edges$Auc.ave,
             direction = direction,
             regulon = edges$Regulon,
             target = edges$TFs,
             stringsAsFactors = FALSE)
}
