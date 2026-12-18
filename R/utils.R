#' Default developmental stages used by TRACE
#'
#' @param start First stage to retain.
#' @param end Last stage to retain.
#' @return A character vector of ordered stage labels.
#' @export
trace_default_stages <- function(start = "E5.5", end = "E8.75") {
  stages <- c("E3.5", "E4.5", "E5.25", "E5.5", "E5.75", "E6.0",
              "E6.25", "E6.5", "E6.75", "E7.0", "E7.25", "E7.5",
              "E7.75", "E8.0", "E8.25", "E8.5", "E8.75")
  if (!start %in% stages || !end %in% stages) {
    stop("Both 'start' and 'end' must be present in the default stage list.", call. = FALSE)
  }
  index <- seq(match(start, stages), match(end, stages))
  if (length(index) < 2L) stop("At least two stages are required.", call. = FALSE)
  stages[index]
}

.trace_abort <- function(message) stop(message, call. = FALSE)

.trace_require <- function(package, purpose = NULL) {
  if (!requireNamespace(package, quietly = TRUE)) {
    suffix <- if (is.null(purpose)) "" else paste0(" for ", purpose)
    .trace_abort(sprintf("Package '%s' is required%s. Please install it first.", package, suffix))
  }
}

.trace_matrix <- function(x, name) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x) || !is.numeric(x)) .trace_abort(sprintf("'%s' must be a numeric matrix or data frame.", name))
  if (nrow(x) < 1L || ncol(x) < 1L) .trace_abort(sprintf("'%s' cannot be empty.", name))
  if (is.null(rownames(x)) || any(!nzchar(rownames(x)))) .trace_abort(sprintf("'%s' must have row names.", name))
  if (is.null(colnames(x)) || any(!nzchar(colnames(x)))) .trace_abort(sprintf("'%s' must have sample column names.", name))
  if (anyDuplicated(rownames(x))) .trace_abort(sprintf("'%s' contains duplicated row names.", name))
  if (anyDuplicated(colnames(x))) .trace_abort(sprintf("'%s' contains duplicated sample names.", name))
  if (any(!is.finite(x))) .trace_abort(sprintf("'%s' contains missing or non-finite values.", name))
  if (any(x < 0)) .trace_abort(sprintf("'%s' cannot contain negative values.", name))
  x
}

.trace_minmax <- function(x) {
  if (!length(x)) return(numeric())
  limits <- range(x, na.rm = TRUE)
  if (!is.finite(limits[1L]) || !is.finite(limits[2L])) return(rep(NA_real_, length(x)))
  if (limits[1L] == limits[2L]) return(rep(0, length(x)))
  (x - limits[1L]) / (limits[2L] - limits[1L])
}

.trace_column <- function(data, candidates, required = TRUE) {
  hit <- candidates[candidates %in% colnames(data)]
  if (length(hit)) return(hit[1L])
  if (required) .trace_abort(paste0("Required column not found; expected one of: ", paste(candidates, collapse = ", "), "."))
  NULL
}

.trace_numeric_unique <- function(x, label) {
  value <- unique(x)
  value <- value[is.finite(value)]
  if (length(value) != 1L) .trace_abort(sprintf("Expected one finite value for %s; found %d.", label, length(value)))
  as.numeric(value)
}

.trace_feature <- function(data, feature, index) {
  column <- paste0(feature, "_", index)
  if (!column %in% colnames(data)) .trace_abort(sprintf("Required chain column '%s' is missing.", column))
  data[[column]]
}
