#' List the method names accepted by transform_lfqdata()
#'
#' Includes transformations and reference-based corrections. Loading the
#' prolfquanormalization namespace makes its additional names available.
#' Calling this function does not load any optional package.
#' @return A character vector of method names for [transform_lfqdata()].
#' @concept LFQData
#' @examples
#' list_normalization_methods()
#' @export
list_normalization_methods <- function() {
  names(.normalization_methods())
}

.additional_normalizations <- function() {
  if (!isNamespaceLoaded("prolfquanormalization")) {
    return(list())
  }
  getExportedValue("prolfquanormalization", "normalization_methods")()
}

.normalization_methods <- function() {
  builtins <- c("robscale", "robscale_lowcv", "vsn", "log2", "none", "center_to_reference", "subtract_offsets")
  methods <- stats::setNames(vector("list", length(builtins)), builtins)
  extra <- .additional_normalizations()
  c(methods, extra[setdiff(names(extra), builtins)])
}

.check_normalization_input <- function(values, raw, method, entry) {
  if (!raw && entry$input_scale == "raw") {
    abort_bad_argument("lfqdata", paste0("contain raw intensities for method \"", method, "\""))
  }
  if (any(is.nan(values)) || any(is.infinite(values)) || (raw && any(values < 0, na.rm = TRUE))) {
    abort_bad_argument("lfqdata", "have finite measured values and nonnegative raw intensities")
  }
}

.normalize_matrix_method <- function(lfqdata, method, entry) {
  raw <- !lfqdata$is_transformed()
  data <- lfqdata$data_long()
  response <- lfqdata$response()
  values <- data[[response]]
  .check_normalization_input(values, raw, method, entry)
  zeros <- raw & !is.na(values) & values == 0
  values[zeros] <- NA_real_
  if (raw && entry$input_scale == "log2") {
    values <- log2(values)
  }

  # Keep integer row/column indices for the round trip. This preserves typed
  # hierarchy keys and the original rows even with incomplete sample coverage.
  keys <- lfqdata$hierarchy_keys()
  sample <- as.character(data[[lfqdata$sample_name()]])
  samples <- sort(unique(sample), method = "radix")
  feature <- dplyr::group_indices(dplyr::group_by(data, dplyr::across(dplyr::all_of(keys))))
  index <- cbind(feature, match(sample, samples))
  if (anyDuplicated(index)) {
    abort_bad_argument("lfqdata", "have one value per feature and sample")
  }
  x <- matrix(NA_real_, max(feature), length(samples), dimnames = list(NULL, samples))
  x[index] <- values
  normalized <- entry$fun(x)
  if (entry$output_scale == "raw") {
    normalized <- log2(normalized)
  }

  column <- tail(make.unique(c(names(data), paste0(response, "_", method))), 1L)
  data[[column]] <- normalized[index]
  cfg <- lfqdata$get_config()
  cfg$set_response(column)
  cfg$is_response_transformed <- TRUE
  result <- LFQData$new(data, cfg, prefix = lfqdata$prefix, record = lfqdata$get_record())
  record <- result$get_record()
  record$add_step(
    "transform_lfqdata",
    list(method = method, output_scale = "log2"),
    packages = "prolfquanormalization"
  )
  if (any(zeros)) {
    record$record(
      "values set to NA",
      .key_ids(data[zeros, ], keys),
      "zero intensity (not detected)",
      n = sum(zeros),
      response = response
    )
    record$report()
  }
  result
}
