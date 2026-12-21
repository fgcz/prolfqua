# correct_by_parent -----

#' Correct child abundances by the abundance of their parent
#'
#' Subtracts from each child value (e.g. a modification site) the value of its parent (e.g. the protein) in the same
#' sample, on the log scale, and adds back the sample's median parent value, so that the corrected value stays on the
#' abundance scale: \eqn{y_{corrected} = y_{child} - y_{parent} + median_s(y_{centre})}{y_corrected = y_child -
#' y_parent + median over the sample of y_centre}. A child keeps only the change its parent does not explain. Any
#' facade of [build_contrast_analysis()] can then fit the corrected values ("correct first").
#'
#' A child row is kept when its parent has a row in the same sample; the corrected value is `NA` when either value is
#' missing. Samples are matched on the `sample_name()` columns of the inputs.
#'
#' @param child [LFQData] of the child features
#' @param parent [LFQData] of the parent features; its response is subtracted
#' @param by columns matching a child to its parent: a character vector, named by the child column where the names
#'   differ, e.g. `c(protein_Id = "protein_Id")`
#' @param centre [LFQData] whose median response per sample is added back; by default `parent`. Pass the observed
#'   parent values when `parent` holds imputed ones.
#' @param response name of the corrected response column
#' @return [LFQData] of the child rows with a parent row in their sample, with `response` as its response
#' @export
#' @family modelling
#' @examples
#' sim <- sim_lfq_data(level = "peptide", n_proteins = 10, seed = 1)
#' lfq <- LFQData$new(sim$data, sim$config)
#' peptides <- lfq$with_config("hierarchy_depth", 2L)
#' proteins <- lfq$get_aggregator("medpolish")$aggregate()
#' corrected <- correct_by_parent(peptides, proteins, by = "protein_Id")
#' corrected$response()
#' head(corrected$data_long())
#' fa <- build_contrast_analysis(corrected, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method = "lm")
#' head(fa$get_contrasts())
correct_by_parent <- function(child, parent, by, centre = parent, response = "corrected") {
  .require_lfqdata(child, "child")
  .require_lfqdata(parent, "parent")
  .require_lfqdata(centre, "centre")
  .assert_string(response)
  by <- .named_by(by)
  parent_values <- parent$data_long()[c(parent$sample_name(), unname(by), parent$response())]
  names(parent_values)[ncol(parent_values)] <- ".parent_value"
  centre_values <- centre$data_long()
  medians <- dplyr::summarize(
    centre_values,
    .centre_value = stats::median(.data[[centre$response()]], na.rm = TRUE),
    .by = dplyr::all_of(centre$sample_name())
  )
  corrected <- dplyr::inner_join(
    child$data_long(),
    parent_values,
    by = c(stats::setNames(parent$sample_name(), child$sample_name()), by)
  ) |>
    dplyr::left_join(medians, by = stats::setNames(centre$sample_name(), child$sample_name()))
  corrected[[response]] <- corrected[[child$response()]] - corrected$.parent_value + corrected$.centre_value
  corrected$.parent_value <- NULL
  corrected$.centre_value <- NULL
  config <- child$get_config()
  config$set_response(response)
  result <- LFQData$new(corrected, config, prefix = child$prefix, record = child$get_record())
  result$get_record()$add_step(
    "correct_by_parent",
    list(by = by, response = response),
    inputs = list(parent$get_record(), centre$get_record())
  )
  result
}

.require_lfqdata <- function(x, arg) {
  if (!inherits(x, "LFQData")) {
    abort_bad_argument(arg, "be an LFQData", not = paste(class(x), collapse = "/"), call = rlang::caller_env())
  }
}
