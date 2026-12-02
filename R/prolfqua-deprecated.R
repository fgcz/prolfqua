#' Deprecated arguments
#'
#' These arguments were renamed or retired. The old names still work and warn; following the policy in
#' [prolfqua-package], they call `.Defunct()` in a later release.
#'
#' Simulator arguments of [sim_lfq_data()], [sim_lfq_data_peptide_config()], [sim_lfq_data_protein_config()] and
#' [sim_lfq_data_2factor_config()]:
#' * `Nprot`: use `n_proteins`
#' * `N`: use `n_per_group`
#' * `PEPTIDE`: use `peptide`
#' * `TWO`: use `two_factor`
#'
#' Argument of [volcano_plotly()]:
#' * `.data`: use `data`
#'
#' Argument of [merge_contrasts_results()]:
#' * `model_name`: never used; the merged model is named after its inputs, `<prefer>_<add>`
#'
#' @name prolfqua-deprecated
#' @keywords internal
NULL

#' Warn that an argument is deprecated and return its value for the replacement
#' @param old deprecated argument name
#' @param new replacement argument name
#' @param value value given to the deprecated argument
#' @noRd
.deprecate_arg <- function(old, new, value) {
  .Deprecated(msg = sprintf("Argument `%s` is deprecated; use `%s` instead.", old, new))
  value
}
