# ModelFirth -----
#' Firth logistic regression models of detection
#'
#' A `Model` of one Firth logistic regression fit (logistf) per feature, modelling whether a protein is detected in a
#' sample. Contrasts are computed from it with `ContrastsFirth`.
#'
#' @examplesIf requireNamespace("logistf", quietly = TRUE)
#' istar <- prolfqua::sim_lfq_data(n_proteins = 10, with_missing = TRUE,
#'   weight_missing = 0.5, seed = 3)
#' mod <- build_model_glm_protein(LFQData$new(istar$data, istar$config), "~ group_")
#' tmp <- mod$get_coefficients()
#' stopifnot(nrow(tmp) == 30)
#' @return An R6 class generator.
#' @noRd
ModelFirth <- R6::R6Class("ModelFirth", inherit = Model)
