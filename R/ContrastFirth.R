#' Keep successful Firth fits with usable coefficients
#' @param model_df table with one fitted model and diagnostics per feature
#' @noRd
.filter_fitted_firth_models <- function(model_df) {
  model_df |>
    dplyr::filter(
      .data$has_model_fit,
      !is.na(.data$nr_coef_not_NA),
      !purrr::map_lgl(.data$linear_model, is.character)
    )
}

# Contrasts -----

#' Contrasts of Firth logistic regression models
#'
#' Wald tests of contrasts of `ModelFirth` fits, one per feature and contrast, on the log-odds scale of
#' protein detection. The reference distribution is normal (`df = Inf`), as in the coefficient table of logistf
#' and `confint()`. Used by the `firth` method of [build_contrast_analysis()].
#' @return An R6 class generator.
#' @examplesIf requireNamespace("logistf", quietly = TRUE)
#'
#' istar <- sim_lfq_data(n_proteins = 10, weight_missing = 1, seed = 3)
#' modi <- build_model_glm_protein(LFQData$new(istar$data, istar$config), "~ group_")
#' contrasts <- c(Avs = "group_A - group_B", AvsCtrl = "group_A - group_Ctrl")
#'
#' ctr <- ContrastsFirth$new(modi,contrasts)
#' ctr$get_contrast_sides()
#' ctr$get_linfct()
#' ctr$get_contrasts()
#' pl <- ctr$get_plotter()
#'
#' @noRd
ContrastsFirth <- R6::R6Class(
  "ContrastsFirth",
  inherit = Contrasts,
  public = list(
    #' @description
    #' initialize
    #' @param model a `ModelFirth`
    #' @param contrasts a character vector with contrast specification
    #' @param p.adjust function to adjust the p-values
    #' @param model_name name of contrast method, default firth
    initialize = function(model, contrasts, p.adjust = prolfqua::adjust_p_values, model_name = "firth") {
      if (!inherits(model, "ModelFirth")) {
        abort_bad_argument("model", "be a ModelFirth", not = paste(class(model), collapse = "/"))
      }
      super$initialize(model, contrasts, p.adjust = p.adjust, model_name = model_name)
      self$models <- .filter_fitted_firth_models(model$model_df)
      strategy <- model$model_strategy
      self$contrastfun <- function(m, linfct) {
        tryCatch(.compute_contrast(m, linfct, strategy = strategy), error = function(e) FALSE)
      }
    },
    #' @description
    #' linear functions of the contrasts, one matrix per fit
    #' @param global ignored: Firth fits always get their own linear functions
    #' @param avg logical TRUE - get also linfct for averages
    #' @return list of linear function matrices, one per row of `models`
    get_linfct = function(global = FALSE, avg = TRUE) {
      .linfct_per_model(self$models, self$contrasts, avg, "firth linfct")
    }
  )
)
