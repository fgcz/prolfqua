# Model -----
#' Firth logistic regression models of detection
#'
#' Holds one Firth logistic regression fit (logistf) per feature, modelling whether a protein is detected in a sample,
#' with the model table in `models$model_df`. Contrasts are computed from it with `ContrastsFirth`.
#'
#' @examplesIf requireNamespace("logistf", quietly = TRUE)
#' istar <- prolfqua::sim_lfq_data(n_proteins = 10, with_missing = TRUE,
#'   weight_missing = 0.5, seed = 3)
#' mod <- build_model_glm_protein(LFQData$new(istar$data, istar$config), "~ group_")
#' tmp <- mod$get_coefficients()
#' stopifnot(nrow(tmp) == 30)
#' @return An R6 class generator.
#' @noRd

ModelFirth <- R6::R6Class(
  "ModelFirth",
  inherit = ModelInterface,
  public = list(
    #' @field models list with \code{model_df}, one fitted model per feature, and the \code{strategy}
    models = NULL,
    #' @field model_name name of model
    model_name = character(),
    #' @field feature_id e.g. protein_Id
    feature_id = character(),
    #' @description
    #' initialize
    #' @param models list with a \code{model_df} data.frame (one fitted model per feature) and the
    #'   \code{strategy}
    #' @param model_name name of model
    #' @param feature_id feature column name
    #'
    initialize = function(
      models,
      model_name = "modelFirth",
      feature_id = "protein_Id"
    ) {
      if (!is.list(models) || !is.data.frame(models$model_df)) {
        abort_bad_argument("models", "be a list of fitted models with a model_df data.frame")
      }
      self$models <- models
      self$model_name <- model_name
      self$feature_id <- feature_id
    }
  )
)
