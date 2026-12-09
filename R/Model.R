# Model -----
#' R6 class representing modelling result
#'
#' Holds one fitted model per feature (for example protein) from [build_model()], together with the model table
#' (`model_df`: fit, residual degrees of freedom, sigma, convergence) and accessors for coefficients and their plots.
#' Contrasts are computed from it with `Contrasts`; nested models are compared with [nested_model_test()].
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("lme4", quietly = TRUE) && requireNamespace("lmerTest", quietly = TRUE)
#'
#'
#'
#' istar <- sim_lfq_data(level = "peptide", n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' model_name <- "f_condtion_r_peptide"
#' mod <- build_model(lfqdata, "~ group_ + (1 | peptide_Id)", method = "lmer",
#'   model_name = model_name)
#'
#' mod$model_df
#' mod$get_coefficients()
#'
#' @srrstats {RE4.0} Model, ModelLimma and ModelFirth retain inspectable fitted-model results.
#' @srrstats {RE4.2} Model and other backends expose coefficient tables through get_coefficients.
#' @srrstats {RE4.11} Contrast results include estimates, errors, df and statistics; nested_model_test() compares
#'   nested models per feature.
#' @noRd
Model <- R6::R6Class(
  "Model",
  inherit = ModelInterface,
  public = list(
    #' @field model_df data.frame with modelling data and model.
    model_df = NULL,
    #' @field model_name name of model
    model_name = character(),
    #' @field feature_id e.g. protein_Id
    feature_id = character(),
    #' @field model_strategy function to create the models
    model_strategy = NULL,
    #' @description
    #' initialize
    #' @param model_df dataframe with modelling results
    #' @param model_strategy model_strategy see \code{strategy_lmer}
    #' @param model_name name of model
    #' @param feature_id feature column name
    #'
    initialize = function(
      model_df,
      model_strategy,
      model_name,
      feature_id = "protein_Id"
    ) {
      if (!is.data.frame(model_df)) {
        abort_bad_argument("model_df", "be a data frame", not = paste(class(model_df), collapse = "/"))
      }
      missing <- setdiff(feature_id, colnames(model_df))
      if (length(missing) > 0) {
        abort_missing_columns(missing, data_nm = "model_df")
      }
      if (!inherits(model_strategy, "StrategyBase")) {
        abort_bad_argument("model_strategy", "be a strategy, e.g. from strategy_lm()")
      }
      self$model_df <- model_df
      self$model_strategy <- model_strategy
      self$model_name <- model_name
      self$feature_id <- feature_id
    }
  )
)
