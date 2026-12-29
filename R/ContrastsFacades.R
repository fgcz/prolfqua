# ContrastsFacades -----

#' Require matching input and output hierarchy levels
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param facade_name facade identity for messages and results
#' @noRd
.assert_aggregated_facade_input <- function(lfqdata, facade_name) {
  feature_id <- lfqdata$feature_id()
  hierarchy_keys <- lfqdata$hierarchy_keys()
  if (!identical(feature_id, hierarchy_keys)) {
    abort_prolfqua(
      facade_name,
      " requires aggregated LFQData. ",
      "`lfqdata$feature_id()` must equal `lfqdata$hierarchy_keys()`. ",
      "Aggregate first."
    )
  }
}

#' Require child-level input below the modelling feature
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param facade_name facade identity for messages and results
#' @noRd
.assert_nested_facade_input <- function(lfqdata, facade_name) {
  feature_id <- lfqdata$feature_id()
  hierarchy_keys <- lfqdata$hierarchy_keys()
  if (!(all(feature_id %in% hierarchy_keys) && length(feature_id) < length(hierarchy_keys))) {
    abort_prolfqua(
      facade_name,
      " requires LFQData with additional hierarchy below `feature_id()`. ",
      "`lfqdata$feature_id()` must be a strict subset of ",
      "`lfqdata$hierarchy_keys()`. Do not aggregate first."
    )
  }
}

#' Check the contrasts against the design before fitting
#'
#' Every name in a contrast is an earlier contrast or a group: a factor key followed by a level (`group_A`), or
#' interactions of those (`` `group_A:time_T0` ``). Groups must have samples with a measured response, and every
#' contrast must put a non-zero weight on at least one group. The names of the contrasts are unique, and none is that
#' of another contrast's average abundance, `avg_` followed by its name.
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param contrasts named character vector of contrast expressions
#' @noRd
#' @srrstats {G2.13} Facades reject groups without measured responses; `.assert_model_input()` rejects NA in hierarchy,
#'   factor and sample keys before fitting and aggregation.
.assert_contrast_groups <- function(lfqdata, contrasts) {
  factor_keys <- lfqdata$factor_keys()
  data <- lfqdata$data_long()
  observed <- !is.na(data[[lfqdata$response()]])
  with_data <- unlist(lapply(
    intersect(factor_keys, colnames(data)),
    function(key) paste0(key, unique(data[[key]][observed]))
  ))
  contrast_names <- names(contrasts)
  clashing <- union(
    contrast_names[duplicated(contrast_names)],
    intersect(contrast_names, paste0("avg_", contrast_names))
  )
  if (length(clashing) > 0) {
    abort_bad_argument(
      "contrasts",
      "have unique names, none of them `avg_` followed by the name of another contrast",
      not = toString(paste0("`", clashing, "`"))
    )
  }
  exprs <- lapply(seq_along(contrasts), function(i) {
    tryCatch(
      str2lang(contrasts[[i]]),
      error = function(e) {
        abort_bad_argument("contrasts", "be valid R expressions", not = sprintf("`%s`", contrasts[[i]]), parent = e)
      }
    )
  })
  group_names <- setdiff(unique(unlist(lapply(exprs, all.vars))), contrast_names)
  # one unit weight per group name, so a contrast's weights show which groups it uses
  n_groups <- length(group_names)
  terms <- stats::setNames(lapply(seq_len(n_groups), function(j) as.numeric(seq_len(n_groups) == j)), group_names)
  for (i in seq_along(contrasts)) {
    names_used <- all.vars(exprs[[i]])
    earlier <- contrast_names[seq_len(i - 1)]
    tokens <- unique(unlist(strsplit(setdiff(names_used, earlier), ":", fixed = TRUE)))
    unknown <- tokens[!vapply(tokens, function(token) any(startsWith(token, factor_keys)), logical(1))]
    if (length(unknown) > 0) {
      abort_bad_argument(
        "contrasts",
        sprintf(
          "name only groups (a factor key followed by a level) or earlier contrasts; contrast `%s` (%s) names %s",
          contrast_names[i],
          contrasts[[i]],
          toString(paste0("`", unknown, "`"))
        ),
        not = paste("factor keys:", toString(factor_keys))
      )
    }
    without_data <- setdiff(tokens, with_data)
    if (length(without_data) > 0) {
      abort_bad_argument(
        "contrasts",
        sprintf(
          "name only groups with samples; contrast `%s` (%s) names %s",
          contrast_names[i],
          contrasts[[i]],
          toString(without_data)
        ),
        not = paste("groups with samples:", toString(with_data))
      )
    }
    weights <- .eval_contrast(contrasts[[i]], terms)
    if (is.character(weights)) {
      abort_bad_argument("contrasts", "be computable", not = sprintf("`%s`: %s", contrasts[[i]], weights))
    }
    if (all(weights == 0)) {
      abort_bad_argument(
        "contrasts",
        "put a non-zero weight on at least one group",
        not = sprintf("contrast `%s` (%s), whose groups cancel", contrast_names[i], contrasts[[i]])
      )
    }
    terms[[contrast_names[i]]] <- weights
  }
}

#' Compute protein x contrast pairs present in input but absent from output.
#'
#' Returns a data.frame with hierarchy columns + `contrast_col`, or 0 rows if nothing missing.
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param contrast_names names of the requested contrasts
#' @param contrast_result computed contrast table
#' @param contrast_col column identifying contrasts
#' @noRd
.compute_missing <- function(lfqdata, contrast_names, contrast_result, contrast_col = "contrast") {
  feature_id <- lfqdata$feature_id()
  all_features <- lfqdata$data_long() |>
    dplyr::select(dplyr::all_of(feature_id)) |>
    dplyr::distinct()
  expected <- tidyr::crossing(all_features, !!contrast_col := contrast_names)
  estimated <- contrast_result |>
    dplyr::select(dplyr::all_of(c(feature_id, contrast_col))) |>
    dplyr::distinct()
  dplyr::anti_join(expected, estimated, by = c(feature_id, contrast_col))
}

#' Stamp the selected facade key as the row's model identity. `model_name` is the
#'
#' single identity column: the inner contrast classes set it to their own model
#' name (e.g. "WaldTest", "limma") and this overwrites it with the facade key
#' (e.g. "rfit", "lm_impute") that the user actually selected. Rescue/imputation
#' state is carried separately in `estimate_type`, set by the inner classes.
#' @param res contrast result table
#' @param facade_name facade identity for messages and results
#' @noRd
.stamp_facade_identity <- function(res, facade_name) {
  res$model_name <- facade_name
  dplyr::relocate(res, dplyr::any_of(c("model_name", "estimate_type")))
}

#' Limma contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_limma} ->
#' \code{build_model_limma} -> \code{ContrastsLimma}.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data()
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLimmaFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLimmaFacade <- R6::R6Class(
  "ContrastsLimmaFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    #' @param trend,robust passed to \code{\link[limma]{eBayes}}, see \code{strategy_limma}
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      weights = lfqdata$nr_children_col(),
      trend = FALSE,
      robust = FALSE
    ) {
      full_formula <- private$.setup(lfqdata, contrasts, "limma", modelstr)
      strat <- strategy_limma(full_formula, trend = trend, robust = robust, weights = weights)
      self$model <- build_model_limma(lfqdata, strat)
      self$contrast <- ContrastsLimma$new(self$model, contrasts)
      self$.drop_na_diff <- TRUE
    }
  )
)


#' Limma contrast analysis with LOD imputation facade
#'
#' Encapsulates the pipeline: \code{strategy_limma} ->
#' \code{build_model_limma_impute} -> \code{ContrastsLimma}.
#'
#' Proteins whose limma fit produces NA coefficients (typically from entire
#' missing groups) are recovered by imputing missing values with the limit of
#' detection (LOD) and refitting. The variance is borrowed from successful fits
#' and degrees of freedom are corrected so that inference is not artificially
#' precise from the constant imputation. The variance of a refit contrast gains
#' tau^2 (c'a)^2, the spread of the values near the LOD times the contrast's shift per unit shift of the LOD cells,
#' after the moderation (\code{lm_impute} uses each protein's own sqrt(tau * s) in place of tau), and a borrowed
#' standard deviation has no degrees of freedom of its own in the moderation.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLimmaImputeFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLimmaImputeFacade <- R6::R6Class(
  "ContrastsLimmaImputeFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata LFQData object (aggregated to protein level)
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param lod numeric limit of detection; if NULL, auto-computed from data
    #' @param df_method "observed" uses max(n_observed - p, 1);
    #'   "borrowed" uses median df from successful fits
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    #' @param trend,robust passed to \code{\link[limma]{eBayes}}, see \code{strategy_limma}
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      lod = NULL,
      df_method = c("observed", "borrowed"),
      weights = lfqdata$nr_children_col(),
      trend = FALSE,
      robust = FALSE
    ) {
      df_method <- match.arg(df_method)
      full_formula <- private$.setup(lfqdata, contrasts, "limma_impute", modelstr)
      strat <- strategy_limma(full_formula, trend = trend, robust = robust, weights = weights)
      self$model <- build_model_limma_impute(lfqdata, strat, lod = lod, df_method = df_method)
      self$contrast <- ContrastsLimma$new(self$model, contrasts, model_name = "limma_impute")
      self$.drop_na_diff <- TRUE
    }
  )
)


#' Limma-voom contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_limma} ->
#' \code{build_model_limma_voom} -> \code{ContrastsLimma}.
#'
#' Uses vooma-style precision weights derived from a mean-variance trend,
#' optionally combined with external weights (e.g. peptide/precursor counts).
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data()
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLimmaVoomFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLimmaVoomFacade <- R6::R6Class(
  "ContrastsLimmaVoomFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    #' @param span lowess smoother span for vooma trend (default 0.5)
    #' @param plot logical; if TRUE, plot the mean-variance trend
    #' @param trend,robust passed to \code{\link[limma]{eBayes}}, see \code{strategy_limma}
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      weights = lfqdata$nr_children_col(),
      span = 0.5,
      plot = FALSE,
      trend = FALSE,
      robust = FALSE
    ) {
      full_formula <- private$.setup(lfqdata, contrasts, "limma_voom", modelstr)
      strat <- strategy_limma(full_formula, trend = trend, robust = robust, weights = weights)
      self$model <- build_model_limma_voom(lfqdata, strat, span = span, plot = plot)
      self$contrast <- ContrastsLimma$new(self$model, contrasts, model_name = "limma_voom")
      self$.drop_na_diff <- TRUE
    }
  )
)


#' Limma-voom contrast analysis with LOD imputation facade
#'
#' Encapsulates the pipeline: \code{strategy_limma} ->
#' \code{build_model_limma_voom_impute} -> \code{ContrastsLimma}.
#'
#' Combines vooma precision weights with LOD imputation for proteins whose
#' fit produces NA coefficients (typically from entire missing groups).
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLimmaVoomImputeFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLimmaVoomImputeFacade <- R6::R6Class(
  "ContrastsLimmaVoomImputeFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata LFQData object (aggregated to protein level)
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param lod numeric limit of detection; if NULL, auto-computed from data
    #' @param df_method "observed" uses max(n_observed - p, 1);
    #'   "borrowed" uses median df from successful fits
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    #' @param span lowess smoother span for vooma trend (default 0.5)
    #' @param plot logical; if TRUE, plot the mean-variance trend
    #' @param trend,robust passed to \code{\link[limma]{eBayes}}, see \code{strategy_limma}
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      lod = NULL,
      df_method = c("observed", "borrowed"),
      weights = lfqdata$nr_children_col(),
      span = 0.5,
      plot = FALSE,
      trend = FALSE,
      robust = FALSE
    ) {
      df_method <- match.arg(df_method)
      full_formula <- private$.setup(lfqdata, contrasts, "limma_voom_impute", modelstr)
      strat <- strategy_limma(full_formula, trend = trend, robust = robust, weights = weights)
      self$model <- build_model_limma_voom_impute(
        lfqdata,
        strat,
        lod = lod,
        df_method = df_method,
        span = span,
        plot = plot
      )
      self$contrast <- ContrastsLimma$new(self$model, contrasts, model_name = "limma_voom_impute")
      self$.drop_na_diff <- TRUE
    }
  )
)


#' Limpa contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_limpa} ->
#' \code{build_model_limpa} -> \code{ContrastsLimma}.
#'
#' Operates as an \code{"aggregated"}-level facade: it consumes whatever aggregated
#' LFQData prolfqua's normal aggregation pipeline produced and fits limpa at
#' that hierarchy level. If \code{config$opt_se} is set (e.g. when the input
#' came from \code{\link{AggregateLimpa}}), the per-observation standard error
#' is used as a vooma precision-weight predictor; otherwise plain vooma is
#' fit. The \code{config$nr_children} column is required and is used to flag
#' imputed observations (\code{nr_children == 0}) for vooma's
#' imputation-aware DF correction.
#'
#' For nested (peptide/precursor) input that should be rolled up to proteins
#' via limpa's DPC quantification, use \code{ContrastsLimpaNestedFacade}
#' instead - that facade owns the \code{\link{AggregateLimpa}} pre-step.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("limpa", quietly = TRUE)
#' istar <- prolfqua::sim_lfq_data(level = "peptide")
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' agg <- lfqdata$get_aggregator("limpa", prefix = "protein")
#' lfq_agg <- agg$aggregate()
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLimpaFacade$new(lfq_agg, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' @noRd
ContrastsLimpaFacade <- R6::R6Class(
  "ContrastsLimpaFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata aggregated LFQData. If \code{config$opt_se} is set
    #'   (e.g. from \code{\link{AggregateLimpa}}), the SE column is used as a
    #'   vooma precision-weight predictor; otherwise vooma is fit without an
    #'   external predictor.
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param plot logical; if TRUE, plot the vooma mean-variance trend
    #' @param span lowess smoother span (NULL = auto)
    #' @param trend,robust passed to \code{\link[limma]{eBayes}}, see \code{strategy_limpa}
    initialize = function(lfqdata, modelstr, contrasts, plot = FALSE, span = NULL, trend = FALSE, robust = FALSE) {
      full_formula <- private$.setup(lfqdata, contrasts, "limpa", modelstr)
      strat <- strategy_limpa(full_formula, plot = plot, span = span, trend = trend, robust = robust)
      self$model <- build_model_limpa(lfqdata, strat)
      self$contrast <- ContrastsLimma$new(self$model, contrasts, model_name = "limpa")
      self$.drop_na_diff <- TRUE
    }
  )
)


#' LM contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_lm} ->
#' \code{\link{build_model}} -> \code{Contrasts} ->
#' \code{ContrastsModerated}.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data()
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLMFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLMFacade <- R6::R6Class(
  "ContrastsLMFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    initialize = function(lfqdata, modelstr, contrasts, weights = lfqdata$nr_children_col()) {
      full_formula <- private$.setup(lfqdata, contrasts, "lm", modelstr)
      strat <- strategy_lm(full_formula, weights = weights)
      self$model <- .build_model_matrix_lm(lfqdata, strat)
      self$contrast <- ContrastsModerated$new(ContrastsMatrixLM$new(self$model, contrasts, model_name = "lm"))
      self$.drop_na_diff <- TRUE
    }
  )
)


#' RLM contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_rlm} ->
#' \code{\link{build_model}} -> \code{Contrasts} ->
#' \code{ContrastsModerated}.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data()
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsRLMFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsRLMFacade <- R6::R6Class(
  "ContrastsRLMFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param control named list of convergence controls, see \code{strategy_rlm}
    initialize = function(lfqdata, modelstr, contrasts, control = list()) {
      full_formula <- private$.setup(lfqdata, contrasts, "rlm", modelstr)
      strat <- strategy_rlm(full_formula, control = control)
      self$model <- .build_model_strategy(lfqdata, strat)
      self$contrast <- ContrastsModerated$new(Contrasts$new(self$model, contrasts, model_name = "rlm"))
    }
  )
)


#' Rfit rank-based regression contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_rfit} ->
#' \code{\link{build_model}} -> \code{Contrasts} ->
#' \code{ContrastsModerated}, using \code{\link[Rfit]{rfit}} rank-based
#' linear regression. Output is the standard Wald contrast schema; the
#' empirical-Bayes moderation shrinks the rank-based scale across proteins.
#'
#' Unlike \code{ContrastsLMFacade} this backend takes no observation
#' weights (\code{rfit} has no \code{weights} argument), so \code{nr_children}
#' weighting is not applied. A protein with fewer than 2 residual degrees of freedom has no fit: Rfit's covariance
#' collapses there; \code{get_missing()} lists it.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' istar <- sim_lfq_data()
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsRfitFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsRfitFacade <- R6::R6Class(
  "ContrastsRfitFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param control named list of convergence controls, see \code{strategy_rfit}
    initialize = function(lfqdata, modelstr, contrasts, control = list()) {
      full_formula <- private$.setup(lfqdata, contrasts, "rfit", modelstr)
      strat <- strategy_rfit(full_formula, control = control)
      self$model <- .build_model_strategy(lfqdata, strat)
      self$contrast <- ContrastsModerated$new(Contrasts$new(self$model, contrasts, model_name = "rfit"))
    }
  )
)


#' LM contrast analysis with LOD imputation facade
#'
#' Encapsulates the pipeline: \code{strategy_lm} ->
#' \code{\link{build_model}} (with \code{impute = TRUE}) ->
#' \code{Contrasts} -> \code{ContrastsModerated}.
#'
#' Proteins whose initial lm fit fails or produces NA coefficients are
#' re-fitted after imputing missing values with the limit of detection (LOD).
#' The covariance matrix is borrowed from successful fits so that the
#' variance is not underestimated by the constant imputation, and gains tau_i^2 a a', with a the shift of the
#' coefficients per unit shift of the rows at the LOD and tau_i = sqrt(tau * s), the geometric mean of tau, the spread
#' of the values near the LOD around it, and s, the protein's residual standard deviation of a typical observation from
#' its observed values (the standard deviation of the refit's variance where these leave no residual degrees of
#' freedom): the LOD rows of a protein whose observations vary little have a smaller unknown level. The moderation
#' leaves that term unscaled; a borrowed standard deviation has no degrees of freedom of its own there.
#'
#' With \code{lod_weight = "detection"}, \code{"detection_p0_sample"} or \code{"tobit"}, every protein with missing
#' values is refitted: each missing value counts P typical observations (P times the harmonic mean of the protein's
#' weights); P is the missing rate of cells whose observed-data fit has
#' the cell's value (with \code{"tobit"}, in that sample), less p0, the missing rate of the top quarter of values (per
#' sample except with \code{"detection"}), which does not depend on intensity: P = max(0, (P - p0) / (1 - p0)). It
#' enters at (LOD + N m) / (N + 1), with N and m the number and mean of the observed values of its group, with
#' \code{"tobit"} at the mean of the protein's normal below the sample's detection threshold. P = 1 and the LOD in a
#' group without observations; the LOD term covers the LOD's share 1 / (N + 1) of each value. With
#' \code{"posterior"} each missing value enters at its mean given that it is missing, from a probit curve with a
#' random-loss floor per sample, counts as one observation in the estimate, by its information in the standard errors,
#' and not in the residual variance. Its residual
#' variance has \code{n_observed - p} degrees of freedom; below 2 it is borrowed as above.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsLMImputeFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsLMImputeFacade <- R6::R6Class(
  "ContrastsLMImputeFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata LFQData object (aggregated to protein level)
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param lod numeric limit of detection; if NULL, auto-computed from data
    #' @param borrow_method "sigma" borrows scalar sigma and uses per-protein
    #'   (X'X)^-1; "vcov" borrows element-wise median of full vcov matrices
    #' @param df_method "observed" uses max(n_observed - p, 1);
    #'   "borrowed" uses median df from successful fits
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    #' @param lod_weight weight P and value of each missing response: "rescue" (at the LOD, P = 1 for proteins
    #'   without an observed-data fit, 0 otherwise), "rescue_empty" (as "rescue", but only the missing responses of
    #'   groups without observations; the others are left out), "detection" (at (LOD + N m) / (N + 1) with N and m the
    #'   number and mean of the observed values of its group, P per cell from the detection curve on the
    #'   observed-data fit's value at the cell), "detection_p0_sample" (as "detection", p0 per
    #'   sample), "tobit" (curve with a sample term, p0 per sample, value below the sample's detection threshold) or
    #'   "posterior" (probit curve with a random-loss floor per sample; each missing response at its posterior mean,
    #'   counted as one observation in the estimate and by its information in the standard errors)
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      lod = NULL,
      borrow_method = c("sigma", "vcov"),
      df_method = c("observed", "borrowed"),
      weights = lfqdata$nr_children_col(),
      lod_weight = c("rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior")
    ) {
      borrow_method <- match.arg(borrow_method)
      df_method <- match.arg(df_method)
      lod_weight <- match.arg(lod_weight)
      full_formula <- private$.setup(lfqdata, contrasts, "lm_impute", modelstr)
      strat <- strategy_lm(full_formula, weights = weights)
      modelled <- .unweighted_as_missing(lfqdata, weights)
      self$model <- .build_model_matrix_lm_impute(
        modelled,
        strat,
        lod = .limit_of_detection(modelled, lod),
        borrowing = .variance_borrowing(borrow_method, df_method),
        detection = .detection_model(lod_weight)
      )
      self$contrast <- ContrastsModerated$new(ContrastsMatrixLM$new(self$model, contrasts, model_name = "lm_impute"))
      self$.drop_na_diff <- TRUE
    }
  )
)


#' Rfit rank-regression contrast analysis with LOD imputation facade
#'
#' The rank-based analogue of \code{ContrastsLMImputeFacade}.
#' Encapsulates the pipeline: \code{strategy_rfit} ->
#' \code{build_model_impute} -> \code{Contrasts} ->
#' \code{ContrastsModerated}, using \code{\link[Rfit]{rfit}}.
#'
#' Proteins whose initial \code{rfit} fit fails, is singular, or has an
#' incomplete design are re-fitted after imputing missing values with the
#' limit of detection (LOD). Uncertainty is borrowed from successful donor
#' fits so it is not underestimated by the constant imputation.
#'
#' Differences from \code{ContrastsLMImputeFacade}:
#' \itemize{
#'   \item Covariance borrowing is \strong{vcov-only} (element-wise median of
#'     the donors' full named covariance matrices). \code{rfit} exposes no
#'     \code{lm}-style \code{cov.unscaled}, so the scalar-sigma borrowing mode
#'     is not available and is not exposed.
#'   \item Borrowing is \strong{fail-hard} (\code{on_misalign = "fail"}): if the
#'     donor covariance matrices cannot be aligned by coefficient name, the
#'     rescue is skipped and those proteins remain in \code{get_missing()}
#'     rather than carrying an \code{lm}-specific approximation.
#'   \item No observation weights (\code{rfit} has no \code{weights} argument),
#'     matching plain \code{rfit}.
#'   \item A refit that \code{Rfit::rfit()} fits as the intercept-only model, with every effect zero, has failed:
#'     the protein stays in \code{get_missing()}.
#' }
#'
#' \code{model_name} is the facade key \code{"rfit_impute"}; rescued rows are
#' flagged in the \code{estimate_type} column as \code{"lod_imputed"}, the same
#' convention used by \code{ContrastsLMImputeFacade}.
#'
#' @return An R6 class generator.
#' @seealso \code{ContrastsLMImputeFacade}, \code{ContrastsRfitFacade},
#'   \code{build_model_impute}
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsRfitImputeFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsRfitImputeFacade <- R6::R6Class(
  "ContrastsRfitImputeFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata LFQData object (aggregated to protein level)
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param lod numeric limit of detection; if NULL, auto-computed from data
    #' @param df_method "observed" uses max(n_observed - p, 1);
    #'   "borrowed" uses median df from successful fits
    #' @param control named list of convergence controls, see \code{strategy_rfit}
    initialize = function(
      lfqdata,
      modelstr,
      contrasts,
      lod = NULL,
      df_method = c("observed", "borrowed"),
      control = list()
    ) {
      df_method <- match.arg(df_method)
      full_formula <- private$.setup(lfqdata, contrasts, "rfit_impute", modelstr)
      strat <- strategy_rfit(full_formula, control = control)
      self$model <- build_model_impute(
        lfqdata,
        strat,
        lod = lod,
        borrow_method = "vcov",
        df_method = df_method,
        on_misalign = "fail"
      )
      self$contrast <- ContrastsModerated$new(Contrasts$new(self$model, contrasts, model_name = "rfit_impute"))
    }
  )
)


#' Firth logistic missingness contrast analysis facade
#'
#' Encapsulates the pipeline: encode missingness ->
#' \code{build_model_glm_protein} -> \code{ContrastsFirth}.
#'
#' Requires aggregated (protein-level) LFQData. For nested peptide-level
#' input use \code{ContrastsBinomialFirthNestedFacade}.
#'
#' Contrasts are Wald tests on the log odds of detection with the normal reference distribution (z, `df = Inf`),
#' as in the coefficient table, `confint()` and \code{\link[logistf]{logistf}} itself. With few samples the test
#' is conservative: in a null simulation with 10 samples per group and detection probability 0.5, 4.1% of the
#' p-values fell below 0.05.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("logistf", quietly = TRUE)
#' istar <- sim_lfq_data(n_proteins = 20, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsFirthFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsFirthFacade <- R6::R6Class(
  "ContrastsFirthFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param control convergence controls of \code{\link[logistf]{logistf}}, see \code{strategy_logistf}
    initialize = function(lfqdata, modelstr, contrasts, control = list()) {
      private$.setup(lfqdata, contrasts, "firth", modelstr)
      self$model <- build_model_glm_protein(lfqdata, modelstr, control = control)
      self$contrast <- ContrastsFirth$new(self$model, contrasts)
    }
  )
)


#' DEqMS contrast analysis facade
#'
#' Encapsulates the pipeline: \code{strategy_lm} ->
#' \code{\link{build_model}} -> \code{Contrasts} ->
#' \code{ContrastsModeratedDEqMS}.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 50)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsDEqMSFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' fa$to_wide()
#' @noRd
ContrastsDEqMSFacade <- R6::R6Class(
  "ContrastsDEqMSFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param weights column name for per-observation weights (default:
    #'   \code{lfqdata$nr_children_col()}). Pass \code{NULL} for unweighted.
    initialize = function(lfqdata, modelstr, contrasts, weights = lfqdata$nr_children_col()) {
      full_formula <- private$.setup(lfqdata, contrasts, "deqms", modelstr)
      strat <- strategy_lm(full_formula, weights = weights)
      self$model <- .build_model_matrix_lm(lfqdata, strat)
      base_contrast <- ContrastsMatrixLM$new(self$model, contrasts, model_name = "deqms")
      count_column <- lfqdata$nr_children_col()
      count_df <- lfqdata$data_long() |>
        dplyr::select(dplyr::all_of(c(base_contrast$feature_id, count_column)))
      self$contrast <- ContrastsModeratedDEqMS$new(base_contrast, count_df = count_df, count_column = count_column)
      self$.drop_na_diff <- TRUE
    }
  )
)


#' DEqMS contrast analysis with vooma weights facade
#'
#' Combines vooma precision weights (mean-variance trend) with DEqMS
#' count-dependent variance moderation. Vooma runs \strong{without} external
#' weights so it captures only the mean-variance relationship; the peptide
#' count enters solely through DEqMS moderation, avoiding double-counting.
#'
#' Pipeline: \code{strategy_limma} (weights = NULL) ->
#' \code{build_model_limma_voom} -> \code{ContrastsLimma}
#' (eBayes = FALSE) -> \code{ContrastsModeratedDEqMS}.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 50)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#' fa <- ContrastsDEqMSVoomFacade$new(lfqdata, "~ group_", contrasts)
#' head(fa$get_contrasts())
#' @noRd
ContrastsDEqMSVoomFacade <- R6::R6Class(
  "ContrastsDEqMSVoomFacade",
  inherit = ContrastsFacadeBase,
  public = list(
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param modelstr model formula string (e.g. "~ group_")
    #' @param contrasts named character vector of contrasts
    #' @param span lowess smoother span for vooma trend (default 0.5)
    #' @param plot logical; if TRUE, plot the mean-variance trend
    initialize = function(lfqdata, modelstr, contrasts, span = 0.5, plot = FALSE) {
      full_formula <- private$.setup(lfqdata, contrasts, "deqms_voom", modelstr)
      # No external weights - vooma handles mean-variance only
      strat <- strategy_limma(full_formula, weights = NULL)
      self$model <- build_model_limma_voom(lfqdata, strat, span = span, plot = plot)
      # eBayes = FALSE: DEqMS replaces eBayes moderation
      base_contrast <- ContrastsLimma$new(self$model, contrasts, eBayes = FALSE, model_name = "deqms_voom")
      count_column <- lfqdata$nr_children_col()
      count_df <- lfqdata$data_long() |>
        dplyr::select(dplyr::all_of(c(base_contrast$feature_id, count_column)))
      self$contrast <- ContrastsModeratedDEqMS$new(base_contrast, count_df = count_df, count_column = count_column)
      self$.drop_na_diff <- TRUE
    }
  )
)


.facade_registry_env <- new.env(parent = emptyenv())

#' Built-in methods: name, facade class and input shape
#' @noRd
.builtin_facade_entries <- function() {
  list(
    lm = list(
      label = "Linear model",
      description = "Fit each feature separately and moderate the residual variances.",
      class = "ContrastsLMFacade",
      needs = "aggregated"
    ),
    lm_impute = list(
      label = "Linear model with imputation",
      description = "Estimate missing groups at the detection limit and borrow variance for incomplete fits.",
      class = "ContrastsLMImputeFacade",
      needs = "aggregated"
    ),
    limma = list(
      label = "limma",
      description = "Fit linear models across features with empirical Bayes moderation.",
      class = "ContrastsLimmaFacade",
      needs = "aggregated"
    ),
    limma_impute = list(
      label = "limma with imputation",
      description = "Use detection-limit estimates for missing groups in a moderated limma fit.",
      class = "ContrastsLimmaImputeFacade",
      needs = "aggregated"
    ),
    limma_voom = list(
      label = "limma with precision weights",
      description = "Estimate precision weights from the mean-variance trend before fitting limma.",
      class = "ContrastsLimmaVoomFacade",
      needs = "aggregated"
    ),
    limma_voom_impute = list(
      label = "Weighted limma with imputation",
      description = "Combine mean-variance weights with detection-limit estimates for missing groups.",
      class = "ContrastsLimmaVoomImputeFacade",
      needs = "aggregated"
    ),
    limpa = list(
      label = "limpa",
      description = "Fit a detection probability curve to account for missing intensities.",
      class = "ContrastsLimpaFacade",
      needs = "aggregated"
    ),
    limpa_nested = list(
      label = "limpa from peptides",
      description = "Use peptide detection probabilities to estimate protein abundances and contrasts.",
      class = "ContrastsLimpaNestedFacade",
      needs = "nested"
    ),
    rlm = list(
      label = "Robust linear model",
      description = "Reduce the influence of outlying observations in each linear fit.",
      class = "ContrastsRLMFacade",
      needs = "aggregated"
    ),
    rfit = list(
      label = "Rank regression",
      description = "Estimate effects by rank-based regression.",
      class = "ContrastsRfitFacade",
      needs = "aggregated"
    ),
    rfit_impute = list(
      label = "Rank regression with imputation",
      description = "Combine rank regression with detection-limit estimates for missing groups.",
      class = "ContrastsRfitImputeFacade",
      needs = "aggregated"
    ),
    deqms = list(
      label = "DEqMS",
      description = "Moderate residual variances using the number of contributing measurements.",
      class = "ContrastsDEqMSFacade",
      needs = "aggregated"
    ),
    deqms_voom = list(
      label = "Weighted DEqMS",
      description = "Combine mean-variance precision weights with count-dependent moderation.",
      class = "ContrastsDEqMSVoomFacade",
      needs = "aggregated"
    ),
    binomial_nested = list(
      label = "Binomial detection",
      description = "Compare peptide detection counts between groups for each protein.",
      class = "ContrastsBinomialNestedFacade",
      needs = "nested",
      needs_log = FALSE
    ),
    binomial_firth_nested = list(
      label = "Firth binomial detection",
      description = "Compare peptide detection counts with bias-reduced logistic regression.",
      class = "ContrastsBinomialFirthNestedFacade",
      needs = "nested",
      needs_log = FALSE
    ),
    hurdle_nested = list(
      label = "Hurdle model",
      description = "Combine peptide detection and intensity evidence for protein differences.",
      class = "ContrastsHurdleNestedFacade",
      needs = "nested"
    ),
    firth = list(
      label = "Firth logistic regression",
      description = "Compare detection across groups with bias-reduced logistic regression.",
      class = "ContrastsFirthFacade",
      needs = "aggregated",
      needs_log = FALSE
    ),
    lmer_nested = list(
      label = "Linear mixed model",
      description = "Model peptide and sample effects when estimating protein contrasts.",
      class = "ContrastsLmerNestedFacade",
      needs = "nested"
    ),
    ropeca_nested = list(
      label = "ROPECA",
      description = "Combine peptide-level evidence into protein-level contrasts.",
      class = "ContrastsROPECANestedFacade",
      needs = "nested"
    ),
    ropecaV2_nested = list(
      label = "ROPECA v2",
      description = "Combine peptide contrasts using the second ROPECA procedure.",
      class = "ContrastsROPECAV2NestedFacade",
      needs = "nested"
    )
  )
}

#' Create the built-in method-to-facade registry
#' @noRd
.seed_facade_registry <- function() {
  entries <- .builtin_facade_entries()
  for (nm in names(entries)) {
    entry <- entries[[nm]]
    entry$package <- "prolfqua"
    entry$standard_contrasts <- TRUE
    entry$needs_saint_annotation <- FALSE
    entry$needs_log <- entry$needs_log %||% TRUE
    assign(nm, entry, envir = .facade_registry_env)
  }
}
.seed_facade_registry()

#' Register a contrast facade class
#'
#' Adds an entry to the prolfqua facade registry so that
#' \code{\link{lookup_facade}} (and downstream consumers such as
#' \code{prolfquapp::R6_DEAnalyse$build_facade()}) can resolve it by
#' short name. Intended for downstream packages that ship additional
#' modelling backends (e.g. \code{prolfquasaint}) and want to plug into
#' the same dispatch path as the built-in facades.
#'
#' @param name short method name, e.g. \code{"saint"}; the names of the built-in methods (\code{"lm"},
#'   \code{"limma"}, ...) are refused.
#' @param class character; R6 facade class name to instantiate.
#' @param needs the input the facade takes: \code{"aggregated"} (input at the
#'   level of the contrasts, \code{feature_id} equal to the hierarchy keys,
#'   \emph{e.g.} protein -> protein FC, peptide -> peptide FC) or
#'   \code{"nested"} (child-level input, parent-level contrasts, \emph{e.g.}
#'   peptide -> protein FC). Any other value is an error; the facade checks its input shape against it.
#' @param package package the facade class lives in. Defaults to
#'   \code{"prolfqua"}.
#' @param needs_saint_annotation \code{TRUE} if the backend requires
#'   annotation reading in SAINT mode (bait / control columns).
#'   Default \code{FALSE}.
#' @param needs_log \code{TRUE} (default) if the method models intensities and needs a log-transformed
#'   response; [build_contrast_analysis()] then stops on untransformed data. \code{FALSE} for methods on detection
#'   or counts.
#' @param label Human-readable method name. Defaults to its identifier.
#' @param description Short explanation of the method for interactive clients.
#' @param standard_contrasts Whether the method returns standard differential-expression contrasts
#'   with estimate, p-value and FDR columns.
#' @param ... additional fields stored on the registry entry, available
#'   to consumers via \code{\link{lookup_facade}}.
#' @return The registered entry (invisibly).
#' @export
#' @family modelling
#' @examples
#' lookup_facade("lm")$class
#' # downstream packages call this from .onLoad():
#' # prolfqua::register_facade("saint", class = "ContrastsSAINTFacade",
#' #                           needs = "aggregated", package = "prolfquasaint",
#' #                           needs_saint_annotation = TRUE)
register_facade <- function(
  name,
  class,
  needs,
  package = "prolfqua",
  needs_saint_annotation = FALSE,
  needs_log = TRUE,
  ...,
  label = name,
  description = "",
  standard_contrasts = TRUE
) {
  .validate_facade_identity(name, needs)
  if (!(.is_facade_string(class) && nzchar(class))) {
    abort_bad_argument("class", "be one non-empty string")
  }
  if (!.is_facade_string(package)) {
    abort_bad_argument("package", "be one string")
  }
  .assert_flag(needs_log)
  .assert_flag(standard_contrasts)
  if (!.is_facade_string(label) || !nzchar(label) || !.is_facade_string(description)) {
    abort_bad_argument("label", "have a nonempty label and a string description")
  }
  entry <- list(
    label = label,
    description = description,
    standard_contrasts = standard_contrasts,
    class = class,
    needs = needs,
    package = package,
    needs_saint_annotation = isTRUE(needs_saint_annotation),
    needs_log = needs_log,
    ...
  )
  assign(name, entry, envir = .facade_registry_env)
  invisible(entry)
}

.validate_facade_identity <- function(name, needs) {
  if (!(.is_facade_string(name) && nzchar(name))) {
    abort_bad_argument("name", "be one non-empty string")
  }
  if (name %in% names(.builtin_facade_entries())) {
    abort_bad_argument("name", "not be the name of a built-in method", not = name)
  }
  if (!.is_facade_string(needs)) {
    abort_bad_argument("needs", "be one character string")
  }
  if (!needs %in% c("aggregated", "nested")) {
    abort_bad_argument("needs", 'be "aggregated" or "nested"', not = needs)
  }
}

.is_facade_string <- function(x) is.character(x) && length(x) == 1 && !is.na(x)

#' Look up a contrast facade by short name
#'
#' Returns the registry entry of a method of [build_contrast_analysis()], including the input it needs
#' (`"aggregated"` or `"nested"`).
#'
#' @param name short method name (e.g. \code{"lm"}, \code{"saint"}).
#' @return Registry entry list with at least \code{class},
#'   \code{needs}, \code{package}, \code{needs_saint_annotation}, \code{needs_log}; or
#'   \code{NULL} if no entry exists.
#' @export
#' @family modelling
#' @examples
#' lookup_facade("lm")$class
#' is.null(lookup_facade("does-not-exist"))
lookup_facade <- function(name) {
  if (length(name) == 1 && !is.na(name) && nzchar(name)) .facade_registry_env[[name]]
}

#' List currently registered contrast facades
#'
#' The methods [build_contrast_analysis()] accepts: the built-in ones and those added by downstream packages
#' with [register_facade()].
#'
#' @return A list mirroring \code{\link{FACADE_REGISTRY}} but reflecting
#'   any entries added via \code{\link{register_facade}} from downstream
#'   packages. Each entry also holds \code{params}: the parameters the method takes in the \code{method} list of
#'   [build_contrast_analysis()], as a named character vector of their default expressions.
#' @export
#' @family modelling
#' @examples
#' head(names(list_facades()))
#' list_facades()$lm_impute$params
list_facades <- function() {
  lapply(as.list(.facade_registry_env, sorted = TRUE), function(entry) {
    generator <- utils::getFromNamespace(entry$class, entry$package)
    entry$params <- vapply(.facade_params(generator), function(x) paste(deparse(x), collapse = " "), character(1))
    entry
  })
}

#' Registry of available contrast facade classes
#'
#' Read-only snapshot of the built-in prolfqua facade registry, taken at
#' package load time. It is derived from the single source of truth
#' (\code{.seed_facade_registry()}); use \code{\link{register_facade}} to add
#' entries from downstream packages, \code{\link{lookup_facade}} to resolve a
#' single entry, and \code{\link{list_facades}()} to enumerate the live
#' registry (which reflects downstream registrations).
#'
#' Each entry has fields \code{class}, \code{needs}, \code{package},
#' and \code{needs_saint_annotation}.
#'
#' @return A named list of built-in facade registry entries.
#' @export
#' @examples
#' names(FACADE_REGISTRY)
#' FACADE_REGISTRY$limma$class
FACADE_REGISTRY <- structure(
  as.list(.facade_registry_env, sorted = TRUE),
  class = c("facade_registry", "list")
)
