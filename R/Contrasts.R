#' Construct factor and interaction contrasts for one complete model
#' @param model model or model specification used by the operation
#' @param contrast named character vector of contrast expressions
#' @param avg include average-abundance linear functions
#' @noRd
.linfct <- function(model, contrast, avg = TRUE) {
  linfct <- .linfct_from_model(model, as_list = FALSE)
  linfct <- unique(linfct) # needed for single factor models
  # each contrast as weights on the groups (factor levels and cells), then on the coefficients
  groups <- diag(nrow(linfct))
  dimnames(groups) <- list(rownames(linfct), rownames(linfct))
  group_weights <- .linfct_matrix_contrasts(groups, contrast)
  linfct_a <- group_weights %*% linfct
  if (avg) {
    # avg_<contrast>: the mean of the groups the contrast compares, each with the share of its absolute weight
    shares <- abs(group_weights) / rowSums(abs(group_weights))
    rownames(shares) <- sprintf("avg_%s", rownames(shares))
    linfct_a <- rbind(linfct_a, shares %*% linfct)
  }
  linfct_a
}

#' Construct the contrasts estimable from one partial model
#' @param model model or model specification used by the operation
#' @param contrast named character vector of contrast expressions
#' @param avg include average-abundance linear functions
#' @noRd
.linfct_partial_model <- function(model, contrast, avg = TRUE) {
  withCallingHandlers(
    .linfct(model, contrast = contrast, avg = avg),
    warning = function(w) invokeRestart("muffleWarning")
  )
}

#' One linfct per model. With `reuse_complete`, models with the coefficients of the complete model fit share its
#'
#' linfct, also when some of them are aliased (an empty cell): contrasts keep their complete-design meaning and their
#' estimability is checked per model. Models with other coefficients (dropped factor levels) get their own linfct from
#' `linfct_fun`.
#' @param model_df table with one fitted model and diagnostics per feature
#' @param contrasts named character vector of contrast expressions
#' @param avg include average-abundance linear functions
#' @param label progress label
#' @param linfct_fun function constructing linear functions for one fit
#' @param reuse_complete reuse the complete model's linear function for fits with its coefficients
#' @noRd
.linfct_per_model <- function(model_df, contrasts, avg, label, linfct_fun = .linfct, reuse_complete = TRUE) {
  res <- vector(mode = "list", nrow(model_df))
  pb <- .make_progress(nrow(model_df), label = label)
  if (reuse_complete && nrow(model_df) > 0) {
    complete_model <- .get_complete_model_fit(model_df)$linear_model[[1]]
    compmodel <- .linfct(complete_model, contrasts, avg = avg)
    complete_coefficients <- names(.model_coefficients(complete_model))
  }
  # the linear functions of a fit depend on its coefficients and the levels of its factors only: once per pattern
  computed <- list()
  for (i in seq_along(model_df$linear_model)) {
    pb$tick()
    model <- model_df$linear_model[[i]]
    if (reuse_complete && identical(names(.model_coefficients(model)), complete_coefficients)) {
      res[[i]] <- compmodel
      next
    }
    key <- .linfct_pattern(model)
    if (is.null(computed[[key]])) {
      computed[[key]] <- linfct_fun(model, contrast = contrasts, avg = avg)
    }
    res[[i]] <- computed[[key]]
  }
  res
}

#' The pattern a fit's linear functions depend on: its coefficient names and the levels of its factors
#' @param model fitted model
#' @noRd
.linfct_pattern <- function(model) {
  data <- if (inherits(model, "lmerModLmerTest")) model@frame else model$model
  factors <- intersect(attr(stats::terms(model), "term.labels"), colnames(data))
  levels <- vapply(factors, function(f) paste(levels(factor(data[[f]])), collapse = "\r"), character(1))
  paste(c(names(.model_coefficients(model)), factors, levels), collapse = "\n")
}

#' Wald-test finish shared by Contrasts and ContrastsFirth: name the contrast columns, join the `avg_` rows back as
#'
#' avg_abundance, adjust p-values and keep the unmoderated standard error and df.
#' @param contrast_result computed contrast table
#' @param contrasts named character vector of contrast expressions
#' @param feature_id column names identifying the modelled features
#' @param p.adjust p-value adjustment function
#' @param zero_residual_variance function(sigma, scale) flagging rows whose tests are set to NA, or NULL
#' @noRd
.finalize_wald_contrasts <- function(contrast_result, contrasts, feature_id, p.adjust, zero_residual_variance = NULL) {
  contrast_result <- dplyr::rename(ungroup(contrast_result), contrast = "lhs")

  differences <- contrast_result |>
    dplyr::filter(.data$contrast %in% names(contrasts))

  avg_abd <- contrast_result |>
    dplyr::select(dplyr::all_of(c(feature_id, "contrast", "estimate"))) |>
    dplyr::filter(startsWith(.data$contrast, "avg_"))

  avg_abd$contrast <- gsub("^avg_", "", avg_abd$contrast)
  avg_abd <- avg_abd |> dplyr::rename(avg_abundance = "estimate")
  contrast_result <- left_join(differences, avg_abd, by = c(feature_id, "contrast"), relationship = "one-to-one")
  if (!is.null(zero_residual_variance)) {
    zero <- zero_residual_variance(contrast_result$sigma, contrast_result$avg_abundance)
    contrast_result <- .na_zero_variance(contrast_result, zero, feature_id)
  }

  contrast_result <- p.adjust(contrast_result, column = "p.value", group_by_col = "contrast")
  contrast_result <- contrast_result |> relocate("FDR", .after = "estimate")
  contrast_result |>
    dplyr::mutate(
      std.error.unmoderated = .data$std.error,
      df.unmoderated = .data$df
    )
}

#' Add `lod.variance`, the variance of each contrast from the unknown level of the model's LOD rows (0 without them)
#' @param result contrast table of one model, or a failure marker
#' @param m fitted model
#' @param linfct contrast weights on its coefficients
#' @noRd
.with_lod_variance <- function(result, m, linfct) {
  if (!is.data.frame(result)) {
    return(result)
  }
  lod_vcov <- attr(m, "lod_vcov")
  result$lod.variance <- if (is.null(lod_vcov)) {
    0
  } else {
    .contrast_variance(linfct[, colnames(lod_vcov), drop = FALSE], lod_vcov)
  }
  result
}

#' Select standard Wald contrast columns or retain all diagnostics
#' @param contrast_result computed contrast table
#' @param all retain all diagnostic columns
#' @noRd
.select_wald_columns <- function(contrast_result, all) {
  if (all) {
    return(contrast_result)
  }
  dplyr::select(contrast_result, -dplyr::all_of(c("sigma.model", "df.residual.model", "is_singular")))
}

# Contrasts -----

#' Estimate contrasts using Wald Test
#'
#' Each contrast is a Wald test of a linear function of the model coefficients; \code{$get_linfct()} returns
#' these coefficient weights.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("lme4", quietly = TRUE) && requireNamespace("lmerTest", quietly = TRUE)
#'
#' # Fitting mixed effects model to peptide data
#' istar <- prolfqua::sim_lfq_data(level = "peptide")
#'
#' modelFunction <-
#'   strategy_lmer("abundance  ~ group_ + (1 | peptide_Id) + (1 | sample)")
#'
#' config <- istar$config
#' config$hierarchy_keys_depth()
#'
#' mod <- build_model(
#'   istar$data,
#'   modelFunction,
#'   feature_id = config$hierarchy_keys_depth()
#' )
#'
#' ref_lfc <- data.frame(
#'   `(Intercept)` = c(0, 0, 0),
#'   group_B = c(0, 1, 0),
#'   group_Ctrl = c(-1, -1, 1),
#'   row.names = c("groupA_vs_Ctrl", "dil.e_vs_b", "dil.ctrl_vs_b")
#' )
#' Contr <- c(
#'   "groupA_vs_Ctrl" = "group_A - group_Ctrl",
#'   "dil.e_vs_b" = "group_B - group_Ctrl",
#'   "dil.ctrl_vs_b" = "group_Ctrl - group_A"
#' )
#' contrastX <- prolfqua::Contrasts$new(mod, Contr)
#' y <- contrastX$get_linfct(avg = FALSE)
#' stopifnot(all(ref_lfc == y))
#' t <- contrastX$get_linfct(global = FALSE)
#'
#' x <- contrastX$get_contrasts()
#' stopifnot(all(x$p.value < 1 & x$p.value > 0))
#' stopifnot(all(x$avg_abundance > 0))
#' stopifnot(all(x$FDR > 0 & x$FDR < 1))
#'
#' x <- contrastX$get_contrast_sides()
#' xd <- contrastX$column_description()
#' modelFunction <-
#'   strategy_lm("abundance  ~ group_")
#' mod <- build_model(
#'   istar$data,
#'   modelFunction,
#'   feature_id = config$hierarchy_keys_depth()
#' )
#' contrastX <- prolfqua::Contrasts$new(mod, Contr)
#' y <- contrastX$get_linfct(avg = FALSE)
#' stopifnot(all(ref_lfc == y))
#'
#' @noRd
Contrasts <- R6::R6Class(
  "Contrasts",
  inherit = ContrastsInterface,
  public = list(
    #' @field models Model
    models = NULL,
    #' @field contrasts character with contrasts
    contrasts = character(),
    #' @field contrastfun function to compute contrasts
    contrastfun = NULL,
    #' @field model_name model name
    model_name = character(),
    #' @field feature_id name of column containing e.g., protein Id's
    feature_id = character(),
    #' @field p.adjust function to adjust p-values (default prolfqua::adjust_p_values)
    p.adjust = NULL,
    #' @field contrast_result data frame containing results of contrast computation
    contrast_result = NULL,
    #' @field global use a global linear function (determined by get_linfct)
    global = TRUE,
    #' @description
    #' initialize
    #' create Contrast
    #' @param model a dataframe with a structure similar to that generated by \code{\link{build_model}}
    #' @param contrasts a character vector with contrast specification
    #' @param p.adjust function to adjust the p-values
    #' @param global development/internal argument (if FALSE determine linfct for each model.)
    #' @param model_name name of contrast method, default WaldTest
    initialize = function(
      model,
      contrasts,
      p.adjust = prolfqua::adjust_p_values,
      global = FALSE,
      model_name = "WaldTest"
    ) {
      if (!inherits(model, "Model")) {
        abort_bad_argument("model", "be a Model object")
      }
      .assert_named_contrasts(contrasts)
      self$models <- model$model_df |> dplyr::filter(.data$has_model_fit)
      self$contrasts <- contrasts
      self$contrastfun <- model$model_strategy$contrast_fun
      private$zero_residual_variance <- model$model_strategy$zero_residual_variance
      self$model_name <- model_name
      self$feature_id <- model$feature_id
      self$p.adjust <- p.adjust
      self$global <- global
    },
    #' @description
    #' get both sides of contrasts
    get_contrast_sides = function() {
      parse_contrast_sides(self$contrasts)
    },
    #' @description
    #' get linear functions from contrasts
    #' @param global logical TRUE - get the a linear functions for all models, FALSE - linear function for each model
    #' @param avg logical TRUE - get also linfct for averages
    get_linfct = function(global = TRUE, avg = TRUE) {
      if (global) {
        model <- .get_complete_model_fit(self$models)$linear_model[[1]]
        res <- .linfct(model, self$contrasts, avg = avg)
        return(res)
      }
      .linfct_per_model(self$models, self$contrasts, avg, "linfct", linfct_fun = .linfct_partial_model)
    },
    #' @description
    #' get table with contrast estimates
    #' @param all should all columns be returned (default FALSE)
    #' @return data.frame with contrasts
    #'
    get_contrasts = function(all = FALSE) {
      if (is.null(self$contrast_result)) {
        linfct <- self$get_linfct(global = self$global)
        contrastfun <- self$contrastfun
        if ("imputed" %in% colnames(self$models)) {
          contrastfun <- function(m, linfct) .with_lod_variance(self$contrastfun(m, linfct), m, linfct)
        }
        contrast_result <- .contrasts_linfct(
          self$models,
          linfct,
          feature_id = self$feature_id,
          contrastfun = contrastfun
        )
        contrast_result <- .finalize_wald_contrasts(
          contrast_result,
          self$contrasts,
          self$feature_id,
          self$p.adjust,
          zero_residual_variance = private$zero_residual_variance
        )
        # Stamp model_name uniformly with the model identity. Rescue/imputation
        # state lives in a separate `estimate_type` column: rows refit from an
        # LOD-imputed model (flagged by impute_refit_singular) get
        # "lod_imputed", everything else "observed". Models of build_model_impute() also pass on
        # `lod_weight_sum`, the weight their LOD rows received, `sigma_borrowed` and, per contrast, `lod.variance`,
        # the part of the variance from the unknown level of the LOD rows.
        estimate_type <- "observed"
        if ("imputed" %in% colnames(self$models)) {
          imputed_lookup <- self$models |>
            dplyr::select(
              dplyr::all_of(c(self$feature_id, "imputed")),
              dplyr::any_of(c("lod_weight_sum", "sigma_borrowed"))
            )
          contrast_result <- dplyr::left_join(
            contrast_result,
            imputed_lookup,
            by = self$feature_id,
            relationship = "many-to-one"
          )
          estimate_type <- ifelse(
            !is.na(contrast_result$imputed) & contrast_result$imputed,
            "lod_imputed",
            "observed"
          )
          contrast_result$imputed <- NULL
        }
        self$contrast_result <- .stamp_model_identity(contrast_result, self$model_name, estimate_type)
      }
      res <- .select_wald_columns(self$contrast_result, all)
      .stop_if_missing_columns(res, super$column_description()$column_name, "return contrasts")
      res
    }
  ),
  private = list(
    zero_residual_variance = NULL
  )
)
