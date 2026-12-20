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

#' One linfct per model. Models with the coefficients of the complete model fit share its
#'
#' linfct, also when some of them are aliased (an empty cell): contrasts keep their complete-design meaning and their
#' estimability is checked per model. Models with other coefficients (dropped factor levels) get their own linfct from
#' `linfct_fun`.
#' @param model_df table with one fitted model and diagnostics per feature
#' @param contrasts named character vector of contrast expressions
#' @param avg include average-abundance linear functions
#' @param label progress label
#' @param linfct_fun function constructing linear functions for one fit
#' @noRd
.linfct_per_model <- function(model_df, contrasts, avg, label, linfct_fun = .linfct) {
  res <- vector(mode = "list", nrow(model_df))
  pb <- .make_progress(nrow(model_df), label = label)
  if (nrow(model_df) > 0) {
    complete_model <- .get_complete_model_fit(model_df)$linear_model[[1]]
    compmodel <- .linfct(complete_model, contrasts, avg = avg)
    complete_coefficients <- names(.model_coefficients(complete_model))
  }
  # the linear functions of a fit depend on its coefficients and the levels of its factors only: once per pattern
  computed <- list()
  for (i in seq_along(model_df$linear_model)) {
    pb$tick()
    model <- model_df$linear_model[[i]]
    if (identical(names(.model_coefficients(model)), complete_coefficients)) {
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

#' The linear functions of each fit, computed once per pattern (`.linfct_pattern()`)
#' @param fits list of fitted models; `NULL` where there is no fit
#' @param linfct_fun function constructing the linear functions of one fit
#' @return a list with the linear functions of each fit, `NULL` where there is no fit
#' @noRd
.linfct_of_fits <- function(fits, linfct_fun) {
  res <- vector(mode = "list", length(fits))
  has_fit <- !vapply(fits, is.null, logical(1))
  keys <- vapply(fits[has_fit], .linfct_pattern, character(1))
  first <- !duplicated(keys)
  computed <- lapply(fits[has_fit][first], linfct_fun)
  res[has_fit] <- computed[match(keys, keys[first])]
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
    dplyr::filter(startsWith(.data$contrast, "avg_")) |>
    dplyr::mutate(contrast = sub("^avg_", "", .data$contrast)) |>
    dplyr::select(dplyr::all_of(c(feature_id, "contrast")), avg_abundance = "estimate")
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

#' Set to NA the contrasts of a refitted model that no observed response enters
#'
#' Such a contrast compares only values the refit entered, e.g. two groups without observations, both at the LOD:
#' it carries no information and is not estimated, as a contrast of coefficients the fit lacks. The `avg_` rows
#' (average abundances) stay.
#' @param result contrast table of one model, or a failure marker
#' @param m fitted model; a refit has the attribute `imputed_rows`, the rows it entered
#' @param linfct contrast weights on its coefficients
#' @noRd
.na_unobserved_contrasts <- function(result, m, linfct) {
  imputed_rows <- attr(m, "imputed_rows")
  if (!is.data.frame(result) || !any(imputed_rows)) {
    return(result)
  }
  n <- nrow(m$model)
  root_weight <- sqrt(stats::weights(m) %||% rep(1, n))
  # the QR of an lm fit is that of the weighted design, unless lm.wfit() left out rows of weight 0; rlm and Rfit fits
  # keep other decompositions
  lm_fit <- identical(setdiff(class(m), "imputed_model"), "lm")
  weighted_qr <- if (lm_fit && !any(root_weight == 0)) {
    m[["qr"]]
  } else {
    qr(root_weight * stats::model.matrix(stats::terms(m), m$model))
  }
  # change of the coefficients per unit change of each observed response
  shift <- qr.coef(weighted_qr, diag(root_weight, n)[, !imputed_rows, drop = FALSE])
  shift[is.na(shift)] <- 0
  in_model <- intersect(colnames(linfct), rownames(shift))
  sensitivity <- linfct[, in_model, drop = FALSE] %*% shift[in_model, , drop = FALSE]
  unobserved <- rownames(linfct)[rowSums(!.is_zero(sensitivity)) == 0 & !startsWith(rownames(linfct), "avg_")]
  result[result$lhs %in% unobserved, c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")] <- NA
  result
}

#' Take the contrasts a rescued model's observed-data fit estimates from that fit
#'
#' A rescue refit enters the LOD and borrows its variance only for the contrasts that need it: the rows the protein's
#' fit to its observed values estimates and tests come from that fit, with its own residual variance and degrees of
#' freedom and no LOD variance. `from_refit` marks the rows that stay with the refit. The observed-data fit lacks the
#' levels without observations, so its coefficients differ from the refit's and it gets its own linear functions, as
#' in `lm`.
#' @param result contrast table of one model, or a failure marker
#' @param m fitted model; a rescue refit has the attribute `observed_fit`
#' @param contrastfun function computing the contrasts of one fit
#' @param observed_linfct the linear functions of the observed-data fit, from `.linfct_of_fits()`
#' @noRd
.with_observed_fit_contrasts <- function(result, m, contrastfun, observed_linfct) {
  if (!is.data.frame(result)) {
    return(result)
  }
  result$from_refit <- TRUE
  result$observed_sigma_borrowed <- FALSE
  observed_fit <- attr(m, "observed_fit")
  if (is.null(observed_fit)) {
    return(result)
  }
  observed <- contrastfun(observed_fit, observed_linfct)
  # an observed-data fit with one level has no contrasts
  if (nrow(observed) == 0L) {
    return(result)
  }
  observed <- observed[match(result$lhs, observed$lhs), ]
  # a contrast the observed-data fit estimates but cannot test (no residual degrees of freedom) stays with the refit
  use <- !is.na(observed$p.value)
  observed$lod.variance <- 0
  observed$from_refit <- FALSE
  # an observed-data fit without residual variance borrows it (`.borrow_zero_variance()`)
  observed$observed_sigma_borrowed <- inherits(observed_fit, "imputed_model")
  result[use, ] <- observed[use, colnames(result)]
  result
}

#' Label the contrasts of a model with LOD refits
#'
#' Rescue/imputation state lives in a separate `estimate_type` column: rows refit from an LOD-imputed model (flagged
#' by impute_refit_singular) get "lod_imputed", everything else "observed". Models of build_model_impute() also pass
#' on `lod_weight_sum`, the weight their LOD rows received, `sigma_borrowed` and, per contrast, `lod.variance`, the
#' part of the variance from the unknown level of the LOD rows.
#' @param contrast_result contrast table with `from_refit` and `observed_sigma_borrowed`
#' @param models fitted features with `imputed` and, if any, `lod_weight_sum` and `sigma_borrowed`
#' @param feature_id feature key columns
#' @return list with `contrast_result` and `estimate_type`
#' @noRd
.label_imputed_contrasts <- function(contrast_result, models, feature_id) {
  imputed_lookup <- models |>
    dplyr::select(dplyr::all_of(c(feature_id, "imputed")), dplyr::any_of(c("lod_weight_sum", "sigma_borrowed")))
  contrast_result <- dplyr::left_join(contrast_result, imputed_lookup, by = feature_id, relationship = "many-to-one")
  # rows of a rescued protein that its observed-data fit estimates come from that fit
  from_refit <- contrast_result$from_refit %in% TRUE
  estimate_type <- ifelse(contrast_result$imputed %in% TRUE & from_refit, "lod_imputed", "observed")
  if ("sigma_borrowed" %in% colnames(contrast_result)) {
    # contrasts of a fit that failed carry no observed_sigma_borrowed
    observed_borrowed <- if (is.null(contrast_result$observed_sigma_borrowed)) {
      FALSE
    } else {
      contrast_result$observed_sigma_borrowed %in% TRUE
    }
    contrast_result$sigma_borrowed <- (contrast_result$sigma_borrowed & from_refit) | observed_borrowed
  }
  if ("lod_weight_sum" %in% colnames(contrast_result)) {
    contrast_result$lod_weight_sum[!from_refit] <- 0
  }
  contrast_result$imputed <- NULL
  contrast_result$from_refit <- NULL
  contrast_result$observed_sigma_borrowed <- NULL
  list(contrast_result = contrast_result, estimate_type = estimate_type)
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
    #' @description
    #' initialize
    #' create Contrast
    #' @param model a dataframe with a structure similar to that generated by \code{\link{build_model}}
    #' @param contrasts a character vector with contrast specification
    #' @param p.adjust function to adjust the p-values
    #' @param model_name name of contrast method, default WaldTest
    initialize = function(
      model,
      contrasts,
      p.adjust = prolfqua::adjust_p_values,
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
        linfct <- self$get_linfct(global = FALSE)
        contrastfun <- self$contrastfun
        if ("imputed" %in% colnames(self$models)) {
          observed_linfct <- .linfct_of_fits(
            lapply(self$models$linear_model, attr, "observed_fit"),
            function(fit) .linfct_partial_model(fit, self$contrasts, avg = TRUE)
          )
          linfct <- Map(function(fit, observed) list(fit = fit, observed = observed), linfct, observed_linfct)
          contrastfun <- function(m, linfct) {
            result <- .with_lod_variance(self$contrastfun(m, linfct$fit), m, linfct$fit)
            result <- .na_unobserved_contrasts(result, m, linfct$fit)
            .with_observed_fit_contrasts(result, m, self$contrastfun, linfct$observed)
          }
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
          labelled <- .label_imputed_contrasts(contrast_result, self$models, self$feature_id)
          contrast_result <- labelled$contrast_result
          estimate_type <- labelled$estimate_type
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
