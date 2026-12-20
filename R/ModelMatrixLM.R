# ModelMatrixLM -----

# Models -----

#' Per-feature lm models fitted on the wide response matrix
#'
#' The model of the lm and deqms facades. Holds the cells (`cells`, a `CellGrid`), the fits to the observed responses
#' (`observed`, a `FitSet`), the fits of the models (`fit`: the observed fits here, the refits in
#' `ModelMatrixLMImputed`), and, like `Model`, a `model_df` with one row per feature and the fit summaries. Fields are
#' set when the model is created and not changed after.
#' @noRd
ModelMatrixLM <- R6::R6Class(
  "ModelMatrixLM",
  inherit = ModelInterface,
  public = list(
    #' @field cells the `CellGrid`
    cells = NULL,
    #' @field observed `FitSet` of the fits to the observed responses
    observed = NULL,
    #' @field fit `FitSet` of the models
    fit = NULL,
    #' @field refit per feature: its model is a refit on data completed to every sample
    refit = NULL,
    #' @field model_df one row per feature with the fit summaries
    model_df = NULL,
    #' @field model_name model name
    model_name = character(),
    #' @field feature_id feature key columns
    feature_id = character(),
    #' @field model_strategy the `StrategyLM`
    model_strategy = NULL,
    #' @description create the model from the fits to the observed responses
    #' @param cells the `CellGrid`
    #' @param observed `FitSet` of the fits to the observed responses
    #' @param model_strategy `StrategyLM`
    #' @param model_name model name
    #' @param feature_id feature key columns
    initialize = function(cells, observed, model_strategy, model_name, feature_id) {
      self$cells <- cells
      self$observed <- observed
      self$fit <- observed
      self$refit <- rep(FALSE, nrow(cells$y))
      self$model_strategy <- model_strategy
      self$model_name <- model_name
      self$feature_id <- feature_id
      self$model_df <- .matrix_lm_model_df(cells$rowdata, observed)
    },
    #' @description contrast rows of every fitted feature, as `.contrasts_linfct()` gives them for lm fits
    #' @param contrasts named contrasts
    #' @return tibble with the feature keys, `lhs`, `sigma`, `df`, `estimate`, `std.error`, `statistic`, `p.value`,
    #'   `conf.low`, `conf.high`, `is_singular`, `sigma.model` and `df.residual.model`
    contrast_rows = function(contrasts) {
      .matrix_lm_model_columns(self, .matrix_lm_contrast_block(self$fit, .matrix_lm_linfct(self, contrasts)))
    },
    #' @description the contrast table with its estimate type
    #' @param contrast_result the finalized contrast table
    #' @return list with `contrast_result` and `estimate_type`
    label_contrasts = function(contrast_result) {
      list(contrast_result = contrast_result, estimate_type = "observed")
    },
    #' @description per feature, whether its model is a refit at the LOD that counts as imputed
    imputed_features = function() {
      rep(FALSE, nrow(self$model_df))
    }
  )
)

#' The cells and the fits to the observed responses of every feature
#' @param lfqdata [LFQData] at the modelled level
#' @param strategy `StrategyLM`
#' @param model_name model name, the label of the progress output
#' @param factors annotation columns of the LOD's groups, kept in the cells
#' @return list with `cells` (`CellGrid`) and `observed` (`FitSet`)
#' @noRd
.fit_observed <- function(lfqdata, strategy, model_name, factors = character()) {
  .assert_model_input(lfqdata)
  cells <- .cell_grid(lfqdata, strategy, factors = factors)
  pb <- .make_progress(nrow(cells$y), label = model_name)
  observed <- .lm_fit_features(
    cells,
    seq_len(nrow(cells$y)),
    on_error = function(i) .lm_fit_error(cells, i, strategy),
    tick = function(n) pb$tick(n)
  )
  list(cells = cells, observed = observed)
}

#' Build the per-feature lm models of the lm and deqms facades on the matrix fit
#' @param lfqdata [LFQData] at the modelled level
#' @param strategy `StrategyLM`
#' @param model_name model name
#' @return `ModelMatrixLM`
#' @noRd
.build_model_matrix_lm <- function(lfqdata, strategy, model_name = strategy$model_name) {
  fitted <- .fit_observed(lfqdata, strategy, model_name)
  model <- ModelMatrixLM$new(fitted$cells, fitted$observed, strategy, model_name, lfqdata$feature_id())
  .add_model_step(model, strategy, list(lfqdata$get_record()))
  .record_matrix_lm_fits(model)
  model$get_record()$report()
  model
}

#' Record the fit outcomes of a `ModelMatrixLM` as `.record_model_fits()` records those of a `Model`
#' @param model `ModelMatrixLM`
#' @param imputed per feature, refit at the LOD; NULL for a model without refits
#' @noRd
.record_matrix_lm_fits <- function(model, imputed = NULL) {
  fits <- model$model_df
  fitted <- fits$has_model_fit
  # a refit's data has its missing responses entered, so it drops none
  dropped <- as.integer(rowSums(model$cells$present & is.na(model$cells$y)))
  .record_fit_events(
    model$get_record(),
    ids = .key_ids(fits, model$feature_id),
    fitted = fitted,
    errors = trimws(model$fit$error),
    warnings = rep(list(character()), nrow(fits)),
    converged = fits$converged,
    is_singular = fits$is_singular,
    n_dropped = ifelse(fitted & !model$refit, dropped, 0L),
    imputed = imputed
  )
}

#' One row per feature with the fit summaries `.model_analyse()` gives
#' @noRd
.matrix_lm_model_df <- function(rowdata, fitset) {
  fitted <- is.na(fitset$error)
  nr_coef <- vapply(fitset$design_of, function(d) ncol(fitset$designs[[d]]$X) %||% NA_integer_, integer(1))
  df <- tibble::as_tibble(rowdata)
  df$has_model_fit <- fitted
  df$is_singular <- ifelse(fitted, fitset$rank < nr_coef | fitset$df.residual < 2, NA)
  df$df.residual <- as.numeric(fitset$df.residual)
  df$sigma <- fitset$sigma
  df$nr_coef <- ifelse(fitted, nr_coef, NA_integer_)
  df$nr_coef_not_NA <- fitset$rank
  df$converged <- ifelse(fitted, TRUE, NA)
  df$iterations <- NA_integer_
  df
}

# Contrasts of the matrix fit -----

#' Linear functions of the contrasts for each design of a fit set
#'
#' As `.linfct_per_model()`: the fit with the most estimated coefficients and more than one residual degree of
#' freedom gives the linear functions of every design with its coefficients; other designs get their own.
#' @param model `ModelMatrixLM`
#' @param contrasts named contrasts
#' @param avg also the linear functions of the mean of the groups each contrast compares
#' @return list with one matrix per design of `model$fit`, NULL for a design without fitted features
#' @noRd
.matrix_lm_linfct <- function(model, contrasts, avg = TRUE) {
  fit <- model$fit
  complete <- .matrix_lm_complete_design(model)
  complete_linfct <- .linfct(.matrix_lm_stub(fit$designs[[complete]]), contrasts, avg = avg)
  complete_names <- colnames(fit$designs[[complete]]$X)
  lapply(fit$designs, function(design) {
    if (length(design$members) == 0L) {
      return(NULL)
    }
    if (identical(colnames(design$X), complete_names)) {
      return(complete_linfct)
    }
    .linfct_partial_model(.matrix_lm_stub(design), contrasts, avg = avg)
  })
}

#' The design of the first fit with the most estimated coefficients and more than one residual degree of freedom
#' @noRd
.matrix_lm_complete_design <- function(model) {
  fits <- model$model_df
  fitted <- fits$has_model_fit
  if (!any(fitted)) {
    abort_prolfqua("No feature has an lm fit, so there are no contrasts.")
  }
  most <- fitted & fits$nr_coef_not_NA == max(fits$nr_coef_not_NA[fitted]) & fits$df.residual > 1
  if (!any(most, na.rm = TRUE)) {
    abort_prolfqua("No feature with all coefficients estimated has more than one residual degree of freedom.")
  }
  model$fit$design_of[which(most)[1]]
}

#' What `.linfct()` reads of an lm fit: its model frame, terms and coefficient names
#' @noRd
.matrix_lm_stub <- function(design) {
  list(
    model = design$frame,
    terms = design$terms,
    coefficients = stats::setNames(rep(0, ncol(design$X)), colnames(design$X))
  )
}

#' Estimate, standard error and t test of each row of `linfct` for features of design `d`
#'
#' As `.compute_estimable_contrast()` per feature: aliased coefficients count as 0, a function a feature with aliased
#' coefficients cannot estimate is NA, and a feature without residual degrees of freedom has an estimate only. With
#' `lod`, also the variance from the unknown level of the LOD rows (`.with_lod_variance()`), and functions that do not
#' depend on the observed responses of a refit are NA (`.na_unobserved_contrasts()`).
#' @param fitset fit set
#' @param d design index
#' @param linfct linear functions, one row each, columns the coefficients of the design
#' @param confint confidence level
#' @param members features of the design to compute, all by default
#' @param lod also `lod.variance` and the check of the refits
#' @return list of matrices (features x functions): `estimate`, `std.error`, `statistic`, `p.value`, `conf.low`,
#'   `conf.high` and with `lod` `lod.variance`
#' @noRd
.matrix_lm_estimates <- function(fitset, d, linfct, confint = 0.95, members = NULL, lod = FALSE) {
  design <- fitset$designs[[d]]
  rows <- if (is.null(members)) seq_along(design$members) else match(members, design$members)
  members <- design$members[rows]
  coefficients <- design$coefficients[rows, , drop = FALSE]
  coefficients[is.na(coefficients)] <- 0
  cov <- design$cov[rows, , drop = FALSE]
  cov[is.na(cov)] <- 0
  estimate <- coefficients %*% t(linfct)
  outer_rows <- matrix(
    vapply(seq_len(nrow(linfct)), function(j) as.vector(tcrossprod(linfct[j, ])), numeric(ncol(linfct)^2)),
    ncol = nrow(linfct)
  )
  df <- fitset$df.residual[members]
  tested <- df > 0
  std.error <- sqrt(fitset$scale[members] * (cov %*% outer_rows))
  std.error[!tested, ] <- NA
  statistic <- estimate / std.error
  p.value <- 2 * stats::pt(abs(statistic), df, lower.tail = FALSE)
  quantile <- rep(NA_real_, length(members))
  quantile[tested] <- -stats::qt((1 - confint) / 2, df[tested])
  result <- list(
    estimate = estimate,
    std.error = std.error,
    statistic = statistic,
    p.value = p.value,
    conf.low = estimate - quantile * std.error,
    conf.high = estimate + quantile * std.error
  )
  na_rows <- function(result, k, rows) {
    for (name in setdiff(names(result), "lod.variance")) {
      result[[name]][k, rows] <- NA
    }
    result
  }
  for (k in which(!vapply(fitset$qr[members], is.null, logical(1)))) {
    result <- na_rows(result, k, !.estimable_linfct(linfct, fitset$qr[[members[k]]]))
  }
  if (lod) {
    result$lod.variance <- .matrix_lm_lod_variance(design, rows, linfct, outer_rows)
    differences <- !startsWith(rownames(linfct), "avg_")
    for (k in which(!vapply(fitset$shift[members], is.null, logical(1)))) {
      sensitivity <- linfct %*% fitset$shift[[members[k]]]
      result <- na_rows(result, k, rowSums(!.is_zero(sensitivity)) == 0 & differences)
    }
  }
  result
}

#' Variance of each function from the unknown level of the LOD rows, as `.with_lod_variance()`
#'
#' A function that uses a coefficient whose LOD covariance is NA (an aliased coefficient) gets NA.
#' @noRd
.matrix_lm_lod_variance <- function(design, rows, linfct, outer_rows) {
  if (is.null(design$lod_cov)) {
    return(matrix(0, length(rows), nrow(linfct)))
  }
  lod_cov <- design$lod_cov[rows, , drop = FALSE]
  with_na <- which(rowSums(is.na(lod_cov)) > 0)
  complete <- lod_cov
  complete[is.na(complete)] <- 0
  variance <- complete %*% outer_rows
  p <- ncol(linfct)
  for (k in with_na) {
    covariance <- matrix(lod_cov[k, ], p, p)
    variance[k, ] <- .contrast_variance(linfct, covariance)
  }
  variance
}

#' Contrast rows of the features of a fit set, one block per design, as `.contrasts_linfct()` gives them
#' @param fitset fit set
#' @param linfct linear functions per design
#' @param members features to compute, NULL for all fitted
#' @param lod also `lod.variance` and the check of the refits
#' @return tibble with `.feature`, `lhs`, `sigma`, `df` and the columns of `.matrix_lm_estimates()`, ordered by
#'   feature and function
#' @noRd
.matrix_lm_contrast_block <- function(fitset, linfct, members = NULL, lod = FALSE) {
  with_rows <- vapply(linfct, function(l) !is.null(l) && nrow(l) > 0L, logical(1))
  parts <- lapply(which(with_rows), function(d) {
    design_members <- fitset$designs[[d]]$members
    selected <- if (is.null(members)) design_members else intersect(design_members, members)
    if (length(selected) == 0L) {
      return(NULL)
    }
    functions <- linfct[[d]]
    estimates <- .matrix_lm_estimates(fitset, d, functions, members = selected, lod = lod)
    n_functions <- nrow(functions)
    tibble::new_tibble(
      c(
        list(
          .feature = rep(selected, each = n_functions),
          .function = rep(seq_len(n_functions), length(selected)),
          lhs = rep(rownames(functions), length(selected)),
          sigma = rep(fitset$sigma[selected], each = n_functions),
          df = rep(fitset$df.residual[selected], each = n_functions)
        ),
        lapply(estimates, function(m) as.vector(t(m)))
      ),
      nrow = n_functions * length(selected)
    )
  })
  columns <- c("estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high", if (lod) "lod.variance")
  prototype <- tibble::tibble(
    .feature = integer(),
    .function = integer(),
    lhs = character(),
    sigma = double(),
    df = integer(),
    !!!stats::setNames(rep(list(double()), length(columns)), columns)
  )
  rows <- dplyr::bind_rows(c(list(prototype), parts))
  rows[order(rows$.feature, rows$.function), , drop = FALSE]
}

#' The contrast rows of a block with the feature keys and the model columns `is_singular`, `sigma.model` and
#' `df.residual.model`
#' @param model `ModelMatrixLM`
#' @param rows result of `.matrix_lm_contrast_block()`
#' @noRd
.matrix_lm_model_columns <- function(model, rows) {
  fits <- model$model_df[rows$.feature, , drop = FALSE]
  dplyr::bind_cols(
    fits[, model$feature_id, drop = FALSE],
    rows[, setdiff(names(rows), c(".feature", ".function")), drop = FALSE],
    tibble::tibble(is_singular = fits$is_singular, sigma.model = fits$sigma, df.residual.model = fits$df.residual)
  )
}

#' Contrasts of the per-feature lm models of a `ModelMatrixLM`
#'
#' Gives the table `Contrasts` gives for the same models: one Wald test per feature and contrast, with the average
#' abundance of the groups it compares.
#' @noRd
ContrastsMatrixLM <- R6::R6Class(
  "ContrastsMatrixLM",
  inherit = ContrastsInterface,
  public = list(
    #' @field model the `ModelMatrixLM`
    model = NULL,
    #' @field contrasts named contrasts
    contrasts = character(),
    #' @field model_name model name of the result
    model_name = character(),
    #' @field feature_id feature key columns
    feature_id = character(),
    #' @field p.adjust p-value adjustment
    p.adjust = NULL,
    #' @field contrast_result computed contrasts
    contrast_result = NULL,
    #' @description create the contrasts
    #' @param model `ModelMatrixLM`
    #' @param contrasts named contrasts
    #' @param p.adjust p-value adjustment
    #' @param model_name model name of the result
    initialize = function(model, contrasts, p.adjust = prolfqua::adjust_p_values, model_name = "WaldTest") {
      if (!inherits(model, "ModelMatrixLM")) {
        abort_bad_argument("model", "be a ModelMatrixLM object")
      }
      .assert_named_contrasts(contrasts)
      self$model <- model
      self$contrasts <- contrasts
      self$model_name <- model_name
      self$feature_id <- model$feature_id
      self$p.adjust <- p.adjust
    },
    #' @description linear functions of the contrasts
    #' @param global those of the fit with the most coefficients (TRUE) or one matrix per fitted feature
    #' @param avg also those of the group means each contrast compares
    get_linfct = function(global = TRUE, avg = TRUE) {
      if (global) {
        design <- self$model$fit$designs[[.matrix_lm_complete_design(self$model)]]
        return(.linfct(.matrix_lm_stub(design), self$contrasts, avg = avg))
      }
      linfct <- .matrix_lm_linfct(self$model, self$contrasts, avg = avg)
      linfct[self$model$fit$design_of[self$model$model_df$has_model_fit]]
    },
    #' @description contrast table
    #' @param all keep the model columns `sigma.model`, `df.residual.model` and `is_singular`
    get_contrasts = function(all = FALSE) {
      if (is.null(self$contrast_result)) {
        result <- .finalize_wald_contrasts(
          self$model$contrast_rows(self$contrasts),
          self$contrasts,
          self$feature_id,
          self$p.adjust,
          zero_residual_variance = self$model$model_strategy$zero_residual_variance
        )
        labelled <- self$model$label_contrasts(result)
        self$contrast_result <- .stamp_model_identity(
          labelled$contrast_result,
          self$model_name,
          labelled$estimate_type
        )
      }
      res <- .select_wald_columns(self$contrast_result, all)
      .stop_if_missing_columns(res, super$column_description()$column_name, "return contrasts")
      res
    }
  )
)

# Accessors of the matrix fit -----

#' Indices of the fitted features
#' @noRd
.matrix_lm_fitted <- function(model) {
  which(model$model_df$has_model_fit)
}

#' @export
.model_coef.ModelMatrixLM <- function(model, n = Inf) {
  fit <- model$fit
  features <- utils::head(.matrix_lm_fitted(model), n)
  results <- lapply(features, function(i) {
    at <- fit$row(i)
    .fit_table(
      term = colnames(at$design$X),
      estimate = unname(at$design$coefficients[at$row, ]),
      std.error = unname(sqrt(diag(fit$vcov(i)))),
      df = rep(fit$df.residual[i], ncol(at$design$X))
    )
  })
  result <- .bind_fit_results(
    model$model_df[features, , drop = FALSE],
    model$feature_id,
    results,
    tibble::tibble(term = character(), estimate = double(), std.error = double(), df = double())
  )
  result[seq_len(min(n, nrow(result))), , drop = FALSE]
}

#' @export
.model_vcov.ModelMatrixLM <- function(model) {
  features <- .matrix_lm_fitted(model)
  .bind_fit_results(
    model$model_df[features, , drop = FALSE],
    model$feature_id,
    lapply(features, function(i) .covariance_table(model$fit$vcov(i))),
    tibble::tibble(term = character(), term2 = character(), covariance = double())
  )
}

#' @export
.model_nobs.ModelMatrixLM <- function(model) {
  features <- .matrix_lm_fitted(model)
  dplyr::bind_cols(
    model$model_df[features, model$feature_id, drop = FALSE],
    nobs = as.numeric(model$fit$nobs[features])
  )
}

#' @export
.model_formula.ModelMatrixLM <- function(model) model$model_strategy$formula

#' @export
.model_fit_status.ModelMatrixLM <- function(model) .fit_status_table(model$model_df)

#' Fitted values of the observed cells of the fitted features, one per long row
#'
#' The fitted value of a cell is its response less the fit's residual, as `fitted()` of an lm. Rows follow the
#' features, then the long data, or for a refit (whose data is completed to every sample) the samples.
#' @noRd
.matrix_lm_cell_values <- function(model, features) {
  cells <- model$cells
  fit <- model$fit
  entered <- fit$entered %||% matrix(FALSE, nrow(fit$mask), ncol(fit$mask))
  used <- fit$mask[cells$cell] & !entered[cells$cell]
  rows <- which(cells$cell[, 1L] %in% features & used)
  feature <- cells$cell[rows, 1L]
  sample <- cells$cell[rows, 2L]
  rows <- rows[order(match(feature, features), ifelse(model$refit[feature], sample, rows))]
  feature <- cells$cell[rows, 1L]
  sample <- cells$cell[rows, 2L]
  residual <- vapply(
    seq_along(rows),
    function(k) fit$residuals[[feature[k]]][sum(fit$mask[feature[k], seq_len(sample[k])])],
    numeric(1)
  )
  response <- cells$y[cbind(feature, sample)]
  list(rows = rows, response = response, fitted = response - residual)
}

#' @export
.model_values.ModelMatrixLM <- function(model, lfqdata) {
  cells <- model$cells
  keys <- intersect(setdiff(.value_keys(model, lfqdata), model$feature_id), names(cells$long))
  values <- .matrix_lm_cell_values(model, .matrix_lm_fitted(model))
  imputed <- model$imputed_features()
  dplyr::bind_cols(
    cells$long[values$rows, c(model$feature_id, keys), drop = FALSE],
    tibble::tibble(
      response = values$response,
      fitted = values$fitted,
      residual = values$response - values$fitted,
      imputed = imputed[cells$cell[values$rows, 1L]]
    )
  )
}

#' @export
.model_group_means.ModelMatrixLM <- function(model, features, level = 0.95) {
  fit <- model$fit
  selected <- which(model$model_df$has_model_fit & model$model_df[[model$feature_id[1]]] %in% features)
  results <- lapply(selected, function(i) {
    d <- fit$design_of[i]
    linear <- .linfct_from_model(.matrix_lm_stub(fit$designs[[d]]))$linfct_interactions
    estimates <- .matrix_lm_estimates(fit, d, linear, confint = level, members = i)
    tibble::tibble(
      group = rownames(linear),
      estimate = as.vector(estimates$estimate),
      conf.low = as.vector(estimates$conf.low),
      conf.high = as.vector(estimates$conf.high)
    )
  })
  .bind_fit_results(
    model$model_df[selected, , drop = FALSE],
    model$feature_id,
    results,
    tibble::tibble(group = character(), estimate = double(), conf.low = double(), conf.high = double())
  )
}

#' Predictions of each feature's model for the rows of `newdata`; NA for levels the model does not know
#' @param fitset fit set
#' @param feature feature of each row of `newdata` (NA for none)
#' @param newdata rows with the predictors
#' @noRd
.matrix_lm_predict <- function(fitset, feature, newdata) {
  prediction <- rep(NA_real_, nrow(newdata))
  for (d in unique(stats::na.omit(fitset$design_of[feature]))) {
    design <- fitset$designs[[d]]
    rows <- which(fitset$design_of[feature] == d)
    known <- rep(TRUE, length(rows))
    for (variable in names(design$xlevels)) {
      known <- known & as.character(newdata[[variable]][rows]) %in% design$xlevels[[variable]]
    }
    rows <- rows[known]
    if (length(rows) == 0L) {
      next
    }
    frame <- stats::model.frame(
      design$terms,
      newdata[rows, , drop = FALSE],
      na.action = stats::na.pass,
      xlev = design$xlevels
    )
    x <- stats::model.matrix(design$terms, frame)
    coefficients <- design$coefficients[match(feature[rows], design$members), colnames(x), drop = FALSE]
    coefficients[is.na(coefficients)] <- 0
    prediction[rows] <- rowSums(x * coefficients)
  }
  prediction
}

#' @export
.model_predict.ModelMatrixLM <- function(model, newdata) {
  feature <- match(.unite_keys(newdata, model$feature_id), .unite_keys(model$model_df, model$feature_id))
  feature[!is.na(feature) & !model$model_df$has_model_fit[feature]] <- NA
  imputed <- model$imputed_features()
  dplyr::mutate(
    newdata,
    prediction = .matrix_lm_predict(model$fit, feature, newdata),
    imputed = !is.na(feature) & imputed[feature] %in% TRUE
  )
}
