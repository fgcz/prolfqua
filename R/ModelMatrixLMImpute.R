# ModelMatrixLMImputed -----

#' Per-feature lm models of the lm_impute facade, fitted on the wide response matrix
#'
#' A `ModelMatrixLM` whose `fit` holds, for the features its `DetectionModel` refits, the refits with the missing
#' responses entered (`refit`), and the fits that borrow their residual variance. A refit with an observed-data fit
#' may take from that fit the contrasts it tests (`alternative`); that fit may itself borrow its variance
#' (`observed_borrowed`). Fields are set when the model is created and not changed after.
#' @noRd
ModelMatrixLMImputed <- R6::R6Class(
  "ModelMatrixLMImputed",
  inherit = ModelMatrixLM,
  public = list(
    #' @field alternative per feature: a refit whose observed-data fit gives the contrasts that fit tests
    alternative = NULL,
    #' @field observed_borrowed per feature: that observed-data fit borrows its variance
    observed_borrowed = NULL,
    #' @field lod the `LimitOfDetection`
    lod = NULL,
    #' @field detection the `DetectionModel`
    detection = NULL,
    #' @description create the model
    #' @param cells the `CellGrid`
    #' @param observed `FitSet` of the fits to the observed responses
    #' @param models result of `.matrix_impute_models()`: `fit`, `observed` (with the borrowed variances),
    #'   `model_df`, `refit`, `alternative` and `observed_borrowed`
    #' @param lod `LimitOfDetection`
    #' @param detection `DetectionModel`
    #' @param model_strategy `StrategyLM`
    #' @param model_name model name
    #' @param feature_id feature key columns
    initialize = function(cells, observed, models, lod, detection, model_strategy, model_name, feature_id) {
      super$initialize(cells, observed, model_strategy, model_name, feature_id)
      self$observed <- models$observed
      self$fit <- models$fit
      self$model_df <- models$model_df
      self$refit <- models$refit
      self$alternative <- models$alternative
      self$observed_borrowed <- models$observed_borrowed
      self$lod <- lod
      self$detection <- detection
    },
    #' @description contrast rows of every fitted feature with `lod.variance`, `from_refit` and
    #'   `observed_sigma_borrowed`; a refit with an observed-data fit takes from that fit the contrasts it tests
    #' @param contrasts named contrasts
    contrast_rows = function(contrasts) {
      rows <- .matrix_lm_contrast_block(self$fit, .matrix_lm_linfct(self, contrasts), lod = TRUE)
      rows$from_refit <- TRUE
      rows$observed_sigma_borrowed <- FALSE
      .matrix_lm_model_columns(self, .matrix_lm_observed_fit_contrasts(self, contrasts, rows))
    },
    #' @description the contrast table with the estimate type "lod_imputed" for the contrasts of imputed refits
    #' @param contrast_result the finalized contrast table
    label_contrasts = function(contrast_result) {
      .label_imputed_contrasts(
        contrast_result,
        self$model_df[self$model_df$has_model_fit, , drop = FALSE],
        self$feature_id
      )
    },
    #' @description per feature, whether its model is a refit that counts as imputed
    imputed_features = function() {
      self$model_df$imputed
    }
  )
)

#' Build the per-feature lm models of the lm_impute facade on the matrix fit
#'
#' The observed-data fits, then the refits of the features `detection` chooses, with the missing responses entered at
#' the values and with the weights it gives, then the borrowed variance of fits without residual variance.
#' @param lfqdata [LFQData] at the modelled level, aggregated
#' @param strategy `StrategyLM`
#' @param model_name model name
#' @param lod `LimitOfDetection`
#' @param borrowing `VarianceBorrowing`
#' @param detection `DetectionModel`
#' @return `ModelMatrixLMImputed`
#' @noRd
.build_model_matrix_lm_impute <- function(
  lfqdata,
  strategy,
  model_name = paste0(strategy$model_name, "Imputed"),
  lod = .limit_of_detection(lfqdata),
  borrowing = .variance_borrowing(),
  detection = .detection_model()
) {
  fitted <- .fit_observed(lfqdata, strategy, model_name, factors = lfqdata$relevant_factor_keys())
  cells <- fitted$cells
  observed <- fitted$observed
  observed_df <- .matrix_lm_model_df(cells$rowdata, observed)
  typical <- cells$typical_weight()
  # the residual standard deviation of a constant response is rounding noise, not 0
  zero <- strategy$zero_residual_variance(observed$sigma, observed$fitted_mean)
  prediction <- c(observed$predict_cells(), list(sd = replace(observed$sigma, zero, 0) / sqrt(typical)))
  weights <- detection$cell_weights(cells, prediction, lod)
  refits <- .matrix_refit(cells, observed, observed_df, strategy, typical, weights, detection, borrowing, lod)
  models <- .matrix_impute_models(observed, observed_df, refits, strategy, borrowing)
  model <- ModelMatrixLMImputed$new(cells, observed, models, lod, detection, strategy, model_name, lfqdata$feature_id())
  .add_model_step(model, strategy, list(lfqdata$get_record()), settings = list(lod = lod$lod, lod_spread = lod$tau))
  .record_matrix_lm_fits(model, imputed = model$model_df$imputed)
  weighted <- model$model_df$lod_weight_sum > 0 & !model$model_df$imputed
  model$get_record()$record(
    "features imputed",
    .key_ids(model$model_df, model$feature_id)[weighted],
    paste0("missing responses entered ", detection$description)
  )
  model$get_record()$report()
  model
}

#' Refit the features a detection model chooses, each missing response entered at its value with its weights
#'
#' A missing response has three weights relative to a typical observation, each multiplied by the feature's typical
#' weight: in the estimate, in the covariance and in the residual sum of squares. A refit feature's residual variance
#' is its weighted residual sum of squares over `n_observed - p` degrees of freedom: the entered rows add no degrees
#' of freedom. The refits the detection model chooses borrow the variance instead. The entered rows add the
#' covariance of their unknown level (`.refit_lod_terms()`).
#' @param cells `CellGrid`
#' @param observed `FitSet` of the observed-data fits
#' @param observed_df their summaries, `.matrix_lm_model_df()`
#' @param strategy `StrategyLM`
#' @param typical weight of a typical observation of each feature, `CellGrid$typical_weight()`
#' @param weights `CellWeights` of `detection`
#' @param detection `DetectionModel`
#' @param borrowing `VarianceBorrowing`
#' @param lod `LimitOfDetection`
#' @return NULL without refits, else list with `fitset` (the refits), `stored` (the refit features) and per refit
#'   `sigma`, `df`, `imputed`, `lod_weight_sum`, `sigma_borrowed` and `alternative`
#' @noRd
.matrix_refit <- function(cells, observed, observed_df, strategy, typical, weights, detection, borrowing, lod) {
  missing <- is.na(cells$y)
  needs <- .needs_lod_refit(observed_df)
  features <- which(detection$refit_features(needs, missing))
  if (length(features) == 0L) {
    return(NULL)
  }
  entered <- weights$entered
  observed_weight <- cells$w %||% matrix(1, nrow(cells$y), ncol(cells$y))
  fit_weight <- ifelse(entered, weights$fit_weight * typical, observed_weight)
  information <- ifelse(entered, weights$information * typical, observed_weight)
  residual_weight <- ifelse(entered, weights$residual_weight * typical, observed_weight)
  lod_share <- ifelse(entered, weights$lod_share, 0)
  y <- ifelse(entered, weights$value, cells$y)
  mask <- !is.na(y) & !is.na(fit_weight) & cells$complete_samples()
  mask[-features, ] <- FALSE
  refit <- .lm_fit_features(
    cells$with_cells(y, fit_weight, mask),
    features,
    on_error = function(i) "refit failed",
    entered = entered & mask
  )
  stored <- which(is.na(refit$error))
  if (length(stored) == 0L) {
    return(NULL)
  }
  n_observed <- rowSums(!missing)
  p <- vapply(stored, function(i) ncol(refit$row(i)$design$X), integer(1))
  residual_df <- n_observed[stored] - p
  residual_ss <- vapply(
    stored,
    function(i) sum(residual_weight[i, mask[i, ]] * refit$residuals[[i]]^2),
    numeric(1)
  )
  own_sigma <- ifelse(residual_df < 2, NA_real_, sqrt(residual_ss / pmax(residual_df, 1)))
  observed_mean <- vapply(stored, function(i) mean(y[i, !missing[i, ]]), numeric(1))
  # a refit whose observed values have no residual variance borrows it, as one with fewer than 2 residual df
  sigma_borrowed <- detection$borrows_sigma(residual_df, strategy$zero_residual_variance(own_sigma, observed_mean))
  borrowed <- if (any(sigma_borrowed)) {
    borrowing$borrow(.model_donors(observed_df, function(good) lapply(good, observed$vcov)))
  }
  sigma <- ifelse(sigma_borrowed, borrowed$sigma %||% NA_real_, own_sigma)
  terms <- lapply(seq_along(stored), function(k) {
    i <- stored[k]
    rows <- mask[i, ]
    x <- refit$row(i)$design$X[rows, , drop = FALSE]
    root_weight <- sqrt(fit_weight[i, rows])
    fit_qr <- qr(root_weight * x)
    information_qr <- if (identical(information[i, rows], fit_weight[i, rows])) {
      fit_qr
    } else {
      qr(sqrt(information[i, rows]) * x)
    }
    cov_unscaled <- .cov_unscaled_qr(information_qr, colnames(x))
    vcov <- if (sigma_borrowed[k]) borrowed$vcov(colnames(x), cov_unscaled) else sigma[k]^2 * cov_unscaled
    lod_terms <- .refit_lod_terms(
      x,
      y[i, rows],
      root_weight,
      fit_qr,
      entered[i, rows],
      lod_share[i, rows],
      lod,
      typical[i],
      sigma[k] / sqrt(typical[i]),
      vcov
    )
    list(
      cov = as.vector(vcov + lod_terms$lod_vcov),
      lod_cov = as.vector(lod_terms$lod_vcov),
      shift = lod_terms$shift,
      df = if (sigma_borrowed[k]) borrowed$residual_df(residual_df[k]) else residual_df[k],
      imputed = detection$marks_imputed(needs[i], any(entered[i, rows])),
      lod_weight_sum = sum(weights$p_missing[i, rows][entered[i, rows]]),
      sigma_borrowed = sigma_borrowed[k]
    )
  })
  field <- function(name, type) vapply(terms, `[[`, type, name)
  df <- field("df", numeric(1))
  list(
    fitset = refit$replace(
      stored,
      values = list(sigma = sigma, scale = rep(1, length(stored)), df.residual = df, nobs = n_observed[stored]),
      cov = lapply(terms, `[[`, "cov"),
      lod_cov = lapply(terms, `[[`, "lod_cov"),
      shift = lapply(terms, `[[`, "shift")
    ),
    stored = stored,
    sigma = sigma,
    df = df,
    imputed = field("imputed", logical(1)),
    lod_weight_sum = field("lod_weight_sum", numeric(1)),
    sigma_borrowed = field("sigma_borrowed", logical(1)),
    alternative = detection$keeps_observed_contrasts & observed_df$has_model_fit[stored]
  )
}

#' Unscaled covariance from a QR decomposition of a weighted design, on all coefficients `names` (NA for aliased ones)
#' @noRd
.cov_unscaled_qr <- function(decomposition, names) {
  r <- seq_len(decomposition$rank)
  estimated <- decomposition$pivot[r]
  cov_unscaled <- matrix(NA_real_, length(names), length(names), dimnames = list(names, names))
  cov_unscaled[estimated, estimated] <- chol2inv(decomposition$qr[r, r, drop = FALSE])
  cov_unscaled
}

#' Residual standard deviation of a typical observation from the observed rows of a weighted design
#'
#' Regressed on the design; without residual degrees of freedom there, `fallback_sd`.
#' @param weighted_x,weighted_y design and response, each row multiplied by the square root of its weight
#' @param observed rows with an observed response
#' @param typical weight of a typical observation of the feature
#' @param fallback_sd standard deviation of a typical observation without residual degrees of freedom
#' @noRd
.observed_residual_sd <- function(weighted_x, weighted_y, observed, typical, fallback_sd) {
  observed_qr <- qr(weighted_x[observed, , drop = FALSE])
  df <- sum(observed) - observed_qr$rank
  if (df < 1) {
    return(fallback_sd)
  }
  sqrt(sum(qr.resid(observed_qr, weighted_y[observed])^2) / df / typical)
}

#' The LOD terms of one refit: the covariance from the unknown level of its LOD rows and the sensitivity of its
#' coefficients to its observed responses
#'
#' The rows entered at the LOD stand for a mean that is unknown by the feature's tau (`LimitOfDetection$feature_tau()`
#' of `.observed_residual_sd()`), and share that error; each row by its LOD share.
#' @param x design rows of the refit
#' @param y responses of the refit
#' @param root_weight square root of the refit's weights
#' @param fit_qr QR decomposition of `root_weight * x`
#' @param entered rows entered into the refit
#' @param lod_share share of each row's value that is the LOD
#' @param lod `LimitOfDetection`
#' @param typical weight of a typical observation of the feature
#' @param fallback_sd standard deviation of a typical observation without residual degrees of freedom
#' @param vcov covariance of the refit, on all coefficients
#' @return list with `lod_vcov` (on all coefficients, 0 where `vcov` is NA) and `shift` (coefficients per unit change
#'   of each observed response, NULL without entered rows)
#' @noRd
.refit_lod_terms <- function(x, y, root_weight, fit_qr, entered, lod_share, lod, typical, fallback_sd, vcov) {
  sd <- .observed_residual_sd(root_weight * x, root_weight * y, !entered, typical, fallback_sd)
  lod_vcov <- lod$feature_tau(sd)^2 * tcrossprod(qr.coef(fit_qr, root_weight * lod_share))
  # coefficients the covariance leaves out add nothing; an aliased coefficient it covers gives NA
  lod_vcov[is.na(vcov)] <- 0
  shift <- NULL
  if (any(entered)) {
    shift <- qr.coef(fit_qr, diag(root_weight, length(y))[, !entered, drop = FALSE])
    shift[is.na(shift)] <- 0
  }
  list(lod_vcov = lod_vcov, shift = shift)
}

#' The fits of the imputed model: the refits written into the observed-data fits, then the borrowed variance of fits
#' without residual variance
#'
#' An observed-data fit without residual variance borrows it as a refit with fewer than 2 residual degrees of freedom
#' does; this applies to the fits the model keeps and to the observed-data fit of a refit whose contrasts come from it
#' (`alternative`). The contrasts then carry `sigma_borrowed`, so the moderation gives them the prior variance and
#' leaves them out of the prior.
#' @param observed `FitSet` of the observed-data fits
#' @param observed_df their summaries
#' @param refits result of `.matrix_refit()`
#' @param strategy `StrategyLM`
#' @param borrowing `VarianceBorrowing`
#' @return list with `fit`, `observed`, `model_df`, `refit`, `alternative` and `observed_borrowed`
#' @noRd
.matrix_impute_models <- function(observed, observed_df, refits, strategy, borrowing) {
  n <- nrow(observed_df)
  fits <- observed_df
  fits$imputed <- FALSE
  fits$lod_weight_sum <- 0
  fits$sigma_borrowed <- FALSE
  models <- list(
    fit = observed,
    observed = observed,
    model_df = fits,
    refit = rep(FALSE, n),
    alternative = rep(FALSE, n),
    observed_borrowed = rep(FALSE, n)
  )
  if (!is.null(refits)) {
    stored <- refits$stored
    fitset <- refits$fitset
    fits$has_model_fit[stored] <- TRUE
    fits$is_singular[stored] <- FALSE
    fits$imputed[stored] <- refits$imputed
    fits$sigma_borrowed[stored] <- refits$sigma_borrowed
    fits$lod_weight_sum[stored] <- refits$lod_weight_sum
    fits$sigma[stored] <- refits$sigma
    fits$df.residual[stored] <- refits$df
    fits$nr_coef[stored] <- vapply(stored, function(i) ncol(fitset$row(i)$design$X), integer(1))
    fits$nr_coef_not_NA[stored] <- fitset$rank[stored]
    fits$converged[stored] <- TRUE
    fits$iterations[stored] <- NA_integer_
    models$refit <- seq_len(n) %in% stored
    models$fit <- observed$combine(fitset, models$refit)
    models$alternative[stored] <- refits$alternative
    models$model_df <- fits
  }
  without_variance <- is.na(observed$error) &
    observed$rank == observed_df$nr_coef &
    strategy$zero_residual_variance(observed$sigma, observed$fitted_mean)
  without_variance[is.na(without_variance)] <- FALSE
  kept <- models$model_df$has_model_fit & !(models$model_df$is_singular %in% TRUE) & !models$refit
  zero_kept <- which(kept & without_variance)
  zero_observed <- which(models$alternative & without_variance)
  if (length(zero_kept) + length(zero_observed) == 0L) {
    return(models)
  }
  borrowed <- borrowing$borrow(.model_donors(observed_df, function(good) lapply(good, observed$vcov)))
  borrow <- function(fitset, features) {
    parts <- lapply(features, function(i) {
      at <- observed$row(i)
      p <- ncol(at$design$X)
      borrowed$cov_scale(colnames(at$design$X), matrix(at$design$cov[at$row, ], p, p))
    })
    fitset$replace(
      features,
      values = list(
        sigma = rep(borrowed$sigma, length(features)),
        df.residual = borrowed$residual_df(observed$df.residual[features]),
        nobs = rowSums(observed$mask[features, , drop = FALSE]),
        scale = vapply(parts, `[[`, numeric(1), "scale")
      ),
      cov = lapply(parts, function(part) as.vector(part$cov))
    )
  }
  if (length(zero_kept) > 0L) {
    models$fit <- borrow(models$fit, zero_kept)
    models$model_df$sigma[zero_kept] <- borrowed$sigma
    models$model_df$df.residual[zero_kept] <- models$fit$df.residual[zero_kept]
    models$model_df$sigma_borrowed[zero_kept] <- TRUE
  }
  if (length(zero_observed) > 0L) {
    models$observed <- borrow(observed, zero_observed)
    models$observed_borrowed[zero_observed] <- TRUE
  }
  models
}

#' Refits with an observed-data fit take from it the contrasts it tests, as `.with_observed_fit_contrasts()`
#' @param model `ModelMatrixLMImputed`
#' @param contrasts named contrasts
#' @param rows contrast rows of the refits
#' @noRd
.matrix_lm_observed_fit_contrasts <- function(model, contrasts, rows) {
  features <- which(model$alternative)
  if (length(features) == 0L) {
    return(rows)
  }
  observed <- model$observed
  linfct <- lapply(observed$designs, function(design) {
    if (any(design$members %in% features)) .linfct_partial_model(.matrix_lm_stub(design), contrasts, avg = TRUE)
  })
  from_observed <- .matrix_lm_contrast_block(observed, linfct, members = features)
  from_observed <- from_observed[!is.na(from_observed$p.value), , drop = FALSE]
  at <- match(paste(from_observed$.feature, from_observed$lhs), paste(rows$.feature, rows$lhs))
  from_observed <- from_observed[!is.na(at), , drop = FALSE]
  at <- at[!is.na(at)]
  columns <- c("sigma", "df", "estimate", "std.error", "statistic", "p.value", "conf.low", "conf.high")
  for (column in columns) {
    rows[[column]][at] <- from_observed[[column]]
  }
  rows$lod.variance[at] <- 0
  rows$from_refit[at] <- FALSE
  rows$observed_sigma_borrowed[at] <- model$observed_borrowed[from_observed$.feature]
  rows
}
