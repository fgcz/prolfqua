# ModelMatrixLM with LOD imputation -----

#' Build the per-feature lm models of the lm_impute facade on the matrix fit
#'
#' The models of `build_model_impute()` for an lm strategy, fitted on the wide response matrix: the observed-data
#' fits, then the refits at the limit of detection (`lod_weight` "rescue" or "rescue_empty", as
#' `impute_refit_singular()`) or with the missing responses weighted by a detection curve (the other modes, as
#' `.refit_lod_weighted()`), then the borrowed variance of fits without residual variance (`.borrow_zero_variance()`).
#' @inheritParams build_model_impute
#' @param strategy `StrategyLM`
#' @return `ModelMatrixLM`
#' @noRd
.build_model_matrix_lm_impute <- function(
  lfqdata,
  strategy,
  model_name = paste0(strategy$model_name, "Imputed"),
  lod = NULL,
  borrow_method = c("sigma", "vcov"),
  df_method = c("observed", "borrowed"),
  lod_weight = c("rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior")
) {
  if (!is.null(lod) && (!is.numeric(lod) || length(lod) != 1 || !is.finite(lod))) {
    abort_bad_argument("lod", "be NULL or one finite number")
  }
  borrow_method <- match.arg(borrow_method)
  df_method <- match.arg(df_method)
  lod_weight <- match.arg(lod_weight)
  model <- .new_model_matrix_lm(lfqdata, strategy, model_name)
  lod <- lod %||% MissingHelpers$new(lfqdata)$get_lod()
  lod_spread <- .resolve_lod_spread(lod, lfqdata)
  observed_df <- model$model_df
  refits <- if (lod_weight %in% c("rescue", "rescue_empty")) {
    .matrix_rescue(model, lod, lod_spread, borrow_method, df_method, empty_levels = lod_weight == "rescue_empty")
  } else {
    detection <- .matrix_detection_probability(model, lfqdata, lod, lod_weight)
    .matrix_refit_weighted(model, detection, lod_spread, borrow_method, df_method)
  }
  .with_matrix_refits(model, refits)
  .matrix_borrow_zero_variance(model, observed_df, borrow_method, df_method)
  .add_model_step(model, strategy, list(lfqdata$get_record()), settings = list(lod = lod, lod_spread = lod_spread))
  .record_matrix_lm_fits(model)
  weighted <- model$model_df$lod_weight_sum > 0 & !model$model_df$imputed
  toward_group <- "between the LOD and the observed mean of their group, weighted by their detection probability"
  entered <- c(
    rescue = "at the LOD, weighted by their detection probability",
    rescue_empty = "at the LOD in levels without observations",
    detection = toward_group,
    detection_p0_sample = toward_group,
    tobit = "at their Tobit value, weighted by their detection probability",
    posterior = "at their posterior mean, the standard errors weighted by their information"
  )
  model$get_record()$record(
    "features imputed",
    .key_ids(model$model_df, model$feature_id)[weighted],
    paste0("missing responses entered ", entered[[lod_weight]])
  )
  model$get_record()$report()
  model
}

#' Weight of a typical observation of each feature: the harmonic mean of its observed weights (`.typical_weight()`)
#' @noRd
.matrix_typical_weight <- function(cells) {
  if (is.null(cells$w)) {
    return(rep(1, nrow(cells$y)))
  }
  vapply(seq_len(nrow(cells$y)), function(i) 1 / mean(1 / cells$w[i, !is.na(cells$y[i, ])]), numeric(1))
}

#' Variance borrowed from the observed-data fits, as `compute_borrowed_variance()` for lm fits
#' @param model_df the observed-data fits
#' @param fitset their fit set
#' @param method "sigma" or "vcov"
#' @noRd
.matrix_borrowed_variance <- function(model_df, fitset, method) {
  good <- which(model_df$has_model_fit & model_df$df.residual > 1 & !model_df$is_singular)
  if (length(good) == 0) {
    abort_prolfqua("No successful model fits available to borrow variance from.")
  }
  borrowed <- list(
    sigma = stats::median(model_df$sigma[good], na.rm = TRUE),
    df = stats::median(model_df$df.residual[good], na.rm = TRUE)
  )
  if (method == "sigma") {
    return(c(borrowed, method = "sigma"))
  }
  names_of <- lapply(good, function(i) colnames(fitset$designs[[fitset$design_of[i]]]$X))
  if (length(unique(names_of)) > 1L) {
    warning("Coefficient names of `vcov()` differ across successful fits; using the sigma method instead.")
    return(c(borrowed, method = "sigma"))
  }
  covariances <- vapply(good, function(i) as.vector(.matrix_lm_vcov(fitset, i)), numeric(length(names_of[[1]])^2))
  vcov <- matrix(apply(matrix(covariances, ncol = length(good)), 1, stats::median), length(names_of[[1]]))
  dimnames(vcov) <- list(names_of[[1]], names_of[[1]])
  c(list(vcov = vcov), borrowed, method = "vcov")
}

#' A covariance matrix on the coefficients `names`: the entries `vcov` names, NA for the others
#' @noRd
.on_coefficients <- function(vcov, names) {
  full <- matrix(NA_real_, length(names), length(names), dimnames = list(names, names))
  shared <- intersect(names, rownames(vcov))
  full[shared, shared] <- vcov[shared, shared]
  full
}

#' Unscaled covariance of a design with its rows weighted by `information`, on all coefficients
#' (`.cov_unscaled_information()`)
#' @noRd
.cov_unscaled_weighted <- function(x, information) {
  decomposition <- qr(sqrt(information) * x)
  r <- seq_len(decomposition$rank)
  estimated <- decomposition$pivot[r]
  cov_unscaled <- matrix(NA_real_, ncol(x), ncol(x), dimnames = list(colnames(x), colnames(x)))
  cov_unscaled[estimated, estimated] <- chol2inv(decomposition$qr[r, r, drop = FALSE])
  cov_unscaled
}

#' The LOD terms of one refit: the feature's tau, the covariance from the unknown level of its LOD rows and the
#' sensitivity of its coefficients to its observed responses
#'
#' As `.feature_lod_spread()`, `.lod_spread_vcov()` and `.na_unobserved_contrasts()` on the refit's design.
#' @param x design rows of the refit
#' @param y responses of the refit
#' @param root_weight square root of the refit's weights
#' @param entered rows entered into the refit
#' @param lod_share share of each row's value that is the LOD
#' @param lod_spread tau of the dataset
#' @param typical weight of a typical observation of the feature
#' @param fallback_sd standard deviation of a typical observation without residual degrees of freedom
#' @param vcov covariance of the refit, on all coefficients
#' @return list with `lod_vcov` (on all coefficients, 0 where `vcov` is NA) and `shift` (coefficients per unit change
#'   of each observed response, NULL without entered rows)
#' @noRd
.refit_lod_terms <- function(x, y, root_weight, entered, lod_share, lod_spread, typical, fallback_sd, vcov) {
  weighted <- root_weight * x
  observed_qr <- qr(weighted[!entered, , drop = FALSE])
  df <- sum(!entered) - observed_qr$rank
  feature_spread <- if (df < 1) {
    sqrt(lod_spread * fallback_sd)
  } else {
    residuals <- qr.resid(observed_qr, (root_weight * y)[!entered])
    sqrt(lod_spread * sqrt(sum(residuals^2) / df / typical))
  }
  weighted_qr <- qr(weighted)
  lod_shift <- qr.coef(weighted_qr, root_weight * lod_share)
  lod_vcov <- feature_spread^2 * tcrossprod(lod_shift)
  # coefficients the covariance leaves out add nothing; an aliased coefficient it covers gives NA
  lod_vcov[is.na(vcov)] <- 0
  shift <- NULL
  if (any(entered)) {
    shift <- qr.coef(weighted_qr, diag(root_weight, length(y))[, !entered, drop = FALSE])
    shift[is.na(shift)] <- 0
  }
  list(lod_vcov = lod_vcov, shift = shift)
}

#' Fit the refits on their entered cells; a refit that fails leaves its feature unrescued
#' @noRd
.matrix_refit_cells <- function(model, cells, features) {
  level_sets <- .lm_level_set_designs(cells$annotation, cells$observed, model$model_strategy$formula)
  .lm_fit_features(cells, level_sets, features, on_error = function(i) "refit failed")
}

#' LOD refits of the features without a full observed-data fit, as `impute_refit_singular()`
#' @param model `ModelMatrixLM` with the observed-data fits
#' @param lod limit of detection
#' @param lod_spread tau of the dataset
#' @param borrow_method,df_method as `build_model_impute()`
#' @param empty_levels enter only the missing responses of levels without observations ("rescue_empty")
#' @return refits, see `.with_matrix_refits()`
#' @noRd
.matrix_rescue <- function(model, lod, lod_spread, borrow_method, df_method, empty_levels) {
  cells <- model$cells
  needs <- .needs_lod_refit(model$model_df)
  if (!any(needs)) {
    return(NULL)
  }
  borrowed <- .matrix_borrowed_variance(model$model_df, model$observed, borrow_method)
  missing <- is.na(cells$y)
  entered <- missing
  if (empty_levels) {
    entered <- missing & .matrix_in_empty_level(cells$annotation, !missing, model$model_strategy$formula)
  }
  typical <- .matrix_typical_weight(cells)
  # a row entered at the LOD counts as a typical observation of the protein, whatever the scale of the weights
  w <- if (is.null(cells$w)) NULL else ifelse(entered, typical, cells$w)
  y <- ifelse(entered, lod, cells$y)
  predictors <- all.vars(model$model_strategy$formula[-2L])
  mask <- (!missing | entered) & !is.na(y) & .lm_complete_samples(cells$annotation, predictors, nrow(y))
  if (!is.null(w)) {
    mask <- mask & !is.na(w)
  }
  mask[!needs, ] <- FALSE
  refit <- .matrix_refit_cells(model, list(annotation = cells$annotation, y = y, w = w, observed = mask), which(needs))
  refit$entered <- entered & mask
  stored <- which(is.na(refit$error))
  n_observed <- rowSums(!missing)
  terms <- lapply(stored, function(i) {
    at <- .fitset_row(refit, i)
    rows <- mask[i, ]
    x <- at$design$X[rows, , drop = FALSE]
    p <- ncol(x)
    cov_unscaled <- matrix(at$design$cov[at$row, ], p, p, dimnames = list(colnames(x), colnames(x)))
    vcov <- if (borrowed$method == "sigma") {
      borrowed$sigma^2 * cov_unscaled
    } else {
      .on_coefficients(borrowed$vcov, colnames(x))
    }
    root_weight <- sqrt(if (is.null(w)) rep(1, sum(rows)) else w[i, rows])
    lod_rows <- entered[i, rows]
    lod <- .refit_lod_terms(
      x,
      y[i, rows],
      root_weight,
      lod_rows,
      lod_rows * 1,
      lod_spread,
      typical[i],
      borrowed$sigma / sqrt(typical[i]),
      vcov
    )
    list(
      cov = as.vector(vcov + lod$lod_vcov),
      lod_cov = as.vector(lod$lod_vcov),
      shift = lod$shift,
      df = if (df_method == "observed") max(n_observed[i] - p, 1) else borrowed$df,
      imputed = any(lod_rows),
      lod_weight_sum = sum(lod_rows)
    )
  })
  # the refit keeps the protein's fit to its observed values, from which the contrasts that fit estimates are taken
  .matrix_refits(
    refit,
    stored,
    terms,
    sigma = rep(borrowed$sigma, length(stored)),
    n_observed = n_observed[stored],
    alternative = model$model_df$has_model_fit[stored]
  )
}

#' Rows whose level of a model term has no observed response, per feature (`.in_empty_level()`)
#' @noRd
.matrix_in_empty_level <- function(annotation, observed, formula) {
  term_factors <- attr(stats::terms(formula), "factors")
  empty <- matrix(FALSE, nrow(observed), ncol(observed))
  for (term in colnames(term_factors)) {
    level <- as.character(interaction(annotation[rownames(term_factors)[term_factors[, term] > 0]], drop = TRUE))
    levels <- unique(level)
    seen <- (observed %*% (outer(level, levels, `==`) * 1)) > 0
    empty <- empty | !seen[, match(level, levels), drop = FALSE]
  }
  empty
}

#' Weight and value of each missing response from the detection curve, as `.detection_probability()`
#' @noRd
.matrix_detection_probability <- function(model, lfqdata, lod, lod_weight) {
  cells <- model$cells
  observed <- model$observed
  n_features <- nrow(cells$y)
  n_samples <- ncol(cells$y)
  sample_template <- .sample_template(lfqdata)
  template_row <- match(cells$annotation[[cells$sample_name]], sample_template[[cells$sample_name]])
  if (anyDuplicated(sample_template[[cells$sample_name]]) || anyNA(template_row)) {
    abort_prolfqua("The sample annotation must have one row per sample.")
  }
  observation_sd <- model$model_df$sigma / sqrt(.matrix_typical_weight(cells))
  x <- matrix(lod, n_features, n_samples)
  predictable <- matrix(FALSE, n_features, n_samples)
  for (design in observed$designs) {
    full <- design$members[observed$rank[design$members] == ncol(design$X)]
    if (length(full) == 0L) {
      next
    }
    known <- !is.na(design$X[, 1L])
    coefficients <- design$coefficients[match(full, design$members), , drop = FALSE]
    x[full, known] <- coefficients %*% t(design$X[known, , drop = FALSE])
    predictable[full, known] <- TRUE
  }
  response <- lfqdata$response()
  completed <- dplyr::bind_cols(
    cells$rowdata[rep(seq_len(n_features), each = n_samples), , drop = FALSE],
    sample_template[rep(template_row, n_features), , drop = FALSE],
    tibble::tibble(!!response := as.vector(t(cells$y)))
  )
  .detection_curve(
    lfqdata,
    completed,
    as.vector(t(predictable)),
    as.vector(t(x)),
    rep(observation_sd, each = n_samples),
    lod,
    lod_weight
  )
}

#' Refit every feature with missing responses, each at its value with its weights, as `.refit_lod_weighted()`
#' @param model `ModelMatrixLM` with the observed-data fits
#' @param detection result of `.detection_curve()`, one row per feature and sample
#' @param lod_spread tau of the dataset
#' @param borrow_method,df_method as `build_model_impute()`
#' @return refits, see `.with_matrix_refits()`
#' @noRd
.matrix_refit_weighted <- function(model, detection, lod_spread, borrow_method, df_method) {
  cells <- model$cells
  n_features <- nrow(cells$y)
  cell <- function(column) matrix(detection[[column]], n_features, byrow = TRUE)
  missing <- is.na(cells$y)
  needs <- .needs_lod_refit(model$model_df)
  features <- which(rowSums(missing) > 0 | needs)
  typical <- .matrix_typical_weight(cells)
  observed_weight <- cells$w %||% matrix(1, n_features, ncol(cells$y))
  fit_weight <- ifelse(missing, cell("fit_weight") * typical, observed_weight)
  information <- ifelse(missing, cell("information") * typical, observed_weight)
  residual_weight <- ifelse(missing, cell("residual_weight") * typical, observed_weight)
  lod_share <- ifelse(missing, cell("lod_share"), 0)
  p_missing <- cell("p_missing")
  y <- ifelse(missing, cell("value"), cells$y)
  predictors <- all.vars(model$model_strategy$formula[-2L])
  mask <- !is.na(y) & !is.na(fit_weight) & .lm_complete_samples(cells$annotation, predictors, n_features)
  mask[-features, ] <- FALSE
  refit <- .matrix_refit_cells(
    model,
    list(annotation = cells$annotation, y = y, w = fit_weight, observed = mask),
    features
  )
  refit$entered <- missing & mask
  stored <- which(is.na(refit$error))
  if (length(stored) == 0L) {
    return(NULL)
  }
  n_observed <- rowSums(!missing)
  p <- vapply(stored, function(i) ncol(.fitset_row(refit, i)$design$X), integer(1))
  residual_df <- n_observed[stored] - p
  residual_ss <- vapply(
    stored,
    function(i) sum(residual_weight[i, mask[i, ]] * refit$residuals[[i]]^2),
    numeric(1)
  )
  own_sigma <- ifelse(residual_df < 2, NA_real_, sqrt(residual_ss / pmax(residual_df, 1)))
  observed_mean <- vapply(stored, function(i) mean(y[i, !missing[i, ]]), numeric(1))
  # a refit whose observed values have no residual variance borrows it, as one with fewer than 2 residual df
  sigma_borrowed <- residual_df < 2 | model$model_strategy$zero_residual_variance(own_sigma, observed_mean)
  borrowed <- if (any(sigma_borrowed)) {
    .matrix_borrowed_variance(model$model_df, model$observed, borrow_method)
  }
  sigma <- ifelse(sigma_borrowed, borrowed$sigma %||% NA_real_, own_sigma)
  terms <- lapply(seq_along(stored), function(k) {
    i <- stored[k]
    rows <- mask[i, ]
    x <- .fitset_row(refit, i)$design$X[rows, , drop = FALSE]
    cov_unscaled <- .cov_unscaled_weighted(x, information[i, rows])
    df <- residual_df[k]
    vcov <- if (!sigma_borrowed[k] || borrowed$method == "sigma") {
      sigma[k]^2 * cov_unscaled
    } else {
      .on_coefficients(borrowed$vcov, colnames(x))
    }
    if (sigma_borrowed[k]) {
      df <- if (df_method == "observed") max(df, 1) else borrowed$df
    }
    lod <- .refit_lod_terms(
      x,
      y[i, rows],
      sqrt(fit_weight[i, rows]),
      missing[i, rows],
      lod_share[i, rows],
      lod_spread,
      typical[i],
      sigma[k] / sqrt(typical[i]),
      vcov
    )
    list(
      cov = as.vector(vcov + lod$lod_vcov),
      lod_cov = as.vector(lod$lod_vcov),
      shift = lod$shift,
      df = df,
      imputed = needs[i],
      lod_weight_sum = sum(p_missing[i, missing[i, ]]),
      sigma_borrowed = sigma_borrowed[k]
    )
  })
  .matrix_refits(refit, stored, terms, sigma, n_observed[stored], alternative = rep(FALSE, length(stored)))
}

#' The refits as a fit set with their covariances, and what `.with_matrix_refits()` writes into the model
#' @param refit fit set of the refits
#' @param stored the refit features
#' @param terms per refit: `cov` and `lod_cov` (flattened), `shift`, `df`, `imputed`, `lod_weight_sum` and
#'   `sigma_borrowed` (TRUE without)
#' @param sigma residual standard deviation of each refit
#' @param n_observed observed responses of each refit
#' @param alternative whether each refit takes the contrasts its observed-data fit tests from that fit
#' @noRd
.matrix_refits <- function(refit, stored, terms, sigma, n_observed, alternative) {
  field <- function(name, default) vapply(terms, function(t) t[[name]] %||% default, default)
  df <- field("df", numeric(1))
  refit <- .fitset_replace(
    refit,
    stored,
    values = list(sigma = sigma, scale = rep(1, length(stored)), df.residual = df, nobs = n_observed),
    cov = lapply(terms, `[[`, "cov"),
    lod_cov = lapply(terms, `[[`, "lod_cov")
  )
  refit$shift[stored] <- lapply(terms, `[[`, "shift")
  list(
    fitset = refit,
    stored = stored,
    sigma = sigma,
    df = df,
    imputed = field("imputed", logical(1)),
    lod_weight_sum = field("lod_weight_sum", numeric(1)),
    sigma_borrowed = field("sigma_borrowed", TRUE),
    alternative = alternative
  )
}

#' Write the refits into the model, as `.store_refits()`
#' @noRd
.with_matrix_refits <- function(model, refits) {
  fits <- model$model_df
  n <- nrow(fits)
  fits$imputed <- FALSE
  fits$lod_weight_sum <- 0
  fits$sigma_borrowed <- FALSE
  model$alternative <- rep(FALSE, n)
  model$observed_borrowed <- rep(FALSE, n)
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
    fits$nr_coef[stored] <- vapply(stored, function(i) ncol(.fitset_row(fitset, i)$design$X), integer(1))
    fits$nr_coef_not_NA[stored] <- fitset$rank[stored]
    fits$converged[stored] <- TRUE
    fits$iterations[stored] <- NA_integer_
    use_refit <- seq_len(n) %in% stored
    model$fit <- .fitset_combine(model$observed, fitset, use_refit)
    model$refit <- use_refit
    model$alternative[stored] <- refits$alternative
  }
  model$model_df <- fits
  invisible(model)
}

#' Observed-data fits without residual variance borrow it, as `.borrow_zero_variance()`
#' @param model `ModelMatrixLM` with its refits
#' @param observed_df the observed-data fits, the donors of the borrowed variance
#' @param borrow_method,df_method as `build_model_impute()`
#' @noRd
.matrix_borrow_zero_variance <- function(model, observed_df, borrow_method, df_method) {
  observed <- model$observed
  nr_coef <- observed_df$nr_coef
  strategy <- model$model_strategy
  without_variance <- is.na(observed$error) &
    observed$rank == nr_coef &
    strategy$zero_residual_variance(observed$sigma, observed$fitted_mean)
  without_variance[is.na(without_variance)] <- FALSE
  kept <- model$model_df$has_model_fit & !(model$model_df$is_singular %in% TRUE) & !model$refit
  zero_kept <- which(kept & without_variance)
  zero_observed <- which(model$alternative & without_variance)
  if (length(zero_kept) + length(zero_observed) == 0L) {
    return(invisible(model))
  }
  borrowed <- .matrix_borrowed_variance(observed_df, observed, borrow_method)
  borrow <- function(fitset, features) {
    df <- if (df_method == "observed") pmax(observed$df.residual[features], 1) else rep(borrowed$df, length(features))
    values <- list(
      sigma = rep(borrowed$sigma, length(features)),
      df.residual = df,
      nobs = rowSums(observed$mask[features, , drop = FALSE])
    )
    if (borrowed$method == "sigma") {
      return(.fitset_replace(
        fitset,
        features,
        values = c(values, list(scale = rep(borrowed$sigma^2, length(features))))
      ))
    }
    cov <- lapply(features, function(i) {
      as.vector(.on_coefficients(borrowed$vcov, colnames(.fitset_row(observed, i)$design$X)))
    })
    .fitset_replace(fitset, features, values = c(values, list(scale = rep(1, length(features)))), cov = cov)
  }
  if (length(zero_kept) > 0L) {
    model$fit <- borrow(model$fit, zero_kept)
    model$model_df$sigma[zero_kept] <- borrowed$sigma
    model$model_df$df.residual[zero_kept] <- model$fit$df.residual[zero_kept]
    model$model_df$sigma_borrowed[zero_kept] <- TRUE
  }
  if (length(zero_observed) > 0L) {
    model$observed <- borrow(model$observed, zero_observed)
    model$observed_borrowed[zero_observed] <- TRUE
  }
  invisible(model)
}
