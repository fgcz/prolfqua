# ModelMatrixLM -----

#' Responses, weights and observed cells of an LFQData as feature x sample matrices
#'
#' A cell is observed when `lm()` keeps its row: response, weight and predictors are not NA.
#' @param lfqdata [LFQData] at the modelled level, one row per feature and sample
#' @param strategy `StrategyLM`; its formula has a response column on the left
#' @return list with `long` (the long data), `feature_id`, `rowdata` (feature keys, in order of appearance),
#'   `annotation` (one row per sample: sample name and predictors), `cell` (row and column of each long row), `y`,
#'   `w` (NULL without weights), `present` (a long row exists) and `observed`
#' @noRd
.lm_matrix_cells <- function(lfqdata, strategy) {
  long <- lfqdata$data_long()
  feature_id <- lfqdata$feature_id()
  sample_name <- lfqdata$sample_name()
  missing <- setdiff(strategy$weights, names(long))
  if (length(missing) > 0) {
    abort_missing_columns(missing)
  }
  predictors <- all.vars(strategy$formula[-2L])
  feature_key <- .unite_keys(long, feature_id)
  features <- unique(feature_key)
  samples <- unique(long[[sample_name]])
  cell <- cbind(match(feature_key, features), match(long[[sample_name]], samples))
  if (anyDuplicated(cell)) {
    abort_prolfqua("The matrix fit of lm needs one row per feature and sample.")
  }
  annotation <- unique(long[c(sample_name, predictors)])
  if (anyDuplicated(annotation[[sample_name]])) {
    abort_prolfqua("The predictors of the model must have one value per sample: ", toString(predictors), ".")
  }
  annotation <- annotation[match(samples, annotation[[sample_name]]), , drop = FALSE]
  wide <- function(values) {
    m <- matrix(NA, length(features), length(samples))
    m[cell] <- values
    m
  }
  present <- !is.na(wide(TRUE))
  y <- wide(as.numeric(long[[as.character(strategy$formula[[2L]])]]))
  w <- if (is.null(strategy$weights)) NULL else wide(as.numeric(long[[strategy$weights]]))
  observed <- present & !is.na(y) & .lm_complete_samples(annotation, predictors, length(features))
  if (!is.null(w)) {
    observed <- observed & !is.na(w)
  }
  list(
    long = long,
    feature_id = feature_id,
    sample_name = sample_name,
    rowdata = long[!duplicated(feature_key), feature_id, drop = FALSE],
    annotation = annotation,
    cell = cell,
    y = y,
    w = w,
    present = present,
    observed = observed
  )
}

#' Samples whose predictors are not NA, as a feature x sample matrix
#' @noRd
.lm_complete_samples <- function(annotation, predictors, n_features) {
  matrix(stats::complete.cases(annotation[predictors]), n_features, nrow(annotation), byrow = TRUE)
}

#' One design matrix per set of observed factor levels
#'
#' `lm()` builds its design from the levels a feature observes, so features observing the same levels share it.
#' The design covers every sample whose levels lie in the set (rows of the others are NA); a set that `model.matrix()`
#' refuses (a factor with one level) gets no design.
#' @param annotation one row per sample with the predictors
#' @param observed feature x sample matrix, the cells each fit uses
#' @param formula model formula
#' @return list with `designs` (per set: `X`, the model `frame` of its samples, `terms`, `xlevels`) and `design_of`,
#'   the design of each feature
#' @noRd
.lm_level_set_designs <- function(annotation, observed, formula) {
  rhs <- stats::delete.response(stats::terms(formula))
  predictors <- all.vars(rhs)
  leveled <- predictors[vapply(annotation[predictors], function(x) is.character(x) || is.factor(x), logical(1))]
  # per feature and factor, which of the factor's values it observes
  seen <- lapply(leveled, function(v) {
    values <- as.character(annotation[[v]])
    (observed %*% (outer(values, unique(values), `==`) * 1)) > 0
  })
  keys <- if (length(seen) == 0L) {
    rep("", nrow(observed))
  } else {
    do.call(paste, c(lapply(seen, function(s) do.call(paste0, as.data.frame(s * 1L))), sep = "|"))
  }
  design_keys <- unique(keys)
  complete <- stats::complete.cases(annotation[predictors])
  designs <- lapply(design_keys, function(key) {
    first <- match(key, keys)
    within <- complete
    for (k in seq_along(leveled)) {
      values <- as.character(annotation[[leveled[k]]])
      within <- within & values %in% unique(values)[seen[[k]][first, ]]
    }
    .lm_design(rhs, annotation[within, predictors, drop = FALSE], within)
  })
  list(designs = designs, design_of = match(keys, design_keys))
}

#' Design matrix of the samples `within` a set of observed levels, as `lm()` builds it
#' @noRd
.lm_design <- function(rhs, data, within) {
  frame <- stats::model.frame(rhs, data, drop.unused.levels = TRUE)
  x <- tryCatch(stats::model.matrix(rhs, frame), error = function(e) NULL)
  if (is.null(x)) {
    return(list(X = NULL))
  }
  full <- matrix(NA_real_, length(within), ncol(x), dimnames = list(NULL, colnames(x)))
  full[within, ] <- x
  list(X = full, frame = frame, terms = rhs, xlevels = stats::.getXlevels(rhs, frame))
}

#' Fit `lm()` to features on the cells of a feature x sample matrix
#'
#' Gives the numbers of `lm(formula, data, weights)` for each feature without building `lm` objects: each feature is
#' fitted with [stats::lm.wfit()] (or [stats::lm.fit()]) on the design rows of its cells. The result, a fit set, holds
#' per design the `members` (fitted features), their `coefficients` and `cov` (covariance per unit `scale`, NA for
#' aliased coefficients) as rows, and per feature `error` (NA when fitted), `sigma` (that of [stats::sigma()]),
#' `scale` (the residual variance `vcov()` uses), `df.residual`, `rank`, `nobs`, `fitted_mean`, `residuals`, `qr`
#' (for features with aliased coefficients) and `shift` (NULL here), with the cells `mask`, response `y` and the
#' cells `entered` into a refit (NULL here).
#' @param cells list with `annotation`, `y`, `w` (or NULL) and `observed`, the cells of each fit
#' @param level_sets designs from `.lm_level_set_designs()` for `cells$observed`
#' @param features the features to fit; the others get the error "not fitted"
#' @param on_error function of a feature that gives the error text of a fit that fails
#' @param tick function of the number of features fitted since its last call, for progress reporting; called every
#'   100 features
#' @return fit set
#' @noRd
.lm_fit_features <- function(cells, level_sets, features, on_error, tick = function(n) NULL) {
  n <- nrow(cells$y)
  error <- rep("not fitted", n)
  error[features] <- NA_character_
  sigma <- scale <- fitted_mean <- rep(NA_real_, n)
  df_residual <- rank <- nobs <- rep(NA_integer_, n)
  coefficients <- cov <- residuals <- qrs <- vector("list", n)
  for (k in seq_along(features)) {
    if (k %% 100L == 0L) {
      tick(100L)
    }
    i <- features[k]
    design <- level_sets$designs[[level_sets$design_of[i]]]
    fit <- if (is.null(design$X)) NULL else .lm_fit_cells(design$X, cells, i)
    if (is.null(fit)) {
      error[i] <- on_error(i)
      next
    }
    summary <- .lm_fit_summary(fit)
    coefficients[[i]] <- fit$coefficients
    cov[[i]] <- summary$cov_unscaled
    residuals[[i]] <- fit$residuals
    sigma[i] <- summary$sigma
    scale[i] <- summary$sigma_vcov^2
    fitted_mean[i] <- mean(fit$fitted.values)
    df_residual[i] <- fit$df.residual
    rank[i] <- fit$rank
    nobs[i] <- summary$nobs
    if (fit$rank < length(fit$coefficients)) {
      qrs[i] <- list(fit$qr)
    }
  }
  if (length(features) %% 100L > 0L) {
    tick(length(features) %% 100L)
  }
  designs <- lapply(seq_along(level_sets$designs), function(d) {
    design <- level_sets$designs[[d]]
    members <- which(level_sets$design_of == d & is.na(error))
    design$members <- members
    design$coefficients <- do.call(rbind, coefficients[members])
    design$cov <- do.call(rbind, lapply(cov[members], as.vector))
    design
  })
  list(
    designs = designs,
    design_of = level_sets$design_of,
    error = error,
    sigma = sigma,
    scale = scale,
    df.residual = df_residual,
    rank = rank,
    nobs = nobs,
    fitted_mean = fitted_mean,
    residuals = residuals,
    qr = qrs,
    shift = vector("list", n),
    mask = cells$observed,
    y = cells$y,
    entered = NULL
  )
}

#' `lm.wfit()` or `lm.fit()` of feature `i` on its cells; NULL when it fails
#' @noRd
.lm_fit_cells <- function(x, cells, i) {
  observed <- cells$observed[i, ]
  x <- x[observed, , drop = FALSE]
  y <- cells$y[i, observed]
  tryCatch(
    if (is.null(cells$w)) stats::lm.fit(x, y) else stats::lm.wfit(x, y, cells$w[i, observed]),
    error = function(e) NULL
  )
}

#' The error message `lm()` gives for feature `i`
#' @noRd
.lm_fit_error <- function(cells, i, strategy) {
  rows <- cells$cell[, 1L] == i
  fit <- strategy$model_fun(cells$long[rows, setdiff(names(cells$long), cells$feature_id), drop = FALSE])
  if (!is.character(fit)) {
    abort_prolfqua("lm() fitted a feature that the matrix fit of lm could not fit.")
  }
  fit
}

#' Residual standard deviations, observation count and unscaled covariance of a `lm.wfit()` / `lm.fit()` result
#'
#' `sigma` is that of `stats::sigma()`, `sigma_vcov` that of `summary.lm()`, which `vcov()` uses; the unscaled
#' covariance has NA rows and columns for aliased coefficients, as `vcov()` of an lm fit.
#' @noRd
.lm_fit_summary <- function(fit) {
  residuals <- fit$residuals
  w <- fit$weights
  rss <- if (is.null(w)) sum(residuals^2) else sum(w * residuals^2)
  nobs <- if (is.null(w)) length(residuals) else sum(w != 0)
  weighted <- if (is.null(w)) residuals else (residuals * sqrt(w))[w != 0]
  p <- length(fit$coefficients)
  cov_unscaled <- matrix(NA_real_, p, p)
  r <- seq_len(fit$rank)
  if (fit$rank > 0L) {
    estimated <- fit$qr$pivot[r]
    cov_unscaled[estimated, estimated] <- chol2inv(fit$qr$qr[r, r, drop = FALSE])
  }
  list(
    sigma = sqrt(sum(weighted^2) / (nobs - fit$rank)),
    sigma_vcov = sqrt(rss / fit$df.residual),
    nobs = nobs,
    cov_unscaled = cov_unscaled
  )
}

# Fit sets -----

#' Design and row of feature `i` in a fit set
#' @noRd
.fitset_row <- function(fitset, i) {
  d <- fitset$design_of[i]
  list(design = fitset$designs[[d]], row = match(i, fitset$designs[[d]]$members))
}

#' Replace per-feature values of a fit set; `cov` and `lod_cov` are lists of flattened matrices, one per feature
#' @noRd
.fitset_replace <- function(fitset, features, values = list(), cov = NULL, lod_cov = NULL) {
  for (name in names(values)) {
    fitset[[name]][features] <- values[[name]]
  }
  for (d in unique(fitset$design_of[features])) {
    design <- fitset$designs[[d]]
    at <- which(fitset$design_of[features] == d)
    rows <- match(features[at], design$members)
    if (!is.null(cov)) {
      design$cov[rows, ] <- do.call(rbind, cov[at])
    }
    if (!is.null(lod_cov)) {
      if (is.null(design$lod_cov)) {
        design$lod_cov <- matrix(0, length(design$members), ncol(design$cov))
      }
      design$lod_cov[rows, ] <- do.call(rbind, lod_cov[at])
    }
    fitset$designs[[d]] <- design
  }
  fitset
}

#' The fits of `b` for the features `use_b`, those of `a` for the others
#' @noRd
.fitset_combine <- function(a, b, use_b) {
  keep <- function(design, features) {
    if (length(design$members) == 0L) {
      return(design)
    }
    kept <- design$members %in% features
    design$members <- design$members[kept]
    design$coefficients <- design$coefficients[kept, , drop = FALSE]
    design$cov <- design$cov[kept, , drop = FALSE]
    if (!is.null(design$lod_cov)) {
      design$lod_cov <- design$lod_cov[kept, , drop = FALSE]
    }
    design
  }
  combined <- a
  combined$designs <- c(lapply(a$designs, keep, which(!use_b)), lapply(b$designs, keep, which(use_b)))
  combined$design_of <- ifelse(use_b, length(a$designs) + b$design_of, a$design_of)
  for (name in c("error", "sigma", "scale", "df.residual", "rank", "nobs", "fitted_mean", "residuals", "qr", "shift")) {
    combined[[name]][use_b] <- b[[name]][use_b]
  }
  combined$mask[use_b, ] <- b$mask[use_b, ]
  combined$y[use_b, ] <- b$y[use_b, ]
  combined$entered <- matrix(FALSE, nrow(a$mask), ncol(a$mask))
  combined$entered[use_b, ] <- b$entered[use_b, ]
  combined
}

# Models -----

#' Per-feature lm models fitted on the wide response matrix
#'
#' The model of the lm, deqms and lm_impute facades. Holds the observed cells (`cells`), the fit set of the fits to
#' the observed responses (`observed`) and the fit set of the models (`fit`: the observed fits, or for lm_impute the
#' refits and borrowed variances), and, like `Model`, a `model_df` with one row per feature and the fit summaries.
#' @noRd
ModelMatrixLM <- R6::R6Class(
  "ModelMatrixLM",
  inherit = ModelInterface,
  public = list(
    #' @field cells observed cells from `.lm_matrix_cells()`
    cells = NULL,
    #' @field observed fit set of the fits to the observed responses
    observed = NULL,
    #' @field fit fit set of the models
    fit = NULL,
    #' @field alternative per feature: a refit whose observed-data fit gives the contrasts that fit tests
    alternative = NULL,
    #' @field observed_borrowed per feature: that observed-data fit borrows its variance
    observed_borrowed = NULL,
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
    #' @param cells observed cells from `.lm_matrix_cells()`
    #' @param observed fit set of the fits to the observed responses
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
    }
  )
)

#' Fit the observed responses of every feature
#' @noRd
.new_model_matrix_lm <- function(lfqdata, strategy, model_name) {
  .assert_model_input(lfqdata)
  cells <- .lm_matrix_cells(lfqdata, strategy)
  level_sets <- .lm_level_set_designs(cells$annotation, cells$observed, strategy$formula)
  pb <- .make_progress(nrow(cells$y), label = model_name)
  observed <- .lm_fit_features(
    cells,
    level_sets,
    seq_len(nrow(cells$y)),
    on_error = function(i) .lm_fit_error(cells, i, strategy),
    tick = function(n) pb$tick(n)
  )
  ModelMatrixLM$new(cells, observed, strategy, model_name, lfqdata$feature_id())
}

#' Build the per-feature lm models of the lm and deqms facades on the matrix fit
#' @param lfqdata [LFQData] at the modelled level
#' @param strategy `StrategyLM`
#' @param model_name model name
#' @return `ModelMatrixLM`
#' @noRd
.build_model_matrix_lm <- function(lfqdata, strategy, model_name = strategy$model_name) {
  model <- .new_model_matrix_lm(lfqdata, strategy, model_name)
  .add_model_step(model, strategy, list(lfqdata$get_record()))
  .record_matrix_lm_fits(model)
  model$get_record()$report()
  model
}

#' Record the fit outcomes of a `ModelMatrixLM` as `.record_model_fits()` records those of a `Model`
#' @noRd
.record_matrix_lm_fits <- function(model) {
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
    imputed = fits[["imputed"]]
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

#' Contrast rows of every fitted feature, as `.contrasts_linfct()` gives them for lm fits
#'
#' For a model with refits (lm_impute) the rows carry `lod.variance`, `from_refit` and `observed_sigma_borrowed`, and
#' a refit with an observed-data fit takes from that fit the contrasts it tests (`.with_observed_fit_contrasts()`).
#' @param model `ModelMatrixLM`
#' @param contrasts named contrasts
#' @return tibble with the feature keys, `lhs`, `sigma`, `df`, `estimate`, `std.error`, `statistic`, `p.value`,
#'   `conf.low`, `conf.high`, (for refits `lod.variance`, `from_refit`, `observed_sigma_borrowed`,) `is_singular`,
#'   `sigma.model` and `df.residual.model`
#' @noRd
.matrix_lm_contrast_rows <- function(model, contrasts) {
  imputed <- "imputed" %in% colnames(model$model_df)
  rows <- .matrix_lm_contrast_block(model$fit, .matrix_lm_linfct(model, contrasts), lod = imputed)
  if (imputed) {
    rows$from_refit <- TRUE
    rows$observed_sigma_borrowed <- FALSE
    rows <- .matrix_lm_observed_fit_contrasts(model, contrasts, rows)
  }
  fits <- model$model_df[rows$.feature, , drop = FALSE]
  dplyr::bind_cols(
    fits[, model$feature_id, drop = FALSE],
    rows[, setdiff(names(rows), c(".feature", ".function")), drop = FALSE],
    tibble::tibble(is_singular = fits$is_singular, sigma.model = fits$sigma, df.residual.model = fits$df.residual)
  )
}

#' Refits with an observed-data fit take from it the contrasts it tests, as `.with_observed_fit_contrasts()`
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
          .matrix_lm_contrast_rows(self$model, self$contrasts),
          self$contrasts,
          self$feature_id,
          self$p.adjust,
          zero_residual_variance = self$model$model_strategy$zero_residual_variance
        )
        estimate_type <- "observed"
        if ("imputed" %in% colnames(self$model$model_df)) {
          fits <- self$model$model_df[self$model$model_df$has_model_fit, , drop = FALSE]
          labelled <- .label_imputed_contrasts(result, fits, self$feature_id)
          result <- labelled$contrast_result
          estimate_type <- labelled$estimate_type
        }
        self$contrast_result <- .stamp_model_identity(result, self$model_name, estimate_type)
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

#' Covariance of the coefficients of feature `i`, NA for coefficients without one, named by the coefficients
#' @noRd
.matrix_lm_vcov <- function(fitset, i) {
  at <- .fitset_row(fitset, i)
  p <- ncol(at$design$X)
  covariance <- fitset$scale[i] * matrix(at$design$cov[at$row, ], p, p)
  dimnames(covariance) <- list(colnames(at$design$X), colnames(at$design$X))
  covariance
}

#' @export
.model_coef.ModelMatrixLM <- function(model, n = Inf) {
  fit <- model$fit
  features <- utils::head(.matrix_lm_fitted(model), n)
  results <- lapply(features, function(i) {
    at <- .fitset_row(fit, i)
    .fit_table(
      term = colnames(at$design$X),
      estimate = unname(at$design$coefficients[at$row, ]),
      std.error = unname(sqrt(diag(.matrix_lm_vcov(fit, i)))),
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
    lapply(features, function(i) .covariance_table(.matrix_lm_vcov(model$fit, i))),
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
  imputed <- model$model_df[["imputed"]] %||% rep(FALSE, nrow(model$model_df))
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
  imputed <- model$model_df[["imputed"]] %||% rep(FALSE, nrow(model$model_df))
  dplyr::mutate(
    newdata,
    prediction = .matrix_lm_predict(model$fit, feature, newdata),
    imputed = !is.na(feature) & imputed[feature] %in% TRUE
  )
}
