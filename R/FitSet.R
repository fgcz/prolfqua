# FitSet -----

#' The lm fits of the features of a `CellGrid`, grouped by design
#'
#' Made by `.lm_fit_features()`. Per design: `members` (the fitted features), their `coefficients` and `cov`
#' (covariance per unit `scale`, flattened, NA for aliased coefficients) as rows, and for refits at the LOD `lod_cov`.
#' Per feature: `error` (NA when fitted), `sigma` (that of [stats::sigma()]), `scale` (the residual variance `vcov()`
#' uses), `df.residual`, `rank`, `nobs`, `fitted_mean`, `residuals`, `qr` (for features with aliased coefficients) and
#' `shift` (coefficients per unit change of each observed response of a refit, else NULL). Per cell: `mask` (the cells
#' fitted), `y`, `w` (the weights, NULL without) and `entered` (cells entered into a refit, NULL for fits to observed
#' responses). `replace()` and
#' `combine()` return a new fit set and leave this one unchanged.
#' @noRd
FitSet <- R6::R6Class(
  "FitSet",
  public = list(
    #' @field designs per design: `X`, `frame`, `terms`, `xlevels`, `members`, `coefficients`, `cov`, `lod_cov`
    designs = NULL,
    #' @field design_of design of each feature
    design_of = NULL,
    #' @field error error text of each feature, NA when fitted
    error = NULL,
    #' @field sigma residual standard deviation of each feature, as [stats::sigma()]
    sigma = NULL,
    #' @field scale residual variance `vcov()` uses
    scale = NULL,
    #' @field df.residual residual degrees of freedom
    df.residual = NULL,
    #' @field rank rank of each fit
    rank = NULL,
    #' @field nobs observations with non-zero weight
    nobs = NULL,
    #' @field fitted_mean mean of each fit's fitted values
    fitted_mean = NULL,
    #' @field residuals residuals of each fit, in the order of its cells
    residuals = NULL,
    #' @field qr QR decomposition of the fits with aliased coefficients
    qr = NULL,
    #' @field shift per refit, coefficients per unit change of each observed response
    shift = NULL,
    #' @field mask cells fitted, feature x sample
    mask = NULL,
    #' @field y responses fitted, feature x sample
    y = NULL,
    #' @field w weights of the fits, feature x sample; NULL for unweighted fits
    w = NULL,
    #' @field entered cells entered into a refit, feature x sample; NULL without refits
    entered = NULL,
    #' @field position row of each feature in its design, NA for features without a fit
    position = NULL,
    #' @description create the fit set; see `.lm_fit_features()`
    #' @param designs,design_of,error,sigma,scale,df.residual,rank,nobs,fitted_mean,residuals,qr,mask,y,w,entered see
    #'   the fields
    initialize = function(
      designs,
      design_of,
      error,
      sigma,
      scale,
      df.residual,
      rank,
      nobs,
      fitted_mean,
      residuals,
      qr,
      mask,
      y,
      w,
      entered = NULL
    ) {
      self$designs <- designs
      self$design_of <- design_of
      self$error <- error
      self$sigma <- sigma
      self$scale <- scale
      self$df.residual <- df.residual
      self$rank <- rank
      self$nobs <- nobs
      self$fitted_mean <- fitted_mean
      self$residuals <- residuals
      self$qr <- qr
      self$shift <- vector("list", length(error))
      self$mask <- mask
      self$y <- y
      self$w <- w
      self$entered <- entered
      self$position <- .member_positions(designs, length(error))
    },
    #' @description design and row of feature `i`
    #' @param i feature index
    row = function(i) {
      list(design = self$designs[[self$design_of[i]]], row = self$position[i])
    },
    #' @description covariance of the coefficients of feature `i`, NA for coefficients without one, named by the
    #'   coefficients
    #' @param i feature index
    vcov = function(i) {
      at <- self$row(i)
      p <- ncol(at$design$X)
      covariance <- self$scale[i] * matrix(at$design$cov[at$row, ], p, p)
      dimnames(covariance) <- list(colnames(at$design$X), colnames(at$design$X))
      covariance
    },
    #' @description each feature's prediction at every cell its design covers, for the features whose coefficients
    #'   are all estimated
    #' @return list with `x` (feature x sample, NA where not predicted) and `predictable`
    predict_cells = function() {
      x <- matrix(NA_real_, nrow(self$mask), ncol(self$mask))
      predictable <- matrix(FALSE, nrow(self$mask), ncol(self$mask))
      for (design in self$designs) {
        full <- design$members[self$rank[design$members] == ncol(design$X)]
        if (length(full) == 0L) {
          next
        }
        known <- !is.na(design$X[, 1L])
        coefficients <- design$coefficients[match(full, design$members), , drop = FALSE]
        x[full, known] <- coefficients %*% t(design$X[known, , drop = FALSE])
        predictable[full, known] <- TRUE
      }
      list(x = x, predictable = predictable)
    },
    #' @description a fit set with the per-feature values, covariances and shifts of `features` replaced
    #' @param features feature indices
    #' @param values named list of per-feature fields and their new values
    #' @param cov,lod_cov lists of flattened matrices, one per feature, or NULL to keep
    #' @param shift list of shift matrices, one per feature, or NULL to keep
    replace = function(features, values = list(), cov = NULL, lod_cov = NULL, shift = NULL) {
      result <- self$clone()
      for (name in names(values)) {
        result[[name]][features] <- values[[name]]
      }
      if (!is.null(shift)) {
        result$shift[features] <- shift
      }
      result$designs <- .replace_design_rows(result$designs, result$design_of, features, cov, lod_cov)
      result
    },
    #' @description the fits of `other` for the features `use_other`, those of this fit set for the others
    #' @param other fit set of the same features
    #' @param use_other logical per feature
    combine = function(other, use_other) {
      combined <- self$clone()
      combined$designs <- c(
        lapply(self$designs, .keep_members, which(!use_other)),
        lapply(other$designs, .keep_members, which(use_other))
      )
      combined$design_of <- ifelse(use_other, length(self$designs) + other$design_of, self$design_of)
      per_feature <- c(
        "error",
        "sigma",
        "scale",
        "df.residual",
        "rank",
        "nobs",
        "fitted_mean",
        "residuals",
        "qr",
        "shift"
      )
      for (name in per_feature) {
        combined[[name]][use_other] <- other[[name]][use_other]
      }
      combined$mask <- .combine_cells(self$mask, other$mask, use_other, FALSE)
      combined$y <- .combine_cells(self$y, other$y, use_other, NA_real_)
      combined$w <- .combine_cells(self$w, other$w, use_other, 1)
      combined$entered <- .combine_cells(self$entered, other$entered, use_other, FALSE)
      combined$position <- .member_positions(combined$designs, length(combined$error))
      combined
    }
  )
)

#' The designs with the covariance rows of `features` replaced; `cov` and `lod_cov` are lists of flattened matrices,
#' one per feature, or NULL to keep
#' @noRd
.replace_design_rows <- function(designs, design_of, features, cov, lod_cov) {
  for (d in unique(design_of[features])) {
    design <- designs[[d]]
    at <- which(design_of[features] == d)
    rows <- match(features[at], design$members)
    if (!is.null(cov)) {
      design$cov[rows, ] <- do.call(rbind, cov[at])
    }
    if (!is.null(lod_cov)) {
      design$lod_cov <- design$lod_cov %||% matrix(0, length(design$members), ncol(design$cov))
      design$lod_cov[rows, ] <- do.call(rbind, lod_cov[at])
    }
    designs[[d]] <- design
  }
  designs
}

#' A design with only the members `features`
#' @noRd
.keep_members <- function(design, features) {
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

#' The feature rows `use_b` of the cell matrix `b`, the others of `a`; a missing matrix is filled with `fill`, and
#' without both the result is NULL
#' @noRd
.combine_cells <- function(a, b, use_b, fill) {
  if (is.null(a) && is.null(b)) {
    return(NULL)
  }
  dims <- dim(a %||% b)
  combined <- a %||% matrix(fill, dims[1], dims[2])
  combined[use_b, ] <- (b %||% matrix(fill, dims[1], dims[2]))[use_b, ]
  combined
}

#' Row of each feature in its design's `members`, NA for features in no design
#' @noRd
.member_positions <- function(designs, n) {
  position <- rep(NA_integer_, n)
  for (design in designs) {
    position[design$members] <- seq_along(design$members)
  }
  position
}

#' One design matrix per set of observed factor levels
#'
#' `lm()` builds its design from the levels a feature observes, so features observing the same levels share it.
#' The design covers every sample whose levels lie in the set (rows of the others are NA); a set that `model.matrix()`
#' refuses (a factor with one level) gets no design.
#' @param grid `CellGrid`; its `observed` cells are those each fit uses
#' @return list with `designs` (per set: `X`, the model `frame` of its samples, `terms`, `xlevels`) and `design_of`,
#'   the design of each feature
#' @noRd
.lm_level_set_designs <- function(grid) {
  annotation <- grid$annotation
  rhs <- stats::delete.response(stats::terms(grid$formula))
  predictors <- all.vars(rhs)
  leveled <- predictors[vapply(annotation[predictors], function(x) is.character(x) || is.factor(x), logical(1))]
  # per feature and factor, which of the factor's values it observes
  seen <- lapply(leveled, function(v) grid$level_totals(v, grid$observed * 1) > 0)
  keys <- if (length(seen) == 0L) {
    rep("", nrow(grid$observed))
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
      within <- within & values %in% colnames(seen[[k]])[seen[[k]][first, ]]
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
#' fitted with [stats::lm.wfit()] (or [stats::lm.fit()]) on the design rows of its cells.
#' @param grid `CellGrid` with the responses, weights and cells of each fit
#' @param features the features to fit; the others get the error "not fitted"
#' @param on_error function of a feature that gives the error text of a fit that fails
#' @param tick function of the number of features fitted since its last call, for progress reporting; called every
#'   100 features
#' @param entered cells entered into a refit, or NULL
#' @return `FitSet`
#' @noRd
.lm_fit_features <- function(grid, features, on_error, tick = function(n) NULL, entered = NULL) {
  level_sets <- .lm_level_set_designs(grid)
  n <- nrow(grid$y)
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
    fit <- if (is.null(design$X)) NULL else .lm_fit_cells(design$X, grid, i)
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
  FitSet$new(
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
    mask = grid$observed,
    y = grid$y,
    w = grid$w,
    entered = entered
  )
}

#' `lm.wfit()` or `lm.fit()` of feature `i` on its cells; NULL when it fails
#' @noRd
.lm_fit_cells <- function(x, grid, i) {
  observed <- grid$observed[i, ]
  x <- x[observed, , drop = FALSE]
  y <- grid$y[i, observed]
  tryCatch(
    if (is.null(grid$w)) stats::lm.fit(x, y) else stats::lm.wfit(x, y, grid$w[i, observed]),
    error = function(e) NULL
  )
}

#' The error message `lm()` gives for feature `i`
#' @noRd
.lm_fit_error <- function(grid, i, strategy) {
  rows <- grid$cell[, 1L] == i
  fit <- strategy$model_fun(grid$long[rows, setdiff(names(grid$long), grid$feature_id), drop = FALSE])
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
