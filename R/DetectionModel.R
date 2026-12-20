# Detection models: how the missing responses of lm_impute enter the refits -----

#' How the missing responses of a feature enter its refit
#'
#' Made by `.detection_model()` from `lod_weight`. A detection model chooses the features to refit, gives each missing
#' cell its value and weights (`cell_weights()`, a `CellWeights`), says when a refit borrows its residual variance and
#' which refits count as imputed. The refit (`.matrix_refit()`) applies these choices without knowing the mode.
#' @noRd
DetectionModel <- R6::R6Class(
  "DetectionModel",
  public = list(
    #' @field description how the missing responses enter, for the record
    description = NA_character_,
    #' @field keeps_observed_contrasts a refit with an observed-data fit takes from that fit the contrasts it tests
    keeps_observed_contrasts = FALSE,
    #' @description the features to refit
    #' @param needs features without a full observed-data fit (`.needs_lod_refit()`)
    #' @param missing feature x sample, the missing responses
    refit_features = function(needs, missing) {
      needs | rowSums(missing) > 0
    },
    #' @description value and weights of each cell
    #' @param grid `CellGrid`
    #' @param prediction list with `x` and `predictable` (`FitSet$predict_cells()` of the observed-data fits) and
    #'   `sd`, the standard deviation of a typical observation of each feature
    #' @param lod `LimitOfDetection`
    #' @return `CellWeights`
    cell_weights = function(grid, prediction, lod) {
      stop("abstract method")
    },
    #' @description which refits borrow their residual variance
    #' @param residual_df residual degrees of freedom of the refits' observed responses
    #' @param zero_variance the refits' observed responses have no residual variance
    borrows_sigma = function(residual_df, zero_variance) {
      residual_df < 2 | zero_variance
    },
    #' @description which refits count as imputed: their contrasts get the estimate type "lod_imputed"
    #' @param needs the refits without a full observed-data fit
    #' @param entered the refits with entered cells
    marks_imputed = function(needs, entered) {
      needs
    }
  )
)

#' "rescue": features without a full observed-data fit are refitted with every missing response at the LOD
#' @noRd
DetectionRescue <- R6::R6Class(
  "DetectionRescue",
  inherit = DetectionModel,
  public = list(
    #' @field description how the missing responses enter, for the record
    description = "at the LOD",
    #' @field keeps_observed_contrasts a refit with an observed-data fit takes from that fit the contrasts it tests
    keeps_observed_contrasts = TRUE,
    #' @description only the features without a full observed-data fit
    #' @param needs,missing see `DetectionModel`
    refit_features = function(needs, missing) {
      needs
    },
    #' @description the LOD in the entered cells, with the weight of a typical observation
    #' @param grid,prediction,lod see `DetectionModel`
    cell_weights = function(grid, prediction, lod) {
      missing <- is.na(grid$y)
      ones <- matrix(1, nrow(missing), ncol(missing))
      .cell_weights(
        entered = self$entered_cells(grid, missing),
        value = lod$lod * ones,
        lod_share = ones,
        fit_weight = ones,
        information = ones,
        residual_weight = ones,
        p_missing = ones
      )
    },
    #' @description the cells entered at the LOD: every missing cell
    #' @param grid `CellGrid`
    #' @param missing feature x sample, the missing responses
    entered_cells = function(grid, missing) {
      missing
    },
    #' @description every refit borrows its residual variance
    #' @param residual_df,zero_variance see `DetectionModel`
    borrows_sigma = function(residual_df, zero_variance) {
      rep(TRUE, length(residual_df))
    },
    #' @description a refit counts as imputed when it has entered cells
    #' @param needs,entered see `DetectionModel`
    marks_imputed = function(needs, entered) {
      entered
    }
  )
)

#' "rescue_empty": as "rescue", but only the missing responses of levels without observations enter; the others are
#' left out
#' @noRd
DetectionRescueEmpty <- R6::R6Class(
  "DetectionRescueEmpty",
  inherit = DetectionRescue,
  public = list(
    #' @field description how the missing responses enter, for the record
    description = "at the LOD in levels without observations",
    #' @description the missing cells whose level of a model term (for an interaction term, their level combination)
    #'   has no observation
    #' @param grid `CellGrid`
    #' @param missing feature x sample, the missing responses
    entered_cells = function(grid, missing) {
      missing & .grid_in_empty_level(grid, !missing)
    }
  )
)

#' Weight and value of each missing response from a logistic detection curve
#'
#' The curve regresses missingness on `x`, the value of the feature's observed-data fit at the cell; a cell the fit
#' cannot predict gets `x` = LOD and P = 1. Only the missingness above p0, the missing rate of the cells in the top
#' quarter of `x`, depends on intensity; P is that excess, `max(0, (P - p0) / (1 - p0))`, so values missing at random
#' get no weight. A missing cell enters at `(LOD + N * m) / (N + 1)`, N and m the number and mean of the observed
#' values of its group (the feature in one combination of the LOD's factor levels), weighted by P in the estimate, the
#' covariance and the residual sum of squares.
#' @noRd
DetectionLogistic <- R6::R6Class(
  "DetectionLogistic",
  inherit = DetectionModel,
  public = list(
    #' @field description how the missing responses enter, for the record
    description = paste(
      "between the LOD and the observed mean of their group,",
      "weighted by their detection probability"
    ),
    #' @description create the curve
    #' @param p0_by_sample one p0 per sample ("detection_p0_sample") instead of one for all cells ("detection")
    initialize = function(p0_by_sample = FALSE) {
      private$p0_by_sample <- p0_by_sample
    },
    #' @description value and weights of each cell from the curve
    #' @param grid,prediction,lod see `DetectionModel`
    cell_weights = function(grid, prediction, lod) {
      cells <- .curve_cells(grid, prediction, lod$lod)
      cells <- if (any(cells$missing)) {
        self$curve(cells, grid, lod$lod)
      } else {
        # nothing is missing, so the missing rate is 0; a curve fitted to it would not converge
        cells$p_missing <- 0
        .curve_weights(cells)
      }
      .cell_weights_of_curve(cells, grid)
    },
    #' @description P, value, LOD share and weights of the cells
    #' @param cells one row per cell, feature-major (`.curve_cells()`)
    #' @param grid `CellGrid`
    #' @param lod limit of detection
    curve = function(cells, grid, lod) {
      fit <- stats::glm(private$formula, family = stats::binomial, data = cells)
      predicted <- cells[cells$predictable, , drop = FALSE]
      if (private$p0_by_sample) {
        p0 <- .p0_top_quarter(predicted$missing, predicted$x, predicted$sample)
        predicted$p0 <- unname(p0[as.character(predicted$sample)])
      } else {
        predicted$p0 <- .p0_top_quarter(predicted$missing, predicted$x)
      }
      p <- stats::predict(fit, newdata = predicted, type = "response")
      cells$p_missing <- 1
      cells$p_missing[cells$predictable] <- pmax(0, (p - predicted$p0) / (1 - predicted$p0))
      .curve_weights(self$cell_values(cells, fit, predicted, grid, lod))
    },
    #' @description the value of each missing cell: between the LOD and the observed mean of its group
    #' @param cells,grid,lod see `curve()`
    #' @param fit the detection curve
    #' @param predicted the predictable cells with their `p0`
    cell_values = function(cells, fit, predicted, grid, lod) {
      toward <- .toward_group(grid, lod)
      cells$value <- as.vector(t(toward$value))
      cells$lod_share <- as.vector(t(toward$lod_share))
      cells
    }
  ),
  private = list(
    formula = missing ~ x,
    p0_by_sample = FALSE
  )
)

#' "tobit": the curve with a sample term and p0 per sample; a missing cell enters at the mean of its normal truncated
#' at its sample's detection threshold (`.tobit_value()`), with the standard deviation of a typical observation of its
#' feature
#' @noRd
DetectionTobit <- R6::R6Class(
  "DetectionTobit",
  inherit = DetectionLogistic,
  public = list(
    #' @field description how the missing responses enter, for the record
    description = "at their Tobit value, weighted by their detection probability",
    #' @description create the curve
    initialize = function() {
      super$initialize(p0_by_sample = TRUE)
      private$formula <- missing ~ x + sample
    },
    #' @description the value of each predictable missing cell: its truncated normal mean
    #' @param cells,fit,predicted,grid,lod see `DetectionLogistic`
    cell_values = function(cells, fit, predicted, grid, lod) {
      # a feature without a residual SD, or with none left (a constant response), has no truncated normal of its own
      usable <- function(s) is.finite(s) & s > 0
      # each feature's standard deviation repeats once per sample, so the median over cells is that over features
      sigma <- predicted$sigma
      sigma[!usable(sigma)] <- stats::median(cells$sigma[usable(cells$sigma)])
      cells$value[cells$predictable] <- .tobit_value(fit, predicted, sigma)
      cells$lod_share[cells$predictable] <- 0
      cells
    }
  )
)

#' "posterior": a probit curve with a random-loss floor per sample (`.detection_mixture()`); each missing cell enters at
#' its posterior mean, counted as one observation in the estimate and by its information in the standard errors
#' (`.posterior_cells()`)
#' @noRd
DetectionPosterior <- R6::R6Class(
  "DetectionPosterior",
  inherit = DetectionLogistic,
  public = list(
    #' @field description how the missing responses enter, for the record
    description = "at their posterior mean, the standard errors weighted by their information",
    #' @description P, value, LOD share and weights of the cells from the posterior
    #' @param cells,grid,lod see `DetectionLogistic`
    curve = function(cells, grid, lod) {
      .posterior_cells(cells)
    }
  )
)

.DETECTION_MODELS <- list(
  rescue = function() DetectionRescue$new(),
  rescue_empty = function() DetectionRescueEmpty$new(),
  detection = function() DetectionLogistic$new(p0_by_sample = FALSE),
  detection_p0_sample = function() DetectionLogistic$new(p0_by_sample = TRUE),
  tobit = function() DetectionTobit$new(),
  posterior = function() DetectionPosterior$new()
)

#' The detection model of a `lod_weight` mode
#' @param lod_weight "rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit" or "posterior"
#' @return `DetectionModel`
#' @noRd
.detection_model <- function(lod_weight = names(.DETECTION_MODELS)) {
  .DETECTION_MODELS[[match.arg(lod_weight)]]()
}

#' Value and weights of each cell of a grid, feature x sample matrices
#'
#' `entered`: the missing cells that enter the refit; for these, `value`, `lod_share` (the share of the value that is
#' the LOD), and the weights relative to a typical observation in the estimate (`fit_weight`), the covariance
#' (`information`) and the residual sum of squares (`residual_weight`); `p_missing`, the detection weight summed in
#' `lod_weight_sum`.
#' @noRd
.cell_weights <- function(entered, value, lod_share, fit_weight, information, residual_weight, p_missing) {
  structure(
    list(
      entered = entered,
      value = value,
      lod_share = lod_share,
      fit_weight = fit_weight,
      information = information,
      residual_weight = residual_weight,
      p_missing = p_missing
    ),
    class = "prolfqua_cell_weights"
  )
}

#' The cells of a grid as rows for the detection curve, feature-major: `missing`, `predictable`, `x` (the LOD where the
#' observed-data fit does not predict), `sigma`, the factor `sample`, and `value` (the LOD) and `lod_share` (1)
#' @noRd
.curve_cells <- function(grid, prediction, lod) {
  x <- prediction$x
  x[!prediction$predictable] <- lod
  cells <- data.frame(
    missing = as.vector(t(is.na(grid$y))),
    predictable = as.vector(t(prediction$predictable)),
    x = as.vector(t(x)),
    sigma = rep(prediction$sd, each = ncol(grid$y)),
    sample = factor(rep(grid$annotation[[grid$sample_name]], nrow(grid$y)))
  )
  cells$value <- lod
  cells$lod_share <- 1
  cells
}

#' The rows of `.curve_cells()` back as `CellWeights`: every missing cell enters
#' @noRd
.cell_weights_of_curve <- function(cells, grid) {
  as_grid <- function(values) matrix(values, nrow(grid$y), byrow = TRUE)
  .cell_weights(
    entered = is.na(grid$y),
    value = as_grid(cells$value),
    lod_share = as_grid(cells$lod_share),
    fit_weight = as_grid(cells$fit_weight),
    information = as_grid(cells$information),
    residual_weight = as_grid(cells$residual_weight),
    p_missing = as_grid(cells$p_missing)
  )
}

#' The curve modes weight a missing cell by P in the estimate, the covariance and the residual sum of squares
#' @noRd
.curve_weights <- function(cells) {
  cells$fit_weight <- cells$p_missing
  cells$information <- cells$p_missing
  cells$residual_weight <- cells$p_missing
  cells
}

#' p0, the missing rate of the cells in the top quarter of `x`; per level of `by`, named by the levels, when given
#' @noRd
.p0_top_quarter <- function(missing, x, by = NULL) {
  top <- function(rows) mean(missing[rows][x[rows] >= stats::quantile(x[rows], 0.75)])
  if (is.null(by)) {
    return(top(seq_along(x)))
  }
  vapply(split(seq_along(x), by, drop = TRUE), top, numeric(1))
}

#' Value of a missing cell between the LOD and the observed mean of its group
#'
#' `(LOD + N * m) / (N + 1)`, N and m the number and mean of the observed values of the cell's group, the feature in
#' one combination of the grid's `factors`: the LOD counts as one more value of the group. In a group without
#' observations the LOD.
#' @param grid `CellGrid`
#' @param lod limit of detection
#' @return list with the feature x sample matrices `value` and `lod_share`, `1 / (N + 1)`
#' @noRd
.toward_group <- function(grid, lod) {
  observed <- !is.na(grid$y)
  n <- grid$level_sums(grid$factors, observed * 1)
  total <- grid$level_sums(grid$factors, ifelse(observed, grid$y, 0))
  list(value = (lod + total) / (n + 1), lod_share = 1 / (n + 1))
}

#' Cells whose level of a model term has no observed response, per feature; for an interaction term, its level
#' combination
#' @param grid `CellGrid`
#' @param observed feature x sample, the observed responses
#' @noRd
.grid_in_empty_level <- function(grid, observed) {
  term_factors <- attr(stats::terms(grid$formula), "factors")
  empty <- matrix(FALSE, nrow(observed), ncol(observed))
  for (term in colnames(term_factors)) {
    factors <- rownames(term_factors)[term_factors[, term] > 0]
    empty <- empty | grid$level_sums(factors, observed * 1) == 0
  }
  empty
}

#' Expected value of a response lost below its sample's detection threshold
#'
#' The response of a cell is normal with mean `x`, its observed-data value, and the residual standard deviation
#' `sigma` of its feature; lost below the sample's threshold t it has the mean of that normal truncated at t,
#' `x - sigma * dnorm(a) / pnorm(a)` with `a = (t - x) / sigma`. t is where the sample's curve, less its p0, crosses
#' 1/2: the curve reaches `p0 + (1 - p0) / 2`. Kept within the range of `x`: without loss that depends on intensity
#' the curve is flat and t would lie far outside the data.
#' @param fit the detection curve, `missing ~ x + sample`
#' @param predicted the predictable cells with `x`, `sample` and their sample's `p0`
#' @param sigma residual standard deviation of each cell's feature
#' @return the value of each predictable cell
#' @noRd
.tobit_value <- function(fit, predicted, sigma) {
  link <- stats::predict(fit, newdata = predicted, type = "link")
  threshold <- predicted$x +
    (stats::qlogis(predicted$p0 + (1 - predicted$p0) / 2) - link) / stats::coefficients(fit)[["x"]]
  threshold <- pmin(pmax(threshold, min(predicted$x)), max(predicted$x))
  a <- (threshold - predicted$x) / sigma
  predicted$x - sigma * exp(stats::dnorm(a, log = TRUE) - stats::pnorm(a, log.p = TRUE))
}

#' Posterior of each missing cell under a probit detection curve with a random-loss floor
#'
#' The curve `p0_j + (1 - p0_j) * pnorm(eta)`, `eta = a + s_j + b * x`, comes from `.detection_mixture()`. The
#' response of a cell is normal around `x` with the standard deviation `sigma` of a typical observation; a probit curve
#' on `x` with slope `b` is then the response's own detection curve integrated over that normal, and `k = sigma * b`,
#' kept within [-1, 1], is its slope on the scale of sigma. A missing cell was censored, not lost at random, with
#' probability `w`; censored, its response has mean `x + sigma * k * lambda` and variance
#' `sigma^2 * (1 - k^2 * lambda * (eta + lambda))`, `lambda = dnorm(eta) / pnorm(eta)`. Lost at random, it keeps the
#' normal around `x`. The cell enters at the mean of the two, `x + w * sigma * k * lambda`, counts as one observation
#' in the estimate, adds nothing to the residual sum of squares, and carries its information fraction
#' `1 - Var / sigma^2 = w * k^2 * lambda * (eta + w * lambda)` into the covariance. Where the mixture makes that
#' fraction negative, the cell adds no information. Cells that are not predictable keep P = 1 and the LOD, with weight
#' 1 everywhere.
#' @param cells one row per feature and sample: `missing`, `predictable`, `x`, `sigma`, the factor `sample` and `value`
#'   (the LOD)
#' @return `cells` with `p_missing` (w), `value`, `lod_share`, `fit_weight`, `information` and `residual_weight`
#' @noRd
.posterior_cells <- function(cells) {
  curve <- .detection_mixture(cells)
  eta <- drop(stats::model.matrix(~ x + sample, data = cells) %*% curve$coefficients)
  p0 <- curve$p0[as.integer(cells$sample)]
  log_censored <- log1p(-p0) + stats::pnorm(eta, log.p = TRUE)
  w <- exp(log_censored - .log_add(log(p0), log_censored))
  lambda <- exp(stats::dnorm(eta, log = TRUE) - stats::pnorm(eta, log.p = TRUE))
  sigma <- cells$sigma
  sigma[!is.finite(sigma)] <- stats::median(sigma[is.finite(sigma)])
  k <- sigma * curve$coefficients[["x"]]
  k <- sign(k) * pmin(abs(k), 1)
  predictable <- cells$predictable
  cells$p_missing <- ifelse(predictable, w, 1)
  cells$value[predictable] <- (cells$x + w * sigma * k * lambda)[predictable]
  cells$lod_share[predictable] <- 0
  cells$fit_weight <- 1
  cells$information <- ifelse(predictable, pmax(0, w * k^2 * lambda * (eta + w * lambda)), 1)
  cells$residual_weight <- ifelse(predictable, 0, 1)
  cells
}

#' log(exp(a) + exp(b)) without overflow
#' @noRd
.log_add <- function(a, b) {
  top <- pmax(a, b)
  top + log1p(exp(pmin(a, b) - top))
}

#' Probit detection curve with a random-loss floor per sample, fitted by maximum likelihood
#'
#' `missing ~ p0_j + (1 - p0_j) * pnorm(a + s_j + b * x)` over all cells, p0_j on the logit scale. Starts from the
#' pooled probit `glm()` `missing ~ x` with every s_j at 0, and from p0_j, the missing rate of the sample's cells in
#' the top quarter of `x`; a curve per sample could separate for a sample without missing values. The likelihood and
#' its gradient evaluate the terms of the missing and of the detected cells each on those cells only.
#' @param cells `missing`, `predictable`, `x` and the factor `sample`
#' @return list with `coefficients` (of `~ x + sample`) and `p0` (per level of `sample`)
#' @noRd
.detection_mixture <- function(cells) {
  design <- stats::model.matrix(~ x + sample, data = cells)
  start <- stats::glm(missing ~ x, family = stats::binomial(link = "probit"), data = cells)
  predictable <- cells$predictable
  p0_start <- unname(.p0_top_quarter(cells$missing[predictable], cells$x[predictable], cells$sample[predictable])[
    levels(cells$sample)
  ])
  n_coef <- ncol(design)
  sample_index <- as.integer(cells$sample)
  missing <- which(cells$missing)
  detected <- which(!cells$missing)
  n_cells <- nrow(cells)
  # eta of every cell, and log p0 and log(1 - p0) of the missing and of the detected cells
  parts <- function(par) {
    q <- par[-seq_len(n_coef)]
    log_p0 <- stats::plogis(q, log.p = TRUE)[sample_index]
    log_kept <- stats::plogis(-q, log.p = TRUE)[sample_index]
    eta <- drop(design %*% par[seq_len(n_coef)])
    list(
      eta_missing = eta[missing],
      eta_detected = eta[detected],
      log_p0_missing = log_p0[missing],
      log_p0_detected = log_p0[detected],
      log_kept_missing = log_kept[missing],
      log_kept_detected = log_kept[detected]
    )
  }
  log_missing <- function(terms) {
    .log_add(terms$log_p0_missing, terms$log_kept_missing + stats::pnorm(terms$eta_missing, log.p = TRUE))
  }
  negative_log_likelihood <- function(par) {
    terms <- parts(par)
    log_likelihood <- numeric(n_cells)
    log_likelihood[missing] <- log_missing(terms)
    log_likelihood[detected] <- terms$log_kept_detected + stats::pnorm(-terms$eta_detected, log.p = TRUE)
    -sum(log_likelihood)
  }
  gradient <- function(par) {
    terms <- parts(par)
    p0_missing <- exp(terms$log_p0_missing)
    p0_detected <- exp(terms$log_p0_detected)
    log_missing_cells <- log_missing(terms)
    d_eta <- d_q <- numeric(n_cells)
    d_eta[missing] <- exp(log1p(-p0_missing) + stats::dnorm(terms$eta_missing, log = TRUE) - log_missing_cells)
    d_eta[detected] <- -exp(
      stats::dnorm(terms$eta_detected, log = TRUE) - stats::pnorm(-terms$eta_detected, log.p = TRUE)
    )
    d_q[missing] <- exp(stats::pnorm(-terms$eta_missing, log.p = TRUE) - log_missing_cells) *
      p0_missing *
      (1 - p0_missing)
    d_q[detected] <- -p0_detected
    -c(drop(crossprod(design, d_eta)), drop(rowsum(d_q, sample_index)))
  }
  # start values only: p0 from the top quarter, kept away from 0 and 1 for the logit
  par <- c(stats::coefficients(start), rep(0, n_coef - 2), stats::qlogis(pmin(pmax(p0_start, 1e-3), 0.5)))
  fit <- stats::optim(par, negative_log_likelihood, gradient, method = "BFGS", control = list(maxit = 1000))
  if (fit$convergence != 0) {
    stop("the detection curve with random-loss floor did not converge: ", fit$message)
  }
  list(
    coefficients = stats::setNames(fit$par[seq_len(n_coef)], colnames(design)),
    p0 = stats::setNames(stats::plogis(fit$par[-seq_len(n_coef)]), levels(cells$sample))
  )
}
