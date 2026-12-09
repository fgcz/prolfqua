# Rfit rank-based regression backend ----
#
# `Rfit::rfit()` fits rank-based linear models with an `lm`-like formula
# interface. The fitted object exposes `coef()` and `vcov()` but, unlike `lm`,
# carries no model frame or terms and returns an unnamed covariance matrix.
# `linfct_from_model()` and `compute_contrast()` rely on all three. The strategy
# therefore augments each fit with its model frame and terms and tags it with
# the `rfit_prolfqua` subclass, for which the S3 methods below restore named
# `vcov()` and supply the rank scale / residual df. With that glue the backend
# reuses the classic `build_model()` / `compute_contrast()` Wald path unchanged.

#' Named variance-covariance matrix for an augmented rfit fit
#'
#' `Rfit::vcov.rfit` returns an unnamed matrix; `compute_contrast()` indexes the
#' covariance by coefficient name, so this method restores the dimnames from
#' `coef()`.
#' @param object an `rfit_prolfqua` fit
#' @param ... passed to the next method
#' @return the rfit covariance matrix with row/column names set to the
#'   coefficient names.
#' @exportS3Method stats::vcov
#' @noRd
#' @family modelling
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' fit <- strategy_rfit("Sepal.Length ~ Species")$model_fun(iris)
#' vcov(fit)
vcov.rfit_prolfqua <- function(object, ...) {
  v <- NextMethod()
  nm <- names(stats::coef(object))
  dimnames(v) <- list(nm, nm)
  v
}


#' Residual degrees of freedom for an augmented rfit fit
#'
#' @param object an `rfit_prolfqua` fit
#' @param ... ignored
#' @return number of observations minus number of coefficients.
#' @exportS3Method stats::df.residual
#' @noRd
#' @family modelling
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' fit <- strategy_rfit("Sepal.Length ~ Species")$model_fun(iris)
#' df.residual(fit)
df.residual.rfit_prolfqua <- function(object, ...) {
  length(object$residuals) - length(stats::coef(object))
}


#' Scale estimate for an augmented rfit fit
#'
#' Returns the rank-based scale `tauhat`. This stands in for the residual
#' standard deviation of an `lm`; it does not affect the Wald std.error or
#' p-value (those come from `vcov()`), but it is reported and used as the per-
#' protein variance estimate if results are passed to limma/eBayes moderation.
#' @param object an `rfit_prolfqua` fit
#' @param ... ignored
#' @return the rank-based scale estimate `tauhat`.
#' @exportS3Method stats::sigma
#' @noRd
#' @family modelling
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' fit <- strategy_rfit("Sepal.Length ~ Species")$model_fun(iris)
#' sigma(fit)
sigma.rfit_prolfqua <- function(object, ...) {
  object$tauhat
}


#' Rank-based regression strategy (R6 class)
#'
#' Encapsulates everything needed to fit per-protein rank-based linear models
#' via \code{\link[Rfit]{rfit}} and extract Wald contrasts. The fit is augmented
#' (model frame, terms, \code{rfit_prolfqua} subclass) so it satisfies the same
#' \code{coef()} / \code{vcov()} / \code{terms()} contract as \code{lm}.
#'
#' Unlike \code{StrategyLM}, \code{rfit} takes no observation weights, so
#' \code{nr_children} weighting is not supported by this backend.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' strat <- StrategyRfit$new("Intensity ~ condition", model_name = "parallel design")
#' strat$formula
#' @noRd
StrategyRfit <- R6::R6Class(
  "StrategyRfit",
  inherit = StrategyBase,
  public = list(
    #' @field packages packages the fitting backend comes from, recorded in the model's settings
    packages = "Rfit",
    #' @description Create a new StrategyRfit. Residual df and scale come from
    #'   \code{df.residual()} and \code{sigma()} of the augmented fit.
    #' @param modelstr model formula string
    #' @param model_name name of model
    #' @param control named list of convergence controls, see \code{strategy_rfit}
    initialize = function(modelstr, model_name = "rfit", control = list()) {
      super$initialize(modelstr, model_name, control = control)
    }
  ),
  private = list(
    control_defaults = function() list(maxit = 200, reltol = .Machine$double.eps^(3 / 4)),
    check_packages = function() rlang::check_installed("Rfit", reason = "for the rfit backend."),
    # Fit rfit, augmenting the fit so the classic contrast path can introspect it.
    fit = function(x) {
      fit <- Rfit::rfit(self$formula, data = x, control = self$control)
      # When the rank fit is no better than the intercept-only model,
      # `Rfit::rfit()` falls back to `bhat0 <- c(median(y), rep(0, p))`,
      # an UNNAMED coefficient vector at full QR rank. The names matter:
      # `.compute_estimable_contrast()` matches the linear-function columns
      # to them by name. The design matrix always carries the correct column
      # names, so restore them. (This is distinct from the rank-deficient case
      # below, which keeps full rank and so is not caught by that guard.)
      if (is.null(names(fit$coefficients))) {
        names(fit$coefficients) <- colnames(fit$x)
        # the rescue at the LOD treats this fit as failed: its zero effects are not estimates
        fit$intercept_only_fallback <- TRUE
      }
      # Rfit silently zeros unestimable coefficients in rank-deficient
      # designs (unlike lm which uses NA), and the resulting vcov()
      # then fails with a Cholesky error. Detect and fail the fit so
      # the protein is reported in get_missing() rather than crashing
      # the contrast loop.
      if (!is.null(fit$qrx1$rank) && fit$qrx1$rank < ncol(fit$x)) {
        return(.error_handler(simpleError("rfit design is rank-deficient")))
      }
      # Below 2 residual degrees of freedom the rank-based covariance collapses towards zero: p-values near 0
      if (nrow(fit$x) - ncol(fit$x) < 2) {
        return(.error_handler(simpleError("rfit fit has fewer than 2 residual degrees of freedom")))
      }
      fit$model <- stats::model.frame(self$formula, data = x)
      fit$terms <- stats::terms(self$formula, data = x)
      class(fit) <- c("rfit_prolfqua", class(fit))
      fit
    }
  )
)


#' Create rank-based regression strategy
#'
#' Convenience wrapper that creates a \code{StrategyRfit} object.
#' @return a \code{StrategyRfit} object
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' tmp <- strategy_rfit("Intensity ~ condition", model_name = "parallel design")
#' tmp$formula
#' @param control for \code{strategy_rfit()}: \code{maxit} (default 200) and \code{reltol} (default
#'   \code{.Machine$double.eps^(3/4)}) of the \code{optim} minimisation of Jaeckel's dispersion, Rfit's own defaults;
#'   relative, so independent of the intensity scale.
#' @noRd
strategy_rfit <- function(modelstr, model_name = "rfit", control = list()) {
  StrategyRfit$new(modelstr, model_name, control = control)
}

#' Number of observations in an augmented rfit fit
#' @param object an `rfit_prolfqua` fit
#' @param ... ignored
#' @return Number of fitted observations, excluding omitted rows.
#' @exportS3Method stats::nobs
#' @noRd
#' @family modelling
#' @examplesIf requireNamespace("Rfit", quietly = TRUE)
#' fit <- strategy_rfit("Sepal.Length ~ Species")$model_fun(iris)
#' stats::nobs(fit)
nobs.rfit_prolfqua <- function(object, ...) {
  NROW(object$residuals)
}
