# Borrowed variance -----

#' How a fit without a usable residual variance borrows one: the method and the residual degrees of freedom
#'
#' Made by `.variance_borrowing()`. `borrow()` takes the donors, the fits whose variance is lent, and returns a
#' `BorrowSigma` or a `BorrowVcov`.
#' @noRd
VarianceBorrowing <- R6::R6Class(
  "VarianceBorrowing",
  public = list(
    #' @field method "sigma" borrows the median residual standard deviation, "vcov" the element-wise median
    #'   covariance of the coefficients
    method = character(),
    #' @field df_method "observed": the borrower keeps max(its residual df, 1); "borrowed": the median df of the donors
    df_method = character(),
    #' @field on_misalign for "vcov", when the donors' coefficients differ: "fallback" warns and borrows sigma;
    #'   "fail" borrows from the largest subset sharing the maximal coefficient set
    on_misalign = character(),
    #' @description create the rule
    #' @param method,df_method,on_misalign see the fields
    initialize = function(method, df_method, on_misalign) {
      self$method <- method
      self$df_method <- df_method
      self$on_misalign <- on_misalign
    },
    #' @description the variance the donors lend
    #' @param donors list with the donors' `sigma` and `df`, and `vcov`, a function that returns their covariance
    #'   matrices (named by coefficient), called only for the "vcov" method
    #' @return `BorrowSigma` or `BorrowVcov`
    borrow = function(donors) {
      if (length(donors$sigma) == 0) {
        abort_prolfqua("No successful model fits available to borrow variance from.")
      }
      sigma <- stats::median(donors$sigma, na.rm = TRUE)
      df <- stats::median(donors$df, na.rm = TRUE)
      residual_df <- if (self$df_method == "observed") {
        function(own) pmax(own, 1)
      } else {
        function(own) rep(df, length(own))
      }
      if (self$method == "sigma") {
        return(BorrowSigma$new(sigma, df, residual_df))
      }
      vcov_list <- donors$vcov()
      if (self$on_misalign == "fail") {
        # Backends without an lm-style sigma fallback (rfit) cannot tolerate a mixed donor pool. Borrow from the
        # largest subset that shares the full (maximal-length, most common) coefficient set: rescued features are
        # completed to the full design, so that is the coefficient set they need, and a few partial-design donors
        # must not poison the element-wise median.
        keys <- vapply(vcov_list, function(v) paste(rownames(v), collapse = "\r"), character(1))
        lens <- vapply(vcov_list, nrow, integer(1))
        tab <- table(keys[lens == max(lens)])
        # the target is one of the donor keys, so this subset is nonempty
        vcov_list <- vcov_list[keys == names(tab)[order(-as.integer(tab), names(tab))][1]]
      } else if (length(unique(lapply(vcov_list, dimnames))) > 1L) {
        warning("Coefficient names of `vcov()` differ across successful fits; using the sigma method instead.")
        return(BorrowSigma$new(sigma, df, residual_df))
      }
      BorrowVcov$new(sigma, df, residual_df, apply(simplify2array(vcov_list), c(1, 2), stats::median))
    }
  )
)

#' The rule of variance borrowing
#' @param method "sigma" or "vcov"
#' @param df_method "observed" or "borrowed"
#' @param on_misalign "fallback" or "fail"
#' @return `VarianceBorrowing`
#' @noRd
.variance_borrowing <- function(
  method = c("sigma", "vcov"),
  df_method = c("observed", "borrowed"),
  on_misalign = c("fallback", "fail")
) {
  VarianceBorrowing$new(match.arg(method), match.arg(df_method), match.arg(on_misalign))
}

#' Variance lent by the donors: their median residual standard deviation and degrees of freedom
#' @noRd
BorrowedVariance <- R6::R6Class(
  "BorrowedVariance",
  public = list(
    #' @field sigma median residual standard deviation of the donors
    sigma = NA_real_,
    #' @field df median residual degrees of freedom of the donors
    df = NA_real_,
    #' @description create the borrowed variance
    #' @param sigma,df see the fields
    #' @param residual_df function of the borrowers' own residual df that gives the df they report
    initialize = function(sigma, df, residual_df) {
      self$sigma <- sigma
      self$df <- df
      private$.residual_df <- residual_df
    },
    #' @description the residual degrees of freedom a borrower reports
    #' @param own the borrowers' own residual degrees of freedom
    residual_df = function(own) {
      private$.residual_df(own)
    },
    #' @description covariance of a borrower's coefficients
    #' @param coefficients names of its coefficients
    #' @param cov_unscaled its unscaled covariance; evaluated only by `BorrowSigma`, so a backend without an lm-style
    #'   unscaled covariance (rfit) can borrow with `BorrowVcov`
    vcov = function(coefficients, cov_unscaled) {
      with(self$cov_scale(coefficients, cov_unscaled), scale * cov)
    },
    #' @description a borrower's covariance as an unscaled part and a scale
    #' @param coefficients names of its coefficients
    #' @param cov_unscaled its unscaled covariance
    #' @return list with `cov` and `scale`
    cov_scale = function(coefficients, cov_unscaled) {
      stop("abstract method")
    }
  ),
  private = list(
    .residual_df = NULL
  )
)

#' The borrower keeps its own unscaled covariance, scaled by the borrowed sigma squared
#' @noRd
BorrowSigma <- R6::R6Class(
  "BorrowSigma",
  inherit = BorrowedVariance,
  public = list(
    #' @description the borrower's unscaled covariance, the borrowed sigma squared as scale
    #' @param coefficients names of its coefficients
    #' @param cov_unscaled its unscaled covariance
    cov_scale = function(coefficients, cov_unscaled) {
      list(cov = cov_unscaled, scale = self$sigma^2)
    }
  )
)

#' The borrower takes the element-wise median covariance of the donors, on its own coefficients
#'
#' A borrower with a coefficient the donors lack has no donor covariance for it and borrows sigma instead.
#' @noRd
BorrowVcov <- R6::R6Class(
  "BorrowVcov",
  inherit = BorrowedVariance,
  public = list(
    #' @field covariance element-wise median covariance of the donors
    covariance = NULL,
    #' @description create the borrowed covariance
    #' @param sigma,df,residual_df see `BorrowedVariance`
    #' @param covariance element-wise median covariance of the donors
    initialize = function(sigma, df, residual_df, covariance) {
      super$initialize(sigma, df, residual_df)
      self$covariance <- covariance
    },
    #' @description the donors' covariance on the borrower's coefficients, scale 1; for a borrower with a coefficient
    #'   the donors lack, its unscaled covariance and the borrowed sigma squared
    #' @param coefficients names of its coefficients
    #' @param cov_unscaled its unscaled covariance; evaluated only when the donors lack a coefficient
    cov_scale = function(coefficients, cov_unscaled) {
      if (!all(coefficients %in% rownames(self$covariance))) {
        return(list(cov = cov_unscaled, scale = self$sigma^2))
      }
      list(cov = self$covariance[coefficients, coefficients, drop = FALSE], scale = 1)
    }
  )
)

#' The donors of an lm or rfit model table: every successful, non-singular fit with more than one residual df
#'
#' Including fits missing a whole group; their sigma estimates the same residual variance.
#' @param model_df one row per feature with `has_model_fit`, `df.residual`, `is_singular` and `sigma`
#' @param vcov function of the donor rows that gives their covariance matrices
#' @return donors for `VarianceBorrowing$borrow()`
#' @noRd
.model_donors <- function(model_df, vcov) {
  good <- which(model_df$has_model_fit & model_df$df.residual > 1 & !model_df$is_singular)
  list(sigma = model_df$sigma[good], df = model_df$df.residual[good], vcov = function() vcov(good))
}

#' The donors of a limma fit: proteins with all coefficients estimated, residual variance and more than one residual df
#'
#' Unlike `.model_donors()`, fits missing a group (NA coefficients in limma) and fits without residual variance lend
#' nothing.
#' @param fit MArrayLM object from \code{\link[limma]{lmFit}}
#' @return donors for `VarianceBorrowing$borrow()` with the "sigma" method
#' @noRd
.limma_donors <- function(fit) {
  good <- which(
    rowSums(is.na(fit$coefficients)) == 0 &
      is.finite(fit$sigma) &
      !.zero_residual_variance(fit$sigma, fit$Amean) &
      is.finite(fit$df.residual) &
      fit$df.residual > 1
  )
  list(sigma = fit$sigma[good], df = fit$df.residual[good], vcov = NULL)
}
