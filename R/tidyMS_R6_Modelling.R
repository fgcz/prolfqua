# Creating models from configuration ----

#' Residual degrees of freedom for rlm objects
#'
#' \code{stats::df.residual} returns \code{NA} for \code{\link[MASS]{rlm}}
#' objects. This S3 method computes weighted residual df instead.
#'
#' @param object an \code{rlm} object
#' @param ... ignored
#' @return numeric scalar
#' @keywords internal
#' @exportS3Method
df.residual.rlm <- function(object, ...) {
  sum(object$w) - object$rank
}

#' Residual scale estimate for rlm objects
#'
#' \code{stats::sigma} returns \code{NA} for \code{\link[MASS]{rlm}} objects.
#' This S3 method computes a weighted residual scale estimate instead.
#'
#' @param object an \code{rlm} object
#' @param ... ignored
#' @return numeric scalar
#' @keywords internal
#' @exportS3Method
sigma.rlm <- function(object, ...) {
  sqrt(sum(object$w * object$resid^2) / (sum(object$w) - object$rank))
}

#' Base class for per-feature model strategies
#'
#' Holds the fields, constructor and default methods shared by \code{StrategyLM},
#' \code{StrategyRLM}, \code{StrategyLmer}, \code{StrategyRfit},
#' \code{StrategyLogistf} and \code{StrategyBinomial}. A subclass implements the private
#' \code{fit(x)} method and overrides only the methods that differ.
#'
#' @return An R6 class generator.
#' @keywords internal
#' @srrstats {RE3.0} Failed fits and warnings raised while fitting or aggregating, including non-convergence of rlm,
#'   lmer, Firth and medpolish, give one `prolfqua_fit_failed` warning per step naming the features and the reason.
#' @srrstats {RE4.1} Strategies expose a formula and fitting specification without fitting a model.
StrategyBase <- R6::R6Class(
  "StrategyBase",
  public = list(
    #' @field packages packages the fitting backend comes from, recorded in the model's settings
    packages = character(0),
    #' @field formula model formula
    formula = NULL,
    #' @field model_name name of model
    model_name = NULL,
    #' @field control convergence controls passed to the fitting backend (empty for non-iterative fits)
    control = NULL,

    #' @description Create a new strategy
    #' @param modelstr model formula string
    #' @param model_name name of model
    #' @param control named list of convergence controls merged over the strategy's defaults; names the
    #'   backend does not accept raise a classed error
    initialize = function(modelstr, model_name = "Model", control = list()) {
      private$check_packages()
      self$formula <- .as_model_formula(modelstr)
      self$model_name <- .assert_string(model_name)
      allowed <- if (length(control) > 0L) private$control_names() else names(private$control_defaults())
      self$control <- .merge_control(control, private$control_defaults(), allowed)
    },

    #' @description Fit the model to one feature's data. A failed fit returns the error message.
    #' @param x data.frame for one feature
    model_fun = function(x) {
      x <- private$prepare(x)
      tryCatch(private$fit(x), error = .error_handler)
    },

    #' @description Fit the model to each feature's data
    #' @param data list with one data.frame per feature
    #' @param tick function called once per feature, e.g. to advance a progress bar
    #' @return a list with one element per feature: the fit (the error message for a failed fit) and the warnings
    #'   it raised, as returned by `.fit_capturing_warnings()`
    fit_features = function(data, tick = function() NULL) {
      lapply(data, function(x) {
        tick()
        .fit_capturing_warnings(self$model_fun, x)
      })
    },

    #' @description Check if model is singular (NA coefficients or df < 2)
    #' @param model fitted model
    isSingular = function(model) {
      df <- self$df_residual(model)
      anyNA(coefficients(model)) || is.na(df) || df < 2
    },

    #' @description Compute contrasts from fitted model
    #' @param ... \code{m} (fitted model), \code{linfct} (contrast weights on its coefficients) and
    #'   \code{confint}, the confidence level (default 0.95)
    contrast_fun = function(...) .compute_estimable_contrast(...),

    #' @description Get residual degrees of freedom
    #' @param model fitted model
    df_residual = function(model) stats::df.residual(model),

    #' @description Get residual standard error
    #' @param model fitted model
    sigma = function(model) stats::sigma(model),

    #' @description Flag residual scales indistinguishable from zero (constant or noiseless response); their
    #'   tests are set to NA
    #' @param sigma residual scales, one per contrast row
    #' @param scale response level of the same rows (average abundance)
    zero_residual_variance = function(sigma, scale) .zero_residual_variance(sigma, scale)
  ),
  private = list(
    # Suggests packages the backend needs, checked once when the strategy is created, not per feature
    check_packages = function() invisible(NULL),
    # convergence controls of the backend and their defaults; non-iterative fits have none
    control_defaults = function() list(),
    control_names = function() names(private$control_defaults()),
    # Input preparation that runs outside the error handler of model_fun().
    prepare = function(x) x,
    fit = function(x) abort_prolfqua("`fit()` is not implemented for this class.")
  )
)

#' Linear mixed-effects model strategy (R6 class)
#'
#' Encapsulates everything needed to fit per-protein linear mixed-effects models
#' via \code{\link[lmerTest]{lmer}} and extract contrasts.
#'
#' @return An R6 class generator.
#' @examplesIf requireNamespace("lme4", quietly = TRUE) && requireNamespace("lmerTest", quietly = TRUE)
#' istar <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE)
#' istar <- prolfqua::LFQData$new(istar$data, istar$config)
#' istar <- istar$with_data(istar$data_long() |> dplyr::group_by(protein_Id) |>
#'   dplyr::mutate(abundanceC = abundance - mean(abundance)) |> dplyr::ungroup())
#' strat <- StrategyLmer$new("abundanceC ~ group_ + (1|peptide_Id)",
#'   model_name = "random_example")
#' mod <- build_model(istar, strat)
#' sum(mod$model_df$has_model_fit)
#' @noRd
StrategyLmer <- R6::R6Class(
  "StrategyLmer",
  inherit = StrategyBase,
  public = list(
    #' @field packages packages the fitting backend comes from, recorded in the model's settings
    packages = c("lme4", "lmerTest"),
    #' @description Check if model is singular
    #' @param model fitted model
    isSingular = function(model) lme4::isSingular(model),

    #' @description Compute contrasts from fitted model
    #' @param ... \code{model} (fitted model), \code{linfct} (contrast weights on its coefficients) and
    #'   \code{ddf}, the denominator degrees of freedom: \code{"Satterthwaite"} (default) or \code{"Kenward-Roger"}
    contrast_fun = function(...) .compute_lmer_contrast(...)
  ),
  private = list(
    check_packages = function() rlang::check_installed(c("lme4", "lmerTest"), reason = "for mixed models."),
    control_names = function() names(formals(lme4::lmerControl)),
    fit = function(x) lmerTest::lmer(self$formula, data = x, control = rlang::exec(lme4::lmerControl, !!!self$control))
  )
)


#' Create linear mixed-effects model strategy
#'
#' Convenience wrapper that creates a \code{StrategyLmer} object.
#' @return a \code{StrategyLmer} object
#' @examplesIf requireNamespace("lme4", quietly = TRUE) && requireNamespace("lmerTest", quietly = TRUE)
#' modelFunction <- strategy_lmer("abundanceC ~ group_ + (1|peptide_Id)",
#'   model_name = "random_example")
#' modelFunction$formula
#' @param control for \code{strategy_lmer()}: arguments of \code{\link[lme4]{lmerControl}}, e.g.
#'   \code{list(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))}; default: lme4's defaults (nloptwrap,
#'   gradient tolerance 0.002), which suit per-protein models of a few dozen observations.
#' @noRd
strategy_lmer <- function(modelstr, model_name = "Model", control = list()) {
  StrategyLmer$new(modelstr, model_name, control = control)
}

#' Linear model strategy (R6 class)
#'
#' Encapsulates everything needed to fit per-protein linear models and extract
#' contrasts: the formula, model fitting function, singularity check, contrast
#' computation, ANOVA, and residual statistics.
#'
#' @return An R6 class generator.
#' @examples
#' strat <- StrategyLM$new("Intensity ~ condition", model_name = "parallel design")
#' strat$formula
#' strat$weights
#' @noRd
StrategyLM <- R6::R6Class(
  "StrategyLM",
  inherit = StrategyBase,
  public = list(
    #' @field weights optional character string naming a column in the data
    #'   containing per-observation weights, passed to \code{\link[stats]{lm}}.
    weights = NULL,

    #' @description Create a new StrategyLM
    #' @param modelstr model formula string
    #' @param model_name name of model
    #' @param weights optional character string naming a column in the data
    #'   containing per-observation weights
    initialize = function(modelstr, model_name = "Model", weights = NULL) {
      super$initialize(modelstr, model_name)
      self$weights <- weights
    },

    #' @description Fit the linear model to each feature's data, with the fits of [stats::lm()]
    #'
    #' Features with the same rows, the same missing responses and the same design values have the same model frame
    #' apart from the response and the weights, and the same design matrix. The first of them is fitted with `lm()`;
    #' the others take its model frame and design matrix and are fitted with [stats::lm.fit()] or
    #' [stats::lm.wfit()], as `lm()` fits them, which gives identical objects without building the frame and the
    #' matrix again. A fit that fails this way is repeated with `lm()`, so that its error message is lm's.
    #' @param data list with one data.frame per feature
    #' @param tick function called once per feature, e.g. to advance a progress bar
    #' @return a list with one element per feature: the fit (the error message for a failed fit) and the warnings
    #'   it raised, as returned by `.fit_capturing_warnings()`
    fit_features = function(data, tick = function() NULL) {
      variables <- c(all.vars(self$formula), self$weights)
      # the frame can be shared only when the response is a column, not an expression, and lm() reads every
      # variable from the data
      shareable <- length(data) > 0L && is.name(self$formula[[2L]]) && all(variables %in% names(data[[1L]]))
      if (!shareable) {
        return(super$fit_features(data, tick))
      }
      response <- as.character(self$formula[[2L]])
      .lm_fit_by_pattern(
        data,
        keys = .lm_pattern_keys(data, variables, all.vars(self$formula[-2L])),
        model_fun = self$model_fun,
        fit_on_template = function(x, template) .lm_fit_on_template(x, template, response, self$weights),
        tick = tick
      )
    }
  ),
  private = list(
    fit = function(x) {
      if (is.null(self$weights)) {
        return(lm(self$formula, data = x))
      }
      eval(bquote(lm(.(self$formula), data = x, weights = .(as.name(self$weights)))))
    }
  )
)

#' Fit each feature: the first of each pattern with `lm()`, the others on its template
#'
#' The first fit of a pattern without error and warnings becomes its template. A fit on a template that fails is
#' repeated with `lm()`, so that its error message is lm's.
#' @param data list with one data.frame per feature
#' @param keys pattern key of each feature, from `.lm_pattern_keys()`
#' @param model_fun the strategy's `model_fun()`, which fits with `lm()`
#' @param fit_on_template function(x, template) fitting a feature on a template
#' @param tick function called once per feature
#' @return list with the fit and the warnings of each feature, as from `.fit_capturing_warnings()`
#' @noRd
.lm_fit_by_pattern <- function(data, keys, model_fun, fit_on_template, tick) {
  on_template <- function(x, template) tryCatch(fit_on_template(x, template), error = function(e) model_fun(x))
  templates <- list()
  fits <- vector("list", length(data))
  for (i in seq_along(data)) {
    tick()
    template <- templates[[keys[i]]]
    if (!is.null(template)) {
      fits[[i]] <- .fit_capturing_warnings(on_template, data[[i]], template)
      next
    }
    fits[[i]] <- .fit_capturing_warnings(model_fun, data[[i]])
    if (!is.character(fits[[i]]$fit) && length(fits[[i]]$warnings) == 0L) {
      templates[[keys[i]]] <- .lm_template(fits[[i]]$fit, data[[i]])
    }
  }
  fits
}

#' One key per feature: features with the same key have the same model frame apart from the response and weights
#'
#' The key holds the feature's layout, its row names and design columns (each distinct layout gets a number; features
#' usually share one), and the rows `lm()` leaves out for missing values.
#' @param data list with one data.frame per feature
#' @param variables the columns `lm()` reads: the formula's variables and the weights column
#' @param design the variables of the right-hand side of the formula
#' @return character vector with one key per feature
#' @noRd
.lm_pattern_keys <- function(data, variables, design) {
  layouts <- list()
  keys <- character(length(data))
  for (i in seq_along(data)) {
    x <- data[[i]]
    layout <- list(attr(x, "row.names"), .subset(x, design))
    layout_id <- Position(function(l) identical(l, layout), layouts, nomatch = 0L)
    if (layout_id == 0L) {
      layouts <- c(layouts, list(layout))
      layout_id <- length(layouts)
    }
    kept <- do.call(stats::complete.cases, unname(.subset(x, variables)))
    keys[i] <- paste0(layout_id, ":", paste(which(!kept), collapse = ","))
  }
  keys
}

#' What a feature's lm fit shares with the features of the same pattern
#'
#' The fit itself (its terms, call, levels and contrasts), its model frame, the design matrix `lm()` built from them
#' and the rows of the feature's data the frame holds.
#' @param fit the feature's fit by `lm()`
#' @param x the feature's data
#' @noRd
.lm_template <- function(fit, x) {
  list(
    fit = fit,
    model = fit$model,
    design = stats::model.matrix(fit$terms, fit$model, NULL),
    rows = match(row.names(fit$model), row.names(x))
  )
}

#' The body of `lm()` after its model frame and design matrix, on those of a template
#'
#' The template's model frame with this feature's response and weights, fitted on the template's design matrix with
#' `lm.fit()` or `lm.wfit()` and completed as `lm()` completes its fit.
#' @param x the feature's data
#' @param template from `.lm_template()`, for a feature with the same pattern
#' @param response the response column
#' @param weights the weights column, or NULL
#' @return an `lm` fit, identical to that of `lm()` on `x`
#' @noRd
.lm_fit_on_template <- function(x, template, response, weights) {
  frame <- template$model
  frame[[1L]] <- x[[response]][template$rows]
  if (!is.null(weights)) {
    frame[["(weights)"]] <- x[[weights]][template$rows]
  }
  y <- stats::model.response(frame, "numeric")
  w <- as.vector(stats::model.weights(frame))
  if (!is.null(w) && !is.numeric(w)) {
    stop("'weights' must be a numeric vector")
  }
  z <- if (is.null(w)) {
    stats::lm.fit(template$design, y, offset = NULL, singular.ok = TRUE)
  } else {
    stats::lm.wfit(template$design, y, w, offset = NULL, singular.ok = TRUE)
  }
  fit <- template$fit
  class(z) <- class(fit)
  z$na.action <- fit$na.action
  z$contrasts <- fit$contrasts
  z$xlevels <- fit$xlevels
  z$call <- fit$call
  z$terms <- fit$terms
  z$model <- frame
  z
}

#' Create linear model strategy
#'
#' Convenience wrapper that creates a \code{StrategyLM} object.
#' @param modelstr model formula
#' @param model_name name of model
#' @param weights optional character string naming a column in the data
#'   containing per-observation weights, passed to \code{\link[stats]{lm}}.
#'   Default \code{NULL} (unweighted).
#' @return a \code{StrategyLM} object
#' @examples
#' tmp <- strategy_lm("Intensity ~ condition", model_name = "parallel design")
#' tmp$formula
#' tmp$weights
#' @noRd
strategy_lm <- function(modelstr, model_name = "Model", weights = NULL) {
  StrategyLM$new(modelstr, model_name, weights)
}


#' Robust linear model strategy (R6 class)
#'
#' Encapsulates everything needed to fit per-protein robust linear models
#' via \code{\link[MASS]{rlm}} and extract contrasts.
#'
#' @return An R6 class generator.
#' @examples
#' strat <- StrategyRLM$new("Intensity ~ condition", model_name = "parallel design")
#' strat$formula
#' @noRd
StrategyRLM <- R6::R6Class(
  "StrategyRLM",
  inherit = StrategyBase,
  public = list(
    #' @field packages packages the fitting backend comes from, recorded in the model's settings
    packages = "MASS",
    #' @description Get the robust residual scale of the fit, the model's sigma
    #'
    #' Returns \code{model$s}, the robust (MAD-based) residual scale of \code{MASS::rlm}, reported as the model's
    #' \code{sigma}. Two other scales enter rlm results: \code{vcov()} uses \code{summary()$stddev}, and the
    #' contrast tables carry \code{stats::sigma()} of the fit, by which \code{ContrastsModerated} rescales the
    #' standard errors. Each protein keeps its ratio of the \code{vcov()} scale to that sigma; under the null this
    #' matches a moderation on one scale within about one percentage point of the rejection rate.
    #' @param model fitted model
    sigma = function(model) model$s
  ),
  private = list(
    control_defaults = function() list(maxit = 20, acc = 1e-4),
    fit = function(x) {
      ls <- stats::lm(self$formula, data = x)
      response <- stats::model.response(stats::model.frame(ls))
      if (!.zero_residual_variance(stats::sigma(ls), mean(response))) {
        return(MASS::rlm(self$formula, data = x, method = "M", maxit = self$control$maxit, acc = self$control$acc))
      }
      # A constant or noiseless response has no robust scale: rlm's IRLS divides residuals of floating-point
      # noise by a scale that can underflow to zero, and on some platforms all weights and coefficients turn
      # NA. Fit rlm to an all-zero response (exact zero scale) and carry over the least-squares estimates.
      zero <- x
      zero[[deparse(self$formula[[2]])]] <- 0
      fit <- MASS::rlm(self$formula, data = zero, method = "M", maxit = self$control$maxit, acc = self$control$acc)
      fit$coefficients <- stats::coef(ls)
      fit$fitted.values <- stats::fitted(ls)
      fit$residuals <- stats::residuals(ls)
      fit$model <- ls$model
      fit
    }
  )
)


#' Create robust linear model strategy
#'
#' Convenience wrapper that creates a \code{StrategyRLM} object.
#' @return a \code{StrategyRLM} object
#' @examples
#' tmp <- strategy_rlm("Intensity ~ condition", model_name = "parallel design")
#' tmp$formula
#' strategy_rlm("Intensity ~ condition", control = list(maxit = 50))$control
#' @param control for \code{strategy_rlm()}: \code{maxit} (default 20) and \code{acc} (default 1e-4), the
#'   iteration limit and the relative change of the IRLS residuals that stops \code{\link[MASS]{rlm}}; the
#'   criterion is relative, so it does not depend on the intensity scale, and 1e-4 is far below the precision of
#'   log2 intensities.
#' @noRd
strategy_rlm <- function(modelstr, model_name = "Model", control = list()) {
  StrategyRLM$new(modelstr, model_name, control = control)
}
