#' Build protein models from data
#'
#' Fits one model per feature (by default per protein) and returns the fits with their status. Failed fits are kept
#' as rows without a model. Use it for coefficients and ANOVA tables; for contrasts use
#' [build_contrast_analysis()].
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param modelstr right-hand side of the model formula, e.g. `"~ group_"`; the response of `lfqdata` is prepended
#' @param method model fitted per feature: `"lm"` (linear model), `"lmer"` (linear mixed model, `lme4::lmer`),
#'   `"rlm"` (robust linear model, `MASS::rlm`) or `"rfit"` (rank-based regression, `Rfit::rfit`)
#' @param ... arguments of the method:
#'   \describe{
#'     \item{all}{`model_name`, name of the model in the results}
#'     \item{`"lm"`}{`weights`, a column of `lfqdata` with observation weights (default none)}
#'     \item{`"lmer"`}{`control`, arguments of [lme4::lmerControl()], e.g. `list(optimizer = "bobyqa")`}
#'     \item{`"rlm"`}{`control`, `maxit` (default 20) and `acc` (default 1e-4, relative change of the IRLS
#'       residuals)}
#'     \item{`"rfit"`}{`control`, `maxit` (default 200) and `reltol` (default `.Machine$double.eps^(3/4)`) of the
#'       minimisation of Jaeckel's dispersion}
#'   }
#' @return a model object with the methods of [ModelInterface] (`$get_coefficients()`) and the table of
#'   fits `$model_df`; compare models with [nested_model_test()]
#' @family modelling
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' mod <- build_model(lfqdata, "~ group_")
#' head(mod$get_coefficients())
#' head(nested_model_test(mod))
#' mod_rlm <- build_model(lfqdata, "~ group_", method = "rlm", model_name = "robust")
#' stopifnot(identical(mod_rlm$model_name, "robust"))
#'
#' @srrstats {G2.14b} Fits omit missing responses; the model's provenance counts them per feature and build_model()
#'   reports them in one message; get_missing() and the analysis provenance list unestimable contrasts.
build_model <- function(lfqdata, modelstr, method = "lm", ...) {
  if (!inherits(lfqdata, "LFQData")) {
    abort_bad_argument("lfqdata", "be an LFQData object")
  }
  method <- .arg_match_prolfqua(method, c("lm", "lmer", "rlm", "rfit"), "method")
  .as_model_rhs(modelstr, lfqdata)
  .assert_log_scale(lfqdata)
  constructor <- switch(method, lm = strategy_lm, lmer = strategy_lmer, rlm = strategy_rlm, rfit = strategy_rfit)
  .build_model_strategy(lfqdata, constructor(paste(lfqdata$response(), modelstr), ...))
}

#' Fit a model strategy once per feature
#'
#' The engine behind [build_model()] and the facades: fits `model_strategy` per feature and records the fits.
#' @param data data frame or [LFQData]
#' @param model_strategy strategy object, e.g. from `strategy_lm()`
#' @param feature_id grouping columns, default the feature of an LFQData, else `"protein_Id"`
#' @param model_name model name
#' @param inputs records the model is computed from, by default the record of `data`
#' @return a `Model`
#' @noRd
.build_model_strategy <- function(
  data,
  model_strategy,
  feature_id = if (inherits(data, "LFQData")) {
    data$feature_id()
  } else {
    "protein_Id"
  },
  model_name = model_strategy$model_name,
  inputs = if (inherits(data, "LFQData")) list(data$get_record()) else list()
) {
  model <- .build_model_core(data, model_strategy, feature_id, model_name)
  .add_model_step(model, model_strategy, inputs)
  .record_model_fits(model$get_record(), model$model_df, model$feature_id, model_strategy)
  model$get_record()$report()
  model
}

#' Start a model's record: a build_model step continuing the records of its inputs
#' @param model model object
#' @param strategy its strategy (formula, model name, controls, weights, backend packages)
#' @param inputs records the model was computed from, usually the input LFQData's
#' @param settings further arguments of the step, e.g. the LOD and its spread of the imputing builders
#' @noRd
.add_model_step <- function(model, strategy, inputs, settings = list()) {
  model$get_record()$add_step(
    "build_model",
    c(
      list(
        model_name = model$model_name,
        formula = paste(deparse(strategy$formula), collapse = " "),
        strategy = class(strategy)[1],
        control = strategy$control,
        weights = strategy$weights
      ),
      settings
    ),
    inputs = inputs,
    packages = strategy$packages
  )
}

#' build_model() without recording and reporting, for builders that change the fits afterwards
#' @inheritParams build_model
#' @noRd
.build_model_core <- function(data, model_strategy, feature_id, model_name) {
  if (inherits(data, "LFQData")) {
    .assert_model_input(data)
  }
  nested_data <- if (inherits(data, "LFQData")) data$data_long() else data
  if (!is.null(model_strategy$weights)) {
    missing <- setdiff(model_strategy$weights, names(nested_data))
    if (length(missing) > 0) {
      abort_missing_columns(missing)
    }
  }
  modelling_result <- .model_analyse(nested_data, model_strategy, model_name = model_name, feature_id = feature_id)
  Model$new(
    model_df = modelling_result$model_df,
    model_strategy = model_strategy,
    model_name = modelling_result$model_name,
    feature_id = feature_id
  )
}


#' Build protein models with LOD imputation for failed fits
#'
#' Fits per-protein models, then re-fits failed/singular proteins after
#' imputing missing values with the limit of detection (LOD); observed values are not changed.
#' Covariance is borrowed from successful fits so that variance is not
#' underestimated by the constant imputation.
#'
#' @param lfqdata LFQData object (aggregated to protein level)
#' @param model_strategy model strategy object (e.g. from strategy_lm)
#' @param model_name model name (default appends "Imputed")
#' @param lod numeric limit of detection; if NULL, auto-computed from data
#' @param borrow_method "sigma" borrows scalar sigma and uses per-protein
#'   (X'X)^-1; "vcov" borrows element-wise median of full vcov matrices
#' @param df_method "observed" uses max(n_observed - p, 1);
#'   "borrowed" uses median df from successful fits
#' @param on_misalign for "vcov", when the donors' coefficients differ (`VarianceBorrowing`): "fallback" (default)
#'   warns and borrows sigma, the lm behaviour; "fail" borrows from the donors sharing the maximal coefficient set
#'   (used by the rfit backend, which has no sigma-method fallback)
#' @param lod_weight "rescue" refits only the features without an observed-data fit, every missing response at the
#'   LOD; "rescue_empty" as "rescue", but enters only the missing responses of levels without observations and leaves
#'   the others out. The other modes of `lm_impute` exist on its matrix fit only (`.build_model_matrix_lm_impute()`)
#' @return a object of class \code{Model}; its \code{model_df} has the columns \code{imputed} (no observed-data fit,
#'   refit at the LOD) and \code{lod_weight_sum} (the number of the feature's LOD rows)
#' @seealso \code{\link{build_model}}, \code{impute_refit_singular}
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' strat <- strategy_lm(paste(lfqdata$response(), "~ group_"))
#' mod <- build_model_impute(lfqdata, strat)
#'
#' @srrstats {G2.14} The `method` argument selects how missing responses are handled (dropped per fit, LOD
#'   imputation, model-based imputation, detection models), stated in ?prolfqua; dropped responses are reported.
#' @srrstats {G2.14c} The imputation builder refits missing groups at the LOD and borrows variance from successful
#'   fits.
#' @srrstats {G5.8a} Empty LOD/contrast/plot cases are tested; zero-row inputs to fitting and aggregation raise a
#'   classed error (test-missing-nonfinite.R).
#' @noRd
build_model_impute <- function(
  lfqdata,
  model_strategy,
  model_name = paste0(model_strategy$model_name, "Imputed"),
  lod = NULL,
  borrow_method = c("sigma", "vcov"),
  df_method = c("observed", "borrowed"),
  on_misalign = c("fallback", "fail"),
  lod_weight = c("rescue", "rescue_empty")
) {
  if (!inherits(lfqdata, "LFQData")) {
    abort_bad_argument("lfqdata", "be an LFQData object")
  }
  # LOD rows complete one row per sample and feature, and the borrowed covariance needs a QR-based fit
  .assert_aggregated_facade_input(lfqdata, "build_model_impute()")
  if (!inherits(model_strategy, c("StrategyLM", "StrategyRfit"))) {
    abort_bad_argument(
      "model_strategy",
      "come from `strategy_lm()` or `strategy_rfit()`",
      not = class(model_strategy)[1]
    )
  }
  lod_weight <- match.arg(lod_weight)
  lfqdata <- .unweighted_as_missing(lfqdata, model_strategy$weights)
  lod <- .limit_of_detection(lfqdata, lod)
  borrowing <- .variance_borrowing(borrow_method, df_method, on_misalign)
  model <- .build_model_core(lfqdata, model_strategy, lfqdata$feature_id(), model_name)
  observed_df <- model$model_df
  model$model_df <- impute_refit_singular(
    model$model_df,
    model_strategy,
    lod = lod,
    response = lfqdata$response(),
    sample_template = .sample_template(lfqdata),
    borrowing = borrowing,
    lod_cells = if (lod_weight == "rescue_empty") "empty_levels" else "all"
  )
  model$model_df <- .borrow_zero_variance(model$model_df, observed_df, model_strategy, borrowing)
  .add_model_step(
    model,
    model_strategy,
    list(lfqdata$get_record()),
    settings = list(lod = lod$lod, lod_spread = lod$tau)
  )
  .record_model_fits(model$get_record(), model$model_df, model$feature_id, model_strategy)
  weighted <- model$model_df$lod_weight_sum > 0 & !model$model_df$imputed
  model$get_record()$record(
    "features imputed",
    .key_ids(model$model_df, model$feature_id)[weighted],
    paste0("missing responses entered ", .detection_model(lod_weight)$description)
  )
  model$get_record()$report()
  model
}

#' Weight of a typical observation of a feature: the harmonic mean of its observed weights
#'
#' An observation of weight w has variance sigma^2 / w, so a typical observation has the mean variance
#' sigma^2 * mean(1 / w). Without a weight column every observation has weight 1.
#' @param dat the feature's data, one row per observation
#' @param response name of the response column
#' @param weights name of the observation weight column, or NULL
#' @noRd
.typical_weight <- function(dat, response, weights) {
  if (is.null(weights)) {
    return(1)
  }
  1 / mean(1 / dat[[weights]][!is.na(dat[[response]])])
}

#' One row per sample holding the annotation columns (file, sample, factors), which do not vary per
#'
#' feature. Feature-specific value columns such as nr_children are not included.
#' @param lfqdata [LFQData] object with the data and its configuration
#' @noRd
.sample_template <- function(lfqdata) {
  data <- lfqdata$data_long()
  data |>
    dplyr::select(dplyr::all_of(intersect(lfqdata$get_config()$annotation_vars(), colnames(data)))) |>
    dplyr::distinct()
}


#' Fill missing responses with predictions from per-feature linear models
#'
#' Completes the data to every feature x every sample and fills each missing
#' response cell with \code{predict()} of that feature's fitted \code{lm}, on the
#' response scale. Observed values are left unchanged. The imputed values carry
#' no noise.
#'
#' Each feature gets one route, checked in this order:
#' \describe{
#'   \item{complete}{no missing cell.}
#'   \item{lod_refit}{the feature was refitted at the LOD by
#'     the \code{lm_impute} facade (\code{model_df$imputed}); that fit's
#'     predictions fill the missing cells.}
#'   \item{fitted}{the observed-data fit has no NA coefficient and knows every
#'     factor level of the missing cells; its predictions fill them.}
#'   \item{none}{no usable fit; the missing cells stay NA.}
#' }
#'
#' @param model a \code{Model} with \code{lm} fits, as returned by
#'   \code{\link{build_model}}, or the \code{model} of a
#'   \code{\link{build_contrast_analysis}(method = "lm_impute")} result
#' @param lfqdata the \code{\link{LFQData}} the model was fitted on (same
#'   response and feature_id)
#' @return a new \code{\link{LFQData}} holding every feature x sample row with missing responses filled, and two
#'   added columns: \code{imputed}, TRUE for a filled cell, and \code{imputation_route}, the route of the row's
#'   feature. Its \code{\link{provenance}} lists the features imputed per route.
#' @family modelling
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' mod <- build_model(lfqdata, "~ group_")
#' filled <- impute_from_model(mod, lfqdata)
#' table(filled$data_long()$imputation_route)
#' n_missing <- function(x) sum(is.na(x$data_long()$abundance))
#' stopifnot(n_missing(filled) <= n_missing(lfqdata))
#' provenance(filled)
impute_from_model <- function(model, lfqdata) {
  feature_id <- model$feature_id
  if (!identical(feature_id, lfqdata$feature_id())) {
    abort_prolfqua(
      "Model feature_id (",
      toString(feature_id),
      ") differs from lfqdata feature_id (",
      toString(lfqdata$feature_id()),
      ")."
    )
  }
  fit_table <- .imputation_fits(model)
  response <- lfqdata$response()
  model_response <- deparse(model$model_strategy$formula[[2]])
  if (!identical(model_response, response)) {
    abort_prolfqua("Model response '", model_response, "' differs from lfqdata response '", response, "'.")
  }

  data <- lfqdata$data_long()
  sample_template <- .sample_template(lfqdata)
  row_keys <- intersect(feature_id, colnames(data))
  completed <- data |>
    dplyr::select(dplyr::all_of(row_keys)) |>
    dplyr::distinct() |>
    tidyr::crossing(sample_template) |>
    dplyr::left_join(data, by = c(row_keys, colnames(sample_template)), relationship = "one-to-many")

  per_feature <- completed |>
    dplyr::group_by(dplyr::across(dplyr::all_of(feature_id))) |>
    tidyr::nest() |>
    dplyr::ungroup() |>
    dplyr::left_join(fit_table, by = feature_id, relationship = "one-to-one")
  if (anyNA(per_feature$has_model_fit)) {
    abort_prolfqua(
      "Model '",
      model$model_name,
      "' has no row for ",
      sum(is.na(per_feature$has_model_fit)),
      " feature(s) of lfqdata."
    )
  }

  filled <- purrr::pmap(
    list(per_feature$data, per_feature$linear_model, per_feature$has_model_fit, per_feature$imputed),
    .fill_missing_response,
    response = response
  )

  routes <- vapply(filled, `[[`, character(1), "route")
  imputed_data <- per_feature |>
    dplyr::select(dplyr::all_of(feature_id)) |>
    dplyr::mutate(data = lapply(filled, `[[`, "data"), imputation_route = routes) |>
    tidyr::unnest("data") |>
    dplyr::select(dplyr::all_of(c(colnames(data), "imputed", "imputation_route")))

  result <- LFQData$new(imputed_data, lfqdata$get_config(), prefix = lfqdata$prefix, record = lfqdata$get_record())
  record <- result$get_record()
  record$add_step("impute_from_model", list(model_name = model$model_name), inputs = list(model$get_record()))
  reasons <- c(
    lod_refit = "missing responses predicted by the fit at the limit of detection",
    fitted = "missing responses predicted by the observed-data fit"
  )
  feature_ids <- .key_ids(per_feature, feature_id)
  for (route in names(reasons)) {
    record$record("features imputed", feature_ids[routes == route], reasons[[route]], response = response)
  }
  record$report()
  result
}

#' The fit of each feature for `impute_from_model()`: feature keys, `linear_model`, `has_model_fit` and `imputed`
#' @param model a model with lm fits
#' @noRd
.imputation_fits <- function(model) UseMethod(".imputation_fits")

#' @export
.imputation_fits.Model <- function(model) {
  model_df <- dplyr::ungroup(model$model_df)
  fits <- model_df$linear_model[model_df$has_model_fit]
  is_lm <- vapply(fits, inherits, logical(1), what = "lm")
  if (!all(is_lm)) {
    abort_prolfqua(
      "`impute_from_model()` needs lm fits, but model `",
      model$model_name,
      "` has fits of class `",
      class(fits[[which(!is_lm)[1]]])[1],
      "`."
    )
  }
  model_df |>
    dplyr::select(dplyr::all_of(c(model$feature_id, "linear_model", "has_model_fit"))) |>
    dplyr::mutate(imputed = if ("imputed" %in% colnames(model_df)) model_df$imputed else FALSE)
}

#' @export
.imputation_fits.ModelMatrixLM <- function(model) {
  fits <- model$model_df
  linear_model <- lapply(seq_len(nrow(fits)), function(i) {
    if (!fits$has_model_fit[i]) {
      return(model$fit$error[i])
    }
    at <- model$fit$row(i)
    structure(
      list(coefficients = at$design$coefficients[at$row, ], xlevels = at$design$xlevels, terms = at$design$terms),
      class = "matrix_lm_feature"
    )
  })
  tibble::tibble(
    fits[model$feature_id],
    linear_model = linear_model,
    has_model_fit = fits$has_model_fit,
    imputed = model$imputed_features()
  )
}

#' Prediction of a feature's fit for the rows of `newdata`
#' @noRd
.feature_predict <- function(fit, newdata) UseMethod(".feature_predict")

#' @export
.feature_predict.default <- function(fit, newdata) stats::predict(fit, newdata = newdata)

#' @export
.feature_predict.matrix_lm_feature <- function(fit, newdata) {
  frame <- stats::model.frame(fit$terms, newdata, na.action = stats::na.pass, xlev = fit$xlevels)
  x <- stats::model.matrix(fit$terms, frame)
  coefficients <- fit$coefficients[colnames(x)]
  coefficients[is.na(coefficients)] <- 0
  drop(x %*% coefficients)
}

#' Fill missing responses from an available fitted model
#' @param rows all sample rows for one feature
#' @param fit fitted model
#' @param has_model_fit whether the feature has a usable fitted model
#' @param imputed whether the fit was refitted after LOD imputation
#' @param response name of the numeric response column
#' @noRd
.fill_missing_response <- function(rows, fit, has_model_fit, imputed, response) {
  missing <- is.na(rows[[response]])
  route <- if (!any(missing)) {
    "complete"
  } else if (isTRUE(imputed)) {
    "lod_refit"
  } else if (has_model_fit && !anyNA(stats::coefficients(fit)) && .fit_knows_levels(fit, rows[missing, ])) {
    "fitted"
  } else {
    "none"
  }
  if (route %in% c("fitted", "lod_refit")) {
    rows[[response]][missing] <- .feature_predict(fit, rows[missing, ])
  }
  rows$imputed <- missing & !is.na(rows[[response]])
  list(
    data = rows,
    n_observed = sum(!missing),
    n_imputed = sum(missing & !is.na(rows[[response]])),
    route = route
  )
}

#' predict.lm() fails on a factor level the fit never saw, e.g. a pair whose
#'
#' samples are all missing; such a feature has no usable fit.
#' @param fit fitted model
#' @param newdata sample rows to predict
#' @noRd
.fit_knows_levels <- function(fit, newdata) {
  all(vapply(
    names(fit$xlevels),
    function(v) all(newdata[[v]] %in% fit$xlevels[[v]]),
    logical(1)
  ))
}


# imputed_model S3 class ----

#' Create an imputed model wrapper
#'
#' Wraps a refitted model (\code{lm}, \code{rfit}, ...) with borrowed
#' covariance information. S3 generics vcov(), sigma(), and df.residual()
#' dispatch to the borrowed values instead of the original model's, while
#' coef()/terms() still fall through to the wrapped fit. The wrapper is
#' backend-neutral: the class is prepended to whatever the refit already
#' carries (e.g. \code{c("imputed_model", "lm")} or
#' \code{c("imputed_model", "rfit_prolfqua", "rfit")}).
#'
#' @param model model object fitted on imputed data
#' @param borrowed_vcov matrix, borrowed variance-covariance matrix
#' @param borrowed_sigma numeric, borrowed residual standard error / scale
#' @param borrowed_df numeric, borrowed residual degrees of freedom
#' @param n_observed integer, number of non-imputed observations
#' @param imputed_rows logical vector identifying rows filled at the LOD
#' @param lod_vcov the part of `borrowed_vcov` from the unknown level of the LOD rows, `.lod_spread_vcov()`; kept
#'   apart so that variance moderation leaves it unscaled
#' @param observed_fit the feature's fit to its observed values, or NULL; the contrasts it estimates are taken from it
#'   (`.with_observed_fit_contrasts()`)
#' @return imputed_model object
#' @examples
#' # Fit a normal lm, then wrap it with borrowed covariance
#' dat <- data.frame(group_ = rep(c("A", "B"), each = 4),
#'                   y = c(20.1, 20.5, 19.8, 20.3, 22.1, 22.4, 21.9, 22.2))
#' fit <- lm(y ~ group_, data = dat)
#'
#' # Wrap with borrowed variance (in practice these come from donor pool)
#' wrapped <- prolfqua:::new_imputed_model(fit,
#'   borrowed_vcov = vcov(fit),
#'   borrowed_sigma = 0.8,
#'   borrowed_df = 6,
#'   n_observed = 5)
#'
#' # S3 dispatch returns borrowed values
#' stopifnot(inherits(wrapped, "imputed_model"))
#' stopifnot(sigma(wrapped) == 0.8)
#' stopifnot(df.residual(wrapped) == 6)
#' # coefficients() still dispatches to underlying lm
#' stopifnot(identical(coefficients(wrapped), coefficients(fit)))
#' @noRd
new_imputed_model <- function(
  model,
  borrowed_vcov,
  borrowed_sigma,
  borrowed_df,
  n_observed,
  imputed_rows = NULL,
  lod_vcov = NULL,
  observed_fit = NULL
) {
  attr(model, "borrowed_vcov") <- borrowed_vcov
  attr(model, "lod_vcov") <- lod_vcov
  attr(model, "borrowed_sigma") <- borrowed_sigma
  attr(model, "borrowed_df") <- borrowed_df
  attr(model, "n_observed") <- n_observed
  attr(model, "imputed_rows") <- imputed_rows
  attr(model, "observed_fit") <- observed_fit
  class(model) <- c("imputed_model", class(model))
  model
}

#' @export
vcov.imputed_model <- function(object, ...) {
  attr(object, "borrowed_vcov")
}

#' @export
sigma.imputed_model <- function(object, ...) {
  attr(object, "borrowed_sigma")
}

#' @export
df.residual.imputed_model <- function(object, ...) {
  attr(object, "borrowed_df")
}


# Covariance borrowing helpers ----

#' Impute and refit singular/failed models
#'
#' For proteins where the initial lm fit failed or produced NA coefficients,
#' impute missing values with LOD, refit, and attach borrowed covariance. The refit keeps the protein's fit to its
#' observed values, from which the contrasts that fit estimates are taken.
#'
#' @param model_df tibble from model_analyse
#' @param model_strategy strategy list from strategy_lm etc.
#' @param lod `LimitOfDetection`
#' @param response character, response column name in nested data
#' @param sample_template data.frame with all sample/group combinations
#'   (columns matching the nested data minus the response). Used to complete
#'   proteins that are entirely missing in one or more groups.
#' @param borrowing `VarianceBorrowing`; with on_misalign "fail", full covariance is borrowed from donors sharing the
#'   maximal coefficient set, without falling back to sigma borrowing
#' @param lod_cells "all" enters every missing response of a refit feature at the LOD; "empty_levels" only those
#'   whose level of a model term (for an interaction term, their level combination) has no observation, and leaves
#'   the other missing responses out
#' @return modified model_df with imputed models replacing failed/singular ones, and the columns `imputed` (rows
#'   entered at the LOD), `lod_weight_sum` (number of LOD rows of a refit feature, 0 for the others) and
#'   `sigma_borrowed`
#' @noRd
impute_refit_singular <- function(
  model_df,
  model_strategy,
  lod,
  response,
  sample_template,
  borrowing,
  lod_cells
) {
  needs_impute <- .needs_lod_refit(model_df)
  # The contrast layer (Contrasts$get_contrasts) reads `imputed` to tag refit rows with estimate_type "lod_imputed"
  model_df$imputed <- FALSE
  model_df$lod_weight_sum <- 0
  model_df$sigma_borrowed <- FALSE
  if (!any(needs_impute)) {
    return(model_df)
  }

  borrowed <- borrowing$borrow(.model_donors(model_df, function(good) lapply(model_df$linear_model[good], stats::vcov)))
  weights <- model_strategy$weights
  # the data of each refit, with its missing responses entered at the LOD; the refits are then fitted together
  enter_one <- function(dat) {
    n_observed <- sum(!is.na(dat[[response]]))
    # Complete data with all samples so missing groups get rows
    dat <- dplyr::left_join(sample_template, dat, by = colnames(sample_template), relationship = "one-to-many")
    missing <- is.na(dat[[response]])
    imputed_rows <- missing
    if (lod_cells == "empty_levels") {
      imputed_rows <- missing & .in_empty_level(dat, !missing, model_strategy$formula)
      dat <- dat[!missing | imputed_rows, , drop = FALSE]
      imputed_rows <- imputed_rows[!missing | imputed_rows]
    }
    # A row entered at the LOD counts as a typical observation of the protein, whatever the scale of the weights
    typical <- .typical_weight(dat, response, weights)
    if (!is.null(weights)) {
      dat[[weights]][imputed_rows] <- typical
    }
    # Missing responses enter at the LOD; observed responses stay as they are, also below the LOD
    dat[[response]][imputed_rows] <- lod$lod
    list(data = dat, n_observed = n_observed, imputed_rows = imputed_rows, typical = typical)
  }
  refit_one <- function(entered, refit, observed_fit) {
    dat <- entered$data
    n_observed <- entered$n_observed
    imputed_rows <- entered$imputed_rows
    typical <- entered$typical
    # A refit that fails (e.g. Rfit on a response that is constant at the LOD) leaves the protein unrescued: it keeps
    # its first failure, and get_missing() reports it. Rfit's intercept-only fallback reports zero effects, not
    # estimates: the refit failed
    if (is.character(refit$fit) || isTRUE(refit$fit$intercept_only_fallback)) {
      return(NULL)
    }
    coefficients <- names(stats::coefficients(refit$fit))
    df <- borrowed$residual_df(n_observed - length(coefficients))
    vcov <- borrowed$vcov(coefficients, .cov_unscaled(refit$fit))
    feature_tau <- lod$feature_tau(.fit_observed_sd(refit$fit, !imputed_rows, typical, borrowed$sigma / sqrt(typical)))
    lod_vcov <- .lod_spread_vcov(refit$fit, imputed_rows, feature_tau, vcov)
    list(
      model = new_imputed_model(
        refit$fit,
        vcov + lod_vcov,
        borrowed$sigma,
        df,
        n_observed = n_observed,
        imputed_rows = imputed_rows,
        lod_vcov = lod_vcov,
        observed_fit = observed_fit
      ),
      fit = refit$fit,
      data = dat,
      sigma = borrowed$sigma,
      df = df,
      imputed = any(imputed_rows),
      sigma_borrowed = TRUE,
      lod_weight_sum = sum(imputed_rows),
      warnings = refit$warnings
    )
  }
  observed_fits <- ifelse(model_df$has_model_fit, model_df$linear_model, list(NULL))
  entered <- lapply(model_df$data[needs_impute], enter_one)
  fitted <- model_strategy$fit_features(lapply(entered, `[[`, "data"))
  refits <- Map(refit_one, entered, fitted, observed_fits[needs_impute])
  stored <- !vapply(refits, is.null, logical(1))
  .store_refits(model_df, which(needs_impute)[stored], refits[stored])
}

#' Observed-data fits without residual variance borrow it
#'
#' A constant or noiseless response leaves a fit without residual variance, whose tests the contrasts would set to NA;
#' e.g. median polish gives a protein the same value in every sample whose peptides no other sample shares. Such a fit
#' borrows the variance as a refit with fewer than 2 residual degrees of freedom, from the observed-data fits. This
#' applies to the fits the refits keep and to the observed-data fit of a rescued feature, from which its contrasts that
#' this fit tests come
#' (`.with_observed_fit_contrasts()`). The contrasts carry `sigma_borrowed`, so the moderation gives them the prior
#' variance and leaves them out of the prior.
#' @inheritParams impute_refit_singular
#' @param observed_df model_df before the refits, the donors of the borrowed variance
#' @noRd
.borrow_zero_variance <- function(model_df, observed_df, model_strategy, borrowing) {
  without_variance <- function(fit) {
    !is.null(fit) &&
      !anyNA(stats::coefficients(fit)) &&
      model_strategy$zero_residual_variance(model_strategy$sigma(fit), mean(stats::fitted(fit)))
  }
  is_refit <- vapply(model_df$linear_model, inherits, logical(1), "imputed_model")
  kept <- model_df$has_model_fit & !(model_df$is_singular %in% TRUE) & !is_refit
  zero_kept <- which(kept)[vapply(model_df$linear_model[kept], without_variance, logical(1))]
  observed_fits <- lapply(model_df$linear_model[is_refit], attr, "observed_fit")
  zero_observed <- which(is_refit)[vapply(observed_fits, without_variance, logical(1))]
  if (length(zero_kept) + length(zero_observed) == 0L) {
    return(model_df)
  }
  borrowed <- borrowing$borrow(
    .model_donors(observed_df, function(good) lapply(observed_df$linear_model[good], stats::vcov))
  )
  borrow <- function(fit) {
    vcov <- borrowed$vcov(names(stats::coefficients(fit)), .cov_unscaled(fit))
    df <- borrowed$residual_df(model_strategy$df_residual(fit))
    new_imputed_model(fit, vcov, borrowed$sigma, df, n_observed = length(stats::fitted(fit)))
  }
  for (i in zero_kept) {
    model_df$linear_model[[i]] <- borrow(model_df$linear_model[[i]])
    model_df$sigma[i] <- borrowed$sigma
    model_df$df.residual[i] <- stats::df.residual(model_df$linear_model[[i]])
    model_df$sigma_borrowed[i] <- TRUE
  }
  for (i in zero_observed) {
    attr(model_df$linear_model[[i]], "observed_fit") <- borrow(attr(model_df$linear_model[[i]], "observed_fit"))
  }
  model_df
}

#' Features the LOD refits rescue: no fit, a singular fit, or fewer coefficients than the largest fit
#' @param model_df table with one fitted model and diagnostics per feature
#' @noRd
.needs_lod_refit <- function(model_df) {
  max_coef <- max(model_df$nr_coef, na.rm = TRUE)
  (!model_df$has_model_fit) |
    (!is.na(model_df$is_singular) & model_df$is_singular) |
    (!is.na(model_df$nr_coef) & model_df$nr_coef < max_coef)
}

#' Rows whose level of a model term has no observed response; for an interaction term, its level combination
#' @param dat one feature's data, completed to all samples
#' @param observed rows with an observed response
#' @param formula model formula
#' @noRd
.in_empty_level <- function(dat, observed, formula) {
  term_factors <- attr(stats::terms(formula), "factors")
  empty <- rep(FALSE, nrow(dat))
  for (term in colnames(term_factors)) {
    level <- interaction(dat[rownames(term_factors)[term_factors[, term] > 0]], drop = TRUE)
    empty <- empty | !level %in% level[observed]
  }
  empty
}

#' Write LOD refits into the rows `idx` of model_df
#' @param model_df table with one fitted model and diagnostics per feature
#' @param idx rows of model_df the refits replace
#' @param refits one list per refit: `model` (from `new_imputed_model()`), `fit` (the refit it wraps), `data`,
#'   `sigma`, `df`, `imputed`, `sigma_borrowed`, `lod_weight_sum` and `warnings`
#' @noRd
.store_refits <- function(model_df, idx, refits) {
  field <- function(name, type) vapply(refits, `[[`, type, name)
  coefficients <- lapply(refits, function(r) stats::coefficients(r$fit))
  convergence <- lapply(refits, function(r) .fit_convergence(r$fit))
  model_df$linear_model[idx] <- lapply(refits, `[[`, "model")
  model_df$data[idx] <- lapply(refits, `[[`, "data")
  model_df$has_model_fit[idx] <- TRUE
  model_df$is_singular[idx] <- FALSE
  model_df$imputed[idx] <- field("imputed", logical(1))
  model_df$sigma_borrowed[idx] <- field("sigma_borrowed", logical(1))
  model_df$lod_weight_sum[idx] <- field("lod_weight_sum", numeric(1))
  model_df$sigma[idx] <- field("sigma", numeric(1))
  model_df$df.residual[idx] <- field("df", numeric(1))
  model_df$nr_coef[idx] <- lengths(coefficients)
  model_df$nr_coef_not_NA[idx] <- vapply(coefficients, function(b) sum(!is.na(b)), integer(1))
  model_df$fit_warnings[idx] <- lapply(refits, `[[`, "warnings")
  model_df$converged[idx] <- vapply(convergence, `[[`, logical(1), "converged")
  model_df$iterations[idx] <- vapply(convergence, `[[`, integer(1), "iterations")
  model_df
}


#' (X'X)^-1 of an lm fit, as summary.lm() computes it, without summary.lm()'s
#'
#' residual checks: a refit at the LOD can be a perfect fit, and its residual
#' variance is replaced by the borrowed one anyway.
#' @param fit fitted model
#' @noRd
.cov_unscaled <- function(fit) {
  p <- seq_len(fit$rank)
  cov_unscaled <- chol2inv(fit$qr$qr[p, p, drop = FALSE])
  coef_names <- names(stats::coef(fit))[fit$qr$pivot[p]]
  dimnames(cov_unscaled) <- list(coef_names, coef_names)
  cov_unscaled
}

#' Covariance of the coefficients from the unknown level of the LOD rows, tau squared times the outer product of a
#'
#' The rows entered at the LOD stand for a mean that is unknown by about tau, and share that error. `a` is the shift
#' of the coefficients per unit shift of these rows: the fit's weighted least squares on their indicator.
#' @param fit refit with the LOD rows
#' @param lod_rows share of each row's value that is the LOD: 1 (or TRUE) at the LOD, 0 for observed rows
#' @param lod_spread the feature's tau (`LimitOfDetection$feature_tau()`)
#' @param vcov covariance the term is added to; gives the order of the coefficients
#' @noRd
.lod_spread_vcov <- function(fit, lod_rows, lod_spread, vcov) {
  # the fit's own model frame: rfit's formula cannot be evaluated again
  design <- stats::model.matrix(stats::terms(fit), fit$model)
  root_weight <- sqrt(stats::weights(fit) %||% rep(1, nrow(design)))
  shift <- qr.coef(qr(root_weight * design), root_weight * lod_rows)
  lod_vcov <- lod_spread^2 * tcrossprod(shift)
  dimnames(lod_vcov) <- list(names(shift), names(shift))
  lod_vcov[rownames(vcov), colnames(vcov), drop = FALSE]
}

#' Residual standard deviation of a typical observation of a refit feature, from its observed rows
#'
#' The observed rows regressed on the refit's design (`.observed_residual_sd()`); without residual degrees of freedom
#' there it is `fallback_sd`.
#' @param fit the refit
#' @param observed logical, the rows of the fit's data with an observed response
#' @param typical_weight weight of a typical observation of the feature (`.typical_weight()`)
#' @param fallback_sd standard deviation of a typical observation without residual degrees of freedom
#' @noRd
.fit_observed_sd <- function(fit, observed, typical_weight, fallback_sd) {
  # the fit's own model frame: rfit's formula cannot be evaluated again
  design <- stats::model.matrix(stats::terms(fit), fit$model)
  root_weight <- sqrt(stats::weights(fit) %||% rep(1, nrow(design)))
  response <- stats::model.response(fit$model)
  .observed_residual_sd(root_weight * design, root_weight * response, observed, typical_weight, fallback_sd)
}


# Fit the models to data ----

#' Retrieve complete model fits
#' @param complete_models model table, the `model_df` of `.model_analyse()`
#' @return the rows of `complete_models` that have a model fit, the maximal number of estimated coefficients and
#'   more than one residual degree of freedom
#' @noRd
.get_complete_model_fit <- function(complete_models) {
  fitted <- dplyr::filter(complete_models, .data$has_model_fit)
  # One maximum over all fits: model_df is grouped by feature, so max() inside filter() would be per fit.
  max_coef <- max(fitted$nr_coef_not_NA)
  dplyr::filter(fitted, .data$nr_coef_not_NA == max_coef, .data$df.residual > 1)
}

#' Fit one model per feature with a modelling strategy
#'
#' used in project p2901
#'
#' @param pepIntensity long-format data with one row per observation
#' @param model_strategy modelling strategy, e.g. from `strategy_lm()`
#' @param feature_id columns identifying a feature; one model is fitted per feature
#' @param model_name name stored with the fitted models
#' @param label short label naming this fitting pass in progress output;
#'   defaults to `model_name`.
#' @param progress progress reporter selector passed to `.make_progress()`;
#'   `NULL` (default) keeps the legacy terminal `progress::progress_bar`, a
#'   `function(i, total, label)` or `"message"` emits batch-visible progress.
#'   Defaults to `getOption("prolfqua.progress", NULL)`.
#' @return a list with `model_name` and `model_df`, a tibble with one row per feature holding the nested `data`,
#'   the fitted `linear_model` (the error message for a failed fit), `fit_warnings`, `has_model_fit`,
#'   `is_singular`, `df.residual`, `sigma`, `nr_coef`, `nr_coef_not_NA`, `converged` and `iterations`
#' @srrstats {RE3.1} model_analyse keeps each feature's fit error and fit warnings (e.g. non-convergence) in
#'   model_df and the model's record; the one summary warning per step can be suppressed while provenance()
#'   keeps the events.
#' @srrstats {RE4.7} model_df keeps per feature `converged` and `iterations` (rlm, glm and Firth, lmer optimizer,
#'   logistf; NA where the backend keeps no status, e.g. rfit), counted as `not_converged` in the fit status.
#' @noRd
.model_analyse <- function(
  pepIntensity,
  model_strategy,
  feature_id = "protein_Id",
  model_name = "Model",
  label = model_name,
  progress = getOption("prolfqua.progress", NULL)
) {
  nested_proteins <- pepIntensity |>
    dplyr::group_by(dplyr::across(dplyr::all_of(feature_id))) |>
    tidyr::nest()

  # fit_features() ticks once per feature; model_fun() cannot, as a fit that warns runs twice
  pb <- .make_progress(nrow(nested_proteins), label = label, reporter = progress)
  model_proteins <- nested_proteins
  fitted <- model_strategy$fit_features(model_proteins$data, tick = function() pb$tick())
  model_proteins$linear_model <- purrr::map(fitted, "fit")
  model_proteins$fit_warnings <- purrr::map(fitted, "warnings")

  # Per-fit summaries; NA for failed fits (the error message is stored in place of the model).
  fits <- model_proteins$linear_model
  has_fit <- !purrr::map_lgl(fits, is.character)
  per_fit <- function(map2_typed, fun, na) map2_typed(fits, has_fit, function(m, ok) if (ok) fun(m) else na)
  count_coef <- function(m, not_na = FALSE) {
    cc <- coefficients(m)
    if (!inherits(cc, "numeric")) {
      ncol(cc[[1]])
    } else if (not_na) {
      sum(!is.na(cc))
    } else {
      length(cc)
    }
  }
  model_proteins$has_model_fit <- has_fit
  model_proteins$is_singular <- per_fit(purrr::map2_lgl, model_strategy$isSingular, NA)
  model_proteins$df.residual <- per_fit(purrr::map2_dbl, model_strategy$df_residual, NA_real_)
  model_proteins$sigma <- per_fit(purrr::map2_dbl, model_strategy$sigma, NA_real_)
  model_proteins$nr_coef <- per_fit(purrr::map2_int, count_coef, NA_integer_)
  model_proteins$nr_coef_not_NA <- per_fit(purrr::map2_int, function(m) count_coef(m, not_na = TRUE), NA_integer_)
  model_proteins$converged <- per_fit(purrr::map2_lgl, function(m) .fit_convergence(m)$converged, NA)
  model_proteins$iterations <- per_fit(purrr::map2_int, function(m) .fit_convergence(m)$iterations, NA_integer_)

  list(model_df = model_proteins, model_name = model_name)
}


#' Run one fit and return it with the warnings it raised, for recording in the model's provenance
#'
#' Most fits raise no warning and return directly. A fit that warns runs again under `purrr::quietly()`, which returns
#' the warnings as a value; it also captures messages and printed output, which are passed on unchanged so the console
#' shows what it showed before. Capturing every fit cost about 100 microseconds per fit.
#' @param fun fitting function
#' @param ... passed to fun
#' @noRd
.fit_capturing_warnings <- function(fun, ...) {
  without_warning <- tryCatch(list(fit = fun(...), warnings = character()), warning = function(w) NULL)
  if (!is.null(without_warning)) {
    return(without_warning)
  }
  captured <- purrr::quietly(fun)(...)
  if (nzchar(captured$output)) {
    cat(captured$output, "\n", sep = "")
  }
  for (msg in captured$messages) {
    message(msg, appendLF = FALSE)
  }
  list(fit = captured$result, warnings = unique(captured$warnings))
}

#' Record the per-feature fit outcomes of a model_df in the model's record
#'
#' Failed fits (with their error text) and warnings raised while fitting are failures; singular fits, fits refit
#' at the limit of detection and missing responses dropped per fit are reported as a message.
#' @param log Record of the model, its last step the fit
#' @param model_df model table from model_analyse() or impute_refit_singular()
#' @param feature_id feature key columns
#' @param model_strategy strategy with the model formula
#' @noRd
.record_model_fits <- function(log, model_df, feature_id, model_strategy) {
  fitted <- model_df$has_model_fit
  responses <- all.vars(model_strategy$formula[[2]])
  n_dropped <- vapply(
    model_df$data,
    function(d) {
      present <- intersect(responses, colnames(d))
      if (length(present) == 0L) 0L else sum(!stats::complete.cases(d[present]))
    },
    integer(1)
  )
  n_dropped[!fitted] <- 0L
  .record_fit_events(
    log,
    ids = .key_ids(model_df, feature_id),
    fitted = fitted,
    errors = trimws(vapply(model_df$linear_model, function(m) if (is.character(m)) m else NA_character_, "")),
    warnings = model_df$fit_warnings,
    converged = model_df$converged,
    is_singular = model_df$is_singular,
    n_dropped = n_dropped,
    imputed = model_df[["imputed"]]
  )
}

#' Record per-feature fit outcomes: failed fits by error, warnings, fits not converged or singular, features refit
#' at the limit of detection and responses dropped
#' @param log Record of the model, its last step the fit
#' @param ids feature IDs
#' @param fitted whether each feature has a fit
#' @param errors error text of each feature without a fit
#' @param warnings list with the warnings of each feature
#' @param converged,is_singular convergence and singularity of each fit
#' @param n_dropped number of responses left out of each fit as NA
#' @param imputed whether each feature was refit at the limit of detection, or NULL
#' @noRd
.record_fit_events <- function(log, ids, fitted, errors, warnings, converged, is_singular, n_dropped, imputed = NULL) {
  for (reason in unique(errors[!fitted])) {
    log$record("fit failed", ids[!fitted & errors == reason], reason)
  }
  warned <- tibble::tibble(id = rep(ids, lengths(warnings)), warning = as.character(unlist(warnings)))
  for (reason in unique(warned$warning)) {
    log$record("fit warning", warned$id[warned$warning == reason], reason)
  }
  silent <- fitted & !is.na(converged) & !converged & lengths(warnings) == 0L
  log$record("fit not converged", ids[silent], "iteration limit reached without convergence")
  singular <- fitted & !is.na(is_singular) & is_singular
  log$record("fit singular", ids[singular], "coefficients not estimable or fewer than 2 residual df")
  if (!is.null(imputed)) {
    log$record(
      "features imputed",
      ids[imputed],
      "refit at the limit of detection: fit failed, singular or missing a group; missing responses imputed at the LOD"
    )
  }
  log$record(
    "responses dropped",
    ids[n_dropped > 0],
    "NA response (missing observation) left out of the fit",
    n = sum(n_dropped)
  )
  invisible(log)
}
