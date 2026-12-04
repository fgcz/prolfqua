#' Likelihood ratio test
#'
#' Compares a complete and a reduced model per subject with a likelihood ratio test, for example to test a factor
#' with several levels at once. Both model tables come from [build_model()] on the same data.
#' @return a tibble with one row per subject: `subject_id` and `likelihood_ratio_test.pValue`, the p-value of
#'   the likelihood ratio test of the reduced against the complete model.
#' @param complete_models table with models (see build model)
#' @param model_name name of model
#' @param complete_models_int reduced model
#' @param model_name_int name of reduced model
#' @param subject_id subject id typically Accession or protein_Id
#' @param path default NULL, set to a directory if you need to write diagnostic plots.
#' @examples
#' data_2Factor <- prolfqua::sim_lfq_data(
#'  design = "two_factor",
#'  n_proteins = 200,
#'  with_missing = TRUE,
#'  weight_missing = 1)
#'
#' pMerged <- LFQData$new(data_2Factor$data, data_2Factor$config)
#'
#' pMerged$response()
#' pMerged$factors()
#'
#' formula_condition_and_Batches <-
#'   prolfqua::strategy_lm("abundance ~ Treatment + Background")
#' modCB <- prolfqua::build_model(
#'   pMerged,
#'   formula_condition_and_Batches)
#'
#' formula_condition <-
#'   prolfqua::strategy_lm("abundance ~ Treatment")
#' modC <- prolfqua::build_model(
#'   pMerged,
#'   formula_condition)
#'
#' tmp <- lr_test(modCB$model_df, "modCB", modC$model_df, "modB")
#' hist(tmp$likelihood_ratio_test.pValue)
#'
#' @noRd
lr_test <- function(
  complete_models,
  model_name,
  complete_models_int,
  model_name_int,
  subject_id = "protein_Id",
  path = NULL
) {
  # Model Comparison
  reg <- dplyr::inner_join(
    dplyr::select(complete_models, dplyr::all_of(subject_id), "linear_model"),
    dplyr::select(complete_models_int, dplyr::all_of(subject_id), "linear_model"),
    by = subject_id,
    relationship = "one-to-one"
  )

  reg <- reg |>
    dplyr::mutate(
      modelComparisonLikelihoodRatioTest = map2(
        .data$linear_model.x,
        .data$linear_model.y,
        .likelihood_ratio_test
      )
    )
  likelihood_ratio_test_result <- reg |>
    dplyr::select(dplyr::all_of(subject_id), dplyr::all_of("modelComparisonLikelihoodRatioTest")) |>
    tidyr::unnest(cols = "modelComparisonLikelihoodRatioTest")
  likelihood_ratio_test_result <- likelihood_ratio_test_result |>
    dplyr::rename(likelihood_ratio_test.pValue = "modelComparisonLikelihoodRatioTest")

  if (!is.null(path)) {
    plot_lrt_diagnostics(likelihood_ratio_test_result, model_name, model_name_int, path)
  }

  likelihood_ratio_test_result
}

#' Write LRT diagnostic plots to PDF
#'
#' Writes a histogram of p-values and an empirical CDF to a PDF file.
#' Called by \code{lr_test} when \code{path} is non-NULL.
#'
#' @param result tibble with a \code{likelihood_ratio_test.pValue} column
#' @param model_name name of the full model
#' @param model_name_int name of the reduced/interaction model
#' @param path directory to write the PDF into
#' @return path the file was written to (invisible)
#' @noRd
plot_lrt_diagnostics <- function(result, model_name, model_name_int, path) {
  file_name <- paste0("hist_LRT_", model_name, "_", model_name_int, ".pdf")
  file_name <- file.path(path, file_name)
  inform_prolfqua("writing figure: ", file_name)
  withr::local_pdf(file_name)
  par(mfrow = c(2, 1))
  hist(result$likelihood_ratio_test.pValue, breaks = 20)
  plot(ecdf(result$likelihood_ratio_test.pValue))
  abline(v = c(0.01, 0.05), col = c(3, 2))
  invisible(file_name)
}


#' Build protein models from data
#'
#' Fits one model per subject (by default per protein) and returns the fits with their status. Failed fits are kept
#' as rows without a model. Use it for coefficients and ANOVA tables; for contrasts use
#' [build_contrast_analysis()].
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param modelstr right-hand side of the model formula, e.g. `"~ group_"`; the response of `lfqdata` is prepended
#' @param method model fitted per subject: `"lm"` (linear model), `"lmer"` (linear mixed model, `lme4::lmer`),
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
#' @return a model object with the methods of [ModelInterface] (`$get_coefficients()`, `$get_anova()`, their plots)
#'   and the table of fits `$model_df`
#' @family modelling
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' mod <- build_model(lfqdata, "~ group_")
#' head(mod$get_coefficients())
#' head(mod$get_anova())
#' mod_rlm <- build_model(lfqdata, "~ group_", method = "rlm", model_name = "robust")
#' stopifnot(identical(mod_rlm$model_name, "robust"))
#'
#' @srrstats {G2.14b} Fits omit missing responses; the model's provenance counts them per subject and build_model()
#'   reports them in one message; get_missing() and the analysis provenance list unestimable contrasts.
build_model <- function(lfqdata, modelstr, method = "lm", ...) {
  if (!inherits(lfqdata, "LFQData")) {
    abort_bad_argument("lfqdata", "be an LFQData object")
  }
  method <- .arg_match_prolfqua(method, c("lm", "lmer", "rlm", "rfit"), "method")
  formula <- .as_model_formula(modelstr)
  if (!is.character(modelstr) || length(formula) != 2) {
    abort_bad_argument("modelstr", "be one right-hand-side formula string, e.g. `~ group_`")
  }
  constructor <- switch(method, lm = strategy_lm, lmer = strategy_lmer, rlm = strategy_rlm, rfit = strategy_rfit)
  .build_model_strategy(lfqdata, constructor(paste(lfqdata$response(), modelstr), ...))
}

#' Fit a model strategy once per subject
#'
#' The engine behind [build_model()] and the facades: fits `model_strategy` per subject and records the fits.
#' @param data data frame or [LFQData]
#' @param model_strategy strategy object, e.g. from `strategy_lm()`
#' @param subject_id grouping columns, default the subject of an LFQData, else `"protein_Id"`
#' @param model_name model name
#' @return a `Model`
#' @noRd
.build_model_strategy <- function(
  data,
  model_strategy,
  subject_id = if (inherits(data, "LFQData")) {
    data$subject_id()
  } else {
    "protein_Id"
  },
  model_name = model_strategy$model_name
) {
  model <- .build_model_core(data, model_strategy, subject_id, model_name)
  .record_model_fits(model$get_provenance_log(), model$model_df, model$subject_id, model_strategy, model$model_name)
  model$get_provenance_log()$report()
  model
}

#' build_model() without recording and reporting, for builders that change the fits afterwards
#' @inheritParams build_model
#' @noRd
.build_model_core <- function(data, model_strategy, subject_id, model_name) {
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
  modelling_result <- .model_analyse(nested_data, model_strategy, model_name = model_name, subject_id = subject_id)
  Model$new(
    model_df = modelling_result$model_df,
    model_strategy = model_strategy,
    model_name = modelling_result$model_name,
    subject_id = subject_id
  )
}


#' Build protein models with LOD imputation for failed fits
#'
#' Fits per-protein models, then re-fits failed/singular proteins after
#' imputing missing values with the limit of detection (LOD) and clamping.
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
#' @param on_misalign passed to \code{compute_borrowed_variance} via
#'   \code{impute_refit_singular}. "fallback" (default) preserves the lm
#'   behaviour; "fail" skips the rescue when a full covariance matrix cannot be
#'   borrowed (used by the rfit backend, which has no sigma-method fallback).
#' @return a object of class \code{Model}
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
#' @noRd
build_model_impute <- function(
  lfqdata,
  model_strategy,
  model_name = paste0(model_strategy$model_name, "Imputed"),
  lod = NULL,
  borrow_method = c("sigma", "vcov"),
  df_method = c("observed", "borrowed"),
  on_misalign = c("fallback", "fail")
) {
  if (!inherits(lfqdata, "LFQData")) {
    abort_bad_argument("lfqdata", "be an LFQData object")
  }
  # LOD rows complete one row per sample and subject, and the borrowed covariance needs a QR-based fit
  .assert_aggregated_facade_input(lfqdata, "build_model_impute()")
  if (!inherits(model_strategy, c("StrategyLM", "StrategyRfit"))) {
    abort_bad_argument(
      "model_strategy",
      "come from `strategy_lm()` or `strategy_rfit()`",
      not = class(model_strategy)[1]
    )
  }
  if (!is.null(lod) && (!is.numeric(lod) || length(lod) != 1 || !is.finite(lod))) {
    abort_bad_argument("lod", "be NULL or one finite number")
  }
  borrow_method <- match.arg(borrow_method)
  df_method <- match.arg(df_method)
  on_misalign <- match.arg(on_misalign)
  model <- .build_model_core(lfqdata, model_strategy, lfqdata$subject_id(), model_name)
  lod <- .resolve_lod(lod, lfqdata)

  # Resolve nr_children column name (used as lm weights; must be filled for imputed rows)
  nr_children_col <- lfqdata$nr_children_col()
  if (!is.null(nr_children_col) && !nr_children_col %in% colnames(lfqdata$data_long())) {
    nr_children_col <- NULL
  }

  model$model_df <- impute_refit_singular(
    model$model_df,
    model_strategy,
    lod = lod,
    response = lfqdata$response(),
    sample_template = .sample_template(lfqdata),
    borrow_method = borrow_method,
    df_method = df_method,
    nr_children_col = nr_children_col,
    on_misalign = on_misalign
  )
  .record_model_fits(model$get_provenance_log(), model$model_df, model$subject_id, model_strategy, model$model_name)
  model$get_provenance_log()$report()
  model
}

#' The limit of detection: `lod` if given, else estimated from the data.
#' @param lod limit of detection on the response scale
#' @param lfqdata [LFQData] object with the data and its configuration
#' @noRd
#' @srrstats {G5.8a} Empty LOD/contrast/plot cases are tested; zero-row inputs to fitting and aggregation raise a
#'   classed error (test-missing-nonfinite.R).
.resolve_lod <- function(lod, lfqdata) {
  if (!is.null(lod)) {
    return(lod)
  }
  MissingHelpers$new(lfqdata$data_long(), lfqdata$get_config())$get_lod()
}

#' One row per sample holding the annotation columns (file, sample, factors), which do not vary per
#'
#' subject. Subject-specific value columns such as nr_children are not included.
#' @param lfqdata [LFQData] object with the data and its configuration
#' @noRd
.sample_template <- function(lfqdata) {
  data <- lfqdata$data_long()
  data |>
    dplyr::select(dplyr::all_of(intersect(lfqdata$get_config()$annotation_vars(), colnames(data)))) |>
    dplyr::distinct()
}


#' Fill missing responses with predictions from per-subject linear models
#'
#' Completes the data to every subject x every sample and fills each missing
#' response cell with \code{predict()} of that subject's fitted \code{lm}, on the
#' response scale. Observed values are left unchanged. The imputed values carry
#' no noise.
#'
#' Each subject gets one route, checked in this order:
#' \describe{
#'   \item{complete}{no missing cell.}
#'   \item{lod_refit}{the subject was refitted at the LOD by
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
#'   response and subject_id)
#' @return list with \code{lfqdata}, a new \code{\link{LFQData}} holding every
#'   subject x sample row with missing responses filled, and \code{summary}, a
#'   tibble with the subject_id columns and \code{n_observed}, \code{n_imputed}
#'   and \code{route} per subject
#' @family modelling
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' mod <- build_model(lfqdata, "~ group_")
#' res <- impute_from_model(mod, lfqdata)
#' table(res$summary$route)
#' n_missing <- function(x) sum(is.na(x$data_long()$abundance))
#' stopifnot(n_missing(res$lfqdata) <= n_missing(lfqdata))
impute_from_model <- function(model, lfqdata) {
  subject_id <- model$subject_id
  if (!identical(subject_id, lfqdata$subject_id())) {
    abort_prolfqua(
      "Model subject_id (",
      toString(subject_id),
      ") differs from lfqdata subject_id (",
      toString(lfqdata$subject_id()),
      ")."
    )
  }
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
  response <- lfqdata$response()
  model_response <- deparse(model$model_strategy$formula[[2]])
  if (!identical(model_response, response)) {
    abort_prolfqua("Model response '", model_response, "' differs from lfqdata response '", response, "'.")
  }

  fit_table <- model_df |>
    dplyr::select(dplyr::all_of(c(subject_id, "linear_model", "has_model_fit"))) |>
    dplyr::mutate(imputed = if ("imputed" %in% colnames(model_df)) model_df$imputed else FALSE)

  data <- lfqdata$data_long()
  sample_template <- .sample_template(lfqdata)
  row_keys <- intersect(subject_id, colnames(data))
  completed <- data |>
    dplyr::select(dplyr::all_of(row_keys)) |>
    dplyr::distinct() |>
    tidyr::crossing(sample_template) |>
    dplyr::left_join(data, by = c(row_keys, colnames(sample_template)), relationship = "one-to-many")

  per_subject <- completed |>
    dplyr::group_by(dplyr::across(dplyr::all_of(subject_id))) |>
    tidyr::nest() |>
    dplyr::ungroup() |>
    dplyr::left_join(fit_table, by = subject_id, relationship = "one-to-one")
  if (anyNA(per_subject$has_model_fit)) {
    abort_prolfqua(
      "Model '",
      model$model_name,
      "' has no row for ",
      sum(is.na(per_subject$has_model_fit)),
      " subject(s) of lfqdata."
    )
  }

  filled <- purrr::pmap(
    list(per_subject$data, per_subject$linear_model, per_subject$has_model_fit, per_subject$imputed),
    .fill_missing_response,
    response = response
  )

  summary <- per_subject |>
    dplyr::select(dplyr::all_of(subject_id)) |>
    dplyr::mutate(
      n_observed = vapply(filled, `[[`, integer(1), "n_observed"),
      n_imputed = vapply(filled, `[[`, integer(1), "n_imputed"),
      route = vapply(filled, `[[`, character(1), "route")
    )
  imputed_data <- per_subject |>
    dplyr::select(dplyr::all_of(subject_id)) |>
    dplyr::mutate(data = lapply(filled, `[[`, "data")) |>
    tidyr::unnest("data") |>
    dplyr::select(dplyr::all_of(colnames(data)))

  list(
    lfqdata = LFQData$new(
      imputed_data,
      lfqdata$get_config(),
      prefix = lfqdata$prefix,
      provenance = lfqdata$get_provenance_log()
    ),
    summary = summary
  )
}

#' Fill missing responses from an available fitted model
#' @param rows all sample rows for one subject
#' @param fit fitted model
#' @param has_model_fit whether the subject has a usable fitted model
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
    rows[[response]][missing] <- stats::predict(fit, newdata = rows[missing, ])
  }
  list(
    data = rows,
    n_observed = sum(!missing),
    n_imputed = sum(missing & !is.na(rows[[response]])),
    route = route
  )
}

#' predict.lm() fails on a factor level the fit never saw, e.g. a pair whose
#'
#' samples are all missing; such a subject has no usable fit.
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


# Model fitting internals ----

#' Compare nested model fits by a likelihood ratio test
#' @param modelNO reduced model
#' @param model model or model specification used by the operation
#' @noRd
.likelihood_ratio_test <- function(modelNO, model) {
  res <- tryCatch(anova(modelNO, model), error = function(x) NULL)
  if (!is.null(res)) {
    p_value_col <- grep("^Pr\\(", colnames(res), value = TRUE)
    if (length(p_value_col) == 0 || nrow(res) < 2) {
      return(NA_real_)
    }
    as.numeric(res[[p_value_col[1]]][2])
  } else {
    NA_real_
  }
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
new_imputed_model <- function(model, borrowed_vcov, borrowed_sigma, borrowed_df, n_observed, imputed_rows = NULL) {
  attr(model, "borrowed_vcov") <- borrowed_vcov
  attr(model, "borrowed_sigma") <- borrowed_sigma
  attr(model, "borrowed_df") <- borrowed_df
  attr(model, "n_observed") <- n_observed
  attr(model, "imputed_rows") <- imputed_rows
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

#' Compute borrowed variance from successful model fits
#'
#' @param model_df tibble from model_analyse
#' @param method "sigma" borrows scalar sigma and uses per-protein (X'X)^-1,
#'   "vcov" borrows element-wise median of full vcov matrices
#' @param on_misalign behaviour when donor \code{vcov} matrices cannot be
#'   aligned by coefficient name (\code{method = "vcov"} only). "fallback"
#'   (default) warns and falls back to the sigma method, preserving the lm
#'   behaviour. "fail" borrows from the largest subset sharing the maximal
#'   coefficient set without a sigma fallback; backends without an lm-style
#'   \code{summary(fit)$cov.unscaled} (e.g. rfit) must use this because the
#'   sigma fallback is not applicable to them.
#' @return list with sigma, df, method, and optionally vcov
#' @examples
#' mod <- prolfqua:::.sim_build_models_lm(model = "parallel3", weight_missing = 1)
#'
#' # Sigma method (default): returns median sigma and df from donors
#' borrowed_s <- prolfqua:::compute_borrowed_variance(
#'   mod$model_df, method = "sigma")
#' stopifnot(borrowed_s$method == "sigma")
#' stopifnot(is.numeric(borrowed_s$sigma) && borrowed_s$sigma > 0)
#' stopifnot(is.numeric(borrowed_s$df) && borrowed_s$df > 0)
#'
#' # Vcov method: element-wise median vcov from donors.
#' # Falls back to sigma if donor models have misaligned coefficient names.
#' mod_no_missing <- prolfqua:::.sim_build_models_lm(model = "parallel3",
#'   n_proteins = 10, with_missing = FALSE)
#' borrowed_v <- prolfqua:::compute_borrowed_variance(
#'   mod_no_missing$model_df, method = "vcov")
#' stopifnot(borrowed_v$method == "vcov")
#' stopifnot(is.matrix(borrowed_v$vcov))
#' @noRd
compute_borrowed_variance <- function(
  model_df,
  method = c("sigma", "vcov"),
  on_misalign = c("fallback", "fail")
) {
  method <- match.arg(method)
  on_misalign <- match.arg(on_misalign)
  # Donors: every successful, non-singular fit with df > 1, including fits missing a whole group;
  # their sigma estimates the same residual variance. Not get_complete_model_fit(): that also drops reduced designs.
  good <- model_df |> dplyr::filter(.data$has_model_fit, .data$df.residual > 1, !.data$isSingular)

  if (nrow(good) == 0) {
    abort_prolfqua("No successful model fits available to borrow variance from.")
  }

  borrowed_sigma <- stats::median(good$sigma, na.rm = TRUE)
  borrowed_df <- stats::median(good$df.residual, na.rm = TRUE)

  if (method == "sigma") {
    return(list(sigma = borrowed_sigma, df = borrowed_df, method = "sigma"))
  }

  vcov_list <- lapply(good$linear_model, stats::vcov)

  if (on_misalign == "fail") {
    # Backends without an lm-style sigma fallback (rfit) cannot tolerate a
    # mixed donor pool. Borrow from the largest subset that shares the full
    # (maximal-length, most common) coefficient set: rescued proteins are
    # completed to the full design, so that is the coefficient set they need,
    # and a few partial-design donors (e.g. a protein missing a whole group)
    # must not poison the element-wise median.
    keys <- vapply(vcov_list, function(v) paste(rownames(v), collapse = "\r"), character(1))
    lens <- vapply(vcov_list, nrow, integer(1))
    maximal_keys <- keys[lens == max(lens)]
    tab <- table(maximal_keys)
    target <- names(tab)[order(-as.integer(tab), names(tab))][1]
    keep <- keys == target
    # target is selected from the existing donor keys, so this subset is nonempty.
    vcov_list <- vcov_list[keep]
  } else {
    # Historical lm behaviour: require ALL donors to align by coefficient name,
    # otherwise fall back to the sigma method. Matching dimnames also implies
    # matching dimensions, so this subsumes the older dimension-only check.
    ref_names <- dimnames(vcov_list[[1]])
    names_ok <- all(vapply(
      vcov_list,
      function(v) identical(dimnames(v), ref_names),
      logical(1)
    ))
    if (!names_ok) {
      warning("Coefficient names of `vcov()` differ across successful fits; using the sigma method instead.")
      return(list(sigma = borrowed_sigma, df = borrowed_df, method = "sigma"))
    }
  }

  ref_dim <- dim(vcov_list[[1]])
  ref_names <- dimnames(vcov_list[[1]])
  vcov_array <- array(unlist(vcov_list), dim = c(ref_dim, length(vcov_list)))
  borrowed_vcov <- apply(vcov_array, c(1, 2), stats::median)
  dimnames(borrowed_vcov) <- ref_names

  list(vcov = borrowed_vcov, sigma = borrowed_sigma, df = borrowed_df, method = "vcov")
}


#' Impute and refit singular/failed models
#'
#' For proteins where the initial lm fit failed or produced NA coefficients,
#' impute missing values with LOD, clamp, refit, and attach borrowed covariance.
#'
#' @param model_df tibble from model_analyse
#' @param model_strategy strategy list from strategy_lm etc.
#' @param lod numeric, limit of detection value
#' @param response character, response column name in nested data
#' @param sample_template data.frame with all sample/group combinations
#'   (columns matching the nested data minus the response). Used to complete
#'   proteins that are entirely missing in one or more groups.
#' @param borrow_method "sigma" or "vcov"
#' @param df_method "observed" uses max(n_observed - p, 1),
#'   "borrowed" uses median df from successful fits
#' @param nr_children_col optional column name for nr_children (peptide counts);
#'   NA values in this column are filled with 1 for imputed rows so that
#'   weighted lm fits do not fail
#' @param on_misalign passed to \code{compute_borrowed_variance}. With
#'   "fail", full covariance is borrowed from donors sharing the maximal
#'   coefficient set, without falling back to sigma borrowing.
#' @return modified model_df with imputed models replacing failed/singular ones
#' @noRd
impute_refit_singular <- function(
  model_df,
  model_strategy,
  lod,
  response,
  sample_template,
  borrow_method = c("sigma", "vcov"),
  df_method = c("observed", "borrowed"),
  nr_children_col = NULL,
  on_misalign = c("fallback", "fail")
) {
  borrow_method <- match.arg(borrow_method)
  df_method <- match.arg(df_method)
  on_misalign <- match.arg(on_misalign)

  max_coef <- max(model_df$nr_coef, na.rm = TRUE)

  needs_impute <- (!model_df$has_model_fit) |
    (!is.na(model_df$isSingular) & model_df$isSingular) |
    (!is.na(model_df$nr_coef) & model_df$nr_coef < max_coef)

  # Track which proteins got the LOD-refit rescue, also when none needs it: the column is always there.
  # The contrast layer (Contrasts$get_contrasts) reads it to tag refit rows with estimate_type "lod_imputed".
  if (!"imputed" %in% colnames(model_df)) {
    model_df$imputed <- FALSE
  }
  if (!any(needs_impute)) {
    return(model_df)
  }

  borrowed <- compute_borrowed_variance(model_df, method = borrow_method, on_misalign = on_misalign)

  impute_idx <- which(needs_impute)
  results <- vector("list", length(impute_idx))
  for (j in seq_along(impute_idx)) {
    results[[j]] <- .impute_one_protein(
      model_df$data[[impute_idx[j]]],
      model_strategy,
      lod,
      response,
      sample_template,
      borrowed,
      df_method,
      nr_children_col
    )
  }

  # Bulk-assign to avoid per-element copy-on-modify (O(n^2) -> O(n))
  succeeded <- !vapply(results, is.null, logical(1))
  idx <- impute_idx[succeeded]
  results <- results[succeeded]

  if (length(idx) > 0) {
    model_df$linear_model[idx] <- lapply(results, `[[`, "linear_model")
    model_df$data[idx] <- lapply(results, `[[`, "data")
    model_df$has_model_fit[idx] <- TRUE
    model_df$isSingular[idx] <- FALSE
    model_df$imputed[idx] <- TRUE
    model_df$sigma[idx] <- vapply(results, `[[`, numeric(1), "sigma")
    model_df$df.residual[idx] <- vapply(results, `[[`, numeric(1), "df.residual")
    model_df$nr_coef[idx] <- vapply(results, `[[`, numeric(1), "nr_coef")
    model_df$nr_coef_not_NA[idx] <- vapply(results, `[[`, numeric(1), "nr_coef_not_NA")
    model_df$fit_warnings[idx] <- lapply(results, `[[`, "fit_warnings")
    convergence <- lapply(results, function(r) .fit_convergence(r$linear_model))
    model_df$converged[idx] <- vapply(convergence, `[[`, logical(1), "converged")
    model_df$iterations[idx] <- vapply(convergence, `[[`, integer(1), "iterations")
  }

  model_df
}

#' Impute and refit a single protein's model
#'
#' Takes one protein's nested data, imputes missing values with LOD,
#' refits the model, and wraps it with borrowed covariance.
#'
#' @param dat data.frame for one protein (nested row)
#' @param model_strategy strategy object with model_fun
#' @param lod limit of detection value
#' @param response response column name
#' @param sample_template data.frame with all sample/group combinations
#' @param borrowed list from compute_borrowed_variance()
#' @param df_method "observed" or "borrowed"
#' @return named list of updated fields, or NULL if refit fails
#' @keywords internal
#' @param nr_children_col column tracking measured child-feature counts
#' @noRd
.impute_one_protein <- function(
  dat,
  model_strategy,
  lod,
  response,
  sample_template,
  borrowed,
  df_method,
  nr_children_col = NULL
) {
  n_observed <- sum(!is.na(dat[[response]]))

  # Complete data with all samples so missing groups get rows
  dat <- dplyr::left_join(sample_template, dat, by = colnames(sample_template), relationship = "one-to-many")

  # Fill nr_children with 1 for imputed rows (no observed peptides in missing group)
  if (!is.null(nr_children_col) && nr_children_col %in% colnames(dat)) {
    dat[[nr_children_col]] <- ifelse(is.na(dat[[nr_children_col]]), 1, dat[[nr_children_col]])
  }

  imputed_rows <- is.na(dat[[response]])

  # Impute NAs with LOD, clamp all values to max(value, LOD)
  dat[[response]] <- ifelse(is.na(dat[[response]]), lod, dat[[response]])
  dat[[response]] <- pmax(dat[[response]], lod)

  # A refit that fails (e.g. Rfit on a response that is constant at the LOD) leaves the
  # protein unrescued: it keeps its first failure, and get_missing() reports it.
  refit <- .fit_capturing_warnings(model_strategy$model_fun, dat)
  new_model <- refit$fit
  if (is.character(new_model)) {
    return(NULL)
  }

  p <- length(stats::coefficients(new_model))

  # Degrees of freedom
  if (df_method == "observed") {
    imp_df <- max(n_observed - p, 1)
  } else {
    imp_df <- borrowed$df
  }

  # Borrowed covariance
  if (borrowed$method == "sigma") {
    cov_unscaled <- .cov_unscaled(new_model)
    imp_vcov <- borrowed$sigma^2 * cov_unscaled
  } else {
    imp_vcov <- borrowed$vcov
  }

  wrapped <- new_imputed_model(
    new_model,
    borrowed_vcov = imp_vcov,
    borrowed_sigma = borrowed$sigma,
    borrowed_df = imp_df,
    n_observed = n_observed,
    imputed_rows = imputed_rows
  )

  list(
    linear_model = wrapped,
    data = dat,
    sigma = borrowed$sigma,
    df.residual = imp_df,
    nr_coef = p,
    nr_coef_not_NA = p,
    fit_warnings = refit$warnings
  )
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


# Fit the models to data ----

#' Retrieve complete model fits
#' @param complete_models model table, the `model_df` of `.model_analyse()`
#' @return the rows of `complete_models` that have a model fit, the maximal number of estimated coefficients and
#'   more than one residual degree of freedom
#' @noRd
.get_complete_model_fit <- function(complete_models) {
  complete_models <- complete_models |> dplyr::filter(.data$has_model_fit)
  # One maximum over all fits: model_df is grouped by subject, so max() inside filter() would be per fit.
  max_coef <- max(complete_models$nr_coef_not_NA)
  complete_models <- complete_models |>
    dplyr::filter(.data$nr_coef_not_NA == max_coef) |>
    dplyr::arrange(dplyr::desc(.data$nr_coef_not_NA))
  complete_models <- complete_models |> dplyr::filter(df.residual > 1)
  complete_models
}

#' Fit one model per subject with a modelling strategy
#'
#' used in project p2901
#'
#' @param pepIntensity long-format data with one row per observation
#' @param model_strategy modelling strategy, e.g. from `strategy_lm()`
#' @param subject_id columns identifying a subject; one model is fitted per subject
#' @param model_name name stored with the fitted models
#' @param label short label naming this fitting pass in progress output;
#'   defaults to `model_name`.
#' @param progress progress reporter selector passed to `.make_progress()`;
#'   `NULL` (default) keeps the legacy terminal `progress::progress_bar`, a
#'   `function(i, total, label)` or `"message"` emits batch-visible progress.
#'   Defaults to `getOption("prolfqua.progress", NULL)`.
#' @return a list with `model_name` and `model_df`, a tibble with one row per subject holding the nested `data`,
#'   the fitted `linear_model` (the error message for a failed fit), `fit_warnings`, `has_model_fit`,
#'   `isSingular`, `df.residual`, `sigma`, `nr_coef`, `nr_coef_not_NA`, `converged` and `iterations`
#' @srrstats {RE3.1} model_analyse keeps each subject's fit error and fit warnings (e.g. non-convergence) in
#'   model_df and the model's provenance; the one summary warning per step can be suppressed while $provenance()
#'   keeps the record.
#' @srrstats {RE4.7} model_df keeps per subject `converged` and `iterations` (rlm, glm and Firth, lmer optimizer,
#'   logistf; NA where the backend keeps no status, e.g. rfit), counted as `not_converged` in the fit status.
#' @noRd
.model_analyse <- function(
  pepIntensity,
  model_strategy,
  subject_id = "protein_Id",
  model_name = "Model",
  label = model_name,
  progress = getOption("prolfqua.progress", NULL)
) {
  nested_proteins <- pepIntensity |>
    dplyr::group_by(dplyr::across(dplyr::all_of(subject_id))) |>
    tidyr::nest()

  # The strategy `model_fun()`s tick `pb` at fit *start* (their existing
  # duck-typed contract). We keep that contract untouched -- this is the core
  # path of every facade -- and only swap the reporter object. With the
  # throttled reporters the start-vs-finish off-by-one is immaterial for a
  # log heartbeat.
  pb <- .make_progress(nrow(nested_proteins), label = label, reporter = progress)
  model_proteins <- nested_proteins |>
    dplyr::mutate(.fitted = purrr::map(data, function(x) .fit_capturing_warnings(model_strategy$model_fun, x, pb = pb)))
  model_proteins$linear_model <- purrr::map(model_proteins$.fitted, "fit")
  model_proteins$fit_warnings <- purrr::map(model_proteins$.fitted, "warnings")
  model_proteins$.fitted <- NULL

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
  model_proteins$isSingular <- per_fit(purrr::map2_lgl, model_strategy$isSingular, NA)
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
#' `purrr::quietly()` returns the warnings as a value; it also captures messages and printed output, which are
#' passed on unchanged so the console shows what it showed before.
#' @param fun fitting function
#' @param ... passed to fun
#' @noRd
.fit_capturing_warnings <- function(fun, ...) {
  captured <- purrr::quietly(fun)(...)
  if (nzchar(captured$output)) {
    cat(captured$output, "\n", sep = "")
  }
  for (msg in captured$messages) {
    message(msg, appendLF = FALSE)
  }
  list(fit = captured$result, warnings = unique(captured$warnings))
}

#' Record the per-subject fit outcomes of a model_df in a provenance log
#'
#' Failed fits (with their error text) and warnings raised while fitting are failures; singular fits, fits refit
#' at the limit of detection and missing responses dropped per fit are reported as a message.
#' @param log Provenance object
#' @param model_df model table from model_analyse() or impute_refit_singular()
#' @param subject_id subject key columns
#' @param model_strategy strategy with the model formula
#' @param model_name model identity, used as the step name
#' @noRd
.record_model_fits <- function(log, model_df, subject_id, model_strategy, model_name) {
  step <- paste0("fit (", model_name, ")")
  ids <- .key_ids(model_df, subject_id)
  fitted <- model_df$has_model_fit
  errors <- trimws(vapply(model_df$linear_model, function(m) if (is.character(m)) m else NA_character_, ""))
  for (reason in unique(errors[!fitted])) {
    log$record(step, "fits failed", ids[!fitted & errors == reason], reason, failure = TRUE)
  }
  if ("fit_warnings" %in% colnames(model_df)) {
    warned <- tibble::tibble(
      id = rep(ids, lengths(model_df$fit_warnings)),
      warning = as.character(unlist(model_df$fit_warnings))
    )
    for (reason in unique(warned$warning)) {
      log$record(step, "fits with a warning", warned$id[warned$warning == reason], reason, failure = TRUE)
    }
  }
  if ("converged" %in% colnames(model_df)) {
    warned_ids <- if ("fit_warnings" %in% colnames(model_df)) ids[lengths(model_df$fit_warnings) > 0L] else character(0)
    silent <- fitted & !is.na(model_df$converged) & !model_df$converged & !ids %in% warned_ids
    log$record(step, "fits not converged", ids[silent], "iteration limit reached without convergence", failure = TRUE)
  }
  singular <- fitted & !is.na(model_df$isSingular) & model_df$isSingular
  log$record(step, "singular fits", ids[singular], "coefficients not estimable or fewer than 2 residual df")
  if ("imputed" %in% colnames(model_df)) {
    log$record(
      step,
      "refit at the limit of detection",
      ids[model_df$imputed],
      "fit failed, singular or missing a group; missing responses imputed at the LOD"
    )
  }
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
  log$record(
    step,
    "missing responses dropped",
    ids[n_dropped > 0],
    "NA response (missing observation) left out of the fit",
    n = sum(n_dropped)
  )
  invisible(log)
}
