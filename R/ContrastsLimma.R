# StrategyLimma -----

#' R6 class for limma modelling strategy
#'
#' Analogous to \code{strategy_lm} but for limma's matrix-based pipeline.
#' Consumed by \code{build_model_limma}.
#'
#' @return An R6 class generator.
#' @examples
#' strat <- StrategyLimma$new("abundance ~ group_")
#' strat$formula
#' strat$model_name
#' @noRd
StrategyLimma <- R6::R6Class(
  "StrategyLimma",
  public = list(
    #' @field packages packages the fitting backend comes from, recorded in the model's settings
    packages = "limma",
    #' @field formula model formula
    formula = NULL,
    #' @field model_name name of model
    model_name = character(),
    #' @field trend logical, passed to \code{\link[limma]{eBayes}}
    trend = FALSE,
    #' @field robust logical, passed to \code{\link[limma]{eBayes}}
    robust = FALSE,
    #' @field weights either a character string (column name) or a numeric matrix
    weights = NULL,
    #' @description Create a new StrategyLimma
    #' @param modelstr,model_name,trend,robust,weights see \code{strategy_limma}
    initialize = function(modelstr, model_name = "limma", trend = FALSE, robust = FALSE, weights = NULL) {
      self$formula <- .as_model_formula(modelstr)
      self$model_name <- .assert_string(model_name)
      self$trend <- .assert_flag(trend)
      self$robust <- .assert_flag(robust)
      self$weights <- weights
    }
  )
)

#' Create limma modelling strategy
#'
#' Wrapper that returns a \code{StrategyLimma} R6 object.
#'
#' @param modelstr model formula as string (e.g. "abundance ~ group_")
#' @param model_name name of model
#' @param trend logical, passed to \code{\link[limma]{eBayes}}
#' @param robust logical, passed to \code{\link[limma]{eBayes}}
#' @param weights either a character string (column name in annotation for
#'   per-sample weights) or a numeric matrix (proteins x samples) passed to
#'   \code{\link[limma]{lmFit}}. Default \code{NULL} (no weights).
#' @return a `StrategyLimma` object holding the formula, model name, `eBayes()` options and weights.
#' @examples
#' strat <- strategy_limma("abundance ~ group_")
#' strat$formula
#' strat$model_name
#' @noRd
strategy_limma <- function(modelstr, model_name = "limma", trend = FALSE, robust = FALSE, weights = NULL) {
  StrategyLimma$new(modelstr, model_name = model_name, trend = trend, robust = robust, weights = weights)
}


# compute_borrowed_variance_limma -----

#' Compute borrowed variance from successful limma fits
#'
#' Extracts median sigma and df from proteins that fitted successfully
#' (no NA coefficients). Used by \code{build_model_limma_impute} to
#' replace the artificially low variance of LOD-imputed proteins.
#'
#' @param fit MArrayLM object from \code{\link[limma]{lmFit}}
#' @return list with \code{sigma} (median residual SD) and \code{df} (median
#'   residual df) from successful proteins
#' @noRd
compute_borrowed_variance_limma <- function(fit) {
  good <- which(
    rowSums(is.na(fit$coefficients)) == 0 &
      is.finite(fit$sigma) &
      fit$sigma > 0 &
      is.finite(fit$df.residual) &
      fit$df.residual > 1
  )
  if (length(good) == 0) {
    abort_prolfqua("No successful limma fits available to borrow variance from.")
  }
  list(
    sigma = stats::median(fit$sigma[good], na.rm = TRUE),
    df = stats::median(fit$df.residual[good], na.rm = TRUE)
  )
}


# .lfqdata_to_elist -----

#' Convert LFQData to limma EList with design matrix and metadata
#'
#' Shared preamble for all \code{build_model_limma*} and \code{build_model_limpa}
#' functions. Pivots LFQData to wide format, builds the design matrix from the
#' formula, resolves the feature_id, and creates a dummy lm for
#' linfct extraction.
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param formula a formula (with response and RHS)
#' @return a list with components:
#' \describe{
#'   \item{elist}{limma EList with \code{$E} = expression matrix}
#'   \item{expr_matrix}{the expression matrix (same as \code{elist$E})}
#'   \item{design}{the design matrix}
#'   \item{annotation}{sample-level annotation data.frame}
#'   \item{feature_id}{character vector of hierarchy keys}
#'   \item{rowdata}{data.frame with one row per feature, columns = feature_id}
#'   \item{rhs_formula}{the RHS-only formula}
#'   \item{dummy_model}{a dummy \code{lm} on the sample annotation, for the linear functions}
#' }
#' @importFrom methods new
#' @noRd
.lfqdata_to_elist <- function(lfqdata, formula) {
  if (length(formula) != 3 || !identical(formula[[2]], as.name(lfqdata$response()))) {
    abort_bad_argument("modelstr", "use the configured LFQData response on the left of `~`")
  }
  wide <- lfqdata$data_wide(as.matrix = TRUE)
  expr_matrix <- wide$data
  annotation <- wide$annotation
  feature_id <- lfqdata$hierarchy_keys()
  rowdata <- wide$rowdata |> dplyr::select(dplyr::all_of(feature_id))

  rhs_formula <- formula(delete.response(terms(formula)))
  design <- model.matrix(rhs_formula, data = annotation)

  elist <- new("EList", list(E = expr_matrix))

  dummy_model <- .limma_dummy_model(annotation, rhs_formula)

  list(
    elist = elist,
    expr_matrix = expr_matrix,
    design = design,
    annotation = annotation,
    feature_id = feature_id,
    rowdata = rowdata,
    rhs_formula = rhs_formula,
    dummy_model = dummy_model
  )
}


# .resolve_weights -----

#' Resolve strategy weights to a matrix or vector for limma::lmFit
#'
#' Shared weight resolution logic for \code{build_model_limma*} functions.
#' Handles character (column name in annotation or LFQData), matrix, or NULL.
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param strategy a strategy object with a \code{weights} field
#' @param annotation the sample-level annotation data.frame
#' @return a weight matrix, vector, or NULL
#' @noRd
.resolve_weights <- function(lfqdata, strategy, annotation) {
  if (is.null(strategy$weights)) {
    return(NULL)
  }

  if (is.matrix(strategy$weights)) {
    return(strategy$weights)
  }

  if (is.character(strategy$weights) && length(strategy$weights) == 1) {
    wcol <- strategy$weights
    data <- lfqdata$data_long()
    if (!wcol %in% names(data)) {
      abort_missing_columns(wcol, data_nm = "lfqdata")
    }
    if (wcol %in% colnames(annotation)) {
      return(annotation[[wcol]])
    }
    if (wcol %in% lfqdata$get_config()$value_vars()) {
      return(lfqdata$data_wide(as.matrix = TRUE, value = wcol)$data)
    }
    fname_col <- lfqdata$file_name()
    wt_df <- unique(data[, c(fname_col, wcol)])
    wt_df <- wt_df[match(annotation[[fname_col]], wt_df[[fname_col]]), ]
    return(wt_df[[wcol]])
  }

  abort_bad_argument("weights", "be NULL, one column name, or a numeric matrix")
}

#' Wrap a matrix fit and its metadata in ModelLimma
#' @param fit fitted model
#' @param setup matrix data and metadata returned by .lfqdata_to_elist
#' @param strategy modelling strategy
#' @param model_name model identity stored in output
#' @param dummy_model representative fit used to construct linear functions
#' @param E expression matrix used for the stored coefficients
#' @param weights observation-weight matrix or NULL
#' @param observed logical matrix identifying originally observed responses
#' @param imputed_proteins identifiers of proteins refitted at the LOD
#' @param lod_shift,lod_spread see the fields of ModelLimma
#' @noRd
.new_model_limma <- function(
  fit,
  setup,
  strategy,
  model_name,
  E,
  weights,
  observed,
  dummy_model = setup$dummy_model,
  imputed_proteins = character(0),
  lod_shift = NULL,
  lod_spread = 0
) {
  ModelLimma$new(
    fit = fit,
    feature_id = setup$feature_id,
    model_name = model_name,
    rowdata = setup$rowdata,
    trend = strategy$trend,
    robust = strategy$robust,
    dummy_model = dummy_model,
    imputed_proteins = imputed_proteins,
    E = E,
    weights = weights,
    observed = observed,
    annotation = setup$annotation,
    formula = strategy$formula,
    lod_shift = lod_shift,
    lod_spread = lod_spread
  )
}

#' lm on the sample annotation, used to derive the linear functions of the contrasts
#'
#' The response is synthetic and complete: the linear functions depend on the design only, not on the data of a
#' protein, which may miss a whole factor level.
#' @param annotation one row of annotations per sample
#' @param rhs_formula response-free model formula
#' @noRd
.limma_dummy_model <- function(annotation, rhs_formula) {
  dummy_data <- annotation
  dummy_data$.response <- as.numeric(seq_len(nrow(annotation)))
  dummy_formula <- update(rhs_formula, .response ~ .)
  lm(dummy_formula, data = dummy_data)
}

#' Replace missing expression cells with the LOD and set their weights to one
#' @param expr_matrix numeric feature-by-sample expression matrix
#' @param weights optional observation weights
#' @param lod limit of detection on the response scale
#' @noRd
.impute_limma_data <- function(expr_matrix, weights, lod) {
  na_mask <- is.na(expr_matrix)
  expr_imputed <- expr_matrix
  expr_imputed[na_mask] <- lod

  weights_imputed <- weights
  if (is.matrix(weights_imputed)) {
    # a value entered at the LOD counts as a typical observation of its protein, the harmonic mean of its observed
    # weights, whatever the scale of the weights
    typical <- 1 / rowMeans(1 / replace(weights_imputed, na_mask, NA), na.rm = TRUE)
    weights_imputed[na_mask] <- typical[row(weights_imputed)[na_mask]]
  }
  list(
    expression = expr_imputed,
    weights = weights_imputed
  )
}

#' Fit an expression matrix and retain its observation weights
#' @param expression feature-by-sample response matrix
#' @param design sample-by-coefficient design matrix
#' @param weights observation or sample weights, or NULL
#' @noRd
.fit_limma <- function(expression, design, weights = NULL) {
  list(
    fit = limma::lmFit(expression, design, weights = weights),
    weights = if (is.null(weights)) NULL else limma::asMatrixWeights(weights, dim(expression))
  )
}

#' Shared body of the build_model_limma* builders. `fit_fun(expression, design, weights = )` fits the
#'
#' expression matrix. With `impute = TRUE`, proteins with NA coefficients are refit on LOD-imputed data
#' and get the variance borrowed from the successful fits.
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param strategy modelling strategy
#' @param model_name model identity stored in output
#' @param fit_fun function fitting an expression matrix on a design matrix
#' @param impute refit proteins with non-estimable coefficients at the LOD
#' @param lod limit of detection on the response scale
#' @param df_method use observed or borrowed residual degrees of freedom
#' @noRd
.build_model_limma_core <- function(
  lfqdata,
  strategy,
  model_name,
  fit_fun,
  impute = FALSE,
  lod = NULL,
  df_method = "observed"
) {
  .assert_model_input(lfqdata)
  setup <- .lfqdata_to_elist(lfqdata, strategy$formula)
  weights <- .resolve_weights(lfqdata, strategy, setup$annotation)
  # limma's warnings go to the model's provenance; proteins with NA coefficients are recorded there as singular
  # fits (and refit with impute = TRUE)
  captured <- .fit_capturing_warnings(fit_fun, setup$expr_matrix, setup$design, weights = weights)
  fitted <- captured$fit
  fit <- fitted$fit
  observed <- is.finite(setup$expr_matrix)
  if (!is.null(weights)) {
    input_weights <- limma::asMatrixWeights(weights, dim(setup$expr_matrix))
    observed <- observed & is.finite(input_weights) & input_weights > 0
  }
  failed <- if (impute) which(rowSums(is.na(fit$coefficients)) > 0) else integer(0)
  if (length(failed) == 0) {
    model <- .new_model_limma(fit, setup, strategy, model_name, setup$expr_matrix, fitted$weights, observed)
    return(.record_limma_fits(model, setup, lfqdata, strategy, fit_warnings = captured$warnings))
  }

  lod <- .resolve_lod(lod, lfqdata)
  borrowed <- compute_borrowed_variance_limma(fit)
  imputed <- .impute_limma_data(setup$expr_matrix, weights, lod)
  fitted_lod <- fit_fun(imputed$expression, setup$design, weights = imputed$weights)
  fit_lod <- fitted_lod$fit
  # shift of the refit coefficients per unit shift of their LOD cells, with the weights of the LOD fit
  lod_cells <- array(0, dim(setup$expr_matrix), dimnames(setup$expr_matrix))
  lod_cells[failed, ] <- is.na(setup$expr_matrix[failed, , drop = FALSE])
  lod_shift <- limma::lmFit(lod_cells, setup$design, weights = fitted_lod$weights)$coefficients
  lod_shift[-failed, ] <- 0
  lod_spread <- .resolve_lod_spread(lod, lfqdata)
  fit$coefficients[failed, ] <- fit_lod$coefficients[failed, ]
  fit$stdev.unscaled[failed, ] <- fit_lod$stdev.unscaled[failed, ]
  fit$sigma[failed] <- borrowed$sigma
  fit$Amean[failed] <- fit_lod$Amean[failed]
  if (df_method == "observed") {
    fit$df.residual[failed] <- pmax(rowSums(!is.na(setup$expr_matrix))[failed] - ncol(setup$design), 1)
  } else {
    fit$df.residual[failed] <- borrowed$df
  }
  E <- setup$expr_matrix
  E[failed, ] <- imputed$expression[failed, ]
  if (!is.null(fitted$weights)) {
    fitted$weights[failed, ] <- fitted_lod$weights[failed, ]
  }
  model <- .new_model_limma(
    fit,
    setup,
    strategy,
    model_name,
    E,
    fitted$weights,
    observed,
    imputed_proteins = setup$rowdata[failed, setup$feature_id[1], drop = TRUE],
    lod_shift = lod_shift,
    lod_spread = lod_spread
  )
  .record_limma_fits(
    model,
    setup,
    lfqdata,
    strategy,
    refit = failed,
    fit_warnings = captured$warnings,
    settings = list(lod = lod, lod_spread = lod_spread)
  )
}

#' Start the record of a limma model and record its per-protein outcomes, then report them
#'
#' Rows with NA coefficients (a factor level without observations) are singular fits, as in build_model();
#' refit rows were imputed at the LOD; NA responses of the other rows are dropped by lmFit.
#' @param model ModelLimma
#' @param setup matrix data and metadata returned by .lfqdata_to_elist
#' @param lfqdata the LFQData the model was fitted on
#' @param strategy the limma strategy
#' @param refit row indices refit at the limit of detection
#' @param fit_warnings warning texts limma raised while fitting all proteins; failures unless rows are singular
#' @param settings further arguments of the build_model step (the LOD and its spread of a refit)
#' @noRd
.record_limma_fits <- function(
  model,
  setup,
  lfqdata,
  strategy,
  refit = integer(0),
  fit_warnings = character(0),
  settings = list()
) {
  .add_model_step(model, strategy, list(lfqdata$get_record()), settings = settings)
  log <- model$get_record()
  ids <- .key_ids(setup$rowdata, setup$feature_id)
  singular <- rowSums(is.na(model$fit$coefficients)) > 0
  log$record("fit singular", ids[singular], "coefficients not estimable (Partial NA coefficients)")
  # lmFit warns about the rows with NA coefficients, recorded as singular fits or refit at the LOD; a warning without
  # such rows concerns the matrix fit of all features
  if (!any(singular) && length(refit) == 0L) {
    for (w in unique(fit_warnings)) {
      log$record("fit warning", ids, paste0("limma: ", w))
    }
  }
  log$record(
    "features imputed",
    ids[refit],
    "refit at the limit of detection: fit failed, singular or missing a group; missing responses imputed at the LOD"
  )
  n_dropped <- rowSums(is.na(setup$expr_matrix))
  n_dropped[refit] <- 0
  log$record(
    "responses dropped",
    ids[n_dropped > 0],
    "NA response (missing observation) left out of the fit",
    n = sum(n_dropped)
  )
  log$report()
  model
}

#' Multiply vooma precision weights by external observation or sample weights
#' @param vooma_weights matrix of abundance-dependent precision weights
#' @param external_weights optional external observation or sample weights
#' @noRd
.combine_vooma_weights <- function(vooma_weights, external_weights) {
  if (is.null(external_weights)) {
    return(vooma_weights)
  }
  if (is.matrix(external_weights)) {
    return(vooma_weights * external_weights)
  }
  vooma_weights *
    rep(
      external_weights,
      each = nrow(vooma_weights)
    )
}

#' Plot the abundance-dependent residual standard deviation trend
#' @param mean_expression mean log expression per protein
#' @param sigma residual standard deviations
#' @param lowess_trend smoothed abundance-variance trend
#' @noRd
.plot_vooma_trend <- function(mean_expression, sigma, lowess_trend) {
  graphics::plot(
    mean_expression,
    sigma,
    xlab = "Average log2 expression",
    ylab = expression(sqrt(sigma)),
    main = "vooma: Mean-variance trend",
    pch = 16,
    cex = 0.3
  )
  graphics::lines(lowess_trend, col = "red", lwd = 2)
}

#' Fit limma with precision weights from an abundance-variance trend
#' @param expression numeric feature-by-sample expression matrix
#' @param design sample-by-coefficient design matrix
#' @param weights optional observation weights
#' @param span smoothing span for the variance trend
#' @param plot draw the fitted variance trend
#' @noRd
.fit_vooma <- function(
  expression,
  design,
  weights,
  span,
  plot
) {
  preliminary_fit <- limma::lmFit(
    expression,
    design,
    weights = weights
  )
  mean_expression <- preliminary_fit$Amean
  sigma <- sqrt(preliminary_fit$sigma)
  # proteins without residual degrees of freedom have no standard deviation; lowess would take the NA in
  finite <- is.finite(sigma) & is.finite(mean_expression)
  lowess_trend <- stats::lowess(
    mean_expression[finite],
    sigma[finite],
    f = span
  )
  trend_function <- stats::approxfun(
    lowess_trend,
    rule = 2,
    ties = list("ordered", mean)
  )
  # an empty group leaves aliased (NA) coefficients; with them as 0 the fitted values of the observed samples are
  # those of every solution, and the other samples carry no observation
  coefficients <- preliminary_fit$coefficients
  coefficients[is.na(coefficients)] <- 0
  fitted_values <- coefficients %*% t(preliminary_fit$design)
  vooma_weights <- 1 / trend_function(fitted_values)^4
  dim(vooma_weights) <- dim(fitted_values)

  if (plot) {
    .plot_vooma_trend(
      mean_expression,
      sigma,
      lowess_trend
    )
  }
  .fit_limma(
    expression,
    design,
    weights = .combine_vooma_weights(
      vooma_weights,
      weights
    )
  )
}


# build_model_limma -----

#' Build limma model from LFQData
#'
#' Analogous to \code{\link{build_model}} but uses limma's matrix-based pipeline.
#' Takes an LFQData object and a strategy from \code{strategy_limma},
#' pivots data to wide format, fits with \code{\link[limma]{lmFit}}, and returns
#' a \code{ModelLimma} object.
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param strategy output of \code{strategy_limma}
#' @param model_name name of model (default from strategy)
#' @return a \code{ModelLimma} object
#' @examples
#'
#' istar <- sim_lfq_data(n_proteins = 50)
#' lProt <- LFQData$new(istar$data, istar$config)
#' lProt$rename_response("transformedIntensity")
#'
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod_limma <- build_model_limma(lProt, strat)
#' mod_limma$get_coefficients()
#'
#' @noRd
build_model_limma <- function(lfqdata, strategy, model_name = strategy$model_name) {
  .build_model_limma_core(lfqdata, strategy, model_name, .fit_limma)
}


# build_model_limma_impute -----

#' Build limma model with LOD imputation for failed proteins
#'
#' Analogous to \code{build_model_impute} but for limma's matrix-based
#' pipeline. Fits all proteins with \code{\link[limma]{lmFit}}, identifies
#' proteins with NA coefficients (typically from entire missing groups), imputes
#' their missing values with the limit of detection (LOD), refits, and replaces
#' the variance with a borrowed estimate from successful proteins.
#'
#' The LOD imputation gives plausible coefficients (fold change direction),
#' while the borrowed sigma and corrected degrees of freedom ensure that
#' inference is not artificially precise from the constant imputation.
#'
#' @param lfqdata an \code{\link{LFQData}} object (aggregated to protein level)
#' @param strategy output of \code{strategy_limma}
#' @param model_name name of model (default: strategy name + "Imputed")
#' @param lod numeric limit of detection; if NULL, auto-computed from data
#'   via \code{\link{MissingHelpers}}
#' @param df_method how to set degrees of freedom for imputed proteins:
#'   \code{"observed"} (default) uses \code{max(n_observed - p, 1)} where
#'   \code{n_observed} counts only non-missing values;
#'   \code{"borrowed"} uses the median df from successful fits
#' @return a \code{ModelLimma} object with a hybrid fit
#' @examples
#' istar <- sim_lfq_data(n_proteins = 50, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#'
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod <- build_model_limma_impute(lfqdata, strat)
#' mod$get_coefficients()
#'
#' @noRd
build_model_limma_impute <- function(
  lfqdata,
  strategy,
  model_name = paste0(strategy$model_name, "Imputed"),
  lod = NULL,
  df_method = c("observed", "borrowed")
) {
  df_method <- match.arg(df_method)
  .build_model_limma_core(lfqdata, strategy, model_name, .fit_limma, impute = TRUE, lod = lod, df_method = df_method)
}


# build_model_limma_voom -----

#' Build limma model with vooma precision weights (proteomics)
#'
#' Estimates observation-level precision weights from a mean-variance trend
#' (vooma) and fits a weighted least squares model via \code{\link[limma]{lmFit}}.
#' For proteomics data that is already log2-transformed.
#'
#' @details
#' The weights follow \code{\link[limma]{vooma}} (Law et al. 2014, \doi{10.1186/gb-2014-15-2-r29}):
#' \enumerate{
#'   \item a preliminary \code{lmFit()} gives the residual standard deviation \eqn{s_g} of each protein;
#'   \item a lowess trend \eqn{f} (span \code{span}) of \eqn{\sqrt{s_g}} against the mean log2 intensity is
#'     evaluated at each fitted value \eqn{\hat{y}_{gj}};
#'   \item since \eqn{f^4} estimates the variance, the precision weight is \eqn{w_{gj} = 1 / f(\hat{y}_{gj})^4},
#'     and the final fit is weighted least squares followed by \code{eBayes()}.
#' }
#' The data are already on the log2 scale, so there is no library-size term. With \code{weights = NULL} and complete
#' data the fit equals \code{limma::vooma()} followed by \code{limma::lmFit()}. In designs with group factors only, all
#' samples of a group share one weight: fold changes equal those of unweighted limma, while standard errors and
#' p-values change.
#'
#' External weights \eqn{n_{gj}} (\code{strategy$weights}, e.g. the \code{nr_children} column, the number of peptides
#' per protein and sample) go beyond \code{vooma()}, which takes none. If a protein intensity averages \eqn{n_{gj}}
#' peptide measurements with independent errors, its variance is \eqn{\sigma^2_g / n_{gj}}. The preliminary fit
#' therefore uses \eqn{n_{gj}} as weights, so the trend is estimated from weighted residuals, and the final fit uses
#' \eqn{n_{gj} w_{gj}}. Only the relative size of \eqn{n_{gj}} matters: a constant weight gives the same result as
#' none. \code{deqms_voom} uses no external weights, because DEqMS already moderates by the peptide count.
#'
#' @param lfqdata an \code{\link{LFQData}} object (aggregated to protein level)
#' @param strategy output of \code{strategy_limma}
#' @param model_name name of model (default from strategy)
#' @param span lowess smoother span for mean-variance trend (default 0.5)
#' @param plot logical; if TRUE, plot the mean-variance trend
#' @return a \code{ModelLimma} object
#' @examples
#'
#' istar <- sim_lfq_data(n_proteins = 50)
#' lProt <- LFQData$new(istar$data, istar$config)
#' lProt$rename_response("transformedIntensity")
#'
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod <- build_model_limma_voom(lProt, strat)
#' mod$get_coefficients()
#'
#' @noRd
build_model_limma_voom <- function(
  lfqdata,
  strategy,
  model_name = strategy$model_name,
  span = 0.5,
  plot = FALSE
) {
  fit_vooma <- function(expression, design, weights) .fit_vooma(expression, design, weights, span, plot)
  .build_model_limma_core(lfqdata, strategy, model_name, fit_vooma)
}


# build_model_limma_voom_impute -----

#' Build limma-voom model with LOD imputation for failed proteins
#'
#' Combines vooma precision weights with LOD imputation for proteins that have
#' entire missing groups (NA coefficients). Mirrors
#' \code{build_model_limma_impute} but uses vooma weights.
#'
#' @param lfqdata an \code{\link{LFQData}} object (aggregated to protein level)
#' @param strategy output of \code{strategy_limma}
#' @param model_name name of model (default: strategy name + "Imputed")
#' @param lod numeric limit of detection; if NULL, auto-computed from data
#' @param df_method how to set degrees of freedom for imputed proteins:
#'   \code{"observed"} (default) uses \code{max(n_observed - p, 1)};
#'   \code{"borrowed"} uses the median df from successful fits
#' @param span lowess smoother span for vooma trend (default 0.5)
#' @param plot logical; if TRUE, plot the mean-variance trend
#' @return a \code{ModelLimma} object with a hybrid fit
#' @examples
#' istar <- sim_lfq_data(n_proteins = 50, weight_missing = 0.5)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#'
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod <- build_model_limma_voom_impute(lfqdata, strat)
#' mod$get_coefficients()
#'
#' @noRd
build_model_limma_voom_impute <- function(
  lfqdata,
  strategy,
  model_name = paste0(strategy$model_name, "Imputed"),
  lod = NULL,
  df_method = c("observed", "borrowed"),
  span = 0.5,
  plot = FALSE
) {
  df_method <- match.arg(df_method)
  fit_vooma <- function(expression, design, weights) .fit_vooma(expression, design, weights, span, plot)
  .build_model_limma_core(lfqdata, strategy, model_name, fit_vooma, impute = TRUE, lod = lod, df_method = df_method)
}


# ModelLimma -----

#' R6 class representing a limma modelling result
#'
#' Same API as \code{Model}: \code{get_coefficients()}, \code{coef_histogram()}, \code{coef_volcano()}.
#'
#' @return An R6 class generator.
#' @examples
#'
#' istar <- sim_lfq_data(n_proteins = 50)
#' lProt <- LFQData$new(istar$data, istar$config)
#' lProt$rename_response("transformedIntensity")
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod <- build_model_limma(lProt, strat)
#'
#' coeffs <- mod$get_coefficients()
#' head(coeffs)
#' mod$coef_histogram()
#' mod$coef_volcano()
#'
#' @noRd
ModelLimma <- R6::R6Class(
  "ModelLimma",
  inherit = ModelInterface,
  public = list(
    #' @field fit limma MArrayLM object from lmFit
    fit = NULL,
    #' @field E response matrix used for the stored coefficients
    E = NULL,
    #' @field weights observation-weight matrix or NULL
    weights = NULL,
    #' @field observed logical matrix identifying responses observed before imputation
    observed = NULL,
    #' @field annotation sample table in response-matrix column order
    annotation = NULL,
    #' @field formula fitted model formula, including the response
    formula = NULL,
    #' @field feature_id protein ID column name(s)
    feature_id = character(),
    #' @field model_name model name
    model_name = character(),
    #' @field rowdata protein ID mapping from to_wide()$rowdata
    rowdata = NULL,
    #' @field trend passed to eBayes
    trend = FALSE,
    #' @field robust passed to eBayes
    robust = FALSE,
    #' @field dummy_model one fitted lm for linfct extraction
    dummy_model = NULL,
    #' @field imputed_proteins character vector of bare protein ids (matching
    #'   the first feature column in \code{rowdata}) that were rescued via LOD
    #'   imputation. \code{ContrastsLimma$get_contrasts()} reads this to
    #'   tag refit rows with \code{estimate_type = "lod_imputed"} so the
    #'   rescue is visible downstream. Empty for builders that do not
    #'   impute.
    imputed_proteins = character(0),
    #' @field lod_shift matrix, one row per protein and one column per coefficient: the shift of a refit protein's
    #'   coefficients per unit shift of its LOD cells; 0 for the other proteins. NULL without refit
    lod_shift = NULL,
    #' @field lod_spread tau, the spread of the values near the LOD: the LOD cells of a refit protein share an error
    #'   of this standard deviation
    lod_spread = 0,
    #' @description
    #' initialize ModelLimma
    #' @param fit limma MArrayLM from lmFit
    #' @param feature_id protein ID column name(s)
    #' @param model_name model name
    #' @param rowdata protein ID mapping
    #' @param trend passed to eBayes
    #' @param robust passed to eBayes
    #' @param dummy_model one fitted lm for linfct extraction
    #' @param imputed_proteins character vector of LOD-rescued protein ids
    #' @param E,weights,observed,annotation,formula retained fitted inputs; see the corresponding fields
    #' @param lod_shift,lod_spread see the corresponding fields
    initialize = function(
      fit,
      feature_id,
      model_name,
      rowdata,
      trend = FALSE,
      robust = FALSE,
      dummy_model = NULL,
      imputed_proteins = character(0),
      E = NULL,
      weights = NULL,
      observed = NULL,
      annotation = NULL,
      formula = NULL,
      lod_shift = NULL,
      lod_spread = 0
    ) {
      self$fit <- fit
      self$feature_id <- feature_id
      self$model_name <- model_name
      self$rowdata <- rowdata
      self$trend <- trend
      self$robust <- robust
      self$dummy_model <- dummy_model
      self$imputed_proteins <- imputed_proteins
      self$E <- E
      self$weights <- weights
      self$observed <- observed
      self$annotation <- annotation
      self$formula <- formula
      self$lod_shift <- lod_shift
      self$lod_spread <- lod_spread
    },
    #' @description
    #' return model coefficient table in long format
    #' @return data.frame
    get_coefficients = function() {
      fit_eb <- limma::eBayes(self$fit, trend = self$trend, robust = self$robust)

      coef_mat <- fit_eb$coefficients
      se_mat <- fit_eb$stdev.unscaled * fit_eb$s2.post^0.5
      t_mat <- fit_eb$t
      p_mat <- fit_eb$p.value

      ncoef <- ncol(coef_mat)
      coef_names <- colnames(coef_mat)
      ngenes <- nrow(coef_mat)

      res_list <- vector("list", ncoef)
      for (j in seq_len(ncoef)) {
        df_j <- self$rowdata
        df_j$term <- coef_names[j]
        df_j$estimate <- coef_mat[, j]
        df_j$std.error <- se_mat[, j]
        df_j$statistic <- t_mat[, j]
        df_j$p.value <- p_mat[, j]
        res_list[[j]] <- df_j
      }
      result <- dplyr::bind_rows(res_list)
      result
    }
  ),
  private = list(
    volcano_colour = NULL,
    volcano_prefix = "Coef_VolcanoPlot_"
  )
)


# ContrastsLimma -----

#' Linear functions of each protein's coefficients, from the design rows of its own fit
#'
#' `limma::contrasts.fit()` uses one coefficient correlation for all proteins, exact only for complete and equally
#' weighted rows, and does not check estimability: with an empty reference group the remaining coefficients change
#' meaning. Here each protein's estimable linear functions are evaluated on its coefficients (aliased ones as 0, a
#' solution of the normal equations), with unscaled standard deviations from its observed, weighted design rows.
#' @param model ModelLimma
#' @param linfct linear functions, one row each, columns in design order
#' @return list of matrices `estimate` and `stdev_unscaled`, one row per protein and one column per row of `linfct`,
#'   NA where the function is not estimable
#' @noRd
.limma_protein_contrasts <- function(model, linfct) {
  design <- model$fit$design
  coefficients <- model$fit$coefficients
  coefficients[is.na(coefficients)] <- 0
  weights <- if (is.null(model$weights)) array(1, dim(model$E)) else model$weights
  used <- is.finite(model$E) & is.finite(weights) & weights > 0
  estimate <- coefficients %*% t(linfct)
  batched <- .batched_linfct_sd(ifelse(used, weights, 0), design, linfct)
  stdev_unscaled <- array(batched$sd, dim(estimate), dimnames(estimate))
  # a protein without full rank lacks a group: its QR decides which functions it estimates
  for (i in which(!batched$full_rank)) {
    rows <- used[i, ]
    decomposition <- qr(design[rows, , drop = FALSE] * sqrt(weights[i, rows]))
    estimable <- .estimable_linfct(linfct, decomposition)
    estimate[i, !estimable] <- NA
    stdev_unscaled[i, ] <- NA
    if (any(estimable)) {
      stdev_unscaled[i, estimable] <- .linfct_unscaled_sd(linfct[estimable, , drop = FALSE], decomposition)
    }
  }
  list(estimate = estimate, stdev_unscaled = stdev_unscaled)
}

#' Unscaled standard deviations of linear functions for all proteins at once: ||L^-1 l||, L the Cholesky factor of
#' a protein's weighted cross-product matrix X'WX
#'
#' Each protein's p x p matrices are one row, entry (a, b) in column a + p (b - 1), so the factorisation loops over the
#' p columns, not over the proteins. A pivot below the squared rank tolerance of `qr()` marks a protein without full
#' rank; its standard deviations are not valid.
#' @param weights proteins x samples, 0 for samples a protein does not use
#' @param design samples x p design matrix
#' @param linfct linear functions, one row each, columns in design order
#' @param tol rank tolerance of `qr()`
#' @return list of `sd` (proteins x linear functions) and `full_rank` (per protein)
#' @noRd
.batched_linfct_sd <- function(weights, design, linfct, tol = 1e-7) {
  p <- ncol(design)
  entry <- function(a, b) a + p * (b - 1)
  cross <- weights %*% (design[, rep(seq_len(p), times = p), drop = FALSE] * design[, rep(seq_len(p), each = p)])
  chol_l <- matrix(0, nrow(cross), p * p)
  full_rank <- rep(TRUE, nrow(cross))
  for (j in seq_len(p)) {
    earlier <- seq_len(j - 1)
    pivot <- cross[, entry(j, j)] - rowSums(chol_l[, entry(j, earlier), drop = FALSE]^2)
    full_rank <- full_rank & pivot > tol^2 * cross[, entry(j, j)]
    pivot[!full_rank] <- 1
    chol_l[, entry(j, j)] <- sqrt(pivot)
    for (i in seq_len(p - j) + j) {
      products <- chol_l[, entry(i, earlier), drop = FALSE] * chol_l[, entry(j, earlier), drop = FALSE]
      chol_l[, entry(i, j)] <- (cross[, entry(i, j)] - rowSums(products)) / chol_l[, entry(j, j)]
    }
  }
  sd <- apply(linfct, 1, function(l) {
    z <- matrix(0, nrow(cross), p)
    for (j in seq_len(p)) {
      earlier <- seq_len(j - 1)
      z[, j] <- (l[j] - rowSums(chol_l[, entry(j, earlier), drop = FALSE] * z[, earlier, drop = FALSE])) /
        chol_l[, entry(j, j)]
    }
    sqrt(rowSums(z^2))
  })
  list(sd = matrix(sd, nrow = nrow(cross)), full_rank = full_rank)
}

#' Limma-based contrasts (direct limma pipeline)
#'
#' Uses limma's \code{contrasts.fit} + \code{eBayes} pipeline directly,
#' rather than fitting per-protein lm models and then moderating.
#' Inherits from \code{\link{ContrastsInterface}} with the same API as
#' \code{Contrasts}.
#'
#' Each protein's contrasts and their unscaled standard errors are computed from the design rows of its own fit
#' (observed samples, with their weights), where \code{contrasts.fit} uses one approximation for all proteins.
#' Contrasts a protein cannot estimate, e.g. with an empty group, are \code{NA}; the others equal the differences of
#' its fitted group means.
#'
#' @return An R6 class generator.
#' @examples
#'
#' istar <- sim_lfq_data(n_proteins = 50)
#' lProt <- LFQData$new(istar$data, istar$config)
#' lProt$rename_response("transformedIntensity")
#'
#' strat <- strategy_limma("transformedIntensity ~ group_")
#' mod_limma <- build_model_limma(lProt, strat)
#'
#' Contr <- c("dil.b_vs_a" = "group_A - group_Ctrl")
#' contr_limma <- ContrastsLimma$new(mod_limma, Contr)
#' res <- contr_limma$get_contrasts()
#' head(res)
#' stopifnot(all(c("estimate", "FDR", "p.value", "statistic") %in% colnames(res)))
#'
#' # Compare with prolfqua's own pipeline
#' modelFunction <- strategy_lm("transformedIntensity ~ group_")
#' mod <- build_model(lProt, modelFunction)
#' contr_prolfqua <- Contrasts$new(mod, Contr)
#' res_prolfqua <- contr_prolfqua$get_contrasts()
#'
#' # fold changes should be very similar
#' merged <- dplyr::inner_join(
#'   dplyr::select(res, protein_Id, diff_limma = estimate),
#'   dplyr::select(res_prolfqua, protein_Id, diff_prolfqua = estimate),
#'   by = "protein_Id")
#' stopifnot(cor(merged$diff_limma, merged$diff_prolfqua, use = "complete.obs") > 0.99)
#'
#' # Plotter works
#' pl <- contr_limma$get_plotter()
#'
#' # to_wide works
#' wide <- contr_limma$to_wide()
#' head(wide)
#'
#' # merge_contrasts_results works
#' Contr2 <- c("dil.b_vs_a" = "group_A - group_Ctrl")
#' imp <- ContrastsLMImputeFacade$new(lProt, "~ group_", Contr2)$contrast
#' merged_res <- merge_contrasts_results(contr_limma, imp)
#'
#' @noRd
ContrastsLimma <- R6::R6Class(
  "ContrastsLimma",
  inherit = ContrastsInterface,
  public = list(
    #' @field model ModelLimma object
    model = NULL,
    #' @field contrasts named character vector of contrasts
    contrasts = character(),
    #' @field model_name model name
    model_name = character(),
    #' @field feature_id columns with feature_id (proteinID)
    feature_id = character(),
    #' @field p.adjust function to adjust p-values
    p.adjust = NULL,
    #' @field contrast_result cached contrast results
    contrast_result = NULL,
    #' @field eBayes logical, apply limma eBayes moderation (default TRUE).
    #'   Set to FALSE to return raw/unmoderated statistics, e.g. for downstream
    #'   DEqMS moderation via \code{ContrastsModeratedDEqMS}.
    eBayes = TRUE,
    #' @description
    #' initialize ContrastsLimma
    #' @param model a \code{ModelLimma} object
    #' @param contrasts named character vector of contrasts
    #' @param p.adjust function to adjust p-values
    #' @param model_name name of the contrast method
    #' @param eBayes logical, apply limma eBayes moderation (default TRUE).
    #'   Set to FALSE to return raw/unmoderated statistics suitable for
    #'   wrapping with \code{ContrastsModeratedDEqMS}.
    initialize = function(model, contrasts, p.adjust = prolfqua::adjust_p_values, model_name = NULL, eBayes = TRUE) {
      self$model <- model
      self$contrasts <- contrasts
      self$feature_id <- model$feature_id
      self$eBayes <- eBayes
      self$model_name <- model_name %||% if (eBayes) "limma" else "limma_raw"
      self$p.adjust <- p.adjust
    },
    #' @description
    #' get both sides of contrasts
    get_contrast_sides = function() {
      parse_contrast_sides(self$contrasts)
    },
    #' @description
    #' get linear functions from contrasts
    #' @param global ignored; kept for compatibility with `Contrasts$get_linfct(global = )`
    #' @param avg logical, also compute avg_abundance linfct
    get_linfct = function(global = TRUE, avg = TRUE) {
      linfct <- .linfct(self$model$dummy_model, self$contrasts, avg = avg)
      linfct
    },
    #' @description
    #' get table with contrast estimates via limma pipeline
    #' @param all ignored; kept for the `ContrastsInterface` signature. The result always has the same columns
    #' @return data.frame with contrasts
    get_contrasts = function(all = FALSE) {
      if (!is.null(self$contrast_result)) {
        return(self$contrast_result)
      }

      # linfct_a: rows = contrasts and their avg_ counterparts (for avg_abundance), cols = model coefficients
      linfct_a <- self$get_linfct()
      diff_names <- names(self$contrasts)
      avg_names <- paste0("avg_", diff_names)

      # Transpose for limma: rows = coefficients, cols = contrasts
      contrast_matrix <- t(linfct_a[diff_names, , drop = FALSE])

      # limma pipeline: contrasts.fit, optionally + eBayes; estimates and unscaled standard errors from each protein's
      # own design rows
      exact <- .limma_protein_contrasts(self$model, linfct_a)
      fit2 <- limma::contrasts.fit(self$model$fit, contrast_matrix)
      fit2$coefficients <- exact$estimate[, diff_names, drop = FALSE]
      fit2$stdev.unscaled <- exact$stdev_unscaled[, diff_names, drop = FALSE]
      # proteins without residual variance stay out of the eBayes prior; their tests are set to NA below
      zero <- .zero_residual_variance(fit2$sigma, self$model$fit$Amean)
      # without any variance there is no eBayes prior; the raw branch runs and the tests are set to NA below
      moderate <- self$eBayes && !all(zero | is.na(fit2$sigma))
      df_unmoderated <- fit2$df.residual
      # variance of each contrast from the unknown level of a refit protein's LOD cells; not moderated
      lod_variance <- array(0, dim(fit2$coefficients))
      if (!is.null(self$model$lod_shift)) {
        lod_variance <- self$model$lod_spread^2 *
          (self$model$lod_shift %*% contrast_matrix[colnames(self$model$lod_shift), , drop = FALSE])^2
      }

      if (moderate) {
        # without residual variance, a protein adds neither to the prior nor to the pooled degrees of freedom that cap
        # the total degrees of freedom of the others
        fit2$sigma[zero] <- NA
        fit2$df.residual[zero] <- 0
        # a borrowed sigma has no degrees of freedom of its own: its posterior is the prior
        refit <- self$model$rowdata[[self$feature_id[1]]] %in% self$model$imputed_proteins
        fit2$df.residual[refit] <- 0
        fit2 <- limma::eBayes(fit2, trend = self$model$trend, robust = self$model$robust)
      }

      # avg_abundance: the avg_ linear functions of each protein (rows = proteins)
      avg_vals <- exact$estimate[, avg_names, drop = FALSE]

      # Extract results per contrast
      res_list <- vector("list", length(diff_names))
      for (i in seq_along(diff_names)) {
        df_i <- self$model$rowdata
        df_i$contrast <- diff_names[i]

        if (moderate) {
          tt <- limma::topTable(fit2, coef = i, number = Inf, sort.by = "none", confint = TRUE)
          df_i$estimate <- tt$logFC
          df_i$std.error.unmoderated <- sqrt((fit2$sigma * fit2$stdev.unscaled[, i])^2 + lod_variance[, i])
          df_i$df.unmoderated <- df_unmoderated
          df_i$std.error <- sqrt(fit2$s2.post) * fit2$stdev.unscaled[, i]
          df_i$statistic <- tt$t
          df_i$p.value <- tt$P.Value
          df_i$sigma <- sqrt(fit2$s2.post)
          df_i$df <- fit2$df.total
          df_i$conf.low <- tt$CI.L
          df_i$conf.high <- tt$CI.R
          lod <- lod_variance[, i] > 0 & !is.na(df_i$estimate)
          if (any(lod)) {
            df_i$std.error[lod] <- sqrt(df_i$std.error[lod]^2 + lod_variance[lod, i])
            df_i$statistic[lod] <- df_i$estimate[lod] / df_i$std.error[lod]
            df_i$p.value[lod] <- 2 * stats::pt(abs(df_i$statistic[lod]), df = df_i$df[lod], lower.tail = FALSE)
            margin <- stats::qt(0.975, df = df_i$df[lod]) * df_i$std.error[lod]
            df_i$conf.low[lod] <- df_i$estimate[lod] - margin
            df_i$conf.high[lod] <- df_i$estimate[lod] + margin
          }
        } else {
          # Raw/unmoderated statistics from the contrasts.fit object
          sigma_raw <- fit2$sigma # per-protein residual SD
          df_raw <- fit2$df.residual # per-protein residual df
          diff_i <- fit2$coefficients[, i]
          se_i <- sqrt((sigma_raw * fit2$stdev.unscaled[, i])^2 + lod_variance[, i])
          t_raw <- diff_i / se_i
          # proteins without residual degrees of freedom get NA p-values and intervals
          df_test <- ifelse(df_raw > 0, df_raw, NA_real_)
          p_raw <- 2 * pt(abs(t_raw), df = df_test, lower.tail = FALSE)
          alpha <- 0.05
          prqt <- -qt(alpha / 2, df = df_test)

          df_i$estimate <- diff_i
          df_i$std.error <- se_i
          df_i$std.error.unmoderated <- se_i
          df_i$statistic <- t_raw
          df_i$p.value <- p_raw
          df_i$sigma <- sigma_raw
          df_i$df <- df_raw
          df_i$df.unmoderated <- df_raw
          df_i$conf.low <- diff_i - prqt * se_i
          df_i$conf.high <- diff_i + prqt * se_i
        }
        df_i$avg_abundance <- avg_vals[, i]
        res_list[[i]] <- df_i
      }
      contrast_result <- dplyr::bind_rows(res_list)
      contrast_result <- .na_zero_variance(contrast_result, rep(zero, length(diff_names)), self$feature_id)

      # Adjust p-values per contrast
      contrast_result <- self$p.adjust(contrast_result, column = "p.value", group_by_col = "contrast", newname = "FDR")
      contrast_result <- contrast_result |> dplyr::relocate("FDR", .after = "estimate")
      # Stamp model_name uniformly with the model identity. Refit proteins
      # (recorded as bare feature_id values on ModelLimma$imputed_proteins by
      # build_model_limma_impute and build_model_limma_voom_impute) are flagged
      # in the separate `estimate_type` column with "lod_imputed"; everything
      # else is "observed". Match on the primary feature_id column; no current
      # limma backend uses multi-key feature_ids.
      is_imputed <- contrast_result[[self$feature_id[1]]] %in% self$model$imputed_proteins
      contrast_result$estimate_type <- dplyr::if_else(is_imputed, "lod_imputed", "observed")
      contrast_result <- dplyr::mutate(contrast_result, model_name = self$model_name, .before = 1)
      contrast_result <- dplyr::relocate(contrast_result, "estimate_type", .after = "model_name")
      contrast_result <- dplyr::ungroup(contrast_result)
      self$contrast_result <- contrast_result

      .stop_if_missing_columns(contrast_result, super$column_description()$column_name, "return contrasts")
      contrast_result
    }
  )
)
