#' Test nested models per feature
#'
#' Compares two models from [build_model()] fitted on the same data, one nested in the other, for each feature (by
#' default each protein). This tests several coefficients at once, for example whether a factor with several levels
#' has any effect. The argument order does not matter: the model whose fixed-effect design lies in the column space
#' of the other is the reduced model. Without a reduced model, the complete model is compared with its intercept-only
#' model.
#'
#' The test depends on the two models:
#' \describe{
#'   \item{`"lm"` and `"lm"`}{F-test of the extra residual sum of squares, \eqn{F = ((RSS_0 - RSS_1) / q) / s^2},
#'     with \eqn{q} the difference in the number of estimable coefficients and \eqn{s^2} the residual variance of the
#'     complete model, compared with \eqn{F(q, n - p)}. It gives the p-values of `anova(reduced, complete)`. With
#'     `moderate = TRUE`, \eqn{s^2} is the posterior variance of [limma::squeezeVar()] over all complete fits, and the
#'     reference is \eqn{F(q, n - p + d_0)}, the moderated F-test of limma; the p-values then differ from
#'     `anova()`.}
#'   \item{`"lmer"` and `"lmer"`, same random effects}{likelihood ratio test (LRT) of the fixed effects. Both models
#'     are refitted by maximum likelihood (ML), \eqn{LR = 2 (\ell_1 - \ell_0)} is compared with \eqn{\chi^2(q)}, as
#'     in `anova()` of two `lmer` fits. The \eqn{\chi^2} reference is asymptotic and anti-conservative with few
#'     samples.}
#'   \item{`"lm"` and `"lmer"`, same fixed effects, one variance component}{LRT of the variance component. The
#'     variance is zero under the null hypothesis, on the boundary of its range, so \eqn{LR} follows a 50:50 mixture
#'     of \eqn{\chi^2(0)} and \eqn{\chi^2(1)}: the p-value is half the \eqn{\chi^2(1)} p-value (Self and Liang
#'     1987).}
#' }
#' Other pairs stop with an error: models that are not nested, `"lm"` and `"lmer"` that also differ in fixed effects
#' or by more than one variance component, `"lmer"` with different random effects, and `"rlm"` or `"rfit"` fits,
#' which have neither a likelihood nor an F-test of nested models.
#'
#' Features present in one model only, without a fit in either model, or with the same design in both models (for
#' example when missing values remove a factor level) are not tested; they are listed in [provenance()] and
#' reported in one message. Comparisons that fail keep their row with `NA` and are reported in a warning.
#'
#' @param complete,reduced models from [build_model()] with `method = "lm"` or `"lmer"`, fitted on the same data
#'   with the same weights.
#'   Without `reduced`, `complete` is compared with its intercept-only model, refitted to the same data with the
#'   same method, weights, controls and random effects: the test whether any fixed effect besides the intercept
#'   differs from zero. For a one-factor model this is the F-test of the factor.
#' @param moderate moderate the residual variance of the F-test with [limma::squeezeVar()]; ignored for the LRT
#' @param p.adjust function adjusting the p-values, called as `p.adjust(result, column = "p.value", group_by_col =
#'   character(0))`
#' @return a tibble with one row per feature: the feature columns, `test` (`"F"`, `"LRT"` or `"LRT_boundary"`),
#'   `statistic`, `df1`, `df2` (`NA` for the LRT), `p.value` and `FDR`, of class `prolfqua_nested_test`. Its last
#'   step in [settings()] lists the model names, the test and its reference distribution, whether models were
#'   refitted by ML, the moderation prior (`df.prior`, `var.prior`), the adjustment and the numbers of features
#'   tested and not tested; the steps before it are those of both models. [provenance()] lists the features not
#'   tested.
#' @references Self, S. G. and Liang, K.-Y. (1987). Asymptotic properties of maximum likelihood estimators and
#'   likelihood ratio tests under nonstandard conditions. Journal of the American Statistical Association, 82,
#'   605-610.
#' @examples
#' d2 <- sim_lfq_data(design = "two_factor", n_proteins = 50, with_missing = FALSE)
#' lfq2 <- LFQData$new(d2$data, d2$config)
#' mod_both <- build_model(lfq2, "~ Treatment + Background", method = "lm")
#' mod_treatment <- build_model(lfq2, "~ Treatment", method = "lm")
#' res <- nested_model_test(mod_both, mod_treatment)
#' head(res)
#' utils::tail(settings(res), 1)$args[[1]]$reference
#' # without `reduced`: does any fixed effect differ from zero?
#' head(nested_model_test(mod_both))
#' hist(res$p.value, breaks = 20)
#' @examplesIf requireNamespace("lme4", quietly = TRUE) && requireNamespace("lmerTest", quietly = TRUE)
#' # Does a random peptide effect improve the fit?
#' pep <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE)
#' lfq_pep <- LFQData$new(pep$data, pep$config)
#' mod_lmer <- build_model(lfq_pep, "~ group_ + (1 | peptide_Id)", method = "lmer")
#' mod_lm <- build_model(lfq_pep, "~ group_", method = "lm")
#' head(nested_model_test(mod_lmer, mod_lm))
#' @srrstats {G5.2, G5.2a} Each pair the test cannot handle stops with its own message (not nested, different
#'   observations, different weights, rlm/rfit, lm vs lmer differing in fixed effects); test-nested_model_test.R
#'   triggers each.
#' @srrstats {RE4.11} nested_model_test() returns the statistic, both degrees of freedom and the p-value of the
#'   F-test or LRT per feature, and records the test and reference distribution in its settings.
#' @family modelling
#' @export
nested_model_test <- function(complete, reduced = NULL, moderate = TRUE, p.adjust = adjust_p_values) {
  if (is.null(reduced) && inherits(complete, "Model")) {
    reduced <- .intercept_model(complete)
  }
  .check_nested_arguments(complete, reduced, moderate)
  test <- .nested_test_kind(complete, reduced)
  feature_id <- complete$feature_id
  # events are collected while testing and recorded once the step with the test settings exists
  not_tested <- list()

  fits_a <- .nested_fits(complete, "a")
  fits_b <- .nested_fits(reduced, "b")
  fits <- dplyr::inner_join(fits_a, fits_b, by = feature_id, relationship = "one-to-one")
  if (nrow(fits) == 0L) {
    abort_prolfqua("The models share no feature.")
  }
  one_model <- dplyr::bind_rows(
    dplyr::anti_join(fits_a, fits_b, by = feature_id),
    dplyr::anti_join(fits_b, fits_a, by = feature_id)
  )
  not_tested[["in one model only"]] <- .key_ids(one_model, feature_id)
  ids <- .unite_keys(fits, feature_id)
  usable <- fits$has_fit_a & fits$has_fit_b
  not_tested[["one of the models has no fit"]] <- ids[!usable]

  nesting <- rep(NA_character_, nrow(fits))
  nesting[usable] <- purrr::map2_chr(fits$fit_a[usable], fits$fit_b[usable], .nesting_relation)
  .abort_on_nesting(nesting, ids, "different observations", "The models were fitted to different observations")
  .abort_on_nesting(nesting, ids, "different weights", "The models were fitted with different weights")
  .abort_on_nesting(nesting, ids, "not nested", "Neither model is nested in the other")
  swap <- .nested_swap(test, nesting[usable], inherits(reduced$model_strategy, "StrategyLmer"))
  if (swap) {
    models <- list(complete = reduced, reduced = complete)
    fit1 <- fits$fit_b
    fit0 <- fits$fit_a
  } else {
    models <- list(complete = complete, reduced = reduced)
    fit1 <- fits$fit_a
    fit0 <- fits$fit_b
  }
  same_design <- usable & nesting == "equal" & test != "LRT_boundary"
  not_tested[["same design in both models: no parameter to test, e.g. a factor level without observations"]] <-
    ids[same_design]
  tested <- usable & !same_design

  result <- tibble::tibble(
    fits[feature_id],
    test = test,
    statistic = NA_real_,
    df1 = NA_real_,
    df2 = NA_real_,
    p.value = NA_real_
  )
  moderation <- NULL
  failed <- list()
  if (test == "F") {
    # the moderation prior uses every complete fit with a residual variance, as limma does; untested rows get NA
    f <- .nested_f_test(fit1[usable], fit0[usable], moderate)
    f$table[same_design[usable], ] <- NA
    result[usable, c("statistic", "df1", "df2", "p.value")] <- f$table
    moderation <- f$moderation
    not_tested[["no residual degrees of freedom: the complete model fits the data exactly"]] <-
      ids[usable][is.na(f$table$p.value) & !same_design[usable]]
  } else {
    lrt <- purrr::map2(fit1[tested], fit0[tested], .nested_lrt, boundary = test == "LRT_boundary")
    errors <- vapply(lrt, function(x) if (is.character(x)) x else NA_character_, character(1))
    ok <- is.na(errors)
    result[which(tested)[ok], c("statistic", "df1", "p.value")] <- dplyr::bind_rows(lapply(lrt[ok], as.list))
    for (reason in unique(errors[!ok])) {
      failed[[reason]] <- ids[tested][!ok & errors == reason]
    }
  }
  result <- p.adjust(result, column = "p.value", group_by_col = character(0))

  record <- Record$new()
  args <- list(
    complete = .model_settings(models$complete),
    reduced = .model_settings(models$reduced),
    test = test,
    reference = switch(
      test,
      F = if (moderate) "F(df1, df2), df2 = residual df + df.prior (moderated)" else "F(df1, df2)",
      LRT = "chi-squared(df1)",
      LRT_boundary = "50:50 mixture of chi-squared(0) and chi-squared(1)"
    ),
    ml_refit = test != "F",
    moderation = moderation,
    p.adjust = deparse(substitute(p.adjust)),
    n_tested = sum(!is.na(result$p.value)),
    n_not_tested = sum(is.na(result$p.value)) + nrow(one_model)
  )
  record$add_step("nested_model_test", args, inputs = list(complete$get_record(), reduced$get_record()))
  for (reason in names(not_tested)) {
    record$record("features not tested", not_tested[[reason]], reason)
  }
  for (reason in names(failed)) {
    record$record("comparison failed", failed[[reason]], reason)
  }
  record$report()
  .as_prolfqua_result(result, "prolfqua_nested_test", record)
}

#' Check the arguments of nested_model_test()
#' @param complete,reduced models from build_model()
#' @param moderate moderate the residual variance
#' @noRd
.check_nested_arguments <- function(complete, reduced, moderate) {
  if (!inherits(complete, "Model")) {
    abort_bad_argument("complete", "be a model from build_model()", not = class(complete)[1])
  }
  if (!inherits(reduced, "Model")) {
    abort_bad_argument("reduced", "be a model from build_model()", not = class(reduced)[1])
  }
  if (!(is.logical(moderate) && length(moderate) == 1L && !is.na(moderate))) {
    abort_bad_argument("moderate", "be TRUE or FALSE")
  }
  if (!identical(complete$feature_id, reduced$feature_id)) {
    abort_prolfqua(
      "The models have different feature IDs: ",
      paste(complete$feature_id, collapse = ", "),
      " and ",
      paste(reduced$feature_id, collapse = ", "),
      "."
    )
  }
}

#' Whether the second model is the complete one; stops when no model is nested in the other
#' @param test test of the pair
#' @param nesting nesting relation of each feature with fits in both models
#' @param reduced_is_lmer whether the second model is the lmer model
#' @noRd
.nested_swap <- function(test, nesting, reduced_is_lmer) {
  directions <- setdiff(unique(nesting), "equal")
  if (test == "LRT_boundary") {
    if (length(directions) > 0L) {
      abort_prolfqua(
        "The lm and lmer models differ in their fixed effects; nested_model_test() compares an lm with an lmer ",
        "only when they differ by one variance component."
      )
    }
    return(reduced_is_lmer)
  }
  if (length(directions) == 0L) {
    abort_prolfqua("The models have the same fixed effects; there is nothing to test.")
  }
  if (length(directions) > 1L) {
    abort_prolfqua("Which model is nested in the other differs between features.")
  }
  directions == "a_in_b"
}

#' Which test compares the two models; stops for pairs without a valid test
#' @param a,b models from build_model()
#' @return `"F"`, `"LRT"` or `"LRT_boundary"`
#' @noRd
.nested_test_kind <- function(a, b) {
  is_lm <- vapply(list(a, b), function(m) inherits(m$model_strategy, "StrategyLM"), logical(1))
  is_lmer <- vapply(list(a, b), function(m) inherits(m$model_strategy, "StrategyLmer"), logical(1))
  if (!all(is_lm | is_lmer)) {
    abort_prolfqua(
      "nested_model_test() compares models fitted with method \"lm\" or \"lmer\"; rlm and rfit fits have neither a ",
      "likelihood nor an F-test of nested models."
    )
  }
  if (all(is_lm)) {
    return("F")
  }
  random <- lapply(list(a, b), function(m) .random_terms(m$model_strategy$formula))
  if (all(is_lmer)) {
    if (!setequal(random[[1]], random[[2]])) {
      abort_prolfqua(
        "The lmer models have different random effects (",
        paste(random[[1]], collapse = ", "),
        " and ",
        paste(random[[2]], collapse = ", "),
        "); nested_model_test() tests fixed effects of lmer models with the same random effects."
      )
    }
    return("LRT")
  }
  lm_model <- list(a, b)[[which(is_lm)]]
  if (length(random[[which(is_lmer)]]) != 1L || !is.null(lm_model$model_strategy$weights)) {
    abort_prolfqua(
      "An lm and an lmer model can be compared only when the lmer model adds one random intercept term and the lm ",
      "has no weights."
    )
  }
  "LRT_boundary"
}

#' Random-effect terms of a model formula, e.g. `"1 | peptide_Id"`
#' @param formula model formula
#' @noRd
.random_terms <- function(formula) {
  grep("|", attr(stats::terms(formula), "term.labels"), fixed = TRUE, value = TRUE)
}

#' The intercept-only model of a model: same data, method, weights, controls and random effects
#' @param model model from build_model()
#' @return model from build_model(), fitted per feature to the data of `model`
#' @noRd
.intercept_model <- function(model) {
  strategy <- model$model_strategy$clone()
  rhs <- c("1", sprintf("(%s)", .random_terms(strategy$formula)))
  strategy$formula <- stats::reformulate(rhs, response = strategy$formula[[2]])
  strategy$model_name <- paste0(model$model_name, "_intercept")
  data <- tidyr::unnest(dplyr::ungroup(model$model_df)[c(model$feature_id, "data")], "data")
  .build_model_strategy(data, strategy, model$feature_id, inputs = list(model$get_record()))
}

#' Fits of a model with their feature columns
#' @param model model from build_model()
#' @param suffix suffix of the fit columns
#' @noRd
.nested_fits <- function(model, suffix) {
  df <- dplyr::ungroup(model$model_df)
  out <- df[model$feature_id]
  out[[paste0("fit_", suffix)]] <- df$linear_model
  out[[paste0("has_fit_", suffix)]] <- df$has_model_fit
  out
}

#' Fixed-effect design matrix of a fit
#' @param fit `lm` or `merMod`
#' @noRd
.fixed_design <- function(fit) {
  if (inherits(fit, "merMod")) lme4::getME(fit, "X") else stats::model.matrix(fit)
}

#' How the fixed-effect designs of two fits relate
#' @param fit_a,fit_b fits of one feature
#' @return `"equal"`, `"b_in_a"`, `"a_in_b"`, `"not nested"`, `"different observations"` or `"different weights"`
#' @noRd
.nesting_relation <- function(fit_a, fit_b) {
  xa <- .fixed_design(fit_a)
  xb <- .fixed_design(fit_b)
  if (nrow(xa) != nrow(xb)) {
    return("different observations")
  }
  # unweighted fits have no weights, which count as 1
  weights_a <- stats::weights(fit_a) %||% rep(1, nrow(xa))
  weights_b <- stats::weights(fit_b) %||% rep(1, nrow(xb))
  if (!isTRUE(all.equal(unname(weights_a), unname(weights_b)))) {
    return("different weights")
  }
  rank_a <- qr(xa)$rank
  rank_b <- qr(xb)$rank
  rank_ab <- qr(cbind(xa, xb))$rank
  if (rank_a == rank_ab && rank_b == rank_ab) {
    "equal"
  } else if (rank_a == rank_ab) {
    "b_in_a"
  } else if (rank_b == rank_ab) {
    "a_in_b"
  } else {
    "not nested"
  }
}

#' Stop when any feature has the given nesting relation, naming up to three features
#' @param nesting nesting relation per feature
#' @param ids feature IDs
#' @param relation relation to stop on
#' @param message error message
#' @noRd
.abort_on_nesting <- function(nesting, ids, relation, message) {
  hit <- !is.na(nesting) & nesting == relation
  if (any(hit)) {
    abort_prolfqua(message, ", e.g. for feature(s) ", paste(utils::head(ids[hit], 3), collapse = ", "), ".")
  }
}

#' F-test of nested lm fits, optionally with the moderated residual variance
#' @param fit1 complete fits
#' @param fit0 reduced fits
#' @param moderate moderate the residual variance
#' @return list with `table` (statistic, df1, df2, p.value) and `moderation` (moderate, df.prior, var.prior)
#' @noRd
.nested_f_test <- function(fit1, fit0, moderate) {
  rss1 <- vapply(fit1, stats::deviance, numeric(1))
  rss0 <- vapply(fit0, stats::deviance, numeric(1))
  df_resid <- vapply(fit1, stats::df.residual, numeric(1))
  df1 <- vapply(fit0, stats::df.residual, numeric(1)) - df_resid
  has_df <- df_resid > 0
  variance <- ifelse(has_df, rss1 / df_resid, NA_real_)
  df2 <- ifelse(has_df, df_resid, NA_real_)
  moderation <- list(moderate = moderate)
  if (moderate && any(has_df)) {
    squeezed <- .squeeze_var(variance[has_df], df_resid[has_df], robust = FALSE)
    variance[has_df] <- squeezed$var.post
    df2[has_df] <- df_resid[has_df] + squeezed$df.prior
    moderation$df.prior <- squeezed$df.prior
    moderation$var.prior <- squeezed$var.prior
  }
  statistic <- ((rss0 - rss1) / df1) / variance
  list(
    table = tibble::tibble(
      statistic = statistic,
      df1 = df1,
      df2 = df2,
      p.value = stats::pf(statistic, df1, df2, lower.tail = FALSE)
    ),
    moderation = moderation
  )
}

#' Likelihood ratio test of nested fits after refitting lmer models by ML
#' @param fit1 complete fit
#' @param fit0 reduced fit
#' @param boundary test a variance component on the boundary: halve the chi-squared(1) p-value
#' @return named numeric vector (statistic, df1, p.value), or the error message
#' @noRd
.nested_lrt <- function(fit1, fit0, boundary) {
  ml_loglik <- function(fit) {
    if (inherits(fit, "merMod") && lme4::isREML(fit)) {
      fit <- lme4::refitML(fit)
    }
    stats::logLik(fit)
  }
  tryCatch(
    {
      ll1 <- ml_loglik(fit1)
      ll0 <- ml_loglik(fit0)
      statistic <- max(2 * (as.numeric(ll1) - as.numeric(ll0)), 0)
      df1 <- attr(ll1, "df") - attr(ll0, "df")
      p_value <- if (boundary) {
        if (statistic > 0) stats::pchisq(statistic, 1, lower.tail = FALSE) / 2 else 1
      } else {
        stats::pchisq(statistic, df1, lower.tail = FALSE)
      }
      c(statistic = statistic, df1 = df1, p.value = p_value)
    },
    error = function(e) conditionMessage(e)
  )
}

#' Model name, formula and method for the settings of nested_model_test()
#' @param model model from build_model()
#' @noRd
.model_settings <- function(model) {
  list(
    model_name = model$model_name,
    formula = deparse1(model$model_strategy$formula),
    method = if (inherits(model$model_strategy, "StrategyLmer")) "lmer" else "lm"
  )
}
