#' Variance explained by the design, per feature
#'
#' Fits a least-squares model to every feature of a log-transformed [LFQData]
#' and splits each feature's variance with its ANOVA table. Use it to check a
#' normalization: a good normalization lowers the within-group variance more than
#' the overall variance, so the share explained by the design, the model R^2,
#' rises.
#'
#' @param lfqdata a log-transformed [LFQData] object.
#' @param modelstr right-hand side of the model formula, as in [build_model()], e.g. `"~ Treatment + Background"`;
#'   the response of `lfqdata` is prepended. `NULL` (default) uses the full factorial of
#'   `lfqdata$relevant_factor_keys()`, for example `"~ Treatment * Background"`.
#' @return A tibble with one row per feature and ANOVA term, residuals included:
#'   the feature keys, `term`, `df`, `sumsq`, `sumsq_total` (the feature's total
#'   sum of squares), `eta2` (`sumsq / sumsq_total`) and `R2` (the feature's model
#'   R^2, `1 - SS_residual / sumsq_total`, repeated on each of its rows). The attribute `settings` holds the
#'   formula and the numbers of features fitted and used; the attribute `provenance` lists the features left out.
#' @details
#' One model is fitted per lowest-level feature (all hierarchy keys), the
#' grouping of `LFQData$get_stats()$stats()`. Missing responses are
#' omitted within each fit. Only full-rank fits with more than one residual
#' degree of freedom are kept,
#' so all features share the same terms; a message reports how many features
#' were left out.
#'
#' Read the model R^2 first. The ANOVA uses sequential (type I) sums of squares:
#' when a feature is unbalanced, for example through missing values, the shares
#' of the individual factors depend on the order of the terms in `modelstr`.
#' R^2 does not.
#'
#' Without any effect R^2 is positive on average: E\[R^2\] = p / (n - 1) for p
#' model degrees of freedom and n observed values. Compare normalizations of the
#' same samples with the same missing values; imputation changes n.
#'
#' Use R^2 as a check of a normalization, not as a criterion to pick the
#' normalization with the highest value: that choice favours the group
#' differences tested afterwards.
#' @srrstats {RE4.11} summarize_variance_explained returns per-feature model R^2 and per-term eta^2 as goodness-of-fit
#'   statistics.
#' @seealso `pooled_variance_explained()`
#' @examples
#' bb <- prolfqua::sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(bb$data, bb$config)
#' # the simulated intensities are already on the log2 scale
#' lfqdata$is_transformed(TRUE)
#' ve <- summarize_variance_explained(lfqdata)
#' head(ve)
#' pooled_variance_explained(ve)
#' @family stats
#' @export
summarize_variance_explained <- function(lfqdata, modelstr = NULL) {
  .assert_log_scale(lfqdata)
  if (is.null(modelstr)) {
    modelstr <- paste("~", paste(lfqdata$relevant_factor_keys(), collapse = " * "))
  }
  .as_model_rhs(modelstr, lfqdata)
  feature_id <- lfqdata$hierarchy_keys()
  model <- .build_model_strategy(lfqdata, strategy_lm(paste(lfqdata$response(), modelstr)), feature_id = feature_id)
  fits <- .get_complete_model_fit(model$model_df)
  n_features <- nrow(model$model_df)
  if (nrow(fits) == 0L) {
    abort_prolfqua(
      "No feature has a full-rank fit with more than one residual degree of freedom for ",
      modelstr,
      "."
    )
  }
  log <- Provenance$new()
  if (nrow(fits) < n_features) {
    inform_prolfqua(
      n_features - nrow(fits),
      " of ",
      n_features,
      " features left out: no full-rank fit with more than one residual degree of freedom."
    )
    left_out <- dplyr::anti_join(dplyr::ungroup(model$model_df), dplyr::ungroup(fits), by = feature_id)
    log$record(
      "summarize_variance_explained()",
      "features left out",
      .key_ids(left_out, feature_id),
      "no full-rank fit with more than one residual degree of freedom"
    )
  }
  fits$variance <- lapply(fits$linear_model, .variance_table)
  result <- fits |>
    dplyr::ungroup() |>
    dplyr::select(dplyr::all_of(c(feature_id, "variance"))) |>
    tidyr::unnest("variance")
  attr(result, "settings") <- list(
    formula = paste(lfqdata$response(), modelstr),
    n_features = n_features,
    n_used = nrow(fits)
  )
  attr(result, "provenance") <- log
  result
}

#' ANOVA table of one fit as variance shares
#' @param fit a fitted `lm` object
#' @return data.frame with term, df, sumsq, sumsq_total, eta2 and R2
#' @keywords internal
#' @noRd
.variance_table <- function(fit) {
  tab <- stats::anova(fit)
  term <- trimws(rownames(tab))
  ss <- tab[["Sum Sq"]]
  ss_total <- sum(ss)
  data.frame(
    term = term,
    df = tab[["Df"]],
    sumsq = ss,
    sumsq_total = ss_total,
    eta2 = ss / ss_total,
    R2 = 1 - ss[term == "Residuals"] / ss_total,
    stringsAsFactors = FALSE
  )
}

#' Variance explained by each term, pooled over features
#'
#' Sums the sums of squares of `summarize_variance_explained()` over features.
#' For each term the result is `sum(sumsq) / sum(sumsq_total)`; one minus the
#' share of the residuals is the pooled R^2. On features without missing values
#' the pooled R^2 equals the PERMANOVA R^2 with Euclidean distances between
#' samples. Features with a large total variance weigh more than in the median
#' of the per-feature `R2`.
#'
#' @param x the tibble returned by `summarize_variance_explained()`.
#' @return A data.frame with columns `term` and `eta2`, one row per term in
#'   the order of the ANOVA table, residuals included.
#' @seealso `summarize_variance_explained()`
#' @examples
#' bb <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 20)
#' bb$config$factor_depth <- 2
#' lfqdata <- LFQData$new(bb$data, bb$config)
#' lfqdata$is_transformed(TRUE)
#' pooled <- pooled_variance_explained(summarize_variance_explained(lfqdata))
#' pooled
#' # pooled R^2
#' 1 - pooled$eta2[pooled$term == "Residuals"]
#' @family stats
#' @export
pooled_variance_explained <- function(x) {
  missing_cols <- setdiff(c("term", "sumsq", "sumsq_total"), names(x))
  if (length(missing_cols) > 0L) {
    abort_missing_columns(missing_cols, "x")
  }
  terms <- unique(x$term)
  eta2 <- vapply(
    terms,
    function(term) {
      rows <- x$term == term
      sum(x$sumsq[rows]) / sum(x$sumsq_total[rows])
    },
    numeric(1)
  )
  data.frame(term = terms, eta2 = unname(eta2), stringsAsFactors = FALSE)
}
