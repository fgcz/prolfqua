# LimitOfDetection -----

#' The limit of detection (LOD) of a dataset and the spread of the values near it
#'
#' Made by `.limit_of_detection()` or `.lod_estimate()`; the imputing models (`lm_impute`, `limma_impute`,
#' `rfit_impute`) enter missing responses at or toward the LOD and add tau to the standard error of what they estimate
#' from them.
#' @noRd
LimitOfDetection <- R6::R6Class(
  "LimitOfDetection",
  public = list(
    #' @field lod limit of detection on the response scale
    lod = NA_real_,
    #' @field tau spread of the values near the detection limit around the LOD: a missing value entered at the LOD
    #'   stands for a mean unknown by about tau
    tau = NA_real_,
    #' @field tier the values the LOD comes from: "at_most_half", "partly" or "all"; NA without observed values
    tier = NA_character_,
    #' @description create the LOD
    #' @param lod limit of detection
    #' @param tau spread of the values near the LOD
    #' @param tier the values the LOD comes from
    initialize = function(lod, tau, tier) {
      self$lod <- lod
      self$tau <- tau
      self$tier <- tier
    },
    #' @description the unknown level of the LOD rows of one feature: sqrt(tau * s), the geometric mean of tau and s,
    #'   so the LOD rows of a feature whose observations vary little are entered with a smaller unknown level
    #' @param sd s, the residual standard deviation of a typical observation of the feature
    feature_tau = function(sd) {
      sqrt(self$tau * sd)
    }
  )
)

#' The LOD and tau of the data of an LFQData
#'
#' A group is a feature in one combination of factor levels (hierarchy keys and `factor_keys_depth()`).
#' @param lfqdata [LFQData]
#' @param lod a given limit of detection, or NULL to estimate it
#' @param prob quantile of the values of the groups at most half observed that is the LOD
#' @return `LimitOfDetection`
#' @noRd
.limit_of_detection <- function(lfqdata, lod = NULL, prob = 0.1) {
  if (!is.null(lod) && (!is.numeric(lod) || length(lod) != 1 || !is.finite(lod))) {
    abort_bad_argument("lod", "be NULL or one finite number")
  }
  config <- lfqdata$get_config()
  .lod_estimate(
    lfqdata$data_long(),
    c(config$hierarchy_keys(), config$factor_keys_depth()),
    lfqdata$response(),
    lod = lod,
    prob = prob
  )
}

#' The groups seen least often are the nearest the data comes to its detection limit
#'
#' Their observed values are collected, groups seen once first, then twice, and so on, until at least `min_values`
#' are collected: from the groups at most half observed, with `prob` as quantile; else from all partly observed groups,
#' whose higher values the lower 5% quantile offsets; else the 1% quantile of all observed values. A group of one
#' sample seen once counts as at most half observed. tau is the root mean squared distance of the collected values from
#' the LOD, the given one or the estimated one.
#' @param data long-format data with one row per feature and sample, missing values as NA
#' @param group_keys columns that define a group: the hierarchy keys and the factors
#' @param response response column
#' @param lod a given limit of detection, or NULL to estimate it
#' @param prob quantile of the values of the groups at most half observed that is the LOD
#' @param min_values number of values to collect
#' @return `LimitOfDetection`; without observed values its LOD is NA (or the given one) and tau NaN
#' @noRd
#' @srrstats {G2.15} LOD estimation uses the observed values only; summaries over possibly missing values set `na.rm`
#'   explicitly or filter NA first (moderation prior df, topN q-value, ROPECA), and `which_missing()` rejects NA.
.lod_estimate <- function(data, group_keys, response, lod = NULL, prob = 0.1, min_values = 100) {
  collected <- .lod_values(data, group_keys, response, min_values)
  if (is.null(collected)) {
    return(LimitOfDetection$new(lod %||% NA_real_, NaN, NA_character_))
  }
  quantile_of_tier <- c(at_most_half = prob, partly = 0.05, all = 0.01)
  lod <- lod %||% unname(stats::quantile(collected$values, quantile_of_tier[[collected$tier]]))
  LimitOfDetection$new(lod, sqrt(mean((collected$values - lod)^2)), collected$tier)
}

#' The observed values the LOD is estimated from, and their tier
#'
#' @inheritParams .lod_estimate
#' @return NULL without observed values, else a list with `values` and `tier`: "at_most_half" (groups at most half
#'   observed), "partly" (partly observed groups) or "all" (all observed values)
#' @noRd
.lod_values <- function(data, group_keys, response, min_values) {
  measured <- !is.na(data[[response]])
  if (!any(measured)) {
    return(NULL)
  }
  key <- .unite_keys(data, group_keys)
  group <- match(key, unique(key))
  nr_samples <- tabulate(group)[group[measured]]
  nr_measured <- tabulate(group[measured], nbins = max(group))[group[measured]]
  values <- data[[response]][measured]
  seen_once <- nr_measured == 1
  at_most_half <- seen_once | nr_measured <= nr_samples / 2
  partly <- seen_once | nr_measured < nr_samples
  collected <- .values_by_tier(values[at_most_half], nr_measured[at_most_half], min_values)
  if (!is.null(collected)) {
    return(list(values = collected, tier = "at_most_half"))
  }
  collected <- .values_by_tier(values[partly], nr_measured[partly], min_values)
  if (!is.null(collected)) {
    return(list(values = collected, tier = "partly"))
  }
  list(values = values, tier = "all")
}

#' The values of the groups seen once, then twice, and so on, up to the first number of observations at which at
#'
#' least `min_values` values are collected; NULL if all of them together are fewer.
#' @param values observed values
#' @param nr_measured number of observed values of the group of each value
#' @param min_values number of values to collect
#' @noRd
.values_by_tier <- function(values, nr_measured, min_values) {
  collected <- cumsum(table(nr_measured))
  enough <- which(collected >= min_values)
  if (length(enough) == 0) {
    return(NULL)
  }
  values[nr_measured <= as.integer(names(collected)[min(enough)])]
}
