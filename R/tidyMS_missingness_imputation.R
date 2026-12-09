#' Group statistics and limit of detection
#'
#' Computes per-group statistics of the abundances and, from them, the limit of
#' detection (LOD) used by the \code{_impute} methods of \code{build_contrast_analysis()} to impute groups
#' without observations.
#'
#' @return An R6 class generator.
#' @export
#' @examples
#' dd <- prolfqua::sim_lfq_data(n_proteins = 100,weight_missing = 1)
#' mh <- prolfqua::MissingHelpers$new(LFQData$new(dd$data, dd$config), prob = 0.8)
#' xx <- mh$get_stats()
#' xx <- mh$get_lod()
#'
#' dd <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 100,weight_missing = 0.1)
#' mh <- prolfqua::MissingHelpers$new(LFQData$new(dd$data, dd$config), prob = 0.8)
#' mh$get_stats()$interaction |> table()
#' mh$get_lod()
#'
MissingHelpers <- R6::R6Class(
  "MissingHelpers",

  public = list(
    #' @field data long-format data of the LFQData
    data = NULL,
    #' @field config AnalysisConfiguration of the LFQData
    config = NULL,
    #' @field prob quantile of the values of the groups at most half observed that is the LOD
    prob = 0.1,
    #' @field stats data.frame with group statistics
    stats = NULL,
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object
    #' @param prob default 0.1, the 10% quantile of the values of the groups at most half observed
    initialize = function(lfqdata, prob = 0.1) {
      if (!inherits(lfqdata, "LFQData")) {
        abort_bad_argument("lfqdata", "be an LFQData object")
      }
      self$data <- lfqdata$data_long()
      self$config <- lfqdata$get_config()
      self$prob <- prob
    },
    #' @description
    #' get data.frame with statistics
    #' @return data.frame
    get_stats = function() {
      if (is.null(self$stats)) {
        self$stats <- summarize_stats_factors(
          LFQData$new(self$data, self$config)
        )
      }
      self$stats
    },
    #' @description
    #' determine limit of detection
    #' A group is a feature in one combination of factor levels. The observed
    #' values of the groups at most half observed are collected, groups seen
    #' once first, then twice, and so on, until there are at least 100; the LOD
    #' is their `prob` quantile. If these groups hold fewer than 100 values, the
    #' partly observed groups are collected the same way and the LOD is the 5%
    #' quantile; if these too hold fewer, it is the 1% quantile of all observed
    #' values.
    #' @return numeric LOD
    get_lod = function() {
      if (is.null(private$.lod_cache)) {
        private$.lod_cache <- .lod_from_values(
          self$data,
          group_keys = c(self$config$hierarchy_keys(), self$config$factor_keys_depth()),
          response = self$config$get_response(),
          prob = self$prob
        )
      }
      private$.lod_cache
    }
  ),
  private = list(
    .lod_cache = NULL
  )
)

#' The groups seen least often are the nearest the data comes to its detection limit. Their values are collected,
#'
#' groups seen once first, then twice, and so on, until at least `min_values` are collected: from the groups at most
#' half observed, with `prob` as quantile; else from all partly observed groups, whose higher values the lower 5%
#' quantile offsets; else the 1% quantile of all observed values. A group of one sample seen once counts as at most
#' half observed.
#' @param data long-format data with one row per feature and sample, missing values as NA
#' @param group_keys columns that define a group: the hierarchy keys and the factors
#' @param response response column
#' @param prob quantile of the values of the groups at most half observed that is the LOD
#' @param min_values number of values to collect
#' @noRd
#' @srrstats {G2.15} LOD estimation uses the observed values only; summaries over possibly missing values set `na.rm`
#'   explicitly or filter NA first (moderation prior df, topN q-value, ROPECA), and `which_missing()` rejects NA.
.lod_from_values <- function(data, group_keys, response, prob, min_values = 100) {
  collected <- .lod_values(data, group_keys, response, min_values)
  if (is.null(collected)) {
    return(NA_real_)
  }
  quantile_of_tier <- c(at_most_half = prob, partly = 0.05, all = 0.01)
  unname(stats::quantile(collected$values, quantile_of_tier[[collected$tier]]))
}

#' tau, the spread of the values near the detection limit around the LOD
#'
#' The root mean squared distance from `lod` of the values `.lod_from_values()` estimates the LOD from. A missing
#' value entered at the LOD stands for a mean unknown by about tau.
#' @inheritParams .lod_from_values
#' @param lod limit of detection, estimated or given
#' @noRd
.lod_spread <- function(data, group_keys, response, lod, min_values = 100) {
  values <- .lod_values(data, group_keys, response, min_values)$values
  sqrt(mean((values - lod)^2))
}

#' The observed values the LOD is estimated from, and their tier
#'
#' @inheritParams .lod_from_values
#' @return NULL without observed values, else a list with `values` and `tier`: "at_most_half" (groups at most half
#'   observed), "partly" (partly observed groups) or "all" (all observed values)
#' @noRd
.lod_values <- function(data, group_keys, response, min_values) {
  data <- dplyr::mutate(
    data,
    nr_samples = dplyr::n(),
    nr_measured = sum(!is.na(.data[[response]])),
    .by = dplyr::all_of(group_keys)
  )
  observed <- data[!is.na(data[[response]]), ]
  if (nrow(observed) == 0) {
    return(NULL)
  }
  seen_once <- observed$nr_measured == 1
  at_most_half <- seen_once | observed$nr_measured <= observed$nr_samples / 2
  partly <- seen_once | observed$nr_measured < observed$nr_samples
  collected <- .values_by_tier(observed[[response]][at_most_half], observed$nr_measured[at_most_half], min_values)
  if (!is.null(collected)) {
    return(list(values = collected, tier = "at_most_half"))
  }
  collected <- .values_by_tier(observed[[response]][partly], observed$nr_measured[partly], min_values)
  if (!is.null(collected)) {
    return(list(values = collected, tier = "partly"))
  }
  list(values = observed[[response]], tier = "all")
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
