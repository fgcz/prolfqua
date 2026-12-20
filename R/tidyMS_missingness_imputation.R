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
        private$.lod_cache <- .lod_estimate(
          self$data,
          group_keys = c(self$config$hierarchy_keys(), self$config$factor_keys_depth()),
          response = self$config$get_response(),
          prob = self$prob
        )$lod
      }
      private$.lod_cache
    }
  ),
  private = list(
    .lod_cache = NULL
  )
)
