# LFQDataStats-----
#'
#' Decorates LFQData with methods to compute statistics of interactions
#'
#' compute stdv, mean and CV per peptide or protein and condition.
#'
#' @family LFQData
#' @examples
#'
#' # study variance of not normalized data
#' #source("c:/Users/wewol/prog/prolfqua/R/LFQData.R")
#' runallfuncs <- function(x, power = TRUE){
#'
#'   stopifnot("data.frame" %in% class(x$stats()))
#'   stopifnot("data.frame" %in% class(x$stats_wide()))
#'   stopifnot(c("long", "wide") %in% names(x$stats_quantiles()))
#'   stopifnot("ggplot" %in% class(x$density()))
#'   stopifnot("ggplot" %in% class(x$density_median()))
#'   stopifnot("ggplot" %in% class(x$density("ecdf")))
#'   stopifnot("ggplot" %in% class(x$density_median("ecdf")))
#'   stopifnot("ggplot" %in% class(x$violin()))
#'   stopifnot("ggplot" %in% class(x$violin_median()))
#'   stopifnot("ggplot" %in% class(x$stdv_vs_mean(size = 400)))
#'   # the power methods need transformed data with replicates and raise an error otherwise
#'   if (power && x$lfq$is_transformed()) {
#'     stopifnot(is.list(x$power_fdr_pilot(delta_mean = 0.1, max_n = 20)))
#'   }
#' }
#' bb <- prolfqua::sim_lfq_data(level = "peptide")
#'
#'
#'
#' lfqdata <- LFQData$new(bb$data, bb$config)
#' # treated as raw intensities, the statistics include the CV
#' lfqdata <- lfqdata$with_config("is_response_transformed", FALSE)
#' lfqstats <- lfqdata$get_stats()
#' stopifnot(ncol(lfqstats$stats_wide()) == 30)
#' lfqstats$violin()
#' runallfuncs(lfqstats)
#' x <- lfqstats
#'
#' #study variance of normalized data
#'
#'
#' lfqdata <- LFQData$new(bb$data, bb$config)
#' lfqdata <- lfqdata$with_config("is_response_transformed", TRUE)
#' lfqstats <- lfqdata$get_stats()
#' stopifnot(ncol(lfqstats$stats_wide()) == 26)
#' runallfuncs(lfqstats)
#'
#' #Slightly different dataset
#'
#'
#' # estimates statistics for all samples
#' lfqstats <- lfqdata$get_stats(stats = "all")
#' stopifnot(ncol(lfqstats$stats_wide()) == 8)
#' runallfuncs(lfqstats)
#' lfqstats <- lfqdata$get_stats(stats = "interaction")
#' stopifnot(ncol(lfqstats$stats_wide()) == 20)
#' runallfuncs(lfqstats)
#'
#' # Group size 1
#' bb <- prolfqua::sim_lfq_data(level = "peptide", n_per_group = 1)
#' lfq1 <- LFQData$new(bb$data, bb$config)
#' lfq1$factors()
#' lfqdata <- LFQData$new(bb$data, bb$config)
#' lfqstats <- lfqdata$get_stats()
#'
#' # stopifnot(ncol(lfqstats$stats_wide()) == 30)
#' lfqstats$violin()
#' runallfuncs(lfqstats, power = FALSE)
#' @return An R6 class generator.
#' @keywords internal

LFQDataStats <- R6::R6Class(
  "LFQDataStats",
  public = list(
    #' @field lfq LFQData
    lfq = NULL,
    #' @field stat either CV or sd (if is_transformed)
    stat = "CV",
    #' @field statsdf frame with statistics.
    statsdf = NULL,
    #' @description
    #' create analyse variances and CV
    #' @param lfqdata [LFQData] object with the data and its configuration
    #' @param stats if `interaction`, compute within-group stats; if `all`,
    #'   compute overall CV; if `pooled`, use pooled variance with grouping
    #'   information
    initialize = function(lfqdata, stats = c("everything", "interaction", "all")) {
      stats <- match.arg(stats)
      self$lfq <- lfqdata$clone(deep = TRUE)
      self$stat <- if (self$lfq$is_transformed()) {
        "sd"
      } else {
        "CV"
      }

      tb <- .table_factors_size(
        lfqdata$data_long(),
        lfqdata$file_name(),
        lfqdata$sample_name(),
        lfqdata$factor_keys(),
        lfqdata$relevant_factor_keys()
      )
      if (all(tb$n == 1)) {
        if (self$lfq$get_config()$factor_depth > 1) {
          self$lfq <- self$lfq$with_config("factor_depth", self$lfq$get_config()$factor_depth - 1)
        } else {
          stats <- "all"
        }
      }

      if (stats == "interaction") {
        self$statsdf <- .summarize_stats(self$lfq)
      } else if (stats == "all") {
        self$statsdf <- .summarize_stats(self$lfq, factor_key = NULL)
      } else if (stats == "everything") {
        self$statsdf <- bind_rows(
          .summarize_stats(self$lfq),
          .summarize_stats(self$lfq, factor_key = NULL)
        )
      }
    },
    #' @description
    #' access data.frame with statistics
    #' @return data.frame with computed statistics
    stats = function() {
      self$statsdf
    },
    #' @description
    #' access data.frame with statistics in wide format
    #' @return data.frame with computed statistics in wide format
    stats_wide = function() {
      res <- tidyr::pivot_wider(
        self$statsdf,
        id_cols = dplyr::all_of(self$lfq$hierarchy_keys()),
        names_from = dplyr::all_of(self$lfq$relevant_factor_keys()),
        values_from = dplyr::any_of(
          c("nrReplicates", "nrMeasured", "sd", "var", "meanAbundance", "medianAbundance", "CV")
        )
      )
      res
    },
    #' @description
    #' Determine CV or sd for the quantiles
    #' @param probs for which quantile to determine CV or sd
    stats_quantiles = function(probs = c(0.1, 0.25, 0.5, 0.75, 0.9)) {
      res <- .summarize_stats_quantiles(
        self$stats(),
        self$lfq$relevant_factor_keys(),
        stats = self$stat,
        probs = probs
      )
      res
    },
    #' @description
    #' plots density or ecdf
    #' @param ggstat either density or ecdf
    #' @return ggplot
    density = function(ggstat = c("density", "ecdf")) {
      .plot_stat_density(
        self$stats(),
        self$lfq$factor_keys()[1],
        stat = self$stat,
        ggstat = ggstat
      )
    },
    #' @description
    #' plot density or ecdf of CV or sd for the 50% of low intensity data and 50% of high intensity data
    #' @param ggstat either density of ecdf
    #' @return ggplot
    density_median = function(ggstat = c("density", "ecdf")) {
      .plot_stat_density_median(
        self$stats(),
        self$lfq$factor_keys()[1],
        stat = self$stat,
        ggstat = ggstat
      )
    },
    #' @description
    #' plot violinplot of CV or sd
    #' @param ggstat either density of ecdf
    #' @return ggplot
    violin = function() {
      .plot_stat_violin(self$stats(), self$lfq$relevant_factor_keys(), stat = self$stat)
    },
    #' @description
    #' plot violinplot of CV or sd for the 50% of low intensity data and 50% of high intensity data
    #'
    #' @return ggplot
    #'
    violin_median = function() {
      .plot_stat_violin_median(self$stats(), self$lfq$factor_keys()[1], stat = self$stat)
    },
    #' @description
    #' plot sd vs mean
    #' @param size number of points to sample (default 200)
    #' @return ggplot
    #'
    stdv_vs_mean = function(size = 200) {
      .plot_stdv_vs_mean(self$stats(), self$lfq$relevant_factor_keys(), size = size)
    },
    #' @description
    #' compute sample sizes for quantiles of the within-group standard deviations of all features
    #' @param probs numeric vector of probabilities in \[0, 1\]: the quantiles of the sd for which sample sizes are
    #'   computed
    #' @param delta numeric vector of positive effect sizes (differences on the response scale)
    #' @param power one number in (0, 1), the power of the test
    #' @param sig.level one number in (0, 1), the significance level
    power_t_test_quantiles = function(
      probs = c(0.1, 0.25, 0.5, 0.75, 0.9),
      delta = c(0.59, 1, 2),
      power = 0.8,
      sig.level = 0.05
    ) {
      if (!self$lfq$is_transformed()) {
        abort_bad_argument(
          "lfqdata",
          "be transformed, e.g. with `transform_lfqdata()`, before `power_t_test_quantiles()`"
        )
      }
      # within-group standard deviations only: the "All" rows take the sd over all samples, group differences included
      within <- self$stats()[self$stats()$interaction != "All", ]
      res <- .summarize_stats_quantiles(within, self$lfq$relevant_factor_keys(), stats = self$stat, probs = probs)
      res <- .lfq_power_t_test_quantiles(res$long, delta = delta, power = power, sig.level = sig.level)
      res
    },
    #' @description
    #' compute sample sizes for each protein and group, from its within-group standard deviation
    #' @param delta numeric vector of positive effect sizes (differences on the response scale)
    #' @param power one number in (0, 1), the power of the test
    #' @param sig.level one number in (0, 1), the significance level
    power_t_test = function(
      delta = c(0.59, 1, 2),
      power = 0.8,
      sig.level = 0.05
    ) {
      if (!self$lfq$is_transformed()) {
        abort_bad_argument("lfqdata", "be transformed, e.g. with `transform_lfqdata()`, before `power_t_test()`")
      }

      res <- .lfq_power_t_test_proteins(
        self$stats()[self$stats()$interaction != "All", ],
        delta = delta,
        power = power,
        sig.level = sig.level,
        min.n = 1.5
      )
      res
    },
    #' @description
    #' Plan balanced two-group sample size from pooled within-group pilot
    #' variances; see [power_fdr_prior_n()] for assumptions and returned values.
    #' Grouping and feature identities follow the current LFQData configuration,
    #' regardless of the `stats` mode used to construct this decorator.
    #' Untransformed data raise an error.
    #' @param delta_mean planned mean difference among non-null features, on the transformed response scale
    #' @param delta_se standard deviation of true non-null differences, not an estimated mean's standard error
    #' @param fdr target false discovery rate
    #' @param power target average power among non-null features
    #' @param pi0 assumed proportion of truly null features
    #' @param max_n largest sample count per group to consider
    #' @return The list returned by [power_fdr_prior_n()].
    power_fdr_pilot = function(delta_mean, delta_se = 0, fdr = 0.05, power = 0.8, pi0 = 0.95, max_n = 100) {
      if (!self$lfq$is_transformed()) {
        abort_bad_argument(
          "lfqdata",
          "be transformed, e.g. with `transform_lfqdata()`, before `power_fdr_pilot()`"
        )
      }
      pooled <- .poolvar(.summarize_stats(self$lfq), self$lfq$get_config())
      if (!any(is.finite(pooled$df) & pooled$df > 0)) {
        abort_bad_argument("lfqdata", "have within-group replication; power_fdr_pilot needs replicates")
      }
      power_fdr_prior_n(
        pooled$var,
        pooled$df,
        delta_mean = delta_mean,
        delta_se = delta_se,
        fdr = fdr,
        power = power,
        pi0 = pi0,
        max_n = max_n
      )
    }
  )
)
