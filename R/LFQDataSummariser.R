# LFQDataSummariser ----
#' Summarize LFQData
#'
#' Counts and summaries of an [LFQData] object: features per hierarchy level overall and per sample, missing values
#' per protein and group, and the percentage abundance of proteins. Obtained with `LFQData$get_summariser()`.
#'
#' @return An R6 class generator.
#' @family LFQData
#' @examplesIf requireNamespace("UpSetR", quietly = TRUE)
#' istar <- prolfqua::sim_lfq_data(level = "peptide")
#'
#' data <- istar$data
#' lfqdata <- LFQData$new(data, istar$config)
#' sum <- lfqdata$get_summariser()
#' sum
#' sum$hierarchy_counts()
#' sum$hierarchy_counts_sample("wide")
#' sum$hierarchy_counts_sample("long")
#' sum$plot_hierarchy_counts_sample()
#' sum$plot_hierarchy_counts_sample()
#' tmp <- sum$interaction_missing_stats()
#'
#' sum$missingness_per_group()
#' sum$missingness_per_group_cumsum()
#' sum$plot_missingness_per_group()
#' sum$plot_missingness_per_group_cumsum()
#' sum$upset_interaction_missing_stats()
#' sum$percentage_abundance()
#' @keywords internal
LFQDataSummariser <- R6::R6Class(
  "LFQDataSummariser",
  public = list(
    #' @field lfq LFQData
    lfq = NULL,
    #' @description
    #' initialize
    #' @param lfqdata [LFQData] object with the data and its configuration
    initialize = function(lfqdata) {
      self$lfq <- lfqdata$clone(deep = TRUE)
    },
    #' @description
    #' number of distinct elements at each hierarchy level
    #' @return tibble with one column per hierarchy level
    hierarchy_counts = function() {
      .hierarchy_counts(self$lfq$data_long(), self$lfq$hierarchy_keys())
    },
    #' @description
    #' one row per feature (e.g. protein): the number of distinct entries of each deeper hierarchy level
    #' (`<level>_n`, observed or not), and `nr_child_exp`, the largest number of observed children in any sample,
    #' taken from the `nr_children` column, so also defined for protein-level data
    #' @return tibble with the feature columns, the `<level>_n` columns and `nr_child_exp`
    summarize_hierarchy = function() {
      lfq <- self$lfq
      keys <- lfq$relevant_hierarchy_keys()
      levels <- .summarize_hierarchy(lfq$data_long(), lfq$hierarchy_keys(), hierarchy = keys)
      children <- .nr_children_experiment(
        lfq$data_long(),
        lfq$response(),
        keys,
        lfq$file_name(),
        lfq$nr_children_col()
      )
      res <- dplyr::left_join(levels, children, by = keys)
      # a feature without any observed value has no observed child in any sample
      res$nr_child_exp[is.na(res$nr_child_exp)] <- 0
      res
    },
    #' @description
    #' number of elements at each level in every sample
    #' @param value `"wide"` (one column per hierarchy level) or `"long"` format
    #' @param nr_children get summary for 1,2 or more number of children
    #' @return tibble of counts per sample and hierarchy level
    hierarchy_counts_sample = function(value = c("wide", "long"), nr_children = 1) {
      value <- match.arg(value)
      hcs <- HierarchyCountsSample$new(self$lfq$data_long(), self$lfq$get_config(), nr_children = nr_children)
      if (value == "wide") hcs$wide() else hcs$long()
    },
    #' @description
    #' barplot showing number of elements at each level in every sample
    #' @param nr_children get summary for 1,2 or more number of children
    plot_hierarchy_counts_sample = function(nr_children = 1) {
      hcs <- HierarchyCountsSample$new(self$lfq$data_long(), self$lfq$get_config(), nr_children = nr_children)
      hcs$plot()
    },
    #' @description
    #' missing per condition and protein
    interaction_missing_stats = function() {
      x2 <- summarize_stats_factors(self$lfq)
      x2
    },
    #' @description
    #' upset plot with missing information per protein and condition
    #' @param tr if less than tr observations in condition then missing
    upset_interaction_missing_stats = function(tr = 2) {
      rlang::check_installed("UpSetR", reason = "for UpSet plots.")
      pups <- upset_interaction_missing_stats(self$lfq, tr = tr)
      res <- UpSetR::upset(pups$data, order.by = "freq", nsets = pups$nsets)
      res
    },
    #' @description
    #' missing stats per condition
    missingness_per_group = function() {
      .missingness_per_condition(self$lfq)$data
    },
    #' @description
    #' missing stats per condition as cumulative sum
    missingness_per_group_cumsum = function() {
      .missingness_per_condition_cumsum(self$lfq)$data
    },
    #' @description
    #' barplot with number of features with 1,2, etc missing in condition
    #' @return ggplot
    plot_missingness_per_group = function() {
      .missingness_per_condition(self$lfq)$figure
    },
    #' @description
    #' barplot with cumulative sum of features with 1,2, etc missing in condition
    #' @return ggplot
    plot_missingness_per_group_cumsum = function() {
      .missingness_per_condition_cumsum(self$lfq)$figure
    },
    #' @description
    #' Does roll up to highest hierarchy and
    #' Computes the percent abundance of proteins overall and within each group
    #' @return data frame
    percentage_abundance = function() {
      dall <- .summarize_stats(self$lfq, factor_key = NULL)
      dfac <- summarize_stats_factors(self$lfq)
      all <- dplyr::bind_rows(dfac, dall)
      res <- all |>
        dplyr::arrange(.data$interaction, .data$meanAbundance) |>
        dplyr::mutate(
          id = dplyr::row_number(),
          abundance_percent = meanAbundance / sum(meanAbundance, na.rm = TRUE) * 100,
          abundance_percent_cumulative = cumsum(ifelse(is.na(abundance_percent), 0, abundance_percent)) +
            abundance_percent * 0,
          percent_prot = id / max(id) * 100,
          .by = "interaction"
        )
      res
    }
  )
)
