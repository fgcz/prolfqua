# ContrastsPlotter ----
#' Plot contrasts
#'
#' Volcano plots, MA plots, histograms of p-values and fold changes, score plots and threshold bar plots for a
#' table of contrasts with one row per feature and contrast. Obtained from `$get_plotter()` of any contrast object.
#'
#' @return An R6 class generator.
#' @export
#' @family modelling
#' @family plotting
#' @examples
#' istar <- sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' Contr <- c("group_A_vs_Ctrl" = "group_A - group_Ctrl",
#'   "group_B_vs_Ctrl" = "group_B - group_Ctrl")
#' fa <- build_contrast_analysis(lfqdata, "~ group_", Contr, method = "lm")
#' contr <- fa$get_contrasts()
#' cp <- ContrastsPlotter$new(contr,
#'   fa$contrast$feature_id,
#'   volcano = list(list(score = "FDR", thresh = 0.1)),
#'   histogram = list(list(score = "p.value", breaks = seq(0, 1, by = 0.05)),
#'                  list(score = "FDR", breaks = seq(0, 1, by = 0.05))),
#'   score =list(list(score = "statistic",  thresh = 5))
#'   )
#'
#' stopifnot("ggplot" %in% class(cp$score_plot(legend=FALSE)$statistic))
#' p <- cp$histogram()
#' stopifnot("ggplot" %in% class(p$FDR))
#' stopifnot("ggplot" %in% class(p$p.value))
#' res <- cp$volcano()
#' stopifnot("ggplot" %in% class(res$FDR))
#' stopifnot("ggplot" %in%  class(cp$ma_plot()))
#' if (requireNamespace("plotly", quietly = TRUE)) {
#'   res_plotly <- cp$volcano_plotly()
#'   stopifnot("plotly" %in% class(res_plotly$FDR))
#'   stopifnot("plotly" %in% class(cp$ma_plotly(rank = TRUE)))
#' }
#' res  <- cp$barplot_threshold()
#' stopifnot("ggplot" %in% class(res$FDR$plot))
#' stopifnot("ggplot" %in%  class(cp$histogram_diff()))
#'
ContrastsPlotter <- R6::R6Class(
  "ContrastsPlotter",
  public = list(
    #' @field color name of the colour column
    color = character(),
    #' @field feature_id hierarchy key columns
    feature_id = character(),
    #' @field estimate column with the log2 fold change estimates
    estimate = "estimate",
    #' @field contrast column with contrasts names, default "contrast"
    contrast = "contrast",
    #' @field crosstalk_group crosstalk group linking the plotly plots (brushing), default "contrast_plots"
    crosstalk_group = "contrast_plots",
    #' @field volcano_spec volcano plot specification
    volcano_spec = NULL,
    #' @field score_spec score plot specification
    score_spec = NULL,
    #' @field histogram_spec plot specification
    histogram_spec = NULL,
    #' @field fc_threshold log2 fold change threshold
    fc_threshold = 1,
    #' @field avg_abundance name of column containing avg abundance values.
    avg_abundance = character(),
    #' @description
    #' create ContrastsPlotter
    #' @param contrast_df frame with contrast data
    #' @param feature_id columns containing feature Identifier
    #' @param volcano which score to plot and which ablines to add.
    #' @param histogram which scores to plot, each \code{list(score = , breaks = )}; \code{breaks} are the bin
    #'   boundaries passed to \code{ggplot2::geom_histogram()}, e.g. \code{seq(0, 1, by = 0.05)}
    #' @param score score parameters
    #' @param fc_threshold default 1 (log2 FC threshold)
    #' @param color name of the colour column. Defaults to \code{"model_name"};
    #'   when left at the default and the contrast carries an \code{estimate_type}
    #'   column, that column is used for colouring instead (so observed vs
    #'   imputed/fallback rows stay distinguishable).
    #' @param estimate log2 fold change column
    #' @param contrast contrast column
    #' @param avg_abundance name of column with average abundance
    #' @param crosstalk_group crosstalk group linking the plotly plots (brushing), default "contrast_plots"
    #' @param fcthresh,modelName,diff,avg.abundance,group,subject_id deprecated, use `fc_threshold`, `color`,
    #'   `estimate`, `avg_abundance`, `crosstalk_group` and `feature_id`
    initialize = function(
      contrast_df,
      feature_id,
      volcano = list(list(score = "FDR", thresh = 0.1)),
      histogram = list(
        list(score = "p.value", breaks = seq(0, 1, by = 0.05)),
        list(score = "FDR", breaks = seq(0, 1, by = 0.05))
      ),
      score = list(list(score = "statistic", thresh = NULL)),
      fc_threshold = 1,
      color = "model_name",
      estimate = "estimate",
      contrast = "contrast",
      avg_abundance = "avg_abundance",
      crosstalk_group = "contrast_plots",
      fcthresh,
      modelName,
      diff,
      avg.abundance,
      group,
      subject_id
    ) {
      if (!missing(fcthresh)) {
        fc_threshold <- .deprecate_arg("fcthresh", "fc_threshold", fcthresh)
      }
      if (!missing(modelName)) {
        color <- .deprecate_arg("modelName", "color", modelName)
      }
      if (!missing(diff)) {
        estimate <- .deprecate_arg("diff", "estimate", diff)
      }
      if (!missing(avg.abundance)) {
        avg_abundance <- .deprecate_arg("avg.abundance", "avg_abundance", avg.abundance)
      }
      if (!missing(group)) {
        crosstalk_group <- .deprecate_arg("group", "crosstalk_group", group)
      }
      if (!missing(subject_id)) {
        feature_id <- .deprecate_arg("subject_id", "feature_id", subject_id)
      }
      private$.contrast_df <- tidyr::unite(
        contrast_df,
        "feature_id",
        dplyr::all_of(feature_id),
        sep = "~",
        remove = FALSE
      )

      # Colour column. `model_name` is the (uniform per run) facade key, so
      # colouring by it yields a single colour. When the contrast carries an
      # `estimate_type` column (observed / lod_imputed / missing_fallback) and
      # the caller did not request a specific colour column, colour by it so
      # rescued/fallback rows stay visually distinct in volcano/MA/score plots.
      if (identical(color, "model_name") && "estimate_type" %in% colnames(contrast_df)) {
        color <- "estimate_type"
      }
      self$color <- color
      self$feature_id <- feature_id
      self$estimate <- estimate
      self$volcano_spec <- volcano
      self$score_spec <- score
      self$histogram_spec <- histogram
      self$fc_threshold <- fc_threshold
      self$contrast <- contrast
      self$avg_abundance <- avg_abundance
      self$crosstalk_group <- crosstalk_group
    },
    #' @description
    #' plot histogram of selected scores (e.g. p-value, FDR, t-statistics)
    histogram = function() {
      res <- list()
      if (length(self$histogram_spec) > 0) {
        for (spec in self$histogram_spec) {
          fig <- private$.histogram(score = spec)
          res[[spec$score]] <- fig
        }
        res
      }
    },
    #' @description
    #' plot histogram of differences (diff) fold change
    #' @param binwidth with of bin in histogram
    histogram_diff = function(binwidth = 0.05) {
      re <- range(private$.contrast_df[[self$estimate]], na.rm = TRUE)
      re[1] <- floor(re[1])
      re[2] <- ceiling(re[2])

      medians <- private$.contrast_df |>
        dplyr::group_by(.data[[self$contrast]]) |>
        dplyr::summarise(median = median(.data[[self$estimate]], na.rm = TRUE), .groups = "drop")
      fig <- ggplot(private$.contrast_df, aes(x = .data[[self$estimate]])) +
        theme_prolfqua() +
        geom_histogram(breaks = seq(from = re[1], to = re[2], by = binwidth)) +
        geom_vline(
          data = medians,
          aes(xintercept = .data$median),
          color = "red",
          linetype = "dashed",
          linewidth = 1
        ) +
        geom_vline(xintercept = 0, col = "grey40", linewidth = 1) +
        facet_wrap(vars(.data[[self$contrast]]))

      fig
    },
    #' @description
    #' volcano plots (fold change vs FDR)
    #' @param colour column name with color information default modelName
    #' @param legend default TRUE
    #' @param scales default fixed \code{\link[ggplot2]{facet_wrap}}, scales argument
    #' @param min_score optional lower bound for p-values or FDR values. If NULL,
    #' only exact zero and negative values are replaced with the smallest positive
    #' observed value in the same score column.
    volcano = function(
      colour = self$color,
      legend = TRUE,
      scales = c("fixed", "free", "free_x", "free_y"),
      min_score = NULL
    ) {
      private$.volcano(colour, legend, match.arg(scales), plotly = FALSE, min_score = min_score)
    },
    #' @description
    #' plotly volcano plots
    #' @param colour column in contrast matrix with colour coding
    #' @return list of ggplots
    #' @param legend default TRUE
    #' @param scales default fixed \code{\link[ggplot2]{facet_wrap}}, scales argument
    #' @param min_score optional lower bound for p-values or FDR values. If NULL,
    #' only exact zero and negative values are replaced with the smallest positive
    #' observed value in the same score column.
    volcano_plotly = function(
      colour = self$color,
      legend = TRUE,
      scales = c("fixed", "free", "free_x", "free_y"),
      min_score = NULL
    ) {
      rlang::check_installed("plotly", reason = "for interactive plots.")
      private$.volcano(colour, legend, match.arg(scales), plotly = TRUE, min_score = min_score)
    },
    #' @description
    #' ma plot
    #'
    #' MA plot displays the effect size estimate as a function
    #' of the mean protein intensity across groups.
    #' Each dot represents an observed protein.
    #' Red horizontal lines represent the fold-change threshold.
    #'
    #' Sometimes measured effects sizes (differences between samples groups)
    #' are biased by the signal intensity (here protein abundance).
    #' Such systematic effects can be explored using MA-plots.
    #'
    #' @param fc fold change abline
    #' @param colour column in contrast matrix with colour coding
    #' @param legend enable legend default TRUE
    #' @param rank default FALSE, if TRUE then rank of avgAbd is used.
    #' @return ggplot
    ma_plot = function(fc = self$fc_threshold, colour = self$color, legend = TRUE, rank = TRUE) {
      private$.ma_fig(private$.contrast_df, fc, colour, legend, rank)
    },
    #' @description
    #' ma plotly
    #' @param fc horizontal lines
    #' @param colour column in contrast matrix with colour coding.
    #' @param legend enable legend default TRUE
    #' @param rank default FALSE, if TRUE then rank of avgAbd is used.
    #' @return list of ggplots
    ma_plotly = function(fc = self$fc_threshold, colour = self$color, legend = TRUE, rank = FALSE) {
      rlang::check_installed("plotly", reason = "for interactive plots.")
      fig <- private$.ma_fig(private$.contrast_df, fc, colour, legend, rank, plotly_mode = TRUE)
      if (!is.null(fig)) {
        fig <- fig |> plotly::ggplotly(tooltip = "feature_id")
      }
      fig
    },
    #' @description
    #' plot a score against the log2 fc e.g. t-statistic
    #' @param scorespec list(score="statistics", fcthres = 2, thresh = 5)
    #' @param colour column with colour coding
    #' @param legend enable legend default TRUE
    #' @return list of ggplots
    score_plot = function(scorespec, colour = self$color, legend = TRUE) {
      if (!missing(scorespec)) {
        self$score_spec[[scorespec$score]] <- scorespec
      }
      res <- list()
      if (length(self$score_spec) > 0) {
        res <- private$.score_plot(
          private$.contrast_df,
          self$score_spec,
          colour = colour,
          legend = legend
        )
      }
      res
    },
    #' @description
    #' shows the number of significant proteins per contrasts
    #' @return list which contains ggplots and summary tables
    barplot_threshold = function() {
      bar_results <- list()
      for (i in seq_along(self$volcano_spec)) {
        score_name <- self$volcano_spec[[i]]$score
        score_threshold <- self$volcano_spec[[i]]$thresh
        filt <- dplyr::filter(
          private$.contrast_df,
          !is.na(.data[[score_name]]),
          .data[[score_name]] < score_threshold
        )
        if (is.numeric(self$fc_threshold)) {
          filt <- dplyr::filter(filt, abs(.data[[self$estimate]]) > self$fc_threshold)
        }
        summary_counts <- group_by(filt, .data[[self$contrast]], .data[[self$color]]) |>
          dplyr::summarize(n = n(), .groups = "drop")
        p <- ggplot(summary_counts, aes(x = .data[[self$contrast]], y = n, fill = .data[[self$color]])) +
          theme_prolfqua() +
          geom_col(position = "stack") +
          scale_fill_manual(values = .factor_palette(dplyr::n_distinct(summary_counts[[self$color]])))
        bar_results[[score_name]] <- list(plot = p, summary = summary_counts)
      }
      bar_results
    }
  ),
  private = list(
    .contrast_df = NULL,
    .ma_fig = function(contrast_df, fc, colour, legend, rank, plotly_mode = FALSE) {
      if (is.null(contrast_df[[self$avg_abundance]])) {
        if (!plotly_mode) {
          warning("Can't draw an MA plot without `group_1` and `group_2` columns.")
        }
        return(NULL)
      }
      abundance_col <- self$avg_abundance
      if (rank) {
        abundance_col <- paste0("rank_", self$avg_abundance)
        contrast_df <- contrast_df |>
          dplyr::group_by(.data[[self$contrast]]) |>
          dplyr::mutate(!!abundance_col := rank(.data[[self$avg_abundance]]))
      } else if (plotly_mode) {
        contrast_df <- contrast_df |> plotly::highlight_key(~feature_id, group = self$crosstalk_group)
      }
      private$.ma_plot(contrast_df, abundance_col, self$estimate, self$contrast, fc, colour = colour, legend = legend)
    },
    .volcano = function(colour, legend, scales, plotly, min_score) {
      fig <- list()
      for (score in self$volcano_spec) {
        column <- score$score
        plot_name <- score$name
        if (is.null(plot_name)) {
          plot_name <- column
        }
        contrasts2 <- private$.contrast_df |>
          dplyr::filter(!is.na(.data[[self$estimate]])) |>
          dplyr::filter(!is.na(.data[[column]])) |>
          dplyr::mutate(!!column := .floor_significance_values(.data[[column]], min_score))
        if (plotly) {
          contrasts2 <- contrasts2 |> plotly::highlight_key(~feature_id, group = self$crosstalk_group)
        }
        p <- .multigroup_volcano(
          contrasts2,
          effect = self$estimate,
          significance = column,
          contrast = self$contrast,
          text = "feature_id",
          xintercept = if (is.numeric(self$fc_threshold)) {
            c(-self$fc_threshold, self$fc_threshold)
          } else {
            NULL
          },
          yintercept = score$thresh,
          colour = colour,
          scales = scales
        )
        if (!legend) {
          p <- p + guides(colour = "none")
        }
        if (plotly) {
          p <- plotly::ggplotly(p, tooltip = "feature_id")
        }
        fig[[plot_name]] <- p
      }
      fig
    },
    .histogram = function(score) {
      breaks <- score$breaks
      if (!is.numeric(breaks) || length(breaks) < 2) {
        abort_bad_argument(
          "histogram",
          "give numeric `breaks` (bin boundaries) for every score",
          not = paste0("no `breaks` for ", score$score)
        )
      }
      score <- score$score
      plot <- private$.contrast_df |>
        ggplot(aes(x = .data[[score]])) +
        theme_prolfqua() +
        geom_histogram(breaks = breaks) +
        facet_wrap(vars(.data[[self$contrast]]))
      plot
    },
    .ma_plot = function(x, avg_abundance, estimate, contrast, fc, colour = NULL, legend = TRUE) {
      p <- ggplot(
        x,
        aes(x = .data[[avg_abundance]], y = .data[[estimate]], text = .data$feature_id, colour = .data[[colour]])
      ) +
        theme_prolfqua(grid = TRUE) +
        geom_point(alpha = 0.3, size = 0.8) +
        scale_colour_manual(values = .contrast_colour_values(colour, x[[colour]])) +
        facet_wrap(vars(.data[[contrast]]))
      if (is.numeric(fc)) {
        p <- p + geom_hline(yintercept = c(-fc, fc), linetype = "dashed", colour = "red")
      }

      if (!legend) {
        p <- p + guides(colour = "none")
      }
      p
    },
    .score_plot = function(x, scores, colour, legend = TRUE) {
      fig <- list()
      for (score in scores) {
        xlim <- self$fc_threshold
        ylim <- score$thresh
        score <- score$score
        ylims <- c(sign(min(x[[score]], na.rm = TRUE)) * ylim, sign(max(x[[score]], na.rm = TRUE)) * ylim)
        p <- ggplot(
          x,
          aes(x = .data[[self$estimate]], y = .data[[!!score]], text = .data$feature_id, colour = .data[[colour]])
        ) +
          theme_prolfqua(grid = TRUE) +
          scale_colour_manual(values = .contrast_colour_values(colour, x[[colour]])) +
          geom_point(alpha = 0.3, size = 0.8) +
          facet_wrap(vars(.data[[self$contrast]])) +
          geom_hline(yintercept = 0, colour = "black") +
          geom_vline(xintercept = 0, colour = "black") +
          geom_hline(yintercept = ylims, colour = "red", linetype = "dashed")

        if (is.numeric(xlim)) {
          p <- p + geom_vline(xintercept = c(-xlim, xlim), colour = "red", linetype = "dashed")
        }

        if (!legend) {
          p <- p + guides(colour = "none")
        }
        fig[[score]] <- p
      }
      fig
    }
  )
)
