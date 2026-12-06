# ContrastsInterface ----
#' Base class for all Contrasts classes
#'
#' Defines the methods every contrast class provides. Subclasses implement `get_contrasts()`; the shared methods
#' (`get_plotter()`, `to_wide()`, `get_rank()`, `get_ora()`, `filter_significant()`, `get_missing()`) build on it,
#' so they behave the same for every modelling backend. Contrast objects are usually obtained from
#' [build_contrast_analysis()].
#' @return An R6 class generator.
#' @export
#' @examples
#' int <- ContrastsInterface$new()
#' # get_plotter / to_wide / get_rank / get_ora / filter_significant call get_contrasts()
#' # internally, which is not implemented on the bare interface, so they surface that error.
#' abstract <- c("get_contrast_sides", "get_contrasts", "get_missing", "get_plotter", "to_wide",
#'   "get_rank", "get_ora", "filter_significant")
#' for (m in abstract) {
#'   stopifnot(inherits(try(int[[m]](), silent = TRUE), "try-error"))
#' }
#' identical(int$extra_artifacts(), list())
#' int$column_description()
ContrastsInterface <- R6::R6Class(
  "ContrastsInterface",
  public = list(
    #' @field config \code{\link{ContrastConfiguration}} describing the
    #'   backend's column-role mapping and behaviour flags. Subclasses
    #'   should populate this in \code{initialize()} so generic consumers
    #'   can resolve column names without hard-coding them.
    config = NULL,
    #' @description
    #' Return the \code{\link{ContrastConfiguration}}, constructing an
    #' LM-flavoured default on demand if a subclass has not set one.
    get_config = function() {
      if (is.null(self$config)) {
        feature_id <- if (length(self$feature_id) > 0) self$feature_id else character()
        self$config <- ContrastConfiguration$new(feature_id = feature_id)
      }
      self$config
    },
    #' @description
    #' get table with sides of the contrast
    get_contrast_sides = function() {
      abort_prolfqua("`get_contrast_sides()` is not implemented for this class.")
    },
    #' @description
    #' get table with contrast results (similar to limma topTable function)
    #' @param all return all columns (TRUE) or the standard ones (FALSE)
    get_contrasts = function(all = FALSE) {
      abort_prolfqua("`get_contrasts()` is not implemented for this class.")
    },
    #' @description
    #' return \code{\link{ContrastsPlotter}} for the contrast results
    #' @param fc_threshold fold change threshold to show in plots
    #' @param fdr_threshold FDR threshold to show in plots
    #' @return \code{\link{ContrastsPlotter}}
    get_plotter = function(fc_threshold = 1, fdr_threshold = 0.1) {
      ContrastsPlotter$new(
        self$get_contrasts(),
        feature_id = self$feature_id,
        fc_threshold = fc_threshold,
        volcano = lapply(private$volcano_scores, function(score) list(score = score, thresh = fdr_threshold)),
        score = list(list(score = "statistic", thresh = 5))
      )
    },
    #' @description
    #' deprecated, use `get_plotter()`
    #' @param ... arguments of `get_plotter()`, whose defaults differ between contrast classes
    get_Plotter = function(...) {
      .deprecate_method("get_Plotter", "get_plotter")
      self$get_plotter(...)
    },
    #' @description
    #' convert contrast results to wide format
    #' @param columns value columns to spread next to \code{estimate}
    #' @return data.frame
    to_wide = function(columns = c("p.value", "FDR", "statistic")) {
      .pivot_contrasts_to_wide(
        self$get_contrasts(),
        feature_id = self$feature_id,
        columns = c("estimate", columns),
        contrast = "contrast"
      )
    },
    #' @description
    #' get protein x contrast pairs that could not be estimated.
    #' Returns a data.frame with hierarchy columns and contrast, or 0 rows.
    get_missing = function() {
      abort_prolfqua("`get_missing()` is not implemented for this class.")
    },
    #' @description
    #' get rank-list input table for enrichment tools.
    #'
    #' If the backend's \code{\link{ContrastConfiguration}} has a p-value
    #' column the default rank score is signed
    #' \code{sign(effect) * -log10(p.value)}. Otherwise the default is the
    #' effect column itself.
    #' @param score column name to use as rank score, or \code{NULL} to
    #'   pick from the config
    #' @return data.frame with feature id, contrast, and score columns.
    get_rank = function(score = NULL) {
      contrasts <- self$get_contrasts()
      cfg <- self$get_config()
      feature_id <- private$feature_columns(cfg)
      contrast_col <- cfg$contrast_col
      effect_col <- cfg$effect_col
      pvalue_col <- cfg$pvalue_col
      if (is.null(score)) {
        if (cfg$has_pvalue() && all(c(effect_col, pvalue_col) %in% colnames(contrasts))) {
          contrasts$.rank_score <- sign(contrasts[[effect_col]]) *
            (-log10(contrasts[[pvalue_col]]))
          score_col_internal <- ".rank_score"
        } else {
          score_col_internal <- effect_col
        }
      } else {
        score_col_internal <- score
      }
      .stop_if_missing_columns(contrasts, c(feature_id, contrast_col, score_col_internal), "create rank table")
      rank_table <- contrasts |>
        dplyr::select(
          dplyr::all_of(feature_id),
          contrast = dplyr::all_of(contrast_col),
          score = dplyr::all_of(score_col_internal)
        ) |>
        dplyr::filter(!is.na(.data$score))
      rank_table
    },
    #' @description
    #' get ORA input table - features passing the FDR and absolute
    #' effect-size threshold in the requested direction.
    #' @param up if TRUE return positive effects, otherwise negative effects
    #' @param FDR_threshold false discovery rate threshold
    #' @param diff_threshold absolute effect-size threshold
    #' @return filtered contrast data.frame for ORA input.
    get_ora = function(up = TRUE, FDR_threshold = 0.05, diff_threshold = 1) {
      contrasts <- self$get_contrasts()
      cfg <- self$get_config()
      effect_col <- cfg$effect_col
      fdr_col <- cfg$fdr_col
      required <- c(private$feature_columns(cfg), cfg$contrast_col, fdr_col, effect_col)
      .stop_if_missing_columns(contrasts, required, "create ORA table")
      direction <- if (up) 1 else -1
      ora <- contrasts[
        contrasts[[fdr_col]] < FDR_threshold &
          !is.na(contrasts[[fdr_col]]) &
          direction * contrasts[[effect_col]] > diff_threshold &
          !is.na(contrasts[[effect_col]]),
      ]
      ora
    },
    #' @description
    #' Filter contrast rows that pass the FDR and effect-size threshold.
    #'
    #' By default this is symmetric on the effect column
    #' (\code{|effect| > diff_threshold}). For backends whose
    #' \code{\link{ContrastConfiguration}} has
    #' \code{significance_directional = TRUE} (e.g. SAINTexpress, where
    #' only positive enrichment is biologically meaningful), the filter
    #' is one-sided (\code{effect > diff_threshold}).
    #' @param FDR_threshold false discovery rate threshold
    #' @param diff_threshold effect-size threshold
    #' @return filtered contrast data.frame.
    filter_significant = function(FDR_threshold = 0.05, diff_threshold = 1) {
      contrasts <- self$get_contrasts()
      cfg <- self$get_config()
      fdr_col <- cfg$fdr_col
      effect_col <- cfg$effect_col
      .stop_if_missing_columns(contrasts, c(fdr_col, effect_col), "filter significant contrasts")
      effect_predicate <- if (isTRUE(cfg$significance_directional)) {
        contrasts[[effect_col]] > diff_threshold
      } else {
        abs(contrasts[[effect_col]]) > diff_threshold
      }
      keep <- contrasts[[fdr_col]] < FDR_threshold &
        !is.na(contrasts[[fdr_col]]) &
        effect_predicate &
        !is.na(contrasts[[effect_col]])
      contrasts[keep, , drop = FALSE]
    },
    #' @description
    #' Per-feature summary table for downstream report grobs. Returns a
    #' small data.frame with canonical column names
    #' \code{contrast}, \code{effect}, \code{score}, \code{fdr}
    #' regardless of backend.
    #' @param rounded if TRUE round numeric columns to `digits` significant digits
    #' @param digits significant digits when `rounded` (default 3, the prolfquapp report convention)
    contrast_summary_table = function(rounded = TRUE, digits = 3) {
      contrasts <- self$get_contrasts()
      cfg <- self$get_config()
      contrast_col <- cfg$contrast_col
      effect_col <- cfg$effect_col
      score_col <- cfg$score_col
      fdr_col <- cfg$fdr_col
      .stop_if_missing_columns(contrasts, c(contrast_col, effect_col, score_col, fdr_col), "build contrast summary")
      res <- data.frame(
        contrast = contrasts[[contrast_col]],
        effect = contrasts[[effect_col]],
        score = contrasts[[score_col]],
        fdr = contrasts[[fdr_col]],
        stringsAsFactors = FALSE
      )
      if (isTRUE(rounded)) {
        numeric_cols <- c("effect", "score", "fdr")
        res[numeric_cols] <- lapply(res[numeric_cols], function(x) if (is.numeric(x)) signif(x, digits) else x)
      }
      res
    },
    #' @description
    #' Backend-specific extra artifacts that a report should carry
    #' along with the contrast results (e.g. SAINT input tables).
    #' Default returns an empty named list.
    extra_artifacts = function() {
      list()
    },
    #' @description
    #' column description
    column_description = function() {
      description <- c(
        "model_name" = "selected analysis method / facade key (e.g. lm, rfit, limma_impute)",
        "estimate_type" = "how the estimate was produced: observed, lod_imputed, or missing_fallback",
        "contrast" = "name of difference e.g. group1_vs_group2",
        "avg_abundance" = "mean abundance value of protein in all samples",
        "estimate" = "difference among conditions",
        "FDR" = "false discovery rate",
        "statistic" = "t-statistics",
        "std.error" = "standard error",
        "std.error.unmoderated" = "standard error before empirical-Bayes variance moderation",
        "df" = "degrees of freedom",
        "df.unmoderated" = "degrees of freedom before empirical-Bayes prior degrees of freedom are added",
        "p.value" = "p-value",
        "conf.low" = "lower value of 95 confidence interval",
        "conf.high" = "high value of 95 confidence interval",
        "sigma" = "residual standard deviation of linear model (needed for empirical Bayes variance shrinkage)."
      )
      description <- data.frame(column_name = names(description), description = description)
      description
    }
  ),
  private = list(
    # score columns shown as volcano plots by the default get_plotter()
    volcano_scores = c("p.value", "FDR"),
    feature_columns = function(cfg) {
      if (length(cfg$feature_id) == 0) self$feature_id else cfg$feature_id
    }
  )
)

#' Require columns needed by a contrast operation
#' @param contrasts named character vector of contrast expressions
#' @param required column names required by the operation
#' @param action operation described in a missing-column error
#' @noRd
.stop_if_missing_columns <- function(contrasts, required, action) {
  missing_columns <- setdiff(required, colnames(contrasts))
  if (length(missing_columns) > 0) {
    abort_prolfqua(
      "Cannot ",
      action,
      ". Missing columns: ",
      toString(missing_columns),
      class = c("prolfqua_error_missing_column", "prolfqua_error_bad_argument")
    )
  }
}

#' Lead the contrast table with the model identity: model_name, then estimate_type.
#' @param contrast_result computed contrast table
#' @param model_name model identity stored in output
#' @param estimate_type label distinguishing observed and imputed estimates
#' @noRd
.stamp_model_identity <- function(contrast_result, model_name, estimate_type) {
  contrast_result$estimate_type <- estimate_type
  contrast_result <- dplyr::mutate(contrast_result, model_name = .env$model_name, .before = 1)
  dplyr::relocate(contrast_result, "estimate_type", .after = "model_name")
}


# Merge contrasts ----
#' Merge contrast results coming from two different model.
#'
#' Typically used to fill proteins missing from \code{Contrasts} with
#' estimates from another model, e.g. the LOD-imputed refits of \code{build_contrast_analysis(method = "lm_impute")}
#'
#' @param prefer contrasts to use preferentially
#' @param add contrasts to add from if missing in prefer
#' @param model_name deprecated and ignored; the merged model is named `<prefer>_<add>` after the model names of
#'   `prefer` and `add`
#' @return A list of three `ContrastsTable` objects: `merged`, all contrasts of `prefer` plus those of `add` for
#'   features missing from `prefer`; `more`, only the added contrasts; `same`, the contrasts of `add` for features
#'   that `prefer` already has.
#' @export
#' @family modelling
#'
#' @examples
#' prefer_df <- data.frame(
#'   protein_Id = c("P1", "P2"),
#'   contrast = "A_vs_B",
#'   model_name = "prefer",
#'   estimate = c(1, 2),
#'   p.value = c(0.01, 0.2),
#'   FDR = c(0.02, 0.2),
#'   statistic = c(3, NA)
#' )
#' add_df <- data.frame(
#'   protein_Id = c("P1", "P2"),
#'   contrast = "A_vs_B",
#'   model_name = "add",
#'   estimate = c(1.1, 2.1),
#'   p.value = c(0.02, 0.03),
#'   FDR = c(0.03, 0.04),
#'   statistic = c(2.8, 2.5)
#' )
#' prefer <- contrasts_table(prefer_df, feature_id = "protein_Id", model_name = "prefer")
#' add <- contrasts_table(add_df, feature_id = "protein_Id", model_name = "add")
#' merged <- merge_contrasts_results(prefer, add)
#' merged$merged$get_contrasts()
merge_contrasts_results <- function(prefer, add, model_name) {
  if (!missing(model_name)) {
    .Deprecated(
      msg = paste0(
        "Argument `model_name` of merge_contrasts_results() is deprecated and ignored; ",
        "the merged model is named <prefer>_<add>."
      )
    )
  }
  c_a <- prefer$get_contrasts()
  c_b <- add$get_contrasts()

  if (length(colnames(c_a)) < length(colnames(c_b))) {
    c_b <- dplyr::select(c_b, dplyr::all_of(colnames(c_a)))
  }

  c_a <- dplyr::filter(c_a, !is.na(.data$statistic))
  more_id <- dplyr::setdiff(
    distinct(select(c_b, dplyr::all_of(c(prefer$feature_id, "contrast")))),
    distinct(select(c_a, dplyr::all_of(c(add$feature_id, "contrast"))))
  )
  more <- inner_join(more_id, c_b, by = c(prefer$feature_id, "contrast"), relationship = "one-to-one")

  same_id <- select(c_a, dplyr::all_of(c(add$feature_id, "contrast")))
  same <- inner_join(same_id, c_b, by = c(add$feature_id, "contrast"), relationship = "one-to-one")

  if (prefer$model_name == add$model_name) {
    prefer_model_name <- paste0(prefer$model_name, "_prefer")
    add_model_name <- paste0(add$model_name, "_add")
    c_a$model_name <- prefer_model_name
    more$model_name <- add_model_name
  } else {
    prefer_model_name <- prefer$model_name
    add_model_name <- add$model_name
  }

  merged <- bind_rows(c_a, more)
  merged$model_name <- factor(merged$model_name, levels = c(levels(factor(c_a$model_name)), add_model_name))

  merged <- ContrastsTable$new(
    merged,
    feature_id = prefer$feature_id,
    model_name = paste0(prefer_model_name, "_", add_model_name)
  )
  more <- ContrastsTable$new(more, feature_id = prefer$feature_id, model_name = add_model_name)
  same <- ContrastsTable$new(same, feature_id = prefer$feature_id, model_name = add_model_name)
  list(merged = merged, more = more, same = same)
}
