#LFQData ----
#'
#' LFQData R6 class
#'
#' The data container of prolfqua: one table in long format, one row per feature (for example peptide) and sample,
#' plus an [AnalysisConfiguration] that names the hierarchy, factor, sample and response columns.
#' [transform_lfqdata()] normalizes it; its decorators (`get_aggregator()`, `get_stats()`, `get_plotter()`,
#' `get_summariser()`) aggregate, summarise and plot the data, and [build_contrast_analysis()] fits models to it.
#'
#' @section Missing Data Assumptions:
#' The filtering and imputation methods in this package assume that
#' missing values are Missing Completely At Random (MCAR) or Missing At
#' Random (MAR). Abundance-dependent missingness (MNAR), which is common
#' in DDA proteomics, is not modelled. When low intensities are missing,
#' fold changes of down-regulated proteins shrink toward zero; LOD imputation
#' (the \code{_impute} methods) caps estimates at the LOD and does not remove
#' this bias. MNAR can also inflate false discovery rates. How \code{NA},
#' zero and non-finite intensities are treated is described in
#' \code{\link{prolfqua-package}}, section "Missing and non-finite values".
#'
#' @return An R6 class generator.
#' @export
#' @family LFQData
#' @examples
#'
#' istar <- sim_lfq_data(level = "peptide")
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata <- lfqdata$filter_proteins_by_peptide_count()
#' tmp <- lfqdata$data_wide()
#' stopifnot(nrow(tmp$data) == nrow(tmp$rowdata))
#' stopifnot(ncol(tmp$data) == nrow(tmp$annotation) + ncol(tmp$rowdata))
#'
#' stopifnot("data.frame" %in% class(tmp$data))
#' tmp <- lfqdata$data_wide(as.matrix = TRUE)
#' stopifnot("matrix" %in% class(tmp$data))
#' stopifnot(lfqdata$is_transformed())
#' lfqdata$get_summariser()$summarize_hierarchy()
#'
#' lfqdata$response()
#' renamed <- lfqdata$rename_response("peptide.intensity")
#' renamed$response()
#' lfqdata$response()
#' stopifnot("LFQData" %in% class(lfqdata$get_copy()))
#' stopifnot("LFQDataStats" %in% class(lfqdata$get_stats()))
#' stopifnot("LFQDataSummariser" %in% class(lfqdata$get_summariser()))
#' stopifnot("LFQDataPlotter" %in% class(lfqdata$get_plotter()))
#' stopifnot("AggregateMedpolish" %in% class(lfqdata$get_aggregator("medpolish")))
#'
#' tmp <-lfqdata$get_sample(5, seed = 4)
#' stopifnot(nrow(tmp$hierarchy()) == 5)
#'
#' @srrstats {G2.8} LFQData wraps validated numeric measurements and their AnalysisConfiguration for all facades.
#' @srrstats {RE4.13} LFQData exposes categorical predictor values, factor keys and configuration.
#' @srrstats {RE7.2} Tests preserve feature IDs and sample alignment, including wide-to-long roundtrips.
LFQData <- R6::R6Class(
  "LFQData",
  private = list(
    .data = NULL,
    .config = NULL,
    .record = NULL,
    # new LFQData holding `data`, continuing this record with one step
    .derive = function(data, call, args = list(), config = private$.config, inputs = list()) {
      result <- LFQData$new(data, config, prefix = self$prefix, record = private$.record)
      result$get_record()$add_step(call, args, inputs = inputs)
      result
    },
    # new LFQData without the dropped rows, recording the removed top-level ids
    .remove_rows = function(pdata, keep, step, reason) {
      top <- self$hierarchy_keys()[1]
      result <- private$.derive(pdata[keep, , drop = FALSE], step)
      record <- result$get_record()
      record$record("features removed", pdata[[top]][!keep], reason, response = self$response())
      record$report()
      result
    },
    # proportion of distinct modelling-level keys (feature_id) whose top-level
    # hierarchy id (protein_Id) is flagged by `detector` (is_decoy / is_contaminant).
    .prefix_proportion = function(detector, pattern) {
      top <- self$hierarchy_keys()[1]
      sid <- self$feature_id()
      keys <- self$data_long() |>
        dplyr::select(dplyr::all_of(unique(c(top, sid)))) |>
        dplyr::distinct()
      n_total <- nrow(dplyr::distinct(dplyr::select(keys, dplyr::all_of(sid))))
      if (n_total == 0) {
        return(0)
      }
      flagged <- detector(keys[[top]], pattern)
      n_flag <- nrow(dplyr::distinct(
        dplyr::select(keys[flagged, , drop = FALSE], dplyr::all_of(sid))
      ))
      n_flag / n_total
    }
  ),
  public = list(
    #' @field prefix e.g. "peptide_", "protein_", "compound_"
    prefix = "",
    #' @description
    #' initialize
    #' @param data prepared long-format data.frame, tibble or data.table (one row per sample and hierarchy key;
    #'   see \code{\link{build_lfqdata}} for raw input); stored as a tibble
    #' @param config AnalysisConfiguration naming the column roles
    #' @param prefix one character string, used as output prefix
    #' @param record internal: record of the object this one continues; a copy is kept. NULL starts a new record
    #'   with an \code{LFQData$new} step holding the configuration.
    initialize = function(data, config, prefix = "ms_", record = NULL) {
      .assert_response_data(data, config)
      .assert_string(prefix)
      # one class for every input (data.frame, tibble, data.table), so column extraction behaves the same
      data <- tibble::as_tibble(data)
      keys <- c(config$file_name, config$hierarchy_keys())
      missing_keys <- setdiff(keys, names(data))
      if (length(missing_keys) > 0L) {
        abort_missing_columns(missing_keys)
      }
      .assert_unique_keys(data, keys)
      private$.data <- .drop_response_attributes(data, config$get_response())
      private$.config <- config$clone(deep = TRUE)
      self$prefix <- prefix
      if (is.null(record)) {
        private$.record <- Record$new()
        private$.record$add_step("LFQData$new", list(config = r6_extract_values(config), prefix = prefix))
      } else {
        private$.record <- record$clone(deep = TRUE)
      }
    },
    #' @description
    #' internal: the record of this data, see \code{\link{settings}} and \code{\link{provenance}}
    #' @return Record object
    get_record = function() {
      private$.record
    },
    #' @description
    #' print samples, response, hierarchy counts, samples per factor level, missing responses and provenance
    #' @param digits significant digits of printed numbers (default 3)
    #' @param ... unused
    #' @return self (invisible)
    print = function(digits = 3, ...) {
      data <- self$data_long()
      response <- self$response()
      samples <- self$factors()
      keys <- self$hierarchy_keys()
      levels <- vapply(seq_along(keys), function(i) dplyr::n_distinct(data[keys[seq_len(i)]]), integer(1))
      n_missing <- sum(is.na(data[[response]]))
      range <- range(data[[response]], na.rm = TRUE)
      cat("LFQData:", nrow(samples), "samples\n")
      cat("Response:", response, if (self$is_transformed()) "(transformed)" else "(not transformed)", "\n")
      cat("Hierarchy:", paste(keys, levels, collapse = ", "), "\n")
      for (key in self$relevant_factor_keys()) {
        counts <- table(samples[[key]])
        cat("Samples per ", key, ": ", paste(names(counts), counts, collapse = ", "), "\n", sep = "")
      }
      cat(
        "Response range: ",
        paste(trimws(formatC(range, digits = digits, format = "g")), collapse = " to "),
        "; missing ",
        n_missing,
        " of ",
        nrow(data),
        " (",
        trimws(formatC(100 * n_missing / nrow(data), digits = digits, format = "g")),
        "%)\n",
        sep = ""
      )
      cat(.record_line(private$.record$steps(), private$.record$events()), "\n")
      invisible(self)
    },
    #' @description
    #' the same configuration with other data, e.g. rows filtered or annotation columns joined
    #' @param new_data data frame with the columns the configuration names
    #' @return new LFQData; this one is unchanged
    with_data = function(new_data) {
      if (!is.data.frame(new_data)) {
        abort_bad_argument("new_data", "be a data frame", not = paste(class(new_data), collapse = "/"))
      }
      .assert_config_columns(new_data, private$.config)
      private$.derive(new_data, "with_data", list(nrow_before = nrow(private$.data)))
    },
    #' @description
    #' a copy of the AnalysisConfiguration; changing it does not change this \code{LFQData}, use
    #'   \code{with_config()} for that
    #' @return AnalysisConfiguration
    get_config = function() {
      private$.config$clone(deep = TRUE)
    },
    #' @description
    #' the same data with one configuration field changed, e.g. \code{hierarchy_depth} or
    #'   \code{is_response_transformed}
    #' @param field configuration field name
    #' @param value new value
    #' @return new LFQData; this one is unchanged
    with_config = function(field, value) {
      .assert_string(field)
      config <- private$.config$clone(deep = TRUE)
      config[[field]] <- value
      .assert_config_columns(private$.data, config)
      private$.derive(private$.data, "with_config", list(field = field, value = value), config = config)
    },
    #' @description
    #' get deep copy
    get_copy = function() {
      self$clone(deep = TRUE)
    },
    #' @description
    #' can the data be aggregated, i.e. is there a hierarchy level below the
    #' modelled one (`hierarchy_depth`)
    #' @return logical
    is_aggregatable = function() {
      n_levels <- length(self$hierarchy_keys())
      n_levels > 1 && length(self$relevant_hierarchy_keys()) < n_levels
    },
    #' @description
    #' samples subset of data
    #' @param size size of subset default 100
    #' @param seed set seed
    get_sample = function(size = 100, seed = NULL) {
      sample_data <- function() {
        .sample_subset(size = size, self$data_long(), self$relevant_hierarchy_keys())
      }
      subset <- if (is.null(seed)) {
        sample_data()
      } else {
        withr::with_seed(seed, sample_data())
      }
      private$.derive(subset, "get_sample", list(size = size, seed = seed))
    },
    #' @description
    #' get subset of data
    #' @param x data frame with columns containing feature_id
    get_subset = function(x) {
      x <- select(x, any_of(self$feature_id())) |> distinct()
      if (ncol(x) == 0L) {
        abort_missing_columns(self$feature_id(), data_nm = "x")
      }
      subset <- inner_join(x, self$data_long(), by = colnames(x), relationship = "one-to-many")
      private$.derive(subset, "get_subset", list(x = x))
    },
    #' @description
    #' get feature ID columns
    feature_id = function() {
      private$.config$hierarchy_keys_depth()
    },
    #' @description
    #' is the response transformed (e.g. log2); change it with \code{with_config("is_response_transformed", TRUE)}
    #' @return logical
    is_transformed = function() {
      private$.config$is_response_transformed
    },
    #' @description
    #' set intensities below `threshold` to NA (some software reports missing values as 0) and drop features left
    #' without any intensity
    #' @param threshold default 4.
    #' @return new LFQData; this one is unchanged
    remove_small_intensities = function(threshold = 4) {
      response <- self$response()
      before <- self$data_long()
      small <- !is.na(before[[response]]) & before[[response]] < threshold
      kept <- dplyr::filter(before, .data[[response]] >= .env$threshold)
      features <- self$hierarchy_keys()
      removed <- setdiff(.key_ids(before, features), .key_ids(kept, features))
      cfg <- private$.config
      kept <- .complete_cases_impl(kept, cfg$file_name, cfg$sample_name, cfg$factor_keys(), features)
      result <- private$.derive(kept, "remove_small_intensities", list(threshold = threshold))
      record <- result$get_record()
      reason <- paste0("intensity below ", threshold)
      small_ids <- .key_ids(before[small, ], features)
      record$record("values set to NA", small_ids, reason, n = sum(small), response = response)
      record$record("features removed", removed, reason, response = response)
      record$report()
      result
    },
    #' @description
    #' remove parents (e.g. proteins) with fewer than `threshold` distinct
    #' children (e.g. peptides) and add the count as a column. By default the
    #' second hierarchy level is counted within the first, independent of
    #' `hierarchy_depth`; a hierarchy with one level is an error.
    #' @param threshold minimum number of children, default `config$min_peptides_protein`
    #' @param parent parent key column, default the first hierarchy key
    #' @param child child key column, default the second hierarchy key
    #' @return new LFQData; this one is unchanged
    filter_proteins_by_peptide_count = function(threshold = NULL, parent = NULL, child = NULL) {
      cfg <- private$.config
      keys <- cfg$hierarchy_keys()
      parent <- parent %||% keys[1]
      child <- child %||% keys[2]
      threshold <- threshold %||% cfg$min_peptides_protein
      before <- self$data_long()
      filtered <- filter_proteins_by_peptide_count(
        before,
        cfg,
        parent = parent,
        child = child,
        threshold = threshold
      )
      inform_prolfqua("filter_proteins_by_peptide_count: column added: ", filtered$name)
      result <- private$.derive(
        filtered$data,
        "filter_proteins_by_peptide_count",
        list(threshold = threshold, parent = parent, child = child)
      )
      record <- result$get_record()
      record$record(
        "features removed",
        setdiff(unique(before[[parent]]), unique(filtered$data[[parent]])),
        paste0(parent, " with fewer than ", threshold, " ", child),
        response = self$response()
      )
      record$report()
      result
    },
    #' @description
    #' set the response of rows whose identification q-value is above `threshold` to NA and drop features left
    #' without any row; rows without a q-value are kept
    #' @param threshold largest q-value kept, one number
    #' @param column q-value column, default `config$ident_q_value`
    #' @return new LFQData; this one is unchanged
    filter_qvalue = function(threshold, column = NULL) {
      column <- column %||% private$.config$ident_q_value
      .assert_string(column)
      .assert_number(threshold, "be one number")
      before <- self$data_long()
      if (!column %in% names(before)) {
        abort_missing_columns(column)
      }
      response <- self$response()
      above <- !is.na(before[[column]]) & before[[column]] > threshold
      kept <- dplyr::filter(before, is.na(.data[[column]]) | .data[[column]] <= .env$threshold)
      features <- self$hierarchy_keys()
      removed <- setdiff(.key_ids(before, features), .key_ids(kept, features))
      cfg <- private$.config
      kept <- .complete_cases_impl(kept, cfg$file_name, cfg$sample_name, cfg$factor_keys(), features)
      result <- private$.derive(kept, "filter_qvalue", list(threshold = threshold, column = column))
      record <- result$get_record()
      reason <- paste0(column, " above ", threshold)
      above_ids <- .key_ids(before[above, ], features)
      record$record("values set to NA", above_ids, reason, n = sum(above), response = response)
      record$record("features removed", removed, reason, response = response)
      record$report()
      result
    },
    #' @description
    #' keep the rows flagged as proteotypic; rows whose flag is FALSE or NA are removed. The flag column need not be
    #' configured: \code{LFQData$new()} keeps columns the configuration does not name.
    #' @param column logical column flagging proteotypic rows, default "proteotypic"
    #' @return new LFQData; this one is unchanged
    filter_proteotypic = function(column = "proteotypic") {
      .assert_string(column)
      before <- self$data_long()
      if (!column %in% names(before)) {
        abort_missing_columns(column)
      }
      kept <- dplyr::filter(before, .data[[column]])
      features <- self$hierarchy_keys()
      removed <- setdiff(.key_ids(before, features), .key_ids(kept, features))
      result <- private$.derive(kept, "filter_proteotypic", list(column = column))
      record <- result$get_record()
      record$record("features removed", removed, paste0("not proteotypic (", column, ")"), response = self$response())
      record$report()
      result
    },
    #' @description
    #' remove decoy / reverse-database entries (rows whose top-level hierarchy id,
    #' e.g. protein_Id, is a decoy). Detection uses the configured
    #' `pattern_decoys` unioned with the built-in defaults (see
    #' \code{\link{is_decoy}}); decoys are always detectable even when no pattern
    #' is configured. Returns a new decoy-free LFQData (self is not modified).
    #' @return LFQData without decoys
    remove_decoys = function() {
      top <- self$hierarchy_keys()[1]
      pdata <- self$data_long()
      keep <- !prolfqua::is_decoy(pdata[[top]], self$get_config()$pattern_decoys)
      private$.remove_rows(pdata, keep, "remove_decoys", "decoy")
    },
    #' @description
    #' remove contaminant entries (rows whose top-level hierarchy id, e.g.
    #' protein_Id, is a contaminant). Detection uses the configured
    #' `pattern_contaminants` unioned with the built-in defaults (see
    #' \code{\link{is_contaminant}}). Returns a new contaminant-free LFQData
    #' (self is not modified).
    #' @return LFQData without contaminants
    remove_contaminants = function() {
      top <- self$hierarchy_keys()[1]
      pdata <- self$data_long()
      keep <- !prolfqua::is_contaminant(pdata[[top]], self$get_config()$pattern_contaminants)
      private$.remove_rows(pdata, keep, "remove_contaminants", "contaminant")
    },
    #' @description
    #' proportion of modelling-level keys (feature_id, e.g. protein or peptide by
    #' `hierarchy_depth`) that are decoys - an empirical-FDR / target-decoy QC
    #' signal. Decoy status derives from the top-level hierarchy id (protein_Id).
    #' @return numeric in \[0, 1\]
    decoy_proportion = function() {
      private$.prefix_proportion(prolfqua::is_decoy, self$get_config()$pattern_decoys)
    },
    #' @description
    #' add rows with NA response for every sample and hierarchy combination absent from the data
    #' @return new LFQData; this one is unchanged
    complete_cases = function() {
      private$.derive(.complete_cases(self), "complete_cases")
    },
    #' @description
    #' converts the data to wide
    #' @param as.matrix return as data.frame or matrix
    #' @param value see possible lfqdata$get_config()$value_vars()
    #' @return list with data, annotation, and configuration
    #'
    data_wide = function(as.matrix = FALSE, value = NULL) {
      cfg <- self$get_config()
      if (!is.null(value)) {
        if (!all(value %in% cfg$value_vars())) {
          abort_bad_argument("value", paste0("be one of ", toString(cfg$value_vars())), not = value)
        }
      }
      wide <- .tidy_to_wide_config(self, as.matrix = as.matrix, value = value %||% self$response())
      wide$config <- cfg$clone(deep = TRUE)
      wide
    },
    #' @description
    #' Annotation table
    #' @return data.frame
    factors = function() {
      .table_factors(self$data_long(), self$file_name(), self$sample_name(), self$factor_keys())
    },
    #' @description
    #' Hierarchy table
    hierarchy = function() {
      hk <- self$relevant_hierarchy_keys()
      hkdf <- self$data_long() |> select(all_of(hk)) |> distinct()
      hkdf
    },
    #' @description
    #' name of response variable
    #' @return data.frame
    response = function() {
      private$.config$get_response()
    },
    #' @description
    #' return all hierarchy column names
    hierarchy_keys = function() {
      private$.config$hierarchy_keys()
    },
    #' @description
    #' return hierarchy column names at current depth (alias for feature_id)
    relevant_hierarchy_keys = function() {
      private$.config$hierarchy_keys_depth()
    },
    #' @description
    #' return all factor column names
    factor_keys = function() {
      private$.config$factor_keys()
    },
    #' @description
    #' return factor column names at current depth
    relevant_factor_keys = function() {
      private$.config$factor_keys_depth()
    },
    #' @description
    #' return sample name column
    sample_name = function() {
      private$.config$sample_name
    },
    #' @description
    #' return file name column
    file_name = function() {
      private$.config$file_name
    },
    #' @description
    #' return name of nr_children column
    nr_children_col = function() {
      private$.config$nr_children
    },
    #' @description
    #' return the tidy (long-format) data frame
    #' @param na.omit if TRUE, remove rows with NA in response column
    data_long = function(na.omit = FALSE) {
      if (na.omit) {
        return(stats::na.omit(private$.data))
      }
      private$.data
    },
    #' @description
    #' new name of response variable. Renaming to the current response name
    #' changes nothing; renaming to another existing column is an error.
    #' @param newname default Intensity
    #' @return new LFQData; this one is unchanged
    rename_response = function(newname = "Intensity") {
      if (identical(newname, self$response())) {
        return(self)
      }
      if (newname %in% colnames(self$data_long())) {
        abort_bad_argument("newname", "not name an existing column", not = newname)
      }
      cfg <- private$.config$clone(deep = TRUE)
      old <- cfg$pop_response()
      cfg$set_response(newname)
      data <- self$data_long() |> dplyr::rename(!!newname := dplyr::all_of(old))
      private$.derive(data, "rename_response", list(newname = newname), config = cfg)
    },
    #' @description
    #' get Plotter
    #' @return LFQDataPlotter
    get_plotter = function() {
      LFQDataPlotter$new(self, self$prefix)
    },
    #' @description
    #' get Summariser
    #' @return LFQDataSummariser
    get_summariser = function() {
      LFQDataSummariser$new(self)
    },
    #' @description
    #' Get \code{\link{LFQDataStats}}. For more details see \code{\link{LFQDataStats}}.
    #' @param stats default interaction, computes statistics within interaction.
    #' @return LFQDataStats
    get_stats = function(stats = c("everything", "interaction", "all")) {
      stats <- match.arg(stats)
      LFQDataStats$new(self, stats = stats)
    },
    #' @description
    #' get Aggregator
    #' @param method aggregation method: "medpolish", "rlm" or "lm" (\code{\link{AggregateLinearModel}} with that
    #'   strategy), "topN", or "limpa"
    #' @param ... passed to aggregator constructor (e.g. prefix, N, func)
    #' @return AggregateMedpolish, AggregateLinearModel, AggregateTopN, or AggregateLimpa
    get_aggregator = function(method = "medpolish", ...) {
      method <- .arg_match_prolfqua(method, c("medpolish", "rlm", "lm", "topN", "limpa"), "method")
      switch(
        method,
        "medpolish" = AggregateMedpolish$new(self, ...),
        "rlm" = AggregateLinearModel$new(self, strategy = "rlm", ...),
        "lm" = AggregateLinearModel$new(self, strategy = "lm", ...),
        "topN" = AggregateTopN$new(self, ...),
        "limpa" = AggregateLimpa$new(self, ...)
      )
    }
  )
)

#' Stop unless `data` has the sample, factor and hierarchy columns `config` names
#' @param data data frame
#' @param config AnalysisConfiguration
#' @noRd
.assert_config_columns <- function(data, config) {
  must_have <- unique(c(config$file_name, config$sample_name, config$factor_keys(), config$hierarchy_keys()))
  missing <- setdiff(must_have, names(data))
  if (length(missing) > 0) {
    abort_missing_columns(missing, data_nm = "LFQData$data")
  }
  invisible(NULL)
}

#' Store the response as a plain double: drop extra classes and attributes (AsIs, units, labels), convert integers
#' @param data long-format data
#' @param response response column
#' @noRd
#' @srrstats {EA2.6} A response with extra classes or attributes (e.g. `I()`, units, labelled) becomes a plain
#'   numeric vector at `LFQData$new()`, with a message, so transformations and models see the values only.
#' @srrstats {G2.4b} The response is converted with `as.numeric()` to double, also when it is an integer count, in
#'   `LFQData$new()` and `build_lfqdata()` (test-input-types.R).
.drop_response_attributes <- function(data, response) {
  values <- data[[response]]
  if (is.null(attributes(values))) {
    if (is.integer(values)) {
      data[[response]] <- as.numeric(values)
    }
    return(data)
  }
  inform_prolfqua(
    "Response `",
    response,
    "`: dropped attributes ",
    toString(names(attributes(values))),
    "; prolfqua uses the numeric values only."
  )
  data[[response]] <- as.numeric(values)
  data
}

#' Plot an LFQData object
#'
#' Default plot: distribution of the response per sample (violin plot), on a log scale when the response is not
#' transformed. Other plots are available from `x$get_plotter()`.
#' @param x LFQData object
#' @param ... unused
#' @return ggplot
#' @family LFQData
#' @exportS3Method graphics::plot
#' @srrstats {EA4.2} LFQData has default `print()` (samples, response, hierarchy, factor levels, missing values,
#'   provenance) and `plot()` (response distribution per sample); fitted analyses have `print()`, `summary()` and
#'   `plot()`.
#' @examples
#' istar <- sim_lfq_data(level = "peptide")
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata
#' plot(lfqdata)
plot.LFQData <- function(x, ...) {
  x$get_plotter()$intensity_distribution_violin()
}

#' Convert an LFQData object to a SummarizedExperiment
#'
#' Builds a `SummarizedExperiment` with the response as the assay `LFQ` (and the child counts as `nr_children`
#' when present; features in rows, samples in columns), the hierarchy keys as row data and the sample annotation as
#' column data, for use with Bioconductor packages.
#'
#' For compatibility with Bioconductor
#' @param lfqdata [LFQData] object with the data and its configuration
#' @return SummarizedExperiment (bioconductor)
#' @family LFQData
#' @export
#' @examples
#'
#' istar <- prolfqua::sim_lfq_data(level = "peptide")
#' data <- istar$data
#' lfqdata <- LFQData$new(data, istar$config)
#' lfqdata$data_wide()
#' if (requireNamespace("SummarizedExperiment", quietly = TRUE)) {
#'    tmp <- lfqdata_to_summarized_experiment(lfqdata)
#' }
#'
lfqdata_to_summarized_experiment <- function(lfqdata) {
  rlang::check_installed(c("SummarizedExperiment", "S4Vectors"), reason = "to build a SummarizedExperiment")
  wide <- lfqdata$data_wide(as.matrix = TRUE)
  ann <- data.frame(wide$annotation)
  rownames(ann) <- wide$annotation[[lfqdata$sample_name()]]
  assays <- S4Vectors::SimpleList(LFQ = wide$data)
  if ("nr_children" %in% lfqdata$get_config()$value_vars()) {
    nr_children <- lfqdata$data_wide(as.matrix = TRUE, value = "nr_children")
    assays[["nr_children"]] <- nr_children$data
  }
  SummarizedExperiment::SummarizedExperiment(
    assays,
    colData = ann,
    rowData = wide$rowdata
  )
}
