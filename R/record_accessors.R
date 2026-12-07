# settings() and provenance() ----

#' How an analysis result was produced and what went wrong on the way
#'
#' Every prolfqua analysis result keeps a record: `settings()` lists the steps that produced it, one row per call
#' of a factory or method, from [build_lfqdata()] on, with the call's arguments, the package versions and the
#' steps it was computed from; `provenance()` lists the problems and dropped items recorded on the way (failed or
#' singular fits, values set to NA, features removed, not tested or imputed), one row per event.
#'
#' The steps form a graph: an analysis fitted on two models, or a test comparing two models, holds the steps of
#' both. [write_record()] writes both tables as JSON.
#'
#' @param x an [LFQData], a model from [build_model()], an analysis from [build_contrast_analysis()], a
#'   [ContrastsComparison], a contrast table, or the result of [nested_model_test()],
#'   [summarize_variance_explained()] or [null_split_check()]
#' @return `settings()`: tibble with one row per step: `step_id`, `call`, `args` (list), `parents` (list of step
#'   ids), `versions` (list of named package versions) and `time` (UTC). `provenance()`: tibble with one row per
#'   event: `step_id`, `call`, `event`, `n`, `ids` (list), `reason`, `failure` and `response`. `event` is one of
#'   "fit failed", "fit not converged", "fit warning", "comparison failed" (the failures), "fit singular",
#'   "responses dropped", "values set to NA", "features removed", "features not tested" and "features imputed".
#' @family record
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata <- lfqdata$remove_small_intensities(threshold = 12)
#' contrasts <- c(AvsCtrl = "group_A - group_Ctrl")
#' fa <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#' settings(fa)[, c("call", "args")]
#' provenance(fa)[, c("call", "event", "n", "reason")]
settings <- function(x) {
  UseMethod("settings")
}

#' @rdname settings
#' @export
provenance <- function(x) {
  UseMethod("provenance")
}

#' @export
settings.default <- function(x) {
  .record_of(x)$steps()
}

#' @export
provenance.default <- function(x) {
  .record_of(x)$events()
}

#' @export
provenance.ContrastsFacadeBase <- function(x) {
  record <- x$get_record()
  dplyr::bind_rows(record$events(), .absent_events(x$get_missing(), record, x$.lfqdata$feature_id()))
}

#' The Record of an analysis result
#' @param x analysis result
#' @noRd
.record_of <- function(x) {
  UseMethod(".record_of")
}

#' @export
.record_of.LFQData <- function(x) x$get_record()

#' @export
.record_of.ModelInterface <- function(x) x$get_record()

#' @export
.record_of.ContrastsInterface <- function(x) x$get_record()

#' @export
.record_of.ContrastsComparison <- function(x) x$get_record()

#' @export
.record_of.prolfqua_result <- function(x) attr(x, "record")

#' One-line record summary for print() and summary()
#' @param steps settings() table
#' @param events provenance() table
#' @noRd
.record_line <- function(steps, events) {
  paste0(
    "Record: ",
    nrow(steps),
    " steps; ",
    sum(events$failure),
    " failures and ",
    sum(!events$failure),
    " other events; see settings() and provenance()"
  )
}

#' Compact one-line text of step arguments
#' @param args list of step arguments
#' @noRd
.args_text <- function(args) {
  if (length(args) == 0L) {
    return("")
  }
  parts <- vapply(
    names(args),
    function(name) {
      value <- args[[name]]
      text <- if (is.list(value)) {
        paste0("<", length(value), " values>")
      } else if (length(value) > 3L) {
        paste0(toString(utils::head(value, 3)), ", ...")
      } else {
        toString(value)
      }
      paste0(name, " = ", text)
    },
    character(1)
  )
  paste(parts, collapse = "; ")
}

# Result classes ----

#' Mark a tibble as a prolfqua analysis result carrying its record
#' @param result tibble
#' @param class result class, e.g. "prolfqua_nested_test"
#' @param record Record
#' @noRd
.as_prolfqua_result <- function(result, class, record) {
  attr(result, "record") <- record
  class(result) <- c(class, "prolfqua_result", class(tibble::as_tibble(result)))
  result
}

#' @exportS3Method pillar::tbl_sum
tbl_sum.prolfqua_result <- function(x, ...) {
  record <- attr(x, "record")
  c(NextMethod(), Record = sub("^Record: ", "", .record_line(record$steps(), record$events())))
}

# print() and summary() ----

#' Print and summarise an analysis result's record
#'
#' `summary()` of an [LFQData], a model, a [ContrastsComparison], a contrast table or a tibble result lists the
#' steps that produced it (call and arguments) and counts its events; `print()` of a model, a comparison or a
#' contrast table shows what the object is, its last step and a one-line record summary. Analyses from
#' [build_contrast_analysis()] have their own methods, see [prolfqua_analysis_methods].
#' @param x,object analysis result
#' @param ... unused
#' @return `summary()`: object of class `prolfqua_record_summary` with `object` (class), `steps` (call and
#'   arguments) and `events` (counts per event and failure); `print()`: `x`, invisibly
#' @name record_summary
#' @family record
#' @examples
#' istar <- sim_lfq_data(n_proteins = 10)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' summary(lfqdata$remove_small_intensities(threshold = 12))
#' model <- build_model(lfqdata, "~ group_")
#' model
NULL

#' Record summary of an analysis result
#' @param x analysis result
#' @noRd
.record_summary <- function(x) {
  steps <- settings(x)
  events <- provenance(x)
  structure(
    list(
      object = class(x)[1],
      steps = tibble::tibble(call = steps$call, args = vapply(steps$args, .args_text, character(1))),
      events = dplyr::count(events, .data$event, .data$failure, wt = .data$n, name = "n")
    ),
    class = "prolfqua_record_summary"
  )
}

#' @rdname record_summary
#' @exportS3Method base::summary
summary.LFQData <- function(object, ...) .record_summary(object)

#' @rdname record_summary
#' @exportS3Method base::summary
summary.ModelInterface <- function(object, ...) .record_summary(object)

#' @rdname record_summary
#' @exportS3Method base::summary
summary.ContrastsComparison <- function(object, ...) .record_summary(object)

#' @rdname record_summary
#' @exportS3Method base::summary
summary.ContrastsInterface <- function(object, ...) .record_summary(object)

#' @rdname record_summary
#' @exportS3Method base::summary
summary.prolfqua_result <- function(object, ...) .record_summary(object)

#' @rdname record_summary
#' @exportS3Method base::print
print.prolfqua_record_summary <- function(x, ...) {
  cat("Record of", x$object, "\n")
  cat("Steps:\n")
  print(x$steps, n = Inf)
  cat("Events:\n")
  print(x$events, n = Inf)
  invisible(x)
}

#' Print the class, the last step and the record line of an analysis result
#' @param x analysis result
#' @param what one line describing the object
#' @noRd
.print_record_holder <- function(x, what) {
  steps <- settings(x)
  last <- utils::tail(steps, 1L)
  cat(what, "\n")
  cat("Last step:", last$call, if (nrow(last) == 1L) paste0("(", .args_text(last$args[[1]]), ")"), "\n")
  cat(.record_line(steps, provenance(x)), "\n")
  invisible(x)
}

#' @rdname record_summary
#' @exportS3Method base::print
print.ModelInterface <- function(x, ...) {
  header <- paste0("prolfqua model: ", x$model_name, " (", class(x)[1], "), ", nrow(x$model_df), " features")
  .print_record_holder(x, header)
}

#' @rdname record_summary
#' @exportS3Method base::print
print.ContrastsComparison <- function(x, ...) {
  .print_record_holder(x, paste0("prolfqua contrast comparison (", class(x)[1], ")"))
}

#' @rdname record_summary
#' @exportS3Method base::print
print.ContrastsInterface <- function(x, ...) {
  .print_record_holder(x, paste0("prolfqua contrasts: ", nrow(x$get_contrasts()), " rows (", class(x)[1], ")"))
}

# write_record() ----

#' Write the record of an analysis result as JSON
#'
#' Writes `settings(x)` and `provenance(x)` to one JSON file with a `schema_version`, so a run can be documented
#' next to its result tables. The format is described by the JSON Schema in
#' `system.file("schema", "analysis_record.schema.json", package = "prolfqua")`. Result tables (contrasts,
#' coefficients) are not included.
#' @param x analysis result, see [settings()]
#' @param path file to write
#' @return `path`, invisibly
#' @family record
#' @export
#' @examples
#' istar <- sim_lfq_data(n_proteins = 10)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' fa <- build_contrast_analysis(lfqdata, "~ group_", c(AvsCtrl = "group_A - group_Ctrl"))
#' path <- write_record(fa, tempfile(fileext = ".json"))
#' str(jsonlite::read_json(path), max.level = 1)
write_record <- function(x, path) {
  .assert_string(path)
  steps <- settings(x)
  events <- provenance(x)
  record <- list(
    schema_version = .RECORD_SCHEMA_VERSION,
    steps = lapply(seq_len(nrow(steps)), function(i) {
      list(
        step_id = steps$step_id[i],
        call = steps$call[i],
        args = .json_object(steps$args[[i]]),
        parents = I(steps$parents[[i]]),
        versions = .json_object(as.list(steps$versions[[i]])),
        time = steps$time[i]
      )
    }),
    events = lapply(seq_len(nrow(events)), function(i) {
      list(
        step_id = events$step_id[i],
        call = events$call[i],
        event = events$event[i],
        n = events$n[i],
        ids = I(events$ids[[i]]),
        reason = events$reason[i],
        failure = events$failure[i],
        response = events$response[i]
      )
    })
  )
  jsonlite::write_json(record, path, auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null", digits = NA)
  invisible(path)
}

#' Version of the analysis record JSON format written by write_record()
#' @noRd
.RECORD_SCHEMA_VERSION <- "1.0.0"

#' Encode a named list as a JSON object: named atomic vectors become objects, vectors of other lengths arrays
#' @param x named list
#' @noRd
.json_object <- function(x) {
  encode <- function(value) {
    if (is.null(value)) {
      NULL
    } else if (is.list(value)) {
      .json_object(value)
    } else if (!is.null(names(value))) {
      as.list(value)
    } else if (length(value) == 1L) {
      value
    } else {
      I(value)
    }
  }
  if (length(x) == 0L) {
    return(stats::setNames(list(), character(0)))
  }
  lapply(x, encode)
}
