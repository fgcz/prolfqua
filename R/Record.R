# Record ----

#' Events an analysis record knows, and which of them are failures
#'
#' Failures are reported as one `prolfqua_fit_failed` warning per step, the others as one message.
#' @noRd
.RECORD_EVENTS <- c(
  "fit failed" = TRUE,
  "fit not converged" = TRUE,
  "fit warning" = TRUE,
  "comparison failed" = TRUE,
  "fit singular" = FALSE,
  "responses dropped" = FALSE,
  "values set to NA" = FALSE,
  "features removed" = FALSE,
  "features not tested" = FALSE,
  "features imputed" = FALSE
)

#' Record of how an object was produced (steps) and what went wrong or was dropped on the way (events)
#'
#' Each step is one call of a factory or method, with its arguments, the package versions and the steps it was
#' computed from (`parents`). Steps form a graph: an analysis of two models has both models' steps. An event belongs
#' to the step that recorded it. A new object continues from a copy of its input's record and adds one step;
#' `add_step(inputs = )` merges the records of further inputs, keeping each step once. `report()` turns the events
#' recorded since the last report into one summary: a `prolfqua_fit_failed` warning for failures, one
#' `prolfqua_message` for everything else.
#' @noRd
Record <- R6::R6Class(
  "Record",
  public = list(
    initialize = function() {
      private$.steps <- tibble::tibble(
        step_id = character(0),
        call = character(0),
        args = list(),
        parents = list(),
        versions = list(),
        time = character(0)
      )
      private$.events <- tibble::tibble(
        step_id = character(0),
        event = character(0),
        n = integer(0),
        ids = list(),
        reason = character(0),
        failure = logical(0),
        response = character(0),
        reported = logical(0)
      )
    },
    # @param call name of the function or method, e.g. "build_model"
    # @param args named list of the call's arguments; see .step_args()
    # @param inputs records of further inputs, merged into this one
    # @param packages packages whose versions the step depends on, besides R and prolfqua
    # @return the new step id, invisibly
    add_step = function(call, args = list(), inputs = list(), packages = character(0)) {
      parents <- unique(c(self$head(), unlist(lapply(inputs, function(input) input$head()))))
      for (input in inputs) {
        private$.merge(input)
      }
      args <- .step_args(args)
      time <- format(Sys.time(), "%Y-%m-%dT%H:%M:%OS6Z", tz = "UTC")
      step_id <- substr(rlang::hash(list(call, args, parents, time)), 1L, 16L)
      private$.steps <- dplyr::bind_rows(
        private$.steps,
        tibble::tibble(
          step_id = step_id,
          call = call,
          args = list(args),
          parents = list(as.character(parents)),
          versions = list(.step_versions(packages)),
          time = time
        )
      )
      invisible(step_id)
    },
    # @return id of the last step, character(0) for an empty record
    head = function() {
      utils::tail(private$.steps$step_id, 1L)
    },
    # Record an event of the last step.
    # @param event one of names(.RECORD_EVENTS)
    # @param ids affected IDs
    # @param reason why; free text
    # @param n count; defaults to the number of distinct IDs
    # @param response response column of an LFQData, NA otherwise
    record = function(event, ids, reason, n = length(unique(ids)), response = NA_character_) {
      if (!event %in% names(.RECORD_EVENTS)) {
        abort_prolfqua("Internal: unknown record event `", event, "`.")
      }
      if (n == 0L) {
        return(invisible(self))
      }
      if (nrow(private$.steps) == 0L) {
        abort_prolfqua("Internal: event `", event, "` recorded before any step.")
      }
      private$.events <- dplyr::bind_rows(
        private$.events,
        tibble::tibble(
          step_id = self$head(),
          event = event,
          n = as.integer(n),
          ids = list(unique(as.character(ids))),
          reason = reason,
          failure = .RECORD_EVENTS[[event]],
          response = response,
          reported = FALSE
        )
      )
      invisible(self)
    },
    # @return tibble with one row per step: step_id, call, args, parents, versions, time
    steps = function() {
      private$.steps
    },
    # @return tibble with one row per event: step_id, call, event, n, ids, reason, failure, response
    events = function() {
      calls <- private$.steps[, c("step_id", "call")]
      events <- dplyr::select(private$.events, -"reported")
      dplyr::left_join(events, calls, by = "step_id") |>
        dplyr::relocate("call", .after = "step_id")
    },
    report = function() {
      new <- self$events()[!private$.events$reported, ]
      private$.events$reported <- TRUE
      failures <- new[new$failure, ]
      if (nrow(failures) > 0L) {
        rlang::warn(.format_events(failures), class = "prolfqua_fit_failed")
      }
      others <- new[!new$failure, ]
      if (nrow(others) > 0L) {
        inform_prolfqua(.format_events(others))
      }
      invisible(self)
    }
  ),
  private = list(
    .steps = NULL,
    .events = NULL,
    # add the steps of another record not yet in this one, with their events (already reported there)
    .merge = function(input) {
      new_steps <- input$steps()[!input$steps()$step_id %in% private$.steps$step_id, ]
      new_events <- input$events()
      new_events <- new_events[new_events$step_id %in% new_steps$step_id, ]
      private$.steps <- dplyr::bind_rows(private$.steps, new_steps)
      private$.events <- dplyr::bind_rows(
        private$.events,
        dplyr::mutate(dplyr::select(new_events, -"call"), reported = TRUE)
      )
    }
  )
)

#' Encode step arguments so they can be written as JSON
#'
#' Atomic vectors keep their names (factors become character), lists are encoded element by element, data frames
#' are described by class and size. Objects such as `LFQData` or models are not arguments but inputs of the step;
#' anything else stops.
#' @param args named list
#' @noRd
.step_args <- function(args) {
  encode <- function(x) {
    if (is.null(x)) {
      NULL
    } else if (is.factor(x)) {
      stats::setNames(as.character(x), names(x))
    } else if (is.atomic(x)) {
      x
    } else if (is.data.frame(x)) {
      list(class = class(x)[1], nrow = nrow(x), ncol = ncol(x))
    } else if (is.list(x) && !inherits(x, "R6")) {
      lapply(unclass(x), encode)
    } else {
      abort_prolfqua("Internal: cannot record an argument of class `", class(x)[1], "`.")
    }
  }
  lapply(args, encode)
}

#' Versions of R, prolfqua and the given packages
#' @param packages package names
#' @noRd
.step_versions <- function(packages) {
  packages <- setdiff(unique(packages), c("prolfqua", "base", "stats"))
  c(
    R = as.character(getRversion()),
    prolfqua = as.character(utils::packageVersion("prolfqua")),
    vapply(stats::setNames(packages, packages), function(p) as.character(utils::packageVersion(p)), character(1))
  )
}

#' One line per event: "call: n event (e.g. ids): reason"
#' @param events record events
#' @noRd
.format_events <- function(events) {
  lines <- vapply(
    seq_len(nrow(events)),
    function(i) {
      ids <- events$ids[[i]]
      example <- toString(utils::head(ids, 5))
      if (length(ids) > 5L) {
        example <- paste0(example, ", ...")
      }
      paste0(events$call[i], ": ", events$n[i], " ", events$event[i], " (e.g. ", example, "): ", events$reason[i])
    },
    character(1)
  )
  paste(c(lines, "See provenance()."), collapse = "\n")
}

#' Key columns joined into one ID per row
#' @param data data frame
#' @param keys key columns
#' @param sep separator
#' @noRd
.unite_keys <- function(data, keys, sep = "~") {
  if (length(keys) == 1L) {
    # one key needs no uniting; paste() turns NA into "NA", as tidyr::unite() does
    return(paste(data[[keys]]))
  }
  dplyr::select(data, dplyr::all_of(keys)) |>
    tidyr::unite(".id", dplyr::all_of(keys), sep = sep) |>
    dplyr::pull(".id")
}

#' Distinct IDs of key columns, joined with "~"
#' @param data data frame
#' @param keys key columns
#' @noRd
.key_ids <- function(data, keys) {
  unique(.unite_keys(data, keys))
}
