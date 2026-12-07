# ContrastsFacadeBase ----

#' Base class for contrast analysis facades
#'
#' The extension point for new modelling backends. Every method of \code{\link{build_contrast_analysis}} is a
#' facade class that inherits from \code{ContrastsFacadeBase}; a package adds a method by writing such a class and
#' registering it with \code{\link{register_facade}} (usually from its \code{.onLoad()}). The base class provides
#' the uniform API: \code{get_contrasts()} (stamped with the method name), \code{get_missing()},
#' \code{get_plotter()}, \code{to_wide()} and \code{get_config()}.
#'
#' A subclass implements \code{initialize(lfqdata, modelstr, contrasts, <parameters>)}; the named parameters with
#' defaults after the first three are the method's parameters, which \code{build_contrast_analysis()} takes in its
#' \code{method} list and \code{\link{list_facades}()} lists:
#' \itemize{
#'   \item call the private \code{.setup(lfqdata, contrasts, key, modelstr)} first; it checks the input shape,
#'     the contrasts and the design, stores a copy of the input, records the parameters' values in the analysis
#'     record (resolve \code{match.arg()} choices before calling it), and returns the full model formula string
#'   \item set \code{self$model} to the fitted model and \code{self$contrast} to the contrast object the facade
#'     delegates to (e.g. \code{ContrastsModerated})
#'   \item set the private field \code{.needs} to \code{"nested"} if the facade takes child-level input
#'     (e.g. peptides) and reports parent-level contrasts; the default is \code{"aggregated"}
#' }
#' The limma family, \code{lm}, \code{deqms} and \code{deqms_voom} additionally set \code{self$.drop_na_diff <- TRUE}
#' to drop rows whose fold change could not be estimated; \code{get_missing()} lists them.
#'
#' @return An R6 class generator.
#' @export
#' @family modelling
#' @seealso \code{\link{register_facade}}, \code{\link{list_facades}}
#' @examples
#' # a facade: unweighted linear model per protein, built on the lm method of build_contrast_analysis()
#' ContrastsUnweightedLMFacade <- R6::R6Class(
#'   "ContrastsUnweightedLMFacade",
#'   inherit = ContrastsFacadeBase,
#'   public = list(
#'     initialize = function(lfqdata, modelstr, contrasts) {
#'       private$.setup(lfqdata, contrasts, "lm_unweighted", modelstr)
#'       lm_fa <- build_contrast_analysis(lfqdata, modelstr, contrasts, method = list(name = "lm", weights = NULL))
#'       self$model <- lm_fa$model
#'       self$contrast <- lm_fa$contrast
#'     }
#'   )
#' )
#' istar <- sim_lfq_data(n_proteins = 10)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' facade <- ContrastsUnweightedLMFacade$new(lfqdata, "~ group_", c(AvsCtrl = "group_A - group_Ctrl"))
#' head(facade$get_contrasts())
#' # registered from a package's .onLoad(), build_contrast_analysis() finds the method by name:
#' # register_facade("lm_unweighted", class = "ContrastsUnweightedLMFacade", needs = "aggregated",
#' #                 package = "mypackage")
#' @srrstats {RE1.3} Facade results retain feature identifiers, and get_missing reports absent feature/contrast pairs.
#' @srrstats {RE4.8} Facades copy LFQData; matrix fits retain E, weights, observed masks and sample annotation.
ContrastsFacadeBase <- R6::R6Class(
  "ContrastsFacadeBase",
  inherit = ContrastsInterface,
  public = list(
    #' @field model fitted model object
    model = NULL,
    #' @field contrast inner contrast object the facade delegates to
    contrast = NULL,
    #' @field .lfqdata snapshot of the input LFQData (used by get_missing)
    .lfqdata = NULL,
    #' @field .contrast_names names of the requested contrasts
    .contrast_names = NULL,
    #' @field facade_name registry key stamped into the model_name column
    facade_name = NULL,
    #' @field .drop_na_diff drop rows with NA diff (limma family); default FALSE
    .drop_na_diff = FALSE,
    #' @description get the \code{\link{ContrastConfiguration}}; defaults to
    #'   the inner contrast object's configuration
    get_config = function() {
      if (is.null(self$config)) {
        self$config <- self$contrast$get_config()
      }
      self$config
    },
    #' @description get contrast results, stamped with the facade key
    #' @param ... passed to the inner contrast object's get_contrasts
    get_contrasts = function(...) {
      res <- .stamp_facade_identity(self$contrast$get_contrasts(...), self$facade_name)
      if (isTRUE(self$.drop_na_diff) && "estimate" %in% colnames(res)) {
        res <- res[!is.na(res$estimate), , drop = FALSE]
      }
      res
    },
    #' @description get feature x contrast pairs that could not be estimated
    get_missing = function() {
      .compute_missing(
        self$.lfqdata,
        self$.contrast_names,
        self$get_contrasts(),
        contrast_col = self$get_config()$contrast_col
      )
    },
    #' @description get \code{\link{ContrastsPlotter}}
    #' @param ... passed to the inner contrast object's get_plotter
    get_plotter = function(...) self$contrast$get_plotter(...),
    #' @description convert results to wide format
    #' @param ... passed to the inner contrast object's to_wide
    to_wide = function(...) self$contrast$to_wide(...),
    #' @description internal: the record of this analysis: the steps of its input data and model(s) plus one
    #'   \code{build_contrast_analysis} step, and the problems recorded on the way; see \code{\link{settings}} and
    #'   \code{\link{provenance}}, which adds the features absent from the contrasts
    #' @return Record object
    get_record = function() {
      if (is.null(private$.record)) {
        models <- if (is.null(self$model)) {
          list(self$contrast$intensity$model, self$contrast$detection$model)
        } else {
          list(self$model)
        }
        private$.record <- Record$new()
        private$.record$add_step(
          "build_contrast_analysis",
          private$.call_args,
          inputs = lapply(models, function(model) model$get_record())
        )
      }
      private$.record
    }
  ),
  private = list(
    # method, facade class, model formula and contrasts, recorded in the build_contrast_analysis step
    .call_args = NULL,
    # input shape this class takes: "aggregated" (feature_id equals the hierarchy) or "nested" (child-level input);
    # nested facades override it. The registry's `needs` mirrors it for callers that look up a method by name.
    .needs = "aggregated",
    # Shared initialize() prologue: check the input shape required by `.needs`, store the input and the contrast
    # names, record the facade key with the values of the caller's parameters (its defaults evaluated; resolve
    # match.arg() choices before calling), and return the full model formula string.
    .setup = function(lfqdata, contrasts, key, modelstr) {
      initialize_frame <- parent.frame()
      initialize_params <- names(.method_params(sys.function(sys.parent())))
      if (!inherits(lfqdata, "LFQData")) {
        abort_bad_argument("lfqdata", "be an LFQData object")
      }
      .assert_model_input(lfqdata)
      .assert_named_contrasts(contrasts)
      if (identical(private$.needs, "nested")) {
        .assert_nested_facade_input(lfqdata, class(self)[1])
      } else {
        .assert_aggregated_facade_input(lfqdata, class(self)[1])
      }
      .as_model_rhs(modelstr, lfqdata)
      .assert_contrast_groups(lfqdata, contrasts)
      .assert_full_rank_design(lfqdata, modelstr)
      self$.lfqdata <- lfqdata$get_copy()
      private$.call_args <- list(
        method = c(list(name = key), mget(initialize_params, envir = initialize_frame)),
        class = class(self)[1],
        modelstr = modelstr,
        contrasts = contrasts
      )
      self$.contrast_names <- names(contrasts)
      self$facade_name <- key
      paste(lfqdata$response(), modelstr)
    }
  )
)


#' Events for the features absent from the contrasts of an analysis
#'
#' One `features not tested` event per contrast and reason, belonging to the analysis's last step. The reason is
#' the failure text when the feature's fit failed, otherwise "contrast not estimable".
#' @param missing get_missing() result: feature columns and contrast
#' @param record the analysis's Record
#' @param feature_id feature key columns
#' @return tibble with the columns of `Record$events()`
#' @noRd
.absent_events <- function(missing, record, feature_id) {
  if (nrow(missing) == 0L) {
    return(record$events()[0, ])
  }
  missing$id <- .unite_keys(missing, feature_id)
  missing$reason <- "contrast not estimable"
  failed <- record$events()
  failed <- failed[failed$event == "fit failed", ]
  for (i in seq_len(nrow(failed))) {
    missing$reason[missing$id %in% failed$ids[[i]]] <- paste("fit failed:", failed$reason[i])
  }
  contrast_col <- setdiff(colnames(missing), c(feature_id, "id", "reason"))[1]
  groups <- unique(missing[, c(contrast_col, "reason")])
  steps <- record$steps()
  dplyr::bind_rows(lapply(seq_len(nrow(groups)), function(i) {
    rows <- missing[[contrast_col]] == groups[[contrast_col]][i] & missing$reason == groups$reason[i]
    ids <- unique(missing$id[rows])
    tibble::tibble(
      step_id = record$head(),
      call = utils::tail(steps$call, 1L),
      event = "features not tested",
      n = length(ids),
      ids = list(ids),
      reason = paste0("absent from contrast ", groups[[contrast_col]][i], ": ", groups$reason[i]),
      failure = FALSE,
      response = NA_character_
    )
  }))
}
