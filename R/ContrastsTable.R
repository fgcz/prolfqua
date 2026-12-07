# ContrastsTable -----

#' Contrast object around a ready-made contrast table
#'
#' @noRd
ContrastsTable <- R6::R6Class(
  "ContrastsTable",
  inherit = ContrastsInterface,
  public = list(
    #' @field contrast_result contrast results
    contrast_result = NULL,
    #' @field model_name model name
    model_name = character(),
    #' @field feature_id default protein_Id
    feature_id = character(),
    #' @description
    #' initialize
    #' @param contrastsdf data.frame
    #' @param feature_id default protein_Id
    #' @param model_name default ContrastTable
    #' @param config optional \code{\link{ContrastConfiguration}} describing the
    #'   result columns; default \code{NULL} builds an LM-flavoured one on demand
    #' @param record internal: record of the step that produced the table; NULL starts one named by the class
    initialize = function(
      contrastsdf,
      feature_id = "protein_Id",
      model_name = "ContrastTable",
      config = NULL,
      record = NULL
    ) {
      if (!is.null(config) && !inherits(config, "ContrastConfiguration")) {
        abort_bad_argument("config", "be a ContrastConfiguration or NULL", not = paste(class(config), collapse = "/"))
      }
      self$contrast_result <- contrastsdf
      self$feature_id <- feature_id
      self$model_name <- model_name
      self$config <- config
      private$.record <- record
    },
    #' @description
    #' return sides of contrast
    #' @return data.frame
    get_contrast_sides = function() {
      NULL
    },
    #' @description not implemented
    get_linfct = function() {
      NULL
    },

    #' @description
    #' get contrasts
    #' @param all ignored; kept for the `ContrastsInterface` signature. The stored table is returned as is
    get_contrasts = function(all = FALSE) {
      self$contrast_result
    },
    #' @description
    #' get \code{\link{ContrastsPlotter}}
    #' @param fc_threshold fold change threshold
    #' @param fdr_threshold fdr threshold
    #' @return \code{\link{ContrastsPlotter}}
    #'
    get_plotter = function(fc_threshold = 1, fdr_threshold = 0.1) {
      score_columns <- colnames(self$contrast_result)
      volcano <- list()
      histogram <- list()
      score <- list()
      if ("p.value" %in% score_columns) {
        volcano <- c(volcano, list(list(score = "p.value")))
        histogram <- c(histogram, list(list(score = "p.value", breaks = seq(0, 1, by = 0.05))))
      }
      if ("FDR" %in% score_columns) {
        volcano <- c(volcano, list(list(score = "FDR", thresh = fdr_threshold)))
        histogram <- c(histogram, list(list(score = "FDR", breaks = seq(0, 1, by = 0.05))))
      }
      if ("statistic" %in% score_columns) {
        score <- list(list(score = "statistic", thresh = NULL))
      }
      res <- ContrastsPlotter$new(
        self$contrast_result,
        feature_id = self$feature_id,
        fc_threshold = fc_threshold,
        volcano = volcano,
        histogram = histogram,
        score = score
      )
      res
    }
  )
)


#' Contrast object from a ready-made contrast table
#'
#' Wraps a table of contrast results, for example the result of [merge_contrasts_results()] or of another tool, into a
#' contrast object with the shared methods of [ContrastsInterface] (plots, wide format, ranking). It has no linear
#' functions, because no model stands behind it.
#'
#' @param contrastsdf data.frame with one row per feature and contrast
#' @param feature_id feature columns, default `"protein_Id"`
#' @param model_name model name, default `"ContrastTable"`
#' @param config optional [ContrastConfiguration] describing the result columns; default `NULL` builds an
#'   LM-flavoured one on demand
#' @param subject_id deprecated, use `feature_id`
#' @return a contrast object; see [ContrastsInterface] for its methods
#' @export
#' @family modelling
#' @examples
#' istar <- sim_lfq_data(n_proteins = 30)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c(aC = "group_A - group_Ctrl", bC = "group_B - group_Ctrl")
#' fa <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#' xcx <- contrasts_table(fa$get_contrasts(), feature_id = fa$contrast$feature_id,
#'   model_name = "TableTest")
#' xcx$get_contrasts()
#' xcx$get_plotter()$volcano()
#' stopifnot(is.null(xcx$get_contrast_sides()))
#' stopifnot(is.null(xcx$get_linfct()))
#' stopifnot(ncol(xcx$to_wide()) == 9)
contrasts_table <- function(
  contrastsdf,
  feature_id = "protein_Id",
  model_name = "ContrastTable",
  config = NULL,
  subject_id
) {
  if (!missing(subject_id)) {
    feature_id <- .deprecate_arg("subject_id", "feature_id", subject_id)
  }
  ContrastsTable$new(contrastsdf, feature_id = feature_id, model_name = model_name, config = config)
}
