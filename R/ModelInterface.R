# ModelInterface -----
#' R6 interface class representing modelling result
#'
#' Defines the methods every model class provides: coefficients and the record of the fit. `Model`,
#' `ModelFirth` and the limma-based models implement it.
#'
#' @return An R6 class generator.
#' @examples
#' istar <- sim_lfq_data(n_proteins = 10)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' mod <- build_model(lfqdata, "~ group_")
#' stopifnot(inherits(mod, "ModelInterface"))
#' head(mod$get_coefficients())
#' @keywords internal
ModelInterface <- R6::R6Class(
  "ModelInterface",
  public = list(
    #' @description
    #' internal: the model's record (the steps of its input data, the fit, and the problems recorded while
    #'   fitting), see \code{\link{settings}} and \code{\link{provenance}}
    #' @return Record object
    get_record = function() {
      if (is.null(private$.record)) {
        private$.record <- Record$new()
      }
      private$.record
    },
    #' @description
    #' coefficients of every successful fit with their Wald t statistic and p-value
    #' @return data.frame with the feature columns, \code{term}, \code{estimate}, \code{std.error}, \code{df},
    #'   \code{statistic} and \code{p.value}
    get_coefficients = function() {
      coefficients <- .model_coef(self)
      coefficients$statistic <- coefficients$estimate / coefficients$std.error
      coefficients$p.value <- 2 * stats::pt(-abs(coefficients$statistic), df = coefficients$df)
      coefficients
    }
  ),
  private = list(
    .record = NULL
  )
)
