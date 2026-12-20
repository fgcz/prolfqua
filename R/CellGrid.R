# CellGrid -----

#' The responses, weights and observed cells of an LFQData as feature x sample matrices
#'
#' Made by `.cell_grid()`, the only step of the matrix fit that reads the LFQData; everything after it (the fits, the
#' LOD refits, the detection curve) works on these matrices. A cell is observed when `lm()` keeps its row: response,
#' weight and predictors are not NA.
#' @noRd
CellGrid <- R6::R6Class(
  "CellGrid",
  public = list(
    #' @field long the long data
    long = NULL,
    #' @field feature_id feature key columns
    feature_id = character(),
    #' @field sample_name sample name column
    sample_name = character(),
    #' @field formula model formula, the response on the left
    formula = NULL,
    #' @field predictors variables of the right-hand side of `formula`
    predictors = character(),
    #' @field factors annotation columns whose combinations are the groups of the LOD
    factors = character(),
    #' @field rowdata feature keys, one row per feature, in order of appearance
    rowdata = NULL,
    #' @field annotation one row per sample: sample name, predictors and the factors of `.cell_grid()`
    annotation = NULL,
    #' @field cell row and column of each long row
    cell = NULL,
    #' @field y response, feature x sample
    y = NULL,
    #' @field w observation weights, feature x sample; NULL without weights
    w = NULL,
    #' @field present a long row exists
    present = NULL,
    #' @field observed the cells a fit uses
    observed = NULL,
    #' @description create the grid; see `.cell_grid()`
    #' @param long,feature_id,sample_name,formula,factors,rowdata,annotation,cell,y,w,present,observed see the fields
    initialize = function(
      long,
      feature_id,
      sample_name,
      formula,
      factors,
      rowdata,
      annotation,
      cell,
      y,
      w,
      present,
      observed
    ) {
      self$long <- long
      self$feature_id <- feature_id
      self$sample_name <- sample_name
      self$formula <- formula
      self$predictors <- all.vars(formula[-2L])
      self$factors <- factors
      self$rowdata <- rowdata
      self$annotation <- annotation
      self$cell <- cell
      self$y <- y
      self$w <- w
      self$present <- present
      self$observed <- observed
    },
    #' @description samples whose predictors are not NA, as a feature x sample matrix
    complete_samples = function() {
      matrix(stats::complete.cases(self$annotation[self$predictors]), nrow(self$y), nrow(self$annotation), byrow = TRUE)
    },
    #' @description weight of a typical observation of each feature: the harmonic mean of its observed weights, so a
    #'   typical observation has the mean variance sigma^2 * mean(1 / w); 1 without weights
    typical_weight = function() {
      if (is.null(self$w)) {
        return(rep(1, nrow(self$y)))
      }
      vapply(seq_len(nrow(self$y)), function(i) 1 / mean(1 / self$w[i, !is.na(self$y[i, ])]), numeric(1))
    },
    #' @description sums of `values` per feature over the samples of each level of `factors`
    #' @param factors annotation columns; their combinations are the levels
    #' @param values feature x sample matrix
    #' @return feature x level matrix, the levels in order of their first sample, as column names
    level_totals = function(factors, values) {
      level <- private$level_of(factors)
      levels <- unique(level)
      totals <- matrix(
        vapply(levels, function(l) rowSums(values[, which(level == l), drop = FALSE]), numeric(nrow(values))),
        nrow(values)
      )
      colnames(totals) <- levels
      totals
    },
    #' @description sums of `values` per feature over the samples of each cell's level of `factors`
    #' @param factors annotation columns; their combinations are the levels
    #' @param values feature x sample matrix
    #' @return feature x sample matrix
    level_sums = function(factors, values) {
      level <- private$level_of(factors)
      self$level_totals(factors, values)[, match(level, unique(level)), drop = FALSE]
    },
    #' @description the same grid with other responses, weights and cells to fit
    #' @param y,w,observed see the fields
    with_cells = function(y, w, observed) {
      grid <- self$clone()
      grid$y <- y
      grid$w <- w
      grid$observed <- observed
      grid
    }
  ),
  private = list(
    level_of = function(factors) {
      if (length(factors) == 0L) {
        return(rep("", nrow(self$annotation)))
      }
      as.character(interaction(self$annotation[factors], drop = TRUE))
    }
  )
)

#' The feature x sample matrices of an LFQData for a model strategy
#'
#' @param lfqdata [LFQData] at the modelled level, one row per feature and sample
#' @param strategy `StrategyLM`; its formula has a response column on the left
#' @param factors further annotation columns to keep: the factors whose combinations are the groups of the LOD
#' @return `CellGrid`
#' @noRd
.cell_grid <- function(lfqdata, strategy, factors = character()) {
  long <- lfqdata$data_long()
  feature_id <- lfqdata$feature_id()
  sample_name <- lfqdata$sample_name()
  missing <- setdiff(strategy$weights, names(long))
  if (length(missing) > 0) {
    abort_missing_columns(missing)
  }
  predictors <- all.vars(strategy$formula[-2L])
  feature_key <- .unite_keys(long, feature_id)
  features <- unique(feature_key)
  samples <- unique(long[[sample_name]])
  cell <- cbind(match(feature_key, features), match(long[[sample_name]], samples))
  if (anyDuplicated(cell)) {
    abort_prolfqua("The matrix fit of lm needs one row per feature and sample.")
  }
  annotation <- unique(long[unique(c(sample_name, predictors, factors))])
  if (anyDuplicated(annotation[[sample_name]])) {
    abort_prolfqua(
      "The predictors of the model must have one value per sample: ",
      toString(setdiff(names(annotation), sample_name)),
      "."
    )
  }
  annotation <- annotation[match(samples, annotation[[sample_name]]), , drop = FALSE]
  wide <- function(values) {
    m <- matrix(NA, length(features), length(samples))
    m[cell] <- values
    m
  }
  present <- !is.na(wide(TRUE))
  y <- wide(as.numeric(long[[as.character(strategy$formula[[2L]])]]))
  w <- if (is.null(strategy$weights)) NULL else wide(as.numeric(long[[strategy$weights]]))
  grid <- CellGrid$new(
    long = long,
    feature_id = feature_id,
    sample_name = sample_name,
    formula = strategy$formula,
    factors = factors,
    rowdata = long[!duplicated(feature_key), feature_id, drop = FALSE],
    annotation = annotation,
    cell = cell,
    y = y,
    w = w,
    present = present,
    observed = NULL
  )
  observed <- present & !is.na(y) & grid$complete_samples()
  if (!is.null(w)) {
    observed <- observed & !is.na(w)
  }
  grid$observed <- observed
  grid
}
