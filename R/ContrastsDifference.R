# ContrastsDifference -----

#' Degrees of freedom of the difference of two independent estimates
#'
#' `df()` takes the standard errors and degrees of freedom of the child and of the parent estimate and returns the
#' degrees of freedom of their difference. `name` is the rule's name in the record.
#' @noRd
DifferenceDf <- R6::R6Class(
  "DifferenceDf",
  public = list(
    name = character(),
    df = function(se_child, df_child, se_parent, df_parent) {
      abort_prolfqua("`df()` is not implemented for this class.")
    }
  )
)

#' Welch-Satterthwaite: (se_c^2 + se_p^2)^2 / (se_c^4 / df_c + se_p^4 / df_p)
#' @noRd
DifferenceDfWelch <- R6::R6Class(
  "DifferenceDfWelch",
  inherit = DifferenceDf,
  public = list(
    name = "welch",
    df = function(se_child, df_child, se_parent, df_parent) {
      (se_child^2 + se_parent^2)^2 / (se_child^4 / df_child + se_parent^4 / df_parent)
    }
  )
)

#' The smaller of the two degrees of freedom
#' @noRd
DifferenceDfMinimum <- R6::R6Class(
  "DifferenceDfMinimum",
  inherit = DifferenceDf,
  public = list(
    name = "minimum",
    df = function(se_child, df_child, se_parent, df_parent) {
      pmin(df_child, df_parent)
    }
  )
)

.DIFFERENCE_DF <- list(
  welch = function() DifferenceDfWelch$new(),
  minimum = function() DifferenceDfMinimum$new()
)

#' Degrees-of-freedom rule by name
#' @param rule one of `names(.DIFFERENCE_DF)`
#' @return a `DifferenceDf` object
#' @noRd
.difference_df <- function(rule = names(.DIFFERENCE_DF)) {
  .DIFFERENCE_DF[[match.arg(rule)]]()
}

# The standard error and degrees of freedom each variance reads. The raw df of the unmoderated pair must be finite and
# positive for a row to be tested; the moderated df are used as reported (an infinite prior gives infinite df).
.DIFFERENCE_VARIANCE <- list(
  moderated = list(std_error = "std.error", df = "df", require_testable_df = FALSE),
  unmoderated = list(std_error = "std.error.unmoderated", df = "df.unmoderated", require_testable_df = TRUE)
)

#' Difference of child and parent contrasts
#'
#' @noRd
ContrastsDifference <- R6::R6Class(
  "ContrastsDifference",
  inherit = ContrastsInterface,
  public = list(
    #' @field feature_id feature columns of the child
    feature_id = character(),
    #' @field by child columns matched to parent columns, named by the child column
    by = character(),
    #' @field df_rule `DifferenceDf` giving the degrees of freedom
    df_rule = NULL,
    #' @field variance `"moderated"` or `"unmoderated"`
    variance = character(),
    #' @description
    #' pair the child and parent contrasts and test their difference
    #' @param child contrast object of the child features
    #' @param parent contrast object of the parent features
    #' @param by named character vector, child column = parent column
    #' @param df_rule `DifferenceDf`
    #' @param variance `"moderated"` or `"unmoderated"`
    initialize = function(child, parent, by, df_rule, variance) {
      self$feature_id <- child$get_config()$feature_id
      self$by <- by
      self$df_rule <- df_rule
      self$variance <- variance
      self$config <- ContrastConfiguration$new(feature_id = self$feature_id)
      table <- .difference_table(child, parent, by, df_rule, .DIFFERENCE_VARIANCE[[variance]])
      private$result <- table$result
      private$standard <- table$standard
      private$missing <- .difference_missing(child, parent, by)
      private$.record <- Record$new()
      private$.record$add_step(
        "ContrastsDifference",
        list(by = by, df = df_rule$name, variance = variance),
        inputs = list(child$get_record(), parent$get_record())
      )
    },
    #' @description
    #' the difference of each child contrast and the contrast of its parent
    #' @param all `FALSE`: the standard columns; `TRUE`: also every input column, suffixed `.child` or `.parent`
    get_contrasts = function(all = FALSE) {
      if (all) private$result else private$result[private$standard]
    },
    #' @description
    #' child feature and contrast pairs without a parent contrast
    get_missing = function() {
      private$missing
    }
  ),
  private = list(
    result = NULL,
    missing = NULL,
    standard = character()
  )
)

# Joined child and parent contrasts with the difference test: `result` holds the child's feature and matching columns,
# contrast, the test, then every other input column with its side suffix; `standard` names the columns before those.
.difference_table <- function(child, parent, by, df_rule, pair) {
  cc <- child$get_config()
  pc <- parent$get_config()
  child_keys <- unique(c(cc$feature_id, names(by), cc$contrast_col))
  parent_keys <- c(unname(by), pc$contrast_col)
  ct <- .difference_side(child$get_contrasts(), cc, child_keys, pair, ".child", "child")
  pt <- .difference_side(parent$get_contrasts(), pc, parent_keys, pair, ".parent", "parent")
  joined <- dplyr::inner_join(
    ct,
    pt,
    by = stats::setNames(parent_keys, c(names(by), cc$contrast_col))
  )
  se_c <- joined[[paste0(pair$std_error, ".child")]]
  se_p <- joined[[paste0(pair$std_error, ".parent")]]
  df_c <- joined[[paste0(pair$df, ".child")]]
  df_p <- joined[[paste0(pair$df, ".parent")]]
  estimate <- joined[[paste0(cc$effect_col, ".child")]] - joined[[paste0(pc$effect_col, ".parent")]]
  std_error <- sqrt(se_c^2 + se_p^2)
  df <- df_rule$df(se_c, df_c, se_p, df_p)
  statistic <- estimate / std_error
  if (pair$require_testable_df) {
    untestable <- !(is.finite(df_c) & df_c > 0 & is.finite(df_p) & df_p > 0)
    df[untestable] <- NA_real_
    statistic[untestable] <- NA_real_
  }
  p_value <- 2 * stats::pt(q = abs(statistic), df = df, lower.tail = FALSE)
  quantile <- stats::qt(0.975, df)
  test <- tibble::tibble(
    model_name = "difference",
    joined[child_keys],
    avg_abundance = joined[[paste0(cc$avg_abundance_col, ".child")]],
    estimate = estimate,
    std.error = std_error,
    df = df,
    statistic = statistic,
    p.value = p_value,
    conf.low = estimate - quantile * std_error,
    conf.high = estimate + quantile * std_error
  )
  names(test)[names(test) == cc$contrast_col] <- "contrast"
  # p.adjust leaves NA p-values out of the number of tests
  test <- dplyr::mutate(test, FDR = stats::p.adjust(.data$p.value, method = "BH"), .by = "contrast", .after = "p.value")
  list(result = dplyr::bind_cols(test, joined[setdiff(names(joined), child_keys)]), standard = names(test))
}

# One side's contrasts: the matching columns as they are, every other column with the side's suffix.
.difference_side <- function(table, config, keys, pair, suffix, side) {
  .stop_if_missing_columns(
    table,
    unique(c(keys, config$effect_col, pair$std_error, pair$df)),
    paste0("test the difference of child and parent contrasts (", side, ")")
  )
  other <- setdiff(names(table), keys)
  names(table)[match(other, names(table))] <- paste0(other, suffix)
  table
}

.difference_missing <- function(child, parent, by) {
  cc <- child$get_config()
  pc <- parent$get_config()
  child_keys <- unique(c(cc$feature_id, names(by), cc$contrast_col))
  ct <- dplyr::distinct(child$get_contrasts()[child_keys])
  pt <- dplyr::distinct(parent$get_contrasts()[c(unname(by), pc$contrast_col)])
  dplyr::anti_join(ct, pt, by = stats::setNames(c(unname(by), pc$contrast_col), c(names(by), cc$contrast_col)))
}

#' Test the difference between child and parent contrasts
#'
#' Pairs each contrast of a child feature (e.g. a modification site) with the same contrast of its parent (e.g. the
#' protein) and tests the difference of the two estimates, e.g. the change of a site not explained by its protein
#' (differential PTM usage). The two estimates are treated as independent: the standard error of the difference is
#' \eqn{\sqrt{se_c^2 + se_p^2}}{sqrt(se_c^2 + se_p^2)}. Its degrees of freedom are given by `df`:
#'
#' - `"welch"`: Welch-Satterthwaite, \eqn{(se_c^2 + se_p^2)^2 / (se_c^4/df_c + se_p^4/df_p)}{(se_c^2 + se_p^2)^2 /
#'   (se_c^4 / df_c + se_p^4 / df_p)}
#' - `"minimum"`: the smaller of the two degrees of freedom; more conservative when the child's variance rests on few
#'   degrees of freedom
#'
#' `variance = "moderated"` reads `std.error` and `df`, `"unmoderated"` reads `std.error.unmoderated` and
#' `df.unmoderated`; with the latter a pair whose degrees of freedom are not finite and positive is not tested. FDR is
#' Benjamini-Hochberg within each contrast.
#'
#' @param child,parent contrast objects, e.g. from [build_contrast_analysis()] or [contrasts_table()], with `estimate`
#'   and the standard error and degrees of freedom of `variance`
#' @param by columns matching a child to its parent: a character vector, named by the child column where the names
#'   differ, e.g. `c(protein_Id = "protein_Id")`. The contrast is always matched.
#' @param df degrees-of-freedom rule, `"welch"` or `"minimum"`
#' @param variance `"moderated"` or `"unmoderated"`
#' @return a contrast object (see [ContrastsInterface]) with one row per child feature and contrast that has a parent;
#'   `get_contrasts(all = TRUE)` adds every input column, suffixed `.child` or `.parent`, and `get_missing()` lists the
#'   child features without a parent
#' @export
#' @family modelling
#' @examples
#' sim <- sim_lfq_data(level = "peptide", n_proteins = 10, seed = 1)
#' lfq <- LFQData$new(sim$data, sim$config)
#' peptides <- lfq$with_config("hierarchy_depth", 2L)
#' proteins <- lfq$get_aggregator("medpolish")$aggregate()
#' contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl")
#' child <- build_contrast_analysis(peptides, "~ group_", contrasts, method = "lm")
#' parent <- build_contrast_analysis(proteins, "~ group_", contrasts, method = "lm")
#' usage <- contrasts_difference(child, parent, by = "protein_Id")
#' head(usage$get_contrasts())
#' minimum <- contrasts_difference(child, parent, by = "protein_Id", df = "minimum")
#' stopifnot(all(minimum$get_contrasts()$df <= usage$get_contrasts()$df, na.rm = TRUE))
contrasts_difference <- function(
  child,
  parent,
  by,
  df = c("welch", "minimum"),
  variance = c("moderated", "unmoderated")
) {
  .require_contrast_object(child, "child")
  .require_contrast_object(parent, "parent")
  by <- .named_by(by)
  ContrastsDifference$new(child, parent, by, .difference_df(match.arg(df)), match.arg(variance))
}

.require_contrast_object <- function(x, arg) {
  if (!inherits(x, "ContrastsInterface")) {
    abort_bad_argument(arg, "be a contrast object", not = paste(class(x), collapse = "/"), call = rlang::caller_env())
  }
}

# `by` named by the child column, as dplyr joins take it: an unnamed entry names itself
.named_by <- function(by, call = rlang::caller_env()) {
  if (!is.character(by) || length(by) == 0) {
    abort_bad_argument("by", "be a character vector of column names", call = call)
  }
  if (is.null(names(by))) {
    names(by) <- by
  }
  names(by)[names(by) == ""] <- by[names(by) == ""]
  by
}
