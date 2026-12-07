# Intensities to wide ----

#' Transform long to wide format
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param as.matrix if TRUE return matrix, otherwise data.frame
#' @param file_name if TRUE use file_name as column labels, otherwise sample_name
#' @param sep separator for row IDs when as.matrix = TRUE
#' @param value column name to pivot (default: lfqdata$response())
#' @param row_keys columns identifying a row of the wide table (default: the
#'   hierarchy keys). They must identify one value per sample.
#' @return list with data, rowdata, and annotation (colData)
#' @noRd
.tidy_to_wide_config <- function(
  lfqdata,
  as.matrix = FALSE,
  file_name = FALSE,
  sep = "~lfq~",
  value = lfqdata$response(),
  row_keys = lfqdata$hierarchy_keys()
) {
  data <- lfqdata$data_long()
  if (file_name) {
    newcolname <- lfqdata$file_name()
  } else {
    newcolname <- lfqdata$sample_name()
  }

  ids <- dplyr::select(
    data,
    all_of(c(lfqdata$sample_name(), lfqdata$file_name(), lfqdata$factor_keys()))
  ) |>
    dplyr::distinct() |>
    dplyr::arrange(dplyr::pick(dplyr::all_of(newcolname)))

  long <- dplyr::select(data, all_of(c(row_keys, newcolname, value)))
  # the default keys are unique by build_lfqdata(); a reduced key set may not be
  if (
    !setequal(row_keys, lfqdata$hierarchy_keys()) &&
      anyDuplicated(long[c(row_keys, newcolname)]) > 0
  ) {
    abort_bad_argument("row_keys", "identify one value per sample", not = toString(row_keys))
  }
  res <- long |>
    tidyr::pivot_wider(names_from = all_of(newcolname), values_from = all_of(value))
  sample_cols <- ids[[newcolname]]
  res <- res |>
    dplyr::select(dplyr::all_of(c(row_keys, sample_cols)))
  rowdata <- res |> dplyr::select(all_of(row_keys))
  if (as.matrix) {
    res_mat <- as.matrix(dplyr::select(res, -dplyr::all_of(row_keys)))
    names <- rowdata |>
      tidyr::unite("newID", dplyr::all_of(row_keys), sep = sep) |>
      dplyr::pull("newID")
    rownames(res_mat) <- names
    res <- res_mat
  }
  list(data = res, annotation = ids, rowdata = rowdata)
}
