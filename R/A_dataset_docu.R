#' @importFrom dplyr across all_of anti_join arrange bind_cols bind_rows case_when desc distinct filter group_by
#' @importFrom dplyr inner_join left_join mutate nest_by
#' @importFrom dplyr rename select starts_with summarize ungroup
#' @importFrom dplyr any_of min_rank n n_distinct pull relocate row_number
#'
#' @importFrom ggplot2 aes element_text facet_grid ggplot ggtitle geom_boxplot
#' @importFrom ggplot2 geom_line geom_violin guides
#' @importFrom ggplot2 stat_summary scale_x_continuous scale_y_continuous theme
#' @importFrom ggplot2 after_stat facet_wrap geom_col geom_histogram geom_hline geom_point geom_smooth geom_text
#' @importFrom ggplot2 geom_vline labs position_dodge position_jitterdodge scale_colour_manual scale_fill_manual
#' @importFrom ggplot2 scale_shape_manual scale_size_continuous scale_x_log10 scale_y_log10 vars
#'
#' @importFrom ggrepel geom_text_repel
#' @importFrom graphics par hist
#' @importFrom graphics abline pairs plot text
#' @importFrom grDevices dev.off pdf
#' @importFrom purrr map map2 map2_dbl map_lgl map_dbl
#' @importFrom rlang := syms .data
#' @importFrom stats as.formula cor
#' @importFrom stats .lm.fit glm model.matrix residuals
#' @importFrom tidyr nest nesting unite unnest
#' @importFrom tidyr pivot_wider pivot_longer
#' @importFrom tibble add_column as_tibble tibble
#' @importFrom stats anova coef coefficients cor.test delete.response
#'   df.residual ecdf formula lm mad median medpolish
#' @importFrom stats na.omit p.adjust pbeta power.t.test prcomp predict pt qt
#'   quantile sd setNames sigma terms update vcov
#' @importFrom stats approx pchisq pnorm rgeom rlnorm rnorm
#' @importFrom utils combn data head tail
#' @importFrom limma lmFit contrasts.fit eBayes topTable
NULL


# Suppress R CMD check NOTEs for variables used in NSE (dplyr/ggplot2)
utils::globalVariables(c(
  ".",
  ".env",
  "Freq",
  "Group",
  "PC",
  "Replicate",
  "group",
  "is_singular",
  "meanAbundance",
  "moderated.var.post",
  "nrPeptides",
  "reference_mean",
  "reference_median",
  "rhs",
  "subject",
  "y"
))

#' Internal Functions by category
#' @family aggregation
#' @family configuration
#' @family modelling
#' @family plotting
#' @family preprocessing
#' @family stats
#' @family summary
#' @family utilities
#' @name INTERNAL_FUNCTIONS_BY_FAMILY
#' @keywords internal
#'
#' @return A documentation topic.
NULL

#' Package Data
#' @family data
#' @name PACKAGE_DATA
#' @keywords datasets
#' @return A documentation topic.
NULL


#' Reference input for the robust summarisation check (87 percent)
#'
#' log2 peptide areas of one protein, used by the tests of the robust
#' (medpolish/rlm) protein summarisation. See `system.file("script", "README.md", package = "prolfqua")`.
#'
#' @format A data frame with 20 rows and the columns `log2Area`, `peptide_Id`,
#'   `sampleName`.
#' @family data
#' @docType data
#' @keywords internal
data_checksummarizationrobust87 <- NULL

#' Reference input for the robust summarisation check (69 percent)
#'
#' log2 peptide areas of one protein, used by the tests of the robust
#' (medpolish/rlm) protein summarisation. See `system.file("script", "README.md", package = "prolfqua")`.
#'
#' @format A data frame with 20 rows and the columns `log2Area`, `peptide_Id`,
#'   `sampleName`.
#' @family data
#' @docType data
#' @keywords internal
data_checksummarizerobust69 <- NULL

#' IonStar peptide-level example data
#'
#' Peptide intensities of 200 proteins from the IonStar human cell lysate with
#' E. coli spike-in dilution series (dilutions a to e, 4 replicates each),
#' processed with MaxQuant. An R6 object holding the data, its
#' \code{\link{AnalysisConfiguration}}, and the methods \code{filtered()},
#' \code{normalized()} and \code{subset_normalized()}. See
#' `system.file("script", "README.md", package = "prolfqua")` for its origin.
#'
#' @format An R6 object of class `IonstarData`; `$data` is a data frame with
#'   26520 rows.
#' @source PRIDE PXD003881
#' @family data
#' @docType data
#' @keywords internal
data_ionstar <- NULL
