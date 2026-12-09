#' Group labels of a two-factor design
#'
#' Names the cell of a two-factor design as `G_<primary>_<secondary>`, the group names that the contrast generators
#' (`generate_contrasts()`) use in their contrast strings.
#'
#' @param primary character, primary factor level
#' @param secondary character, secondary factor level
#' @return A character vector with combined group labels.
#' @examples
#' group_label("a", "b")
#' @noRd
group_label <- function(primary, secondary) paste0("G_", primary, "_", secondary)


#' All contrasts of a two-factor design
#'
#' For every pair of primary levels: the main effect (the difference of their means averaged over the secondary
#' levels, `<high>_vs_<low>`), the difference within each secondary level (`<high>_vs_<low>_at_<secondary>`) and,
#' optionally, for every pair of secondary levels the difference of differences
#' (`interaction_<high>_vs_<low>_at_<s2>_vs_<s1>`). Groups are named by `group_label()`.
#'
#' @param primary_levels character vector of primary factor levels
#' @param secondary_levels character vector of secondary factor levels
#' @param interactions logical, if TRUE include interaction contrasts
#' @return A data.frame with the columns `ContrastName` and `Contrast` (the contrast string), one row per contrast:
#'   main effects, then level-specific differences, then interactions.
#' @examples
#' generate_contrasts(c("KO", "WT"), c("T0", "T150", "T300"))
#' @noRd
generate_contrasts <- function(primary_levels, secondary_levels, interactions = TRUE) {
  main <- level <- inter <- character()
  n_sec <- length(secondary_levels)
  for (pair in combn(primary_levels, 2, simplify = FALSE)) {
    high <- group_label(pair[2], secondary_levels)
    low <- group_label(pair[1], secondary_levels)
    vs <- paste0(pair[2], "_vs_", pair[1])
    main[vs] <- sprintf("(%s)/%d - (%s)/%d", paste(high, collapse = " + "), n_sec, paste(low, collapse = " + "), n_sec)
    level[paste0(vs, "_at_", secondary_levels)] <- paste(high, "-", low)
    if (interactions) {
      for (sp in combn(seq_len(n_sec), 2, simplify = FALSE)) {
        inter[paste0("interaction_", vs, "_at_", secondary_levels[sp[2]], "_vs_", secondary_levels[sp[1]])] <-
          sprintf("(%s - %s) - (%s - %s)", high[sp[2]], low[sp[2]], high[sp[1]], low[sp[1]])
      }
    }
  }
  res <- c(main, level, inter)
  data.frame(ContrastName = names(res), Contrast = res)
}

#' Add the contrasts of a two-factor design to a sample annotation
#'
#' Unites the two factor columns into a `Group` column and appends the contrasts of the design as the columns
#' `ContrastName` and `Contrast`, in the layout of a prolfquapp dataset annotation. The shorter side is padded with
#' `NA` rows: with fewer contrasts than samples the contrast columns, with more contrasts than samples the sample
#' columns, so the extra rows carry only a contrast. Nothing is written to disk.
#'
#' The contrast strings name the groups `G_<primary>_<secondary>`, the coefficients of a model `~ G_` on a factor
#' `G_` holding the `Group` column. For every pair of primary levels, ordered by `decreasing`:
#' \describe{
#'   \item{main effect, `<high>_vs_<low>`}{difference of the two means over all secondary levels}
#'   \item{level-specific, `<high>_vs_<low>_at_<secondary>`}{difference within one secondary level}
#'   \item{interaction, `interaction_<high>_vs_<low>_at_<s2>_vs_<s1>`}{change of that difference between two
#'     secondary levels; only with `interactions = TRUE`}
#' }
#'
#' @param df data.frame with annotation data
#' @param primary_col character, name of the primary factor column
#' @param secondary_col character, name of the secondary factor column
#' @param prefix character, prefix for output naming (default "G_")
#' @param dataset_id character, dataset identifier for output naming
#' @param decreasing logical, if TRUE sort factor levels in decreasing order
#' @param interactions logical, if TRUE include interaction contrasts
#' @return A list with `annot`, the annotation with the `Group`, `ContrastName` and `Contrast` columns (the two factor
#'   columns are dropped), and `name`, a suggested file name `DEA_<prefix>_<dataset_id>.csv`.
#' @export
#' @family contrasts
#' @examples
#'
#' # 2 genotypes x 3 time points x 6 replicates
#' design <- expand.grid(
#'   rep = 1:6, factor_B = c("T0", "T150", "T300"), factor_A = c("WT", "KO"),
#'   stringsAsFactors = FALSE
#' )
#' annotation <- data.frame(
#'   Name = paste(design$factor_A, design$factor_B, design$rep, sep = "_"),
#'   factor_A = design$factor_A,
#'   factor_B = design$factor_B
#' )
#' annotation_add_contrasts(annotation, "factor_A", "factor_B", "primary")
#' annotation_add_contrasts(annotation, "factor_B", "factor_A", "secondary")
annotation_add_contrasts <- function(
  df,
  primary_col,
  secondary_col,
  prefix = "G_",
  dataset_id = "dataset",
  decreasing = FALSE,
  interactions = TRUE
) {
  levels_p <- sort(unique(df[[primary_col]]), decreasing = decreasing)
  levels_s <- sort(unique(df[[secondary_col]]), decreasing = decreasing)

  df <- df |> tidyr::unite("Group", dplyr::all_of(c(primary_col, secondary_col)), sep = "_", remove = FALSE)
  cells <- unique(df[c("Group", primary_col, secondary_col)])
  shared <- cells[cells$Group %in% cells$Group[duplicated(cells$Group)], ]
  if (nrow(shared) > 0) {
    abort_bad_argument(
      "df",
      paste0("give each combination of `", primary_col, "` and `", secondary_col, "` its own group name"),
      not = toString(paste0(shared[[primary_col]], " + ", shared[[secondary_col]], " as ", shared$Group))
    )
  }
  df_contrast <- generate_contrasts(levels_p, levels_s, interactions = interactions)

  n_rows <- max(nrow(df), nrow(df_contrast))
  annot <- dplyr::bind_cols(
    pad_rows(df |> dplyr::select(-dplyr::all_of(c(primary_col, secondary_col))), n_rows),
    pad_rows(df_contrast, n_rows)
  )
  name <- paste0("DEA_", prefix, "_", dataset_id, ".csv")
  list(annot = annot, name = name)
}

pad_rows <- function(x, n) {
  x <- x[c(seq_len(nrow(x)), rep(NA_integer_, n - nrow(x))), , drop = FALSE]
  rownames(x) <- NULL
  x
}
