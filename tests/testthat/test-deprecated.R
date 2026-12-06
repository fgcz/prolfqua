## Deprecated arguments keep working with a deprecation warning

test_that("volcano functions take `data`; `.data` warns and gives the same plot", {
  d <- withr::with_seed(
    1,
    data.frame(
      fc = rnorm(40),
      BFDR = runif(40),
      condition = rep(c("A", "B"), 20),
      Prey = paste0("P", 1:40),
      model_name = "m",
      colour = "x",
      name = paste0("n", 1:40)
    )
  )
  expect_warning(old <- .multigroup_volcano_labelled(.data = d, significance = "BFDR", label = "name"), "deprecated")
  new <- .multigroup_volcano_labelled(data = d, significance = "BFDR", label = "name")
  expect_identical(ggplot2::layer_data(old, 1), ggplot2::layer_data(new, 1))

  skip_if_not_installed("plotly")
  skip_if_not_installed("crosstalk")
  saint <- list(effect = "fc", significance = "BFDR", contrast = "condition")
  expect_warning(old <- do.call(volcano_plotly, c(list(.data = d, feature_id = "Prey"), saint)), "deprecated")
  new <- do.call(volcano_plotly, c(list(d, feature_id = "Prey"), saint))
  expect_length(old, length(new))
  expect_equal(plotly::plotly_build(old[[1]])$x$data[[1]]$x, plotly::plotly_build(new[[1]])$x$data[[1]]$x)
  expect_warning(by_protein_id <- do.call(volcano_plotly, c(list(d, proteinID = "Prey"), saint)), "feature_id")
  expect_length(by_protein_id, length(new))
})

test_that("merge_contrasts_results warns on `model_name` and ignores it", {
  tab <- function(model, diff) {
    df <- data.frame(
      protein_Id = c("P1", "P2"),
      contrast = "A_vs_B",
      model_name = model,
      estimate = diff,
      p.value = c(0.01, 0.2),
      FDR = c(0.02, 0.2),
      statistic = c(3, NA)
    )
    ContrastsTable$new(df, feature_id = "protein_Id", model_name = model)
  }
  prefer <- tab("prefer", c(1, 2))
  add <- tab("add", c(1.1, 2.1))
  expect_warning(old <- merge_contrasts_results(prefer, add, model_name = "my_merge"), "deprecated")
  new <- merge_contrasts_results(prefer, add)
  expect_identical(old$merged$get_contrasts(), new$merged$get_contrasts())
  expect_identical(old$merged$model_name, "prefer_add")
})

test_that("subject_id names still work with a deprecation warning", {
  bb <- prolfqua::sim_lfq_data(n_proteins = 3, with_missing = FALSE)
  lfq <- LFQData$new(bb$data, bb$config)
  expect_warning(ids <- lfq$subject_id(), "feature_id")
  expect_identical(ids, lfq$feature_id())
  expect_warning(cfg <- ContrastConfiguration$new(subject_id = "protein_Id"), "feature_id")
  expect_identical(cfg$feature_id, "protein_Id")
  df <- data.frame(protein_Id = "p", contrast = "AvsB", estimate = 1, statistic = 2, p.value = 0.1, FDR = 0.2)
  expect_warning(ct <- contrasts_table(df, subject_id = "protein_Id"), "feature_id")
  expect_identical(ct$get_config()$feature_id, "protein_Id")
})

test_that("configurations saved with subject_id are read as feature_id", {
  cfg <- list_to_contrast_configuration(list(subject_id = c("protein_Id", "site"), fdr_col = "FDR"))
  expect_identical(cfg$feature_id, c("protein_Id", "site"))
})

test_that("upper-case getters still work with a deprecation warning", {
  bb <- prolfqua::sim_lfq_data(n_proteins = 3, with_missing = FALSE)
  lfq <- LFQData$new(bb$data, bb$config)
  expect_warning(expect_s3_class(lfq$get_Plotter(), "LFQDataPlotter"), "get_plotter")
  expect_warning(expect_s3_class(lfq$get_Summariser(), "LFQDataSummariser"), "get_summariser")
  expect_warning(expect_s3_class(lfq$get_Stats(), "LFQDataStats"), "get_stats")
  fit <- build_contrast_analysis(lfq, "~ group_", c(AvsC = "group_A - group_Ctrl"))
  expect_warning(expect_s3_class(fit$get_Plotter(), "ContrastsPlotter"), "get_plotter")
  expect_warning(lfq$hierarchy_counts(), "get_summariser")
  expect_warning(lfq$summarize_hierarchy(), "get_summariser")
})

test_that("table_facade() and pivot_model_contrasts_to_wide() warn and keep working", {
  df <- data.frame(a = 1)
  expect_warning(out <- table_facade(df, caption = "x", kable = FALSE), "format_table")
  expect_identical(out, df)
  long <- data.frame(protein_Id = c("P1", "P1"), contrast = c("a", "b"), estimate = 1:2, p.value = 0.1, FDR = 0.2)
  expect_warning(wide <- pivot_model_contrasts_to_wide(long), "to_wide")
  expect_named(wide, c("protein_Id", "estimate.a", "estimate.b", "p.value.a", "p.value.b", "FDR.a", "FDR.b"))
})
