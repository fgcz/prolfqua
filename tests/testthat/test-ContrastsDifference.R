difference_row <- function(id, estimate, se, df, se_raw, df_raw, contrast = "a_vs_b") {
  data.frame(
    protein_Id = id,
    contrast = contrast,
    estimate = estimate,
    std.error = se,
    df = df,
    std.error.unmoderated = se_raw,
    df.unmoderated = df_raw
  )
}

difference_tables <- function(child, parent) {
  list(
    child = contrasts_table(child, feature_id = "protein_Id"),
    parent = contrasts_table(parent, feature_id = "protein_Id")
  )
}

test_that("the Welch rule reproduces a hand-computed test", {
  x <- difference_tables(difference_row("P1", 2, 0.2, 100, 0.3, 4), difference_row("P1", 0.5, 0.25, 120, 0.4, 6))
  res <- contrasts_difference(x$child, x$parent, by = "protein_Id", variance = "unmoderated")$get_contrasts()
  expect_equal(res$estimate, 1.5)
  expect_equal(res$std.error, 0.5)
  expect_equal(res$df, 9.933774834437084, tolerance = 1e-12)
  expect_equal(res$statistic, 3)
  expect_equal(res$p.value, 0.01343834065037431, tolerance = 1e-12)
  expect_equal(res$conf.low, 1.5 - stats::qt(0.975, res$df) * 0.5)
})

test_that("the moderated variance reads std.error and df", {
  x <- difference_tables(difference_row("P1", 2, 0.2, 100, 0.3, 4), difference_row("P1", 0.5, 0.25, 120, 0.4, 6))
  res <- contrasts_difference(x$child, x$parent, by = "protein_Id")$get_contrasts()
  expect_equal(res$std.error, sqrt(0.2^2 + 0.25^2))
  expect_equal(res$df, (0.2^2 + 0.25^2)^2 / (0.2^4 / 100 + 0.25^4 / 120))
})

test_that("the minimum rule takes the smaller degrees of freedom", {
  x <- difference_tables(difference_row("P1", 2, 0.2, 100, 0.3, 4), difference_row("P1", 0.5, 0.25, 120, 0.4, 6))
  res <- contrasts_difference(x$child, x$parent, by = "protein_Id", df = "minimum", variance = "unmoderated")
  expect_equal(res$get_contrasts()$df, 4)
  expect_equal(res$get_contrasts()$p.value, 2 * stats::pt(3, 4, lower.tail = FALSE))
})

test_that("the factory maps rule names to classes", {
  expect_s3_class(.difference_df("welch"), "DifferenceDfWelch")
  expect_s3_class(.difference_df("minimum"), "DifferenceDfMinimum")
  expect_identical(.difference_df()$name, "welch")
  expect_error(.difference_df("satterthwaite"))
})

test_that("unmoderated pairs without finite positive df are not tested and stay out of BH", {
  child <- rbind(
    difference_row("P1", 2, 0.2, 100, 0.3, 4),
    difference_row("P2", 1.5, 0.2, 100, 0.3, 0),
    difference_row("P3", 1, 0.2, 100, 0.3, 4)
  )
  parent <- rbind(
    difference_row("P1", 0.5, 0.25, 120, 0.4, 6),
    difference_row("P2", 0.5, 0.25, 120, 0.4, 6),
    difference_row("P3", 0.5, 0.25, 120, 0.4, Inf)
  )
  x <- difference_tables(child, parent)
  res <- contrasts_difference(x$child, x$parent, by = "protein_Id", variance = "unmoderated")$get_contrasts()
  untested <- res$protein_Id != "P1"
  expect_true(all(is.na(res$df[untested])))
  expect_true(all(is.na(res$statistic[untested])))
  expect_true(all(is.na(res$FDR[untested])))
  expect_equal(res$FDR[!untested], res$p.value[!untested])
})

test_that("an infinite moderated df is used as reported", {
  x <- difference_tables(difference_row("P1", 2, 0.2, 10, 0.3, 4), difference_row("P1", 0.5, 0.25, Inf, 0.4, 6))
  res <- contrasts_difference(x$child, x$parent, by = "protein_Id")$get_contrasts()
  expect_equal(res$df, (0.2^2 + 0.25^2)^2 / (0.2^4 / 10))
})

test_that("a child without parent is listed as missing, several children share their parent", {
  child <- rbind(
    cbind(site = "S1", difference_row("P1", 2, 0.2, 10, 0.3, 4)),
    cbind(site = "S2", difference_row("P1", 1, 0.2, 10, 0.3, 4)),
    cbind(site = "S3", difference_row("P4", 1, 0.2, 10, 0.3, 4))
  )
  parent <- difference_row("P1", 0.5, 0.25, 12, 0.4, 6)
  res <- contrasts_difference(
    contrasts_table(child, feature_id = c("protein_Id", "site")),
    contrasts_table(parent, feature_id = "protein_Id"),
    by = "protein_Id"
  )
  expect_equal(res$get_contrasts()$site, c("S1", "S2"))
  expect_equal(res$get_contrasts()$estimate, c(1.5, 0.5))
  expect_equal(res$get_missing()$site, "S3")
  expect_identical(res$feature_id, c("protein_Id", "site"))
})

test_that("child and parent columns are matched under different names", {
  parent <- difference_row("P1", 0.5, 0.25, 12, 0.4, 6)
  names(parent)[1] <- "protein"
  res <- contrasts_difference(
    contrasts_table(difference_row("P1", 2, 0.2, 10, 0.3, 4), feature_id = "protein_Id"),
    contrasts_table(parent, feature_id = "protein"),
    by = c(protein_Id = "protein")
  )
  expect_equal(res$get_contrasts()$estimate, 1.5)
})

test_that("inputs without the t-test columns or not contrast objects are refused", {
  child <- difference_row("P1", 2, 0.2, 10, 0.3, 4)
  x <- difference_tables(child, child[setdiff(names(child), "std.error")])
  expect_error(contrasts_difference(x$child, x$parent, by = "protein_Id"), class = "prolfqua_error_missing_column")
  expect_error(contrasts_difference(child, x$parent, by = "protein_Id"), class = "prolfqua_error_bad_argument")
  expect_error(contrasts_difference(x$child, x$child, by = 1), class = "prolfqua_error_bad_argument")
})

test_that("facade results pair peptides with their protein", {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 8, seed = 2)
  lfq <- suppressMessages(LFQData$new(sim$data, sim$config))
  peptides <- lfq$with_config("hierarchy_depth", 2L)
  proteins <- suppressMessages(lfq$get_aggregator("medpolish")$aggregate())
  contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl")
  for (method in c("lm", "limma", "lm_impute")) {
    child <- suppressWarnings(suppressMessages(build_contrast_analysis(
      peptides,
      "~ group_",
      contrasts,
      method = method
    )))
    parent <- suppressWarnings(suppressMessages(build_contrast_analysis(
      proteins,
      "~ group_",
      contrasts,
      method = method
    )))
    usage <- contrasts_difference(child, parent, by = "protein_Id")
    res <- usage$get_contrasts(all = TRUE)
    expect_equal(res$estimate, res$estimate.child - res$estimate.parent, label = method)
    expect_true(all(
      c("protein_Id", "peptide_Id", "contrast", "estimate", "std.error", "df", "p.value", "FDR") %in%
        names(usage$get_contrasts())
    ))
    expect_false(any(grepl("[.]child$|[.]parent$", names(usage$get_contrasts()))))
  }
})

test_that("the difference behaves as a contrast object and records its step", {
  x <- difference_tables(
    rbind(difference_row("P1", 2, 0.2, 10, 0.3, 4), difference_row("P2", -1, 0.3, 10, 0.3, 4)),
    rbind(difference_row("P1", 0.5, 0.25, 12, 0.4, 6), difference_row("P2", 0.1, 0.25, 12, 0.4, 6))
  )
  usage <- contrasts_difference(x$child, x$parent, by = "protein_Id", df = "minimum")
  expect_s3_class(usage, "ContrastsInterface")
  expect_equal(nrow(usage$to_wide()), 2)
  expect_type(usage$get_plotter()$volcano(), "list")
  steps <- settings(usage)
  expect_equal(utils::tail(steps$call, 1), "ContrastsDifference")
  expect_equal(utils::tail(steps$args, 1)[[1]]$df, "minimum")
})
