# Regression tests for nr_obs_sample and the nr_child_exp column of summarize_hierarchy().
#
# These pin the contract that a code review (TODO_prolfqua_prolfquapp_code_review.md) misread as a bug:
# nr_child_exp maxes the per-SAMPLE SUMMED child count, not the un-aggregated source column.
# The misread came from nr_obs_sample's default `new_child = nr_children_col` reusing the source name.

.nr_child_fixture <- function() {
  dd <- prolfqua::sim_lfq_data(level = "peptide")
  prolfqua::LFQData$new(dd$data, dd$config)
}

test_that("nr_obs_sample sums nr_children per (hierarchy, sample) into the new_child column", {
  lfq <- .nr_child_fixture()
  d <- lfq$data_long()
  nr_col <- lfq$nr_children_col()

  out <- nr_obs_sample(
    d,
    lfq$response(),
    lfq$relevant_hierarchy_keys(),
    lfq$file_name(),
    nr_children_col = nr_col,
    new_child = "summed_children"
  )

  # output carries the requested column name (not the source name)
  expect_true("summed_children" %in% colnames(out))
  expect_false(nr_col %in% setdiff(colnames(out), c(lfq$relevant_hierarchy_keys(), lfq$file_name())))

  # values equal an independent per-(protein, sample) sum of nr_children over observed rows
  ref <- d[!is.na(d[[lfq$response()]]), ] |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(lfq$relevant_hierarchy_keys(), lfq$file_name())))) |>
    dplyr::summarize(ref = sum(.data[[nr_col]], na.rm = TRUE), .groups = "drop")
  chk <- dplyr::inner_join(out, ref, by = c(lfq$relevant_hierarchy_keys(), lfq$file_name()))
  expect_equal(chk$summed_children, chk$ref)
})

test_that("summarize_hierarchy()$nr_child_exp maxes the per-sample SUMMED count, not the un-aggregated column", {
  lfq <- .nr_child_fixture()
  d <- lfq$data_long()
  nr_col <- lfq$nr_children_col()

  # In peptide-level sim data every observed per-row nr_children == 1.
  observed <- d[!is.na(d[[lfq$response()]]), ]
  expect_equal(unique(observed[[nr_col]]), 1)

  xd <- lfq$get_summariser()$summarize_hierarchy()

  # Killer assertion: if the function maxed the un-aggregated all-1 column, every value would be 1.
  # It is > 1 only because it maxes the per-sample SUM (peptides observed per protein in a sample).
  expect_gt(max(xd$nr_child_exp), 1)
  expect_equal(min(xd$nr_child_exp), 1) # roxygen @examples invariant

  # Cross-check against an independent max_over_samples(sum_per_sample(nr_children)).
  ref <- d[!is.na(d[[lfq$response()]]), ] |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(lfq$relevant_hierarchy_keys(), lfq$file_name())))) |>
    dplyr::summarize(s = sum(.data[[nr_col]], na.rm = TRUE), .groups = "drop") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(lfq$relevant_hierarchy_keys()))) |>
    dplyr::summarize(ref = max(s), .groups = "drop")
  chk <- dplyr::inner_join(xd, ref, by = lfq$relevant_hierarchy_keys())
  expect_equal(chk$nr_child_exp, chk$ref)
})

# Regression tests for .linear_model_estimate (TODO_prolfqua_prolfquapp_code_review.md).
# The review flagged "three different column schemas". The column SET is in fact identical in all
# three branches and the per-sample key is never dropped (consumers bind by name), so there were no
# wrong results -- but column ORDER diverged and only the main branch re-established all samples.
# These pin one consistent schema + full sample coverage across every branch.

test_that(".linear_model_estimate returns one consistent column schema across all three branches", {
  expected <- c("samples", "mean.response", "lmrob", "weights")

  # branch 1: single feature, multiple samples
  df_feat1 <- data.frame(samples = letters[1:4], feature = "F1", response = c(10, 11, 12, 13))
  res_feat1 <- prolfqua:::.linear_model_estimate(df_feat1, "response", "feature", "samples")

  # branch 2: multiple features, single sample
  df_samp1 <- data.frame(samples = "a", feature = c("F1", "F2", "F3"), response = c(10, 11, 12))
  res_samp1 <- prolfqua:::.linear_model_estimate(df_samp1, "response", "feature", "samples")

  # main path: multiple features and samples
  withr::local_seed(42)
  xx <- data.frame(response = rnorm(20, 0, 10), feature = rep(LETTERS[1:5], 4), samples = rep(letters[1:4], 5))
  res_main <- prolfqua:::.linear_model_estimate(xx, "response", "feature", "samples")

  # same column SET in every branch (always true -- documents the no-wrong-results finding)
  expect_setequal(colnames(res_feat1), expected)
  expect_setequal(colnames(res_samp1), expected)
  expect_setequal(colnames(res_main), expected)

  # identical column ORDER in every branch (the defect: order diverged before the fix)
  expect_identical(colnames(res_feat1), expected)
  expect_identical(colnames(res_samp1), expected)
  expect_identical(colnames(res_main), expected)
})

test_that(".linear_model_estimate re-establishes every input sample in all branches", {
  # single-feature unit with explicit NA-response rows -- samples b and d must NOT be dropped
  df_na <- data.frame(samples = letters[1:4], feature = "F1", response = c(10, NA, 12, NA))
  res_na <- prolfqua:::.linear_model_estimate(df_na, "response", "feature", "samples")
  expect_setequal(res_na$samples, letters[1:4])
  expect_equal(nrow(res_na), 4L)

  # main path already re-establishes all samples -- pin that it stays true
  withr::local_seed(7)
  xx <- data.frame(response = rnorm(20, 0, 10), feature = rep(LETTERS[1:5], 4), samples = rep(letters[1:4], 5))
  res_main <- prolfqua:::.linear_model_estimate(xx, "response", "feature", "samples")
  expect_setequal(res_main$samples, letters[1:4])

  # stored problem cases for the robust summary
  # dataset 69 has eight observations for four samples and five peptides: rlm stops at its iteration limit
  for (ds in c("data_checksummarizationrobust87", "data_checksummarizerobust69")) {
    x <- prolfqua::prolfqua_data(ds)
    if (ds == "data_checksummarizerobust69") {
      expect_warning(
        res <- prolfqua:::.linear_model_estimate(x, "log2Area", "peptide_Id", "sampleName"),
        "failed to converge"
      )
    } else {
      res <- prolfqua:::.linear_model_estimate(x, "log2Area", "peptide_Id", "sampleName")
    }
    expect_setequal(res$sampleName, unique(x$sampleName))
  }
})

test_that("rlm and medpolish aggregation produce the same (protein, sample) rows (boundary invariant)", {
  muffle_warnings_matching(rlm_convergence_warning, expr = {
    dd <- prolfqua::sim_lfq_data(level = "peptide")
    lfq <- prolfqua::LFQData$new(dd$data, dd$config)

    bbMed <- suppressMessages(.estimate_intensity(lfq, method = "medpolish"))
    bbRob <- suppressMessages(.estimate_intensity(lfq, method = "rlm"))

    keycols <- c(bbMed$config$hierarchy_keys(), bbMed$config$sample_name)
    keyM <- dplyr::distinct(bbMed$data, dplyr::across(dplyr::all_of(keycols)))
    keyR <- dplyr::distinct(bbRob$data, dplyr::across(dplyr::all_of(keycols)))
    expect_equal(nrow(dplyr::anti_join(keyM, keyR, by = keycols)), 0L)
    expect_equal(nrow(dplyr::anti_join(keyR, keyM, by = keycols)), 0L)

    # rlm carries its estimate, fitting weights, and the nr_children count
    expect_true(all(c("lmrob", "weights") %in% colnames(bbRob$data)))
    expect_true(bbRob$config$nr_children %in% colnames(bbRob$data))
  })
})

test_that("rlm aggregation removes only aliased columns (factor sample with an unused level)", {
  withr::local_seed(3)
  grid <- expand.grid(feature = paste0("p", 1:4), samples = c("a", "b", "c"), stringsAsFactors = FALSE)
  grid$response <- 10 +
    match(grid$samples, c("a", "b", "c")) +
    match(grid$feature, paste0("p", 1:4)) / 2 +
    rnorm(nrow(grid), sd = 0.1)
  as_factor <- grid
  as_factor$samples <- factor(as_factor$samples, levels = c("a", "b", "unused", "c"))
  expected <- prolfqua:::.linear_model_estimate(grid, "response", "feature", "samples")
  estimated <- prolfqua:::.linear_model_estimate(as_factor, "response", "feature", "samples")
  expect_equal(
    unname(estimated$lmrob),
    unname(expected$lmrob[match(as.character(estimated$samples), expected$samples)])
  )
  means <- tapply(grid$response, grid$samples, mean)
  expect_false(isTRUE(all.equal(unname(estimated$lmrob), unname(means[as.character(estimated$samples)]))))
})

test_that("rlm aggregation ignores an unused level of a factor feature column", {
  withr::local_seed(4)
  grid <- expand.grid(feature = paste0("p", 1:4), samples = c("a", "b", "c"), stringsAsFactors = FALSE)
  grid$response <- 10 +
    match(grid$samples, c("a", "b", "c")) +
    match(grid$feature, paste0("p", 1:4)) / 2 +
    rnorm(nrow(grid), sd = 0.1)
  as_factor <- grid
  as_factor$feature <- factor(as_factor$feature, levels = c("p1", "unused", "p2", "p3", "p4"))
  expected <- prolfqua:::.linear_model_estimate(grid, "response", "feature", "samples")
  estimated <- prolfqua:::.linear_model_estimate(as_factor, "response", "feature", "samples")
  expect_equal(unname(estimated$lmrob), unname(expected$lmrob))
})

test_that("lm aggregation is the least-squares fit of sample and peptide effects with sum contrasts", {
  withr::local_seed(5)
  grid <- expand.grid(feature = paste0("p", 1:4), samples = c("a", "b", "c"), stringsAsFactors = FALSE)
  grid$response <- 10 + match(grid$samples, c("a", "b", "c")) + rnorm(nrow(grid), sd = 0.3)
  grid <- grid[-2, ]
  estimated <- prolfqua:::.linear_model_estimate(grid, "response", "feature", "samples", strategy = "lm")
  expect_identical(colnames(estimated), c("samples", "mean.response", "lm", "weights"))
  fit <- stats::lm(response ~ -1 + samples + feature, data = grid, contrasts = list(feature = "contr.sum"))
  expect_equal(estimated$lm, unname(coef(fit)[paste0("samples", estimated$samples)]))
  mean_sq <- tapply(residuals(fit)^2, grid$samples, mean)
  expect_equal(estimated$weights, as.vector(1 / mean_sq[estimated$samples]))
})

test_that("medpolish, rlm and lm aggregation return unnamed estimates, so LFQData drops no attributes", {
  dd <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 10)
  lfq <- prolfqua::LFQData$new(dd$data, dd$config)
  for (method in c("medpolish", "rlm", "lm")) {
    res <- suppressWarnings(suppressMessages(.estimate_intensity(lfq, method = method)))
    response <- res$config$get_response()
    expect_null(attributes(res$data[[response]]), info = method)
  }
})

test_that("medpolish leaves out peptides seen in one sample; a sample with only such peptides has no value", {
  # S1 and S2 share p1 (20, 22); S3 has only p2 and p3 (10, 12), which say nothing about how S3 differs from S1 and
  # S2. Median polish gave S1 11, S2 13 and S3 12: S3 at the protein's level, whatever its peptides
  sim <- sim_lfq_data(level = "peptide", n_proteins = 5, with_missing = FALSE, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  data <- lfq$data_long()
  response <- lfq$response()
  n_peptides <- tapply(data$peptide_Id, data$protein_Id, function(p) length(unique(p)))
  protein <- names(n_peptides)[n_peptides >= 3][1]
  rows <- data$protein_Id == protein
  peptides <- unique(data$peptide_Id[rows])[1:3]
  samples <- unique(data$sampleName)[1:3]
  data[[response]][rows] <- NA
  set_value <- function(peptide, sample, value) {
    data[[response]][rows & data$peptide_Id == peptide & data$sampleName == sample] <<- value
  }
  set_value(peptides[1], samples[1], 20)
  set_value(peptides[1], samples[2], 22)
  set_value(peptides[2], samples[3], 10)
  set_value(peptides[3], samples[3], 12)
  result <- .estimate_intensity(LFQData$new(data, lfq$get_config()), method = "medpolish")
  res <- result$data
  got <- res[res$protein_Id == protein & !is.na(res$medpolish), ]
  expect_setequal(got$sampleName, samples[1:2])
  expect_equal(got$medpolish[match(samples[1:2], got$sampleName)], c(20, 22))
  # the peptides the polish used, one per sample
  expect_equal(got[[result$config$nr_children]], c(1, 1))
})

test_that("medpolish keeps the peptides of a protein observed in one sample", {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 5, with_missing = FALSE, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  data <- lfq$data_long()
  response <- lfq$response()
  protein <- data$protein_Id[1]
  rows <- data$protein_Id == protein
  data[[response]][rows & data$sampleName != data$sampleName[1]] <- NA
  res <- .estimate_intensity(LFQData$new(data, lfq$get_config()), method = "medpolish")$data
  got <- res[res$protein_Id == protein & !is.na(res$medpolish), ]
  expect_equal(got$sampleName, data$sampleName[1])
  expect_equal(got$medpolish, stats::median(data[[response]][rows & data$sampleName == data$sampleName[1]]))
})

test_that("estimate_intensity medpolish equals stats::medpolish on the pivoted feature x sample matrix", {
  sim <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 6, weight_missing = 0.3, seed = 11)
  lfq <- suppressMessages(prolfqua::LFQData$new(sim$data, sim$config))
  res <- .estimate_intensity(lfq, method = "medpolish")
  expect_identical(
    colnames(res$data)[1:4],
    c("protein_Id", "sampleName", "group_", "sample")
  )
  for (prot in unique(res$data$protein_Id)[1:3]) {
    wide <- lfq$data_long() |>
      dplyr::filter(.data$protein_Id == prot) |>
      dplyr::select(dplyr::all_of(c("peptide_Id", "sampleName", lfq$response()))) |>
      tidyr::pivot_wider(names_from = "sampleName", values_from = dplyr::all_of(lfq$response()))
    mp <- stats::medpolish(as.matrix(wide[, -1]), na.rm = TRUE, trace.iter = FALSE, maxiter = 10, eps = 0.01)
    got <- res$data[res$data$protein_Id == prot, ]
    expect_equal(got$medpolish, unname((mp$col + mp$overall)[got$sampleName]), tolerance = 1e-12)
  }
})

topn_raw_peptides <- function(seed = 1) {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE, seed = seed)
  transform_response(LFQData$new(sim$data, sim$config), function(x) 2^x, transformed = FALSE)
}

test_that("topN gives NA for a sample in which none of the top peptides is observed", {
  withr::local_options(prolfqua.verbose = FALSE)
  raw <- topn_raw_peptides()
  data <- raw$data_long()
  protein <- data$protein_Id[1]
  sample <- data$sampleName[1]
  data[[raw$response()]][data$protein_Id == protein & data$sampleName == sample] <- NA
  raw <- LFQData$new(data, raw$get_config())
  for (func in c("sum", "mean")) {
    proteins <- raw$get_aggregator("topN", N = 3, func = func)$aggregate()
    rows <- proteins$data_long()
    value <- rows[rows$protein_Id == protein & rows$sampleName == sample, ][[proteins$response()]]
    expect_true(is.na(value) && !is.nan(value), label = func)
  }
})

test_that("topN counts as children the peptides it aggregates", {
  withr::local_options(prolfqua.verbose = FALSE)
  raw <- topn_raw_peptides()
  proteins <- raw$get_aggregator("topN", N = 2, func = "sum")$aggregate()
  counts <- proteins$data_long()[[proteins$nr_children_col()]]
  peptides <- dplyr::count(raw$data_long(), protein_Id, sampleName)
  expected <- pmin(peptides$n, 2)[match(
    paste(proteins$data_long()$protein_Id, proteins$data_long()$sampleName),
    paste(peptides$protein_Id, peptides$sampleName)
  )]
  expect_equal(counts, expected)
})

test_that("topN aggregates data without a q-value column", {
  withr::local_options(prolfqua.verbose = FALSE)
  raw <- topn_raw_peptides()
  config <- raw$get_config()
  data <- raw$data_long()
  data[[config$ident_q_value]] <- NULL
  config$ident_q_value <- character()
  raw <- LFQData$new(data, config)
  proteins <- raw$get_aggregator("topN", N = 3, func = "sum")$aggregate()
  expect_false("ident_qValue" %in% names(proteins$data_long()))
  expect_equal(nrow(proteins$data_long()), nrow(dplyr::distinct(data, protein_Id, sampleName)))
})

test_that("topN at hierarchy depth 2 ranks the precursors within each peptide", {
  withr::local_options(prolfqua.verbose = FALSE)
  raw <- topn_raw_peptides()
  data <- raw$data_long()
  response <- raw$response()
  precursors <- dplyr::bind_rows(
    dplyr::mutate(data, precursor_Id = paste0(peptide_Id, "_2")),
    dplyr::mutate(data, precursor_Id = paste0(peptide_Id, "_3"), !!response := .data[[response]] / 2)
  )
  config <- raw$get_config()
  config$hierarchy[["precursor_Id"]] <- "precursor_Id"
  config$hierarchy_depth <- 2
  peptides <- LFQData$new(precursors, config)$get_aggregator("topN", N = 1, func = "sum")$aggregate()
  # ranked within the protein, only the protein's top precursor survived: whole peptides were dropped
  expect_setequal(unique(peptides$data_long()$peptide_Id), unique(data$peptide_Id))
})

test_that("lm and rlm aggregation handle a protein without observations as medpolish does", {
  withr::local_options(prolfqua.verbose = FALSE)
  sim <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  data <- lfq$data_long()
  protein <- data$protein_Id[1]
  data[[lfq$response()]][data$protein_Id == protein] <- NA
  lfq <- LFQData$new(data, lfq$get_config())
  reference <- lfq$get_aggregator("medpolish")$aggregate()$data_long()
  for (method in c("lm", "rlm")) {
    # lm and rlm aborted the whole aggregation; rlm does not converge for one simulated protein
    proteins <- muffle_warnings_matching(lfq$get_aggregator(method)$aggregate(), rlm_convergence_warning)
    rows <- proteins$data_long()
    expect_true(all(is.na(rows[[proteins$response()]][rows$protein_Id == protein])), label = method)
    expect_setequal(unique(rows$protein_Id), unique(reference$protein_Id))
  }
})
