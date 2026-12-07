# null_split_check()

.ns_lfq <- function(n_proteins = 30, with_missing = FALSE) {
  bb <- sim_lfq_data(n_proteins = n_proteins, with_missing = with_missing)
  lfq <- LFQData$new(bb$data, bb$config)
  lfq <- lfq$with_config("is_response_transformed", TRUE)
  lfq
}

test_that("one row per split with summary and list-columns", {
  res <- null_split_check(.ns_lfq(), method = "limma", n_splits = 4, seed = 1)
  expect_equal(nrow(res), 4)
  expect_named(
    res,
    c("split", "n", "p_below_0.05", "p_below_0.01", "n_FDR_below_0.05", "ks_D", "assignment", "contrasts")
  )
  expect_true(all(res$p_below_0.05 >= 0 & res$p_below_0.05 <= 1))
  expect_true(all(res$ks_D >= 0 & res$ks_D <= 1))
  ct <- res$contrasts[[1]]
  expect_true(all(c("protein_Id", "estimate", "p.value", "FDR") %in% colnames(ct)))
  expect_equal(res$n[1], sum(!is.na(ct$p.value)))
  expect_equal(res$p_below_0.05[1], mean(ct$p.value < 0.05, na.rm = TRUE))
})

test_that("splits are balanced within strata and distinct up to swapping A and B", {
  lfq <- .ns_lfq()
  res <- null_split_check(lfq, method = "limma", n_splits = 6, seed = 2)
  groups <- dplyr::distinct(lfq$data_long(), sampleName, group_)
  for (a in res$assignment) {
    counts <- table(dplyr::inner_join(a, groups, by = "sampleName")[, c("group_", "pseudo_group_")])
    expect_true(all(counts == 2))
  }
  canonical <- vapply(
    res$assignment,
    function(a) {
      g <- a$pseudo_group_
      if (g[1] == "B") {
        g <- ifelse(g == "A", "B", "A")
      }
      paste(g, collapse = "")
    },
    character(1)
  )
  expect_equal(anyDuplicated(canonical), 0L)
})

test_that("one group of four samples has three distinct splits", {
  lfq <- .ns_lfq()
  lfq <- lfq$with_data(lfq$data_long() |> dplyr::filter(group_ == "Ctrl"))
  expect_message(
    res <- null_split_check(lfq, method = "limma", n_splits = 10, strata = character(0), seed = 3),
    "only 3 distinct splits"
  )
  expect_equal(nrow(res), 3)
})

test_that("same seed gives the same result", {
  lfq <- .ns_lfq()
  r1 <- null_split_check(lfq, method = "limma", n_splits = 3, n_features = 10, seed = 5)
  r2 <- null_split_check(lfq, method = "limma", n_splits = 3, n_features = 10, seed = 5)
  expect_identical(drop_record(r1), drop_record(r2))
  expect_s3_class(r1, "prolfqua_null_split")
})

test_that("n_features restricts the tested proteins", {
  res <- null_split_check(.ns_lfq(), method = "limma", n_splits = 2, n_features = 10, seed = 6)
  for (ct in res$contrasts) {
    expect_lte(length(unique(ct$protein_Id)), 10)
  }
  ids <- lapply(res$contrasts, function(ct) sort(unique(ct$protein_Id)))
  expect_identical(ids[[1]], ids[[2]])
})

test_that("invalid strata and splits raise", {
  lfq <- .ns_lfq()
  expect_error(null_split_check(lfq, strata = "batch"), class = "prolfqua_error_bad_argument")
  expect_error(null_split_check(lfq, n_splits = 0), class = "prolfqua_error_bad_argument")
  one <- lfq$get_copy()
  d <- one$data_long()
  one <- one$with_data(d[!(d$group_ == "A" & d$sampleName != "A_V1"), ])
  expect_error(null_split_check(one, method = "limma"), "at least two samples")
})

test_that("null_split_check() leaves the caller's LFQData unchanged", {
  lfq <- .ns_lfq()
  keys_before <- lfq$factor_keys()
  wide_before <- lfq$data_wide()$data
  null_split_check(lfq, method = "limma", n_splits = 2, seed = 8)
  expect_identical(lfq$factor_keys(), keys_before)
  expect_false("pseudo_group_" %in% names(lfq$get_config()$factors))
  expect_identical(lfq$data_wide()$data, wide_before)
  expect_s3_class(lfq$get_stats()$stats(), "data.frame")
})

test_that("non-LFQData input raises", {
  expect_error(null_split_check(data.frame(x = 1)), class = "prolfqua_error_bad_argument")
})

test_that("p-values of a no-effect simulation are calibrated", {
  lfq <- .ns_lfq(n_proteins = 200)
  res <- null_split_check(lfq, method = "limma", n_splits = 10, seed = 7)
  expect_gt(stats::median(res$p_below_0.05), 0.01)
  expect_lt(stats::median(res$p_below_0.05), 0.12)
  expect_lt(stats::median(res$n_FDR_below_0.05), 5)
})

test_that("calibrated methods give about 5% of p-values below 0.05 under the null (extended)", {
  skip_if_not_extended()
  lfq <- .ns_lfq(n_proteins = 200)
  for (method in c("lm", "limma", "deqms", "rlm")) {
    res <- muffle_warnings_matching(
      null_split_check(lfq, method = method, n_splits = 10, seed = 7),
      paste(loess_ties_warning, rlm_convergence_warning, sep = "|")
    )
    expect_gt(stats::median(res$p_below_0.05), 0.01, label = method)
    expect_lt(stats::median(res$p_below_0.05), 0.12, label = method)
  }
})

test_that("null_split_check records its settings", {
  bb <- prolfqua::sim_lfq_data(n_proteins = 5, with_missing = FALSE)
  lfq <- LFQData$new(bb$data, bb$config)
  lfq <- lfq$with_config("is_response_transformed", TRUE)
  res <- suppressMessages(null_split_check(lfq, n_splits = 2, seed = 1))
  settings <- last_step_args(res)
  expect_equal(utils::tail(settings(res)$call, 1), "null_split_check")
  expect_identical(settings$method, "lm")
  expect_identical(settings$modelstr, "~ group_ + pseudo_group_")
  expect_identical(settings$seed, 1)
})
