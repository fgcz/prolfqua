# Intensity methods need a log-transformed response; detection methods do not

.raw_lfq <- function() {
  bb <- prolfqua::sim_lfq_data(n_proteins = 3, with_missing = FALSE)
  lfq <- LFQData$new(bb$data, bb$config)
  lfq <- lfq$with_config("is_response_transformed", FALSE)
  lfq
}

test_that("simulated data are marked as log-transformed", {
  bb <- prolfqua::sim_lfq_data(n_proteins = 3)
  expect_true(LFQData$new(bb$data, bb$config)$is_transformed())
})

test_that("intensity entry points stop on an untransformed response", {
  lfq <- .raw_lfq()
  contrasts <- c(AvsC = "group_A - group_Ctrl")
  expect_error(build_model(lfq, "~ group_"), "log-transformed", class = "prolfqua_error_bad_argument")
  expect_error(
    build_contrast_analysis(lfq, "~ group_", contrasts),
    "log-transformed",
    class = "prolfqua_error_bad_argument"
  )
  expect_error(summarize_variance_explained(lfq), "log-transformed", class = "prolfqua_error_bad_argument")
  expect_error(null_split_check(lfq, n_splits = 1), "log-transformed", class = "prolfqua_error_bad_argument")
})

test_that("the registry records which methods need the log scale", {
  expect_true(lookup_facade("lm")$needs_log)
  expect_true(lookup_facade("limma_voom")$needs_log)
  expect_false(lookup_facade("firth")$needs_log)
  expect_false(lookup_facade("binomial_nested")$needs_log)
  expect_false(lookup_facade("binomial_firth_nested")$needs_log)
  expect_error(
    register_facade("raw_counts_test", class = "ContrastsLMFacade", needs = "aggregated", needs_log = NA),
    class = "prolfqua_error_bad_argument"
  )
  register_facade("raw_counts_test", class = "ContrastsLMFacade", needs = "aggregated", needs_log = FALSE)
  withr::defer(rm(list = "raw_counts_test", envir = .facade_registry_env))
  expect_false(lookup_facade("raw_counts_test")$needs_log)
})
