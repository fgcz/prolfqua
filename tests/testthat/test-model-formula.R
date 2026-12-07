# modelstr: one right-hand-side convention, terms limited to operators on columns

.formula_lfq <- function() {
  bb <- prolfqua::sim_lfq_data(n_proteins = 3, with_missing = FALSE)
  lfq <- LFQData$new(bb$data, bb$config)
  lfq <- lfq$with_config("is_response_transformed", TRUE)
  lfq
}

test_that("a formula calling an R function is refused before anything is fitted", {
  lfq <- .formula_lfq()
  seen <- new.env()
  seen$ran <- FALSE
  probe <- function() {
    seen$ran <- TRUE
    0
  }
  expect_error(
    build_model(lfq, "~ group_ + I(probe())"),
    "which calls `I`, `probe`",
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    build_contrast_analysis(lfq, "~ group_ + log(abundance)", c(AvsC = "group_A - group_Ctrl")),
    "which calls `log`",
    class = "prolfqua_error_bad_argument"
  )
  expect_false(seen$ran)
})

test_that("terms must name columns of the data", {
  lfq <- .formula_lfq()
  outside <- rep(1, 100)
  expect_error(build_model(lfq, "~ group_ + outside"), "which names `outside`", class = "prolfqua_error_bad_argument")
})

test_that("every entry point takes the right-hand side only", {
  lfq <- .formula_lfq()
  two_sided <- paste(lfq$response(), "~ group_")
  expect_error(build_model(lfq, two_sided), "right-hand-side", class = "prolfqua_error_bad_argument")
  expect_error(summarize_variance_explained(lfq, two_sided), "right-hand-side", class = "prolfqua_error_bad_argument")
  expect_error(
    build_contrast_analysis(lfq, two_sided, c(AvsC = "group_A - group_Ctrl")),
    "right-hand-side",
    class = "prolfqua_error_bad_argument"
  )
})

test_that("interactions, nesting and random effects pass the check", {
  lfq <- .formula_lfq()
  expect_silent(.as_model_rhs("~ group_ * sampleName - 1", lfq))
  expect_silent(.as_model_rhs("~ group_ + (1 | sampleName)", lfq))
  expect_silent(.as_model_rhs("~ group_ / sampleName + group_:sampleName", lfq))
})
