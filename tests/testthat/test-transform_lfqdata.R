transform_sim <- function() {
  sim <- as_untransformed(sim_lfq_data(n_proteins = 20, with_missing = FALSE))
  LFQData$new(sim$data, sim$config)
}

test_that("transform_lfqdata() log2-transforms for log2 and none, and robust-scales for robscale", {
  lfq <- transform_sim()
  logged <- LFQDataTransformer$new(lfq)$log2()$lfq
  expect_equal(transform_lfqdata(lfq, "log2")$data_long(), logged$data_long())
  expect_equal(transform_lfqdata(lfq, "none")$data_long(), logged$data_long())
  expect_true(transform_lfqdata(lfq, "log2")$is_transformed())
  expect_false(lfq$is_transformed())

  scaled <- LFQDataTransformer$new(lfq)$log2()$robscale()$lfq
  expect_equal(transform_lfqdata(lfq)$data_long(), scaled$data_long())
})

test_that("transform_lfqdata() robscale with a reference takes the scales from the reference", {
  lfq <- transform_sim()
  reference <- lfq$get_subset(head(lfq$hierarchy(), 5))
  expected <- LFQDataTransformer$new(lfq)$log2()$robscale_subset(
    LFQDataTransformer$new(reference)$log2()$lfq,
    colname = "transformedIntensity"
  )$lfq
  expect_equal(transform_lfqdata(lfq, "robscale", reference = reference)$data_long(), expected$data_long())
})

test_that("transform_lfqdata() centres to a reference and subtracts offsets, after log2 when needed", {
  lfq <- transform_sim()
  reference <- lfq$get_subset(head(lfq$hierarchy(), 5))
  logged <- transform_lfqdata(lfq, "log2")
  centred <- transform_lfqdata(lfq, "center_to_reference", reference = reference)
  expected <- LFQDataTransformer$new(logged)$center_to_reference(transform_lfqdata(reference, "log2"))$lfq
  expect_equal(centred$data_long(), expected$data_long())
  # already transformed data are centred as they are
  expect_no_warning(
    again <- transform_lfqdata(
      logged,
      "center_to_reference",
      reference = logged$get_subset(head(logged$hierarchy(), 5))
    )
  )
  expect_equal(again$data_long(), expected$data_long())

  samples <- unique(logged$data_long()[[logged$sample_name()]])
  offsets <- stats::setNames(seq_along(samples) / 10, samples)
  shifted <- transform_lfqdata(lfq, "subtract_offsets", offsets = offsets)
  data <- shifted$data_long()
  before <- logged$data_long()
  expect_equal(
    data[[shifted$response()]],
    before[[logged$response()]] - unname(offsets[as.character(before[[logged$sample_name()]])])
  )
})

test_that("transform_lfqdata() asks for reference and offsets exactly where a method uses them", {
  lfq <- transform_sim()
  reference <- lfq$get_subset(head(lfq$hierarchy(), 5))
  expect_error(transform_lfqdata(lfq, "center_to_reference"), class = "prolfqua_error_bad_argument")
  expect_error(transform_lfqdata(lfq, "subtract_offsets"), class = "prolfqua_error_bad_argument")
  expect_error(transform_lfqdata(lfq, "log2", reference = reference), class = "prolfqua_error_bad_argument")
  expect_error(transform_lfqdata(lfq, "vsn", offsets = c(a = 1)), class = "prolfqua_error_bad_argument")
  expect_error(transform_lfqdata(lfq, "quantile"), class = "prolfqua_error_bad_argument")
})

test_that("transform_lfqdata() vsn normalizes the matrix and falls back to log2 for one sample", {
  skip_if_not_installed("vsn")
  sim <- as_untransformed(sim_lfq_data(n_proteins = 100, with_missing = FALSE))
  lfq <- LFQData$new(sim$data, sim$config)
  res <- suppressMessages(transform_lfqdata(lfq, "vsn"))
  expect_true(res$is_transformed())
  expect_false(identical(
    res$data_long()[[res$response()]],
    transform_lfqdata(lfq, "log2")$data_long()[["log2_abundance"]]
  ))
  one <- lfq$get_subset(lfq$hierarchy())
  one <- one$with_data(one$data_long()[one$data_long()$sampleName == one$data_long()$sampleName[1], ])
  expect_warning(single <- transform_lfqdata(one, "vsn"), "vsn requires at least 2 samples")
  expect_equal(single$data_long(), transform_lfqdata(one, "log2")$data_long())
})

test_that("center_to_reference stops on samples without a finite reference value", {
  lfq <- transform_lfqdata(transform_sim(), "log2")
  ref_ids <- head(lfq$hierarchy(), 2)
  reference <- lfq$get_subset(ref_ids)
  data <- reference$data_long()
  first <- data[[lfq$sample_name()]][1]
  data[[lfq$response()]][data[[lfq$sample_name()]] == first] <- NA
  reference <- reference$with_data(data)
  expect_error(
    transform_lfqdata(lfq, "center_to_reference", reference = reference),
    paste0("No finite reference intensity for samples: ", first),
    class = "prolfqua_error"
  )
})

test_that("transform_response() applies the named function to every response value", {
  lfq <- transform_sim()
  values <- lfq$data_long()[[lfq$response()]]
  functions <- list(log2 = log2, log = log, exp = exp, exp2 = function(x) 2^x, sqrt = sqrt, asinh = asinh)
  for (fun in names(functions)) {
    transformed <- transform_response(lfq, fun)
    expect_identical(transformed$response(), paste0(fun, "_abundance"))
    expect_identical(transformed$data_long()[[transformed$response()]], functions[[fun]](values), label = fun)
  }
  logged <- transform_response(lfq, "log")
  expect_equal(logged$data_long()[[logged$response()]], log(lfq$data_long()[[lfq$response()]]))
  expect_true(logged$is_transformed())
  expect_identical(logged$response(), "log_abundance")
  back <- transform_response(logged, "exp", transformed = FALSE)
  expect_false(back$is_transformed())
  expect_equal(back$data_long()[[back$response()]], lfq$data_long()[[lfq$response()]])
  back <- transform_response(transform_response(lfq, "log2"), "exp2", transformed = FALSE)
  expect_equal(back$data_long()[[back$response()]], lfq$data_long()[[lfq$response()]])
})

test_that("transform_response() takes the name of a function, not a function", {
  lfq <- transform_sim()
  expect_error(transform_response(lfq, log), "one character string", class = "prolfqua_error_bad_argument")
  expect_error(transform_response(lfq, "log10"), "\"asinh\"", class = "prolfqua_error_bad_argument")
})

test_that("transform_response() reads a zero as not detected in the log transforms", {
  lfq <- transform_sim()
  data <- lfq$data_long()
  data[[lfq$response()]][1] <- 0
  lfq <- lfq$with_data(data)
  first <- function(fun) {
    transformed <- transform_response(lfq, fun)
    transformed$data_long()[[transformed$response()]][1]
  }
  expect_true(is.na(first("log")))
  expect_true(is.na(first("log2")))
  expect_identical(first("sqrt"), 0)
})
