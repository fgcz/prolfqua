test_that("method names reserve the seven built-in options", {
  builtins <- c("robscale", "robscale_lowcv", "vsn", "log2", "none", "center_to_reference", "subtract_offsets")
  expect_identical(head(list_normalization_methods(), length(builtins)), builtins)
  expect_error(transform_lfqdata(NULL, "unknown"), class = "prolfqua_error_bad_argument")
  local_mocked_bindings(
    .additional_normalizations = function() list(robscale = list(fun = identity))
  )
  expect_identical(list_normalization_methods(), builtins)
  expect_null(.normalization_methods()[["robscale"]])
})
