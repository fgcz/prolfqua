# Integration test with both installed packages. Run in fresh processes with
# Rscript --vanilla make/test-normalization.R core-first (or extension-first).
order <- match.arg(commandArgs(TRUE)[1L], c("core-first", "extension-first"))
builtins <- c("robscale", "robscale_lowcv", "vsn", "log2", "none", "center_to_reference", "subtract_offsets")
if (order == "extension-first") {
  library(prolfquanormalization)
  stopifnot(!isNamespaceLoaded("prolfqua"))
}
library(prolfqua)
set.seed(39)
sim <- sim_lfq_data(n_proteins = 100, with_missing = FALSE)
data <- sim$data[sample.int(nrow(sim$data)), ]
data <- data[-1, ]
response <- sim$config$get_response()
data[[response]] <- 2^data[[response]]
data[[response]][1:3] <- c(0, 1, NA)
sim$config$is_response_transformed <- FALSE
raw <- LFQData$new(data, sim$config)
if (order == "core-first") {
  stopifnot(identical(list_normalization_methods(), builtins), !isNamespaceLoaded("prolfquanormalization"))
  testthat::expect_error(transform_lfqdata(raw, "pqn"), class = "prolfqua_error_bad_argument")
  before <- transform_lfqdata(raw)$data_long()
  loadNamespace("prolfquanormalization")
  stopifnot(identical(before, transform_lfqdata(raw)$data_long()))
}
methods <- prolfquanormalization::normalization_methods()
stopifnot(identical(list_normalization_methods(), c(builtins, names(methods))))
original <- raw$data_long()
wide <- raw$data_wide(as.matrix = TRUE)$data
wide[wide == 0] <- NA_real_
logged <- transform_lfqdata(raw, "log2")
for (method in names(methods)) {
  entry <- methods[[method]]
  reference <- if (entry$input_scale == "raw") log2(entry$fun(wide)) else entry$fun(log2(wide))
  result <- transform_lfqdata(raw, method)
  testthat::expect_equal(result$data_wide(as.matrix = TRUE)$data, reference, tolerance = 1e-9)
  stopifnot(identical(result$data_long()[names(original)], original), result$is_transformed())
  step <- tail(settings(result)$args, 1)[[1]]
  stopifnot(step$method == method, step$output_scale == "log2", any(provenance(result)$n == 1))
  if (entry$input_scale == "log2") {
    other <- transform_lfqdata(logged, method)
    testthat::expect_equal(other$data_wide(as.matrix = TRUE)$data, reference, tolerance = 1e-9)
  } else {
    testthat::expect_error(transform_lfqdata(logged, method), "raw intensities")
  }
}
stopifnot(identical(raw$data_long(), original))
cat(order, "passed for", toString(names(methods)), "\n")
