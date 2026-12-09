# Effect of centring on contrasts (srr RE2.3).

centring_fixture <- function() {
  sim <- sim_lfq_data(n_proteins = 10, with_missing = FALSE, seed = 42)
  suppressMessages(LFQData$new(sim$data, sim$config))
}

contrast_table <- function(lfq) {
  fit <- build_contrast_analysis(lfq, "~ group_", c(AvsC = "group_A - group_Ctrl", BvsC = "group_B - group_Ctrl"), "lm")
  dplyr::arrange(fit$get_contrasts(), .data$protein_Id, .data$contrast)
}

test_that("preserve_mean changes the average abundance, not the contrasts", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- centring_fixture()
  kept <- contrast_table(LFQDataTransformer$new(lfq)$robscale(preserve_mean = TRUE)$lfq)
  zero <- contrast_table(LFQDataTransformer$new(lfq)$robscale(preserve_mean = FALSE)$lfq)
  for (column in c("estimate", "std.error", "statistic", "p.value")) {
    expect_equal(kept[[column]], zero[[column]], tolerance = 1e-10, label = column)
  }
  expect_gt(min(abs(kept$avg_abundance - zero$avg_abundance)), 1)
})

test_that("a shift common to all samples leaves contrasts unchanged; a per-group shift moves them by its difference", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- centring_fixture()
  base <- contrast_table(lfq)
  samples <- lfq$factors()
  common <- stats::setNames(rep(3, nrow(samples)), samples$sampleName)
  shifted <- contrast_table(LFQDataTransformer$new(lfq)$subtract_sample_offsets(common)$lfq)
  expect_equal(shifted$estimate, base$estimate, tolerance = 1e-10)
  expect_equal(shifted$p.value, base$p.value, tolerance = 1e-10)
  expect_equal(shifted$avg_abundance, base$avg_abundance - 3, tolerance = 1e-10)
  by_group <- stats::setNames(ifelse(samples$group_ == "A", 0.5, 0), samples$sampleName)
  moved <- contrast_table(LFQDataTransformer$new(lfq)$subtract_sample_offsets(by_group)$lfq)
  is_avsc <- moved$contrast == "AvsC"
  expect_equal(moved$estimate[is_avsc], base$estimate[is_avsc] - 0.5, tolerance = 1e-10)
  expect_equal(moved$estimate[!is_avsc], base$estimate[!is_avsc], tolerance = 1e-10)
})

# robscale_lowcv ----

# null proteins; group A loaded 0.5 lower, values below 18 not detected, so A detects fewer low-intensity proteins
detection_bias_fixture <- function() {
  sim <- sim_lfq_data(n_proteins = 400, with_missing = FALSE, seed = 42)
  data <- sim$data
  withr::with_seed(1, {
    protein_mean <- stats::setNames(stats::rnorm(400, 20, 2), unique(data$protein_Id))
    data$abundance <- unname(protein_mean[data$protein_Id]) + stats::rnorm(nrow(data), sd = 0.2)
  })
  data$abundance <- data$abundance - ifelse(data$group_ == "A", 0.5, 0)
  data$abundance[data$abundance < 18] <- NA
  suppressMessages(LFQData$new(data, sim$config))
}

# median A - Ctrl difference of the proteins observed in every sample of both groups
group_offset <- function(lfq) {
  means <- lfq$data_long() |>
    dplyr::filter(.data$group_ %in% c("A", "Ctrl")) |>
    dplyr::summarise(m = mean(.data[[lfq$response()]]), .by = c("protein_Id", "group_")) |>
    tidyr::pivot_wider(names_from = "group_", values_from = "m")
  stats::median(means$A - means$Ctrl, na.rm = TRUE)
}

test_that("robscale_lowcv removes most of the offset of a group that detects fewer features", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- detection_bias_fixture()
  all_observed <- group_offset(transform_lfqdata(lfq, "robscale"))
  expect_lt(all_observed, -0.1)
  expect_lt(abs(group_offset(transform_lfqdata(lfq, "robscale_lowcv"))), abs(all_observed) / 2)
})

test_that("robscale_lowcv removes per-sample shifts and keeps the overall level", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- detection_bias_fixture()
  samples <- lfq$factors()$sampleName
  shift <- stats::setNames(seq(0, 2, length.out = length(samples)), samples)
  shifted <- LFQDataTransformer$new(lfq)$subtract_sample_offsets(-shift)$lfq
  base <- LFQDataTransformer$new(lfq)$robscale_lowcv()$lfq
  moved <- LFQDataTransformer$new(shifted)$robscale_lowcv()$lfq
  expect_identical(.lowcv_features(shifted, 0.5), .lowcv_features(lfq, 0.5))
  difference <- moved$data_long()[[moved$response()]] - base$data_long()[[base$response()]]
  expect_equal(difference[!is.na(difference)], rep(mean(shift), sum(!is.na(difference))), tolerance = 1e-10)
})

test_that("low-CV features are the requested share of the features observed in every sample", {
  lfq <- detection_bias_fixture()
  data <- lfq$data_long()
  observed <- tapply(!is.na(data[[lfq$response()]]), data$protein_Id, sum)
  complete <- names(observed)[observed == dplyr::n_distinct(data$sampleName)]
  expect_lt(length(complete), length(observed))
  lowcv <- .lowcv_features(lfq, 0.25)
  expect_identical(lowcv$n_candidates, length(complete))
  expect_equal(nrow(lowcv$features), round(0.25 * length(complete)))
  expect_true(all(lowcv$features$protein_Id %in% complete))
  expect_equal(nrow(.lowcv_features(lfq, 1)$features), length(complete))
})

test_that("features that differ between groups are not low-CV features", {
  lfq <- detection_bias_fixture()
  data <- lfq$data_long()
  proteins <- unique(data$protein_Id)
  differential <- proteins[seq(1, length(proteins), by = 3)]
  in_b <- data$protein_Id %in% differential & data$group_ == "B"
  data[[lfq$response()]][in_b] <- data[[lfq$response()]][in_b] + 3
  lowcv <- .lowcv_features(lfq$with_data(data), 0.5)
  expect_false(any(lowcv$features$protein_Id %in% differential))
})

test_that("transform_lfqdata(method = \"robscale_lowcv\") is the transformer's robscale_lowcv()", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- detection_bias_fixture()
  normalized <- transform_lfqdata(lfq, "robscale_lowcv")
  expect_identical(normalized$response(), "transformedIntensity")
  direct <- LFQDataTransformer$new(lfq)$robscale_lowcv(fraction = 0.5)$lfq
  expect_equal(normalized$data_long()$transformedIntensity, direct$data_long()$transformedIntensity)
  reference <- dplyr::semi_join(normalized$data_long(), .lowcv_features(lfq, 0.5)$features, by = "protein_Id")
  medians <- as.vector(tapply(reference$transformedIntensity, reference$sampleName, stats::median))
  expect_equal(medians, rep(mean(medians), length(medians)), tolerance = 1e-10)
})

test_that("robscale_lowcv rejects untransformed data, a bad fraction and data without complete features", {
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- detection_bias_fixture()
  raw <- transform_response(lfq, function(x) 2^x, transformed = FALSE)
  expect_error(.lowcv_features(raw, 0.5), "log-transformed", class = "prolfqua_error_bad_argument")
  expect_error(.lowcv_features(lfq, 0), class = "prolfqua_error_bad_argument")
  expect_error(.lowcv_features(lfq, 1.5), class = "prolfqua_error_bad_argument")
  data <- lfq$data_long()
  samples <- unique(data$sampleName)
  missing_sample <- samples[match(data$protein_Id, unique(data$protein_Id)) %% length(samples) + 1]
  data[[lfq$response()]][data$sampleName == missing_sample] <- NA
  expect_error(
    .lowcv_features(lfq$with_data(data), 0.5),
    "observed in every sample",
    class = "prolfqua_error_bad_argument"
  )
})
