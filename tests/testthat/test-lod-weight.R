# lm_impute: LOD rows weighted by the detection probability P (lod_weight)

LW_CONTRASTS <- c(AvC = "group_A - group_Ctrl", BvC = "group_B - group_Ctrl")

lw_fit <- function(lfq, ...) {
  suppressMessages(build_contrast_analysis(lfq, "~ group_", LW_CONTRASTS, method = list(name = "lm_impute", ...)))
}

# complete protein data with `n_na` values per protein set to NA, at most one per group, so no group is empty
lw_partial_gaps <- function(n_proteins = 20, n_na = 2) {
  sim <- sim_lfq_data(n_proteins = n_proteins, with_missing = FALSE, seed = 7)
  data <- sim$data
  for (protein in unique(data$protein_Id)) {
    rows <- which(data$protein_Id == protein)
    groups <- unique(data$group_[rows])
    for (group in groups[seq_len(min(n_na, length(groups)))]) {
      data$abundance[rows[data$group_[rows] == group][1]] <- NA
    }
  }
  LFQData$new(data, sim$config)
}

# detection probability forced to `p` for every cell
local_detection_probability <- function(p, env = parent.frame()) {
  real <- .detection_probability
  local_mocked_bindings(
    .detection_probability = function(lfqdata, model_df, lod, by_sample) {
      cells <- real(lfqdata, model_df, lod, by_sample)
      cells$p_missing <- p
      cells
    },
    .env = env
  )
}

# P of the cells in groups with observations; complete sim_lfq_data() proteins, cells of the first sample lost at
# random with `rate_first`, of the others with `rate_rest`; `first_sample` flags the first sample's cells
lw_random_loss_p <- function(rate_first, rate_rest, by_sample) {
  sim <- sim_lfq_data(n_proteins = 200, with_missing = FALSE, seed = 1)
  first <- sim$data$sampleName == sim$data$sampleName[1]
  withr::with_seed(1, sim$data$abundance[stats::runif(nrow(sim$data)) < ifelse(first, rate_first, rate_rest)] <- NA)
  lfq <- LFQData$new(sim$data, sim$config)
  model <- .build_model_core(lfq, strategy_lm(paste(lfq$response(), "~ group_")), lfq$feature_id(), "lm")
  cells <- lfq$data_long() |>
    dplyr::mutate(
      n_observed = sum(!is.na(.data$abundance)),
      .by = c("protein_Id", "group_")
    ) |>
    dplyr::mutate(first_sample = .data$sampleName == sim$data$sampleName[1])
  p <- dplyr::inner_join(
    .detection_probability(lfq, model$model_df, lod = 14, by_sample = by_sample),
    cells,
    by = c("protein_Id", "sampleName")
  )
  p[p$n_observed > 0, ]
}

test_that("values missing at random get no weight: P counts only the missing rate above the top quarter's", {
  for (by_sample in c(FALSE, TRUE)) {
    p <- lw_random_loss_p(0.2, 0.2, by_sample)
    # the curve alone gives about 0.2 everywhere
    expect_lt(mean(p$p_missing), 0.05, label = paste("by_sample", by_sample))
  }
})

test_that("detection_sample takes p0 per sample, so a sample with more random loss gets no extra weight", {
  p <- lw_random_loss_p(0.4, 0.1, by_sample = TRUE)
  # with one p0 for all samples, P in the first sample would be about (0.4 - 0.125) / (1 - 0.125) = 0.31
  expect_lt(mean(p$p_missing[p$first_sample]), 0.15)
})

test_that("rescue is the default and its LOD weight sum counts the LOD rows of rescued proteins", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  default <- lw_fit(lfq)$get_contrasts()
  rescue <- lw_fit(lfq, lod_weight = "rescue")$get_contrasts()
  expect_equal(rescue, default)
  observed <- rescue$estimate_type == "observed"
  expect_true(all(rescue$lod_weight_sum[observed] == 0))
  expect_true(all(rescue$lod_weight_sum[!observed] >= 1))
  expect_true(all(rescue$lod_weight_sum == round(rescue$lod_weight_sum)))
})

test_that("on complete data every lod_weight mode gives the lm results", {
  lfq <- protein_lfqdata_fixture(with_missing = FALSE)
  columns <- c("protein_Id", "contrast", "estimate", "std.error", "df", "p.value", "FDR")
  lm <- suppressMessages(build_contrast_analysis(lfq, "~ group_", LW_CONTRASTS, "lm"))$get_contrasts()
  for (mode in c("detection", "detection_sample")) {
    res <- lw_fit(lfq, lod_weight = mode)$get_contrasts()
    expect_equal(res[columns], lm[columns], label = mode)
    expect_true(all(res$lod_weight_sum == 0))
  }
})

test_that("P = 0 gives the estimates and standard errors of the observed-data lm", {
  lfq <- lw_partial_gaps()
  local_detection_probability(0)
  res <- lw_fit(lfq, lod_weight = "detection")$get_contrasts()
  lm <- suppressMessages(build_contrast_analysis(lfq, "~ group_", LW_CONTRASTS, "lm"))$get_contrasts()
  columns <- c("protein_Id", "contrast", "estimate", "std.error", "df")
  expect_equal(res[columns], lm[columns])
  expect_true(all(res$estimate_type == "observed"))
  expect_true(all(res$lod_weight_sum == 0))
})

test_that("P = 1 gives group means with every missing value at the LOD", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  local_detection_probability(1)
  res <- lw_fit(lfq, lod_weight = "detection", lod = 20, weights = NULL)$get_contrasts()
  group_means <- lfq$data_long() |>
    dplyr::mutate(value = dplyr::coalesce(.data$transformedIntensity, 20)) |>
    dplyr::summarise(mean = mean(.data$value), .by = c("protein_Id", "group_")) |>
    tidyr::pivot_wider(names_from = "group_", values_from = "mean")
  expected <- dplyr::bind_rows(
    tibble::tibble(protein_Id = group_means$protein_Id, contrast = "AvC", expected = group_means$A - group_means$Ctrl),
    tibble::tibble(protein_Id = group_means$protein_Id, contrast = "BvC", expected = group_means$B - group_means$Ctrl)
  )
  compared <- dplyr::inner_join(res, expected, by = c("protein_Id", "contrast"))
  expect_equal(nrow(compared), nrow(expected))
  expect_equal(compared$estimate, compared$expected)
  n_missing <- lfq$data_long() |>
    dplyr::summarise(n_missing = sum(is.na(.data$transformedIntensity)), .by = "protein_Id")
  compared <- dplyr::inner_join(compared, n_missing, by = "protein_Id")
  expect_equal(compared$lod_weight_sum, compared$n_missing)
})

test_that("refitted proteins keep the residual degrees of freedom of their observed values", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  fa <- lw_fit(lfq, lod_weight = "detection")
  model_df <- dplyr::ungroup(fa$model$model_df)
  refit <- model_df$lod_weight_sum > 0
  expect_true(any(refit))
  n_observed <- lfq$data_long() |>
    dplyr::summarise(n_observed = sum(!is.na(.data$transformedIntensity)), .by = "protein_Id")
  n_observed <- n_observed$n_observed[match(model_df$protein_Id[refit], n_observed$protein_Id)]
  expect_equal(model_df$df.residual[refit], pmax(n_observed - 3, 1))
  expect_true(any(n_observed - 3 < 2))
  expect_true(any(n_observed - 3 >= 2))
})

test_that("the detection curve reads P per cell from the observed-data fit, with P = 1 for empty groups", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  model <- .build_model_core(lfq, strategy_lm(paste(lfq$response(), "~ group_")), lfq$feature_id(), "lm")
  cells <- lfq$data_long() |>
    dplyr::mutate(
      group_mean = mean(.data$transformedIntensity, na.rm = TRUE),
      n_observed = sum(!is.na(.data$transformedIntensity)),
      .by = c("protein_Id", "group_")
    ) |>
    dplyr::select("protein_Id", "sampleName", "group_", "group_mean", "n_observed")
  by_protein <- dplyr::inner_join(
    .detection_probability(lfq, model$model_df, lod = 20, by_sample = FALSE),
    cells,
    by = c("protein_Id", "sampleName")
  )
  by_sample <- dplyr::inner_join(
    .detection_probability(lfq, model$model_df, lod = 20, by_sample = TRUE),
    cells,
    by = c("protein_Id", "sampleName")
  )
  empty <- by_protein$n_observed == 0
  expect_true(any(empty))
  expect_true(all(by_protein$p_missing[empty] == 1))
  expect_true(all(by_sample$p_missing[by_sample$n_observed == 0] == 1))
  seen <- by_protein[!empty, ]
  # cells at high intensity go missing no more often than the top quarter, so their P drops to 0
  expect_true(all(seen$p_missing >= 0 & seen$p_missing < 1))
  expect_true(any(seen$p_missing == 0))
  expect_true(any(seen$p_missing > 0))
  # one P per group without the sample term, the groups of a protein differ, low groups go missing more often
  spread <- function(p, by) max(tapply(p$p_missing, by, function(x) diff(range(x))))
  expect_equal(spread(seen, paste(seen$protein_Id, seen$group_)), 0)
  expect_gt(spread(seen, seen$protein_Id), 0)
  expect_lt(stats::cor(seen$group_mean, seen$p_missing), 0)
  # the sample term lets P differ between the samples of a group
  seen_by_sample <- by_sample[by_sample$n_observed > 0, ]
  expect_gt(spread(seen_by_sample, paste(seen_by_sample$protein_Id, seen_by_sample$group_)), 0)
})

test_that("the detection modes record the proteins that received LOD rows", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  fa <- lw_fit(lfq, lod_weight = "detection")
  events <- provenance(fa)
  weighted <- events[grepl("weighted by their detection probability", events$reason), ]
  expect_equal(weighted$event, "features imputed")
  res <- fa$get_contrasts()
  expected <- unique(res$protein_Id[res$lod_weight_sum > 0 & res$estimate_type == "observed"])
  expect_setequal(weighted$ids[[1]], expected)
  expect_equal(utils::tail(settings(fa), 1)$args[[1]]$method$lod_weight, "detection")
})

test_that("with intensity-dependent dropout the detection modes bias the group means less than the rescue", {
  full <- sim_lfq_data(n_proteins = 200, with_missing = FALSE, seed = 1)
  truth <- dplyr::summarise(full$data, true = mean(.data$abundance), .by = c("protein_Id", "group_"))
  sim <- sim_lfq_data(n_proteins = 200, weight_missing = 0.5, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  partial <- lfq$data_long() |>
    dplyr::summarise(n_na = sum(is.na(.data$abundance)), n = dplyr::n(), .by = c("protein_Id", "group_")) |>
    dplyr::filter(.data$n_na > 0, .data$n_na < .data$n)
  # The LOD is fixed, so the test checks the weighting, not the LOD estimator. The values sim_lfq_data() drops have a
  # mean of 17.2, near the observed 10% quantile; the default LOD (about 14.2, at the bottom of the observed values,
  # where real data loses them) lies 3 below them, and the detection modes would pull these group means down by 0.35.
  group_mean_bias <- function(mode) {
    model_df <- dplyr::ungroup(lw_fit(lfq, lod_weight = mode, weights = NULL, lod = 16)$model$model_df)
    model_df <- model_df[model_df$has_model_fit, ]
    newdata <- data.frame(group_ = c("A", "B", "Ctrl"))
    means <- dplyr::bind_rows(lapply(seq_len(nrow(model_df)), function(i) {
      tibble::tibble(
        protein_Id = model_df$protein_Id[i],
        group_ = newdata$group_,
        mean = unname(stats::predict(model_df$linear_model[[i]], newdata = newdata))
      )
    }))
    estimated <- dplyr::inner_join(partial, means, by = c("protein_Id", "group_")) |>
      dplyr::inner_join(truth, by = c("protein_Id", "group_"))
    mean(estimated$mean - estimated$true)
  }
  rescue <- group_mean_bias("rescue")
  expect_gt(rescue, 0.1)
  expect_lt(abs(group_mean_bias("detection")), rescue / 2)
  expect_lt(abs(group_mean_bias("detection_sample")), rescue / 2)
})
