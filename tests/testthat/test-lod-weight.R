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

# detection probability forced to `p` for every cell of the "detection" curve
local_detection_probability <- function(p, env = parent.frame()) {
  forced <- R6::R6Class(
    "DetectionForced",
    inherit = DetectionLogistic,
    public = list(
      curve = function(cells, grid, lod) {
        cells <- super$curve(cells, grid, lod)
        cells$p_missing <- p
        .curve_weights(cells)
      }
    )
  )
  local_mocked_bindings(.detection_model = function(lod_weight) forced$new(), .env = env)
}

# P, value, LOD share and weights of every cell (`DetectionModel$cell_weights()`), one row per protein and sample;
# `sd` changes the standard deviation of a typical observation of the proteins it names
lw_cell_weights <- function(lfq, lod_weight, lod, sd = NULL) {
  strategy <- strategy_lm(paste(lfq$response(), "~ group_"), weights = NULL)
  fitted <- suppressMessages(.fit_observed(lfq, strategy, "lm", factors = lfq$relevant_factor_keys()))
  cells <- fitted$cells
  prediction <- c(fitted$observed$predict_cells(), list(sd = fitted$observed$sigma / sqrt(cells$typical_weight())))
  changed <- cells$rowdata$protein_Id %in% names(sd)
  prediction$sd[changed] <- sd[cells$rowdata$protein_Id[changed]]
  weights <- .detection_model(lod_weight)$cell_weights(cells, prediction, .limit_of_detection(lfq, lod))
  samples <- cells$annotation[[cells$sample_name]]
  long <- tibble::tibble(
    protein_Id = rep(cells$rowdata$protein_Id, each = length(samples)),
    sampleName = rep(samples, nrow(cells$y))
  )
  for (column in c("p_missing", "value", "lod_share", "fit_weight", "information", "residual_weight")) {
    long[[column]] <- as.vector(t(weights[[column]]))
  }
  long
}

# P and value of the cells, with the observed response and `n_observed` of the cell's group; `lose` takes the complete
# sim_lfq_data() proteins and returns which cells are lost
lw_detection <- function(lose, lod_weight, lod = 14) {
  sim <- sim_lfq_data(n_proteins = 200, with_missing = FALSE, seed = 1)
  sim$data$abundance[lose(sim$data)] <- NA
  lfq <- LFQData$new(sim$data, sim$config)
  cells <- lfq$data_long() |>
    dplyr::mutate(n_observed = sum(!is.na(.data$abundance)), .by = c("protein_Id", "group_")) |>
    dplyr::mutate(first_sample = .data$sampleName == sim$data$sampleName[1])
  dplyr::inner_join(lw_cell_weights(lfq, lod_weight, lod), cells, by = c("protein_Id", "sampleName"))
}

# P of the cells in groups with observations; cells of the first sample lost at random with `rate_first`, of the
# others with `rate_rest`; `first_sample` flags the first sample's cells
lw_random_loss_p <- function(rate_first, rate_rest, lod_weight) {
  lose <- function(data) {
    first <- data$sampleName == data$sampleName[1]
    withr::with_seed(1, stats::runif(nrow(data)) < ifelse(first, rate_first, rate_rest))
  }
  p <- lw_detection(lose, lod_weight)
  p[p$n_observed > 0, ]
}

test_that("values missing at random get no weight: P counts only the missing rate above the top quarter's", {
  for (mode in c("detection", "detection_p0_sample", "tobit", "posterior")) {
    p <- lw_random_loss_p(0.2, 0.2, mode)
    # the curve alone gives about 0.2 everywhere
    expect_lt(mean(p$p_missing), 0.05, label = mode)
  }
})

test_that("p0 per sample: a sample with more random loss gets no extra weight", {
  for (mode in c("detection_p0_sample", "tobit", "posterior")) {
    p <- lw_random_loss_p(0.4, 0.1, mode)
    # with one p0 for all samples, P in the first sample would be about (0.4 - 0.125) / (1 - 0.125) = 0.31
    expect_lt(mean(p$p_missing[p$first_sample]), 0.15, label = mode)
  }
})

test_that("tobit values stay in the data when the loss does not depend on intensity", {
  p <- lw_random_loss_p(0.2, 0.2, "tobit")
  # the curve is flat, so the threshold lies at the edge of the observed-data values, not far outside them
  expect_true(all(is.finite(p$value)))
  expect_gt(min(p$value), min(p$abundance, na.rm = TRUE) - 1)
  expect_true(all(p$value <= max(p$abundance, na.rm = TRUE)))
})

test_that("tobit values follow each sample's detection threshold, the detection value its group", {
  # every sample loses its values below its 20% quantile, the first sample below its 40% quantile
  lose <- function(data) {
    prob <- ifelse(data$sampleName == data$sampleName[1], 0.4, 0.2)
    threshold <- stats::ave(as.numeric(seq_along(prob)), data$sampleName, FUN = function(i) {
      stats::quantile(data$abundance[i], prob[i][1])
    })
    data$abundance < threshold
  }
  tobit <- suppressWarnings(lw_detection(lose, "tobit", lod = 17))
  missing <- tobit[is.na(tobit$abundance) & tobit$n_observed > 0, ]
  first <- mean(missing$value[missing$first_sample])
  others <- mean(missing$value[!missing$first_sample])
  expect_gt(first, others + 0.5)
  expect_gt(first, 17.5)
  # the detection value is (LOD + N * mean) / (N + 1) of the cell's group, the same in every sample
  detection <- suppressWarnings(lw_detection(lose, "detection", lod = 17))
  groups <- detection |>
    dplyr::mutate(total = sum(.data$abundance, na.rm = TRUE), .by = c("protein_Id", "group_"))
  expect_equal(groups$value, (17 + groups$total) / (groups$n_observed + 1))
  expect_equal(groups$lod_share, 1 / (groups$n_observed + 1))
})

test_that("tobit: a feature without residual variance gets its missing values from the median residual SD", {
  # median polish gives a protein the same value in every sample when its peptides are observed in disjoint samples;
  # its lm then has a residual SD of exactly 0
  sim <- sim_lfq_data(n_proteins = 200, with_missing = FALSE, seed = 1)
  sim$data$abundance[sim$data$abundance < stats::quantile(sim$data$abundance, 0.2)] <- NA
  # above the detection threshold, where a zero SD put the truncated-normal mean at NaN
  constant <- sim$data$protein_Id == sim$data$protein_Id[1]
  sim$data$abundance[constant] <- 30
  sim$data$abundance[constant & !duplicated(sim$data[c("protein_Id", "group_")])] <- NA
  lfq <- LFQData$new(sim$data, sim$config)
  cells <- lw_cell_weights(lfq, "tobit", lod = 14, sd = stats::setNames(0, sim$data$protein_Id[1]))
  expect_true(all(is.finite(cells$value)))
})

test_that("every mode tests a protein without residual variance with the borrowed variance", {
  # median polish gives a protein the same value in every sample whose peptides no other sample shares; the fit to
  # its observed values then has a residual SD of 0. noiseless: A 22, B and Ctrl 20, one value of B missing (kept
  # observed-data fit in the rescue modes, refit in the curve modes); constant: 20 in every sample; sparse: A 22, B 20
  # and two Ctrl 20, the rest missing (1 residual df: rescued, its contrasts from its observed-data fit)
  sim <- sim_lfq_data(n_proteins = 100, with_missing = FALSE, seed = 1)
  ids <- unique(sim$data$protein_Id)
  noiseless <- sim$data$protein_Id == ids[1]
  sim$data$abundance[noiseless] <- ifelse(sim$data$group_[noiseless] == "A", 22, 20)
  sim$data$abundance[which(noiseless & sim$data$group_ == "B")[1]] <- NA
  sim$data$abundance[sim$data$protein_Id == ids[2]] <- 20
  sparse <- which(sim$data$protein_Id == ids[3])
  sim$data$abundance[sparse] <- NA
  keep <- c(sparse[sim$data$group_[sparse] == "A"][1], sparse[sim$data$group_[sparse] == "B"][1])
  sim$data$abundance[keep] <- c(22, 20)
  sim$data$abundance[sparse[sim$data$group_[sparse] == "Ctrl"][1:2]] <- 20
  lfq <- LFQData$new(sim$data, sim$config)
  for (mode in c("rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior")) {
    facade <- lw_fit(lfq, lod_weight = mode)
    res <- facade$get_contrasts()
    rows <- res[res$protein_Id %in% ids[1:3], ]
    expect_true(all(is.finite(rows$p.value)), label = mode)
    # the detection modes enter the missing B value between the LOD and the group mean: the refit of noiseless has a
    # residual variance of its own
    wald <- facade$contrast$get_contrasts(all = TRUE)
    expect_true(all(wald$sigma_borrowed[wald$protein_Id == ids[2]]), label = mode)
    if (mode %in% c("rescue", "rescue_empty")) {
      sparse_rows <- wald[wald$protein_Id == ids[3], ]
      expect_true(all(sparse_rows$sigma_borrowed & sparse_rows$estimate_type == "observed"), label = mode)
    }
    avc <- rows[rows$protein_Id == ids[1] & rows$contrast == "AvC", ]
    expect_lt(avc$p.value, 0.05, label = mode)
  }
})

test_that("the weighted modes do not change when every observation weight is multiplied by a constant", {
  sim <- sim_lfq_data(n_proteins = 100, weight_missing = 0.5, seed = 1)
  sim$data$w <- withr::with_seed(2, sample(1:5, nrow(sim$data), replace = TRUE))
  sim$data$w10 <- 10 * sim$data$w
  lfq <- LFQData$new(sim$data, sim$config)
  columns <- c("protein_Id", "contrast", "estimate", "std.error", "p.value")
  for (mode in c("detection", "tobit", "posterior")) {
    w1 <- lw_fit(lfq, lod_weight = mode, weights = "w")$get_contrasts()
    w10 <- lw_fit(lfq, lod_weight = mode, weights = "w10")$get_contrasts()
    expect_equal(w10[columns], w1[columns], label = mode)
  }
})

test_that("a response with weight 0 or without weight is modelled as missing by every imputing method", {
  sim <- sim_lfq_data(n_proteins = 60, weight_missing = 0.3, seed = 7)
  weight <- sim$config$nr_children
  proteins <- unique(sim$data$protein_Id)
  cells <- function(protein, group) which(sim$data$protein_Id == protein & sim$data$group_ == group)
  # protein 1: no value in B, one weight 0 in A; protein 2: the same with a missing weight; protein 3: only weights
  # of 0 in B, as limpa gives a group without peptides
  data <- sim$data
  data$abundance[data$protein_Id %in% proteins[1:3]] <- 20 + seq_len(sum(data$protein_Id %in% proteins[1:3])) %% 5
  data$abundance[c(cells(proteins[1], "B"), cells(proteins[2], "B"))] <- NA
  unweighted <- c(cells(proteins[1], "A")[1], cells(proteins[2], "A")[1], cells(proteins[3], "B"))
  data[[weight]][unweighted] <- c(0, NA, rep(0, length(unweighted) - 2))
  without <- data
  without$abundance[unweighted] <- NA
  without[[weight]][unweighted] <- 1

  contrasts <- function(data, method) {
    lfq <- LFQData$new(data, sim$config)
    fit <- suppressWarnings(suppressMessages(build_contrast_analysis(lfq, "~ group_", LW_CONTRASTS, method = method)))
    as.data.frame(suppressMessages(fit$get_contrasts()))
  }
  modes <- lapply(names(.DETECTION_MODELS), function(mode) list(name = "lm_impute", lod_weight = mode))
  for (method in c(modes, "limma_impute", "limma_voom_impute")) {
    result <- contrasts(data, method)
    expect_equal(result, contrasts(without, method), info = toString(method))
    affected <- result[result$protein_Id %in% proteins[1:3], ]
    expect_equal(nrow(affected), 6, info = toString(method))
    expect_false(anyNA(affected$p.value), info = toString(method))
  }
})

test_that("responses modelled as missing because of their weight are recorded", {
  sim <- sim_lfq_data(n_proteins = 20, with_missing = FALSE, seed = 7)
  row <- which(sim$data$protein_Id == unique(sim$data$protein_Id)[5])[1]
  sim$data[[sim$config$nr_children]][row] <- 0
  events <- provenance(lw_fit(LFQData$new(sim$data, sim$config)))
  dropped <- events[events$event == "responses dropped" & grepl("^weight 0", events$reason), ]
  expect_equal(unlist(dropped$ids), sim$data$protein_Id[row])
})

test_that("posterior: values lost at random leave the estimates and standard errors of the observed-data lm", {
  # the gaps fall on the first sample of each group, whatever the intensity, and no group is empty
  lfq <- lw_partial_gaps(n_proteins = 200)
  res <- lw_fit(lfq, lod_weight = "posterior")$get_contrasts()
  lm <- suppressMessages(build_contrast_analysis(lfq, "~ group_", LW_CONTRASTS, "lm"))$get_contrasts()
  columns <- c("protein_Id", "contrast", "estimate", "std.error", "df")
  expect_equal(res[columns], lm[columns])
})

test_that("posterior values follow each sample's detection threshold, with information between 0 and 1", {
  # every sample loses its values below its 20% quantile, the first sample below its 40% quantile
  lose <- function(data) {
    prob <- ifelse(data$sampleName == data$sampleName[1], 0.4, 0.2)
    threshold <- stats::ave(as.numeric(seq_along(prob)), data$sampleName, FUN = function(i) {
      stats::quantile(data$abundance[i], prob[i][1])
    })
    data$abundance < threshold
  }
  cells <- suppressWarnings(lw_detection(lose, "posterior"))
  missing <- cells[is.na(cells$abundance) & cells$n_observed > 0, ]
  expect_gt(mean(missing$value[missing$first_sample]), mean(missing$value[!missing$first_sample]) + 0.5)
  expect_true(all(cells$information >= 0 & cells$information <= 1))
  # one observation in the estimate; outside the residual sum of squares unless entered at the LOD (lw_detection: 14)
  expect_true(all(missing$fit_weight == 1))
  expect_true(all(missing$residual_weight[missing$value != 14] == 0))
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
  for (mode in c("detection", "detection_p0_sample", "tobit", "posterior")) {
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

test_that("P = 1 gives group means with every missing value at the detection value", {
  lfq <- protein_lfqdata_fixture(weight_missing = 0.5)
  local_detection_probability(1)
  res <- lw_fit(lfq, lod_weight = "detection", lod = 20, weights = NULL)$get_contrasts()
  # each missing value at (LOD + N * mean) / (N + 1), N the observed values of its group
  group_means <- lfq$data_long() |>
    dplyr::mutate(
      n_observed = sum(!is.na(.data$transformedIntensity)),
      total = sum(.data$transformedIntensity, na.rm = TRUE),
      .by = c("protein_Id", "group_")
    ) |>
    dplyr::mutate(
      value = dplyr::coalesce(.data$transformedIntensity, (20 + .data$total) / (.data$n_observed + 1))
    ) |>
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
  cells <- lfq$data_long() |>
    dplyr::mutate(
      group_mean = mean(.data$transformedIntensity, na.rm = TRUE),
      n_observed = sum(!is.na(.data$transformedIntensity)),
      .by = c("protein_Id", "group_")
    ) |>
    dplyr::select("protein_Id", "sampleName", "group_", "group_mean", "n_observed")
  by_protein <- dplyr::inner_join(
    lw_cell_weights(lfq, "detection", lod = 20),
    cells,
    by = c("protein_Id", "sampleName")
  )
  by_sample <- dplyr::inner_join(lw_cell_weights(lfq, "tobit", lod = 20), cells, by = c("protein_Id", "sampleName"))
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
  expect_match(weighted$reason, "between the LOD and the observed mean of their group", fixed = TRUE)
  res <- fa$get_contrasts()
  expected <- unique(res$protein_Id[res$lod_weight_sum > 0 & res$estimate_type == "observed"])
  expect_setequal(weighted$ids[[1]], expected)
  expect_equal(utils::tail(settings(fa), 1)$args[[1]]$method$lod_weight, "detection")
})

test_that("with intensity-dependent dropout the curve modes bias the group means less than the rescue", {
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
    model <- lw_fit(lfq, lod_weight = mode, weights = NULL, lod = 16)$model
    fitted <- model$model_df$protein_Id[model$model_df$has_model_fit]
    newdata <- tidyr::expand_grid(protein_Id = fitted, group_ = c("A", "B", "Ctrl"))
    means <- dplyr::rename(.model_predict(model, newdata), mean = "prediction")
    estimated <- dplyr::inner_join(partial, means, by = c("protein_Id", "group_")) |>
      dplyr::inner_join(truth, by = c("protein_Id", "group_"))
    mean(estimated$mean - estimated$true)
  }
  rescue <- group_mean_bias("rescue")
  expect_gt(rescue, 0.1)
  # the detection value lies between the LOD and the observed group mean, which the dropout biases up: 0.12 against
  # the rescue's 0.18
  for (mode in c("detection", "detection_p0_sample")) {
    expect_lt(abs(group_mean_bias(mode)), rescue * 0.8, label = mode)
  }
  # tobit does not use the LOD set near the dropped values; it takes the group mean and the residual standard deviation
  # from the observed values, which the dropout biases up and down, so it removes less of the bias (0.18 to 0.14)
  expect_lt(abs(group_mean_bias("tobit")), rescue * 0.8)
  expect_lt(abs(group_mean_bias("posterior")), rescue / 2)
})

test_that("a refit with a coefficient the donors lack borrows sigma, not an incomplete covariance", {
  sim <- sim_lfq_data(n_proteins = 40, weight_missing = 0, seed = 5)
  data <- sim$data
  proteins <- unique(data$protein_Id)
  replicate <- stats::ave(seq_len(nrow(data)), data$protein_Id, data$group_, FUN = seq_along)
  # the donors lack group B; the others have it, with at most one residual degree of freedom
  donor <- data$protein_Id %in% proteins[1:30]
  one_df <- data$protein_Id %in% proteins[36:40] & data$group_ == "Ctrl"
  data$abundance[(donor & data$group_ == "B") | (!donor & replicate > ifelse(one_df, 2, 1))] <- NA
  lfq <- LFQData$new(data, sim$config)
  borrowed_sigma <- lw_fit(lfq, borrow_method = "sigma")$get_contrasts()
  borrowed_vcov <- lw_fit(lfq, borrow_method = "vcov")$get_contrasts()
  own <- borrowed_sigma$protein_Id %in% proteins[31:40]
  expect_equal(borrowed_vcov[own, ], borrowed_sigma[own, ])
})

test_that("the residual standard deviation of a constant response is 0 for the detection models, not rounding noise", {
  lfq <- lw_partial_gaps()
  data <- lfq$data_long()
  constant <- data$protein_Id == unique(data$protein_Id)[1] & !is.na(data$abundance)
  sigma_of <- function(value) {
    data$abundance[constant] <- value
    sd <- NULL
    local_mocked_bindings(.curve_cells = function(grid, prediction, lod) {
      sd <<- prediction$sd
      rlang::abort("stop", class = "seen")
    })
    tryCatch(lw_fit(lfq$with_data(data), lod_weight = "tobit"), seen = identity)
    min(sd, na.rm = TRUE)
  }
  for (value in c(19.1, 20, 21.3, 23.7)) {
    expect_identical(sigma_of(value), 0)
  }
})
