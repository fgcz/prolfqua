# StrategyLM$fit_features() fits features that share their model frame without rebuilding it, and must give the
# fits, warnings and error messages of lm() per feature.

lm_features <- function() {
  design <- data.frame(
    sample = sprintf("s%02d", 1:12),
    group_ = rep(c("A", "B", "Ctrl"), each = 4),
    batch = rep(c("x", "y"), 6)
  )
  feature <- function(seed, missing = integer(0), weight = NULL) {
    set.seed(seed)
    d <- design
    d$abundance <- stats::rnorm(12, 20) + rep(c(0, 1, -1), each = 4)
    d$abundance[missing] <- NA
    d$nr_children <- if (is.null(weight)) sample(1:5, 12, replace = TRUE) else weight
    tibble::as_tibble(d)
  }
  list(
    feature(1),
    feature(2),
    feature(3, missing = c(2, 7)),
    feature(4, missing = c(2, 7)),
    feature(5, missing = 9:12), # group Ctrl without observations: its level is dropped
    feature(6, missing = 9:12),
    feature(7, missing = 5:12), # one group left: lm() fails
    feature(8, missing = 5:12),
    feature(9, weight = c(0, rep(2, 11))), # a weight of 0
    feature(10, missing = 1),
    within(feature(11), abundance[3] <- Inf) # lm() fails on a non-finite response
  )
}

test_that("fit_features gives the fits, warnings and errors of lm() per feature", {
  data <- lm_features()
  for (weights in list(NULL, "nr_children")) {
    for (rhs in c("~ group_", "~ group_ + batch")) {
      strategy <- strategy_lm(paste("abundance", rhs), weights = weights)
      fits <- strategy$fit_features(data)
      expected <- lapply(data, function(x) .fit_capturing_warnings(strategy$model_fun, x))
      expect_identical(fits, expected)
    }
  }
})

test_that("fit_features calls tick once per feature", {
  data <- lm_features()
  ticks <- 0L
  strategy_lm("abundance ~ group_")$fit_features(data, tick = function() ticks <<- ticks + 1L)
  expect_identical(ticks, length(data))
})

test_that("fit_features of a response expression falls back to one lm() per feature", {
  data <- lm_features()[1:4]
  strategy <- strategy_lm("log2(abundance) ~ group_")
  expect_identical(
    strategy$fit_features(data),
    lapply(data, function(x) .fit_capturing_warnings(strategy$model_fun, x))
  )
})

test_that(".contrast_vcov() is vcov() of lm fits, with aliased coefficients, and of other fits", {
  data <- lm_features()[[3]]
  data$cell <- interaction(data$group_, data$batch)
  aliased <- stats::lm(abundance ~ group_ + batch + cell, data = data)
  expect_true(anyNA(stats::coefficients(aliased)))
  fits <- list(
    stats::lm(abundance ~ group_, data = data),
    stats::lm(abundance ~ group_, data = data, weights = nr_children),
    aliased
  )
  for (fit in fits) {
    expect_identical(.contrast_vcov(fit), stats::vcov(fit))
  }
  imputed <- new_imputed_model(fits[[1]], diag(3), 1, 4, n_observed = 10)
  expect_identical(.contrast_vcov(imputed), diag(3))
})

test_that(".linfct_of_fits() gives each fit the linear functions of its pattern", {
  data <- lm_features()
  fits <- lapply(data[c(1, 2, 5, 10)], function(x) stats::lm(abundance ~ group_, data = x))
  contrasts <- c(BvsA = "group_B - group_A")
  linfct_fun <- function(fit) .linfct_partial_model(fit, contrasts, avg = TRUE)
  res <- .linfct_of_fits(c(fits[1:2], list(NULL), fits[3:4]), linfct_fun)
  expect_null(res[[3]])
  expect_identical(res[-3], lapply(fits, linfct_fun))
})
