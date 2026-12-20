# one group of `size` samples per protein, the given values observed and the rest missing
groups <- function(..., size = 3) {
  values <- list(...)
  dplyr::bind_rows(lapply(seq_along(values), function(i) {
    tibble::tibble(protein = paste0("p", i), group = "A", y = c(values[[i]], rep(NA, size - length(values[[i]]))))
  }))
}

lod <- function(data, min_values = 3) {
  .lod_estimate(data, c("protein", "group"), "y", prob = 0.5, min_values = min_values)$lod
}

tier <- function(data, min_values = 3) {
  .lod_estimate(data, c("protein", "group"), "y", prob = 0.5, min_values = min_values)$tier
}

test_that("with enough values in groups seen once, only these give the LOD", {
  expect_equal(lod(groups(10, 12, 14, c(1, 2), size = 4)), 12)
  expect_equal(tier(groups(10, 12, 14, c(1, 2), size = 4)), "at_most_half")
})

test_that("groups seen twice enter as a whole while at most half observed, and give the `prob` quantile", {
  # seen once: 10, 12; seen twice of 4: 5, 7; seen three times of 4 (1, 2, 3) is more than half observed
  expect_equal(lod(groups(10, 12, c(5, 7), c(1, 2, 3), size = 4)), 8.5)
})

test_that("if the groups at most half observed hold too few values, the partly observed groups give the 5% quantile", {
  # seen once of 3: 10; seen twice of 3: 4, 6; the complete group (1, 2, 3) never enters
  expect_equal(lod(groups(10, c(4, 6), c(1, 2, 3))), unname(stats::quantile(c(10, 4, 6), 0.05)))
  expect_equal(tier(groups(10, c(4, 6), c(1, 2, 3))), "partly")
})

test_that("if the partly observed groups hold too few values, the LOD is the 1% quantile of all observed values", {
  expect_equal(
    lod(groups(10, c(1, 2, 3), c(4, 5, 6))),
    unname(stats::quantile(c(10, 1, 2, 3, 4, 5, 6), 0.01))
  )
  expect_equal(tier(groups(10, c(1, 2, 3), c(4, 5, 6))), "all")
})

test_that("groups of one sample count as seen once", {
  expect_equal(lod(groups(10, 12, 14, size = 1)), 12)
})

test_that("the groups of one protein are counted apart", {
  data <- tibble::tibble(protein = "p1", group = rep(c("A", "B"), each = 3), y = c(10, NA, NA, 1, 2, NA))
  expect_equal(lod(data, min_values = 1), 10)
})

test_that("data without any observation has no LOD", {
  expect_true(is.na(lod(groups(numeric(0)))))
  expect_true(is.na(tier(groups(numeric(0)))))
})

test_that("MissingHelpers groups by protein and factor levels, with the 10% quantile and 100 values", {
  sim <- sim_lfq_data(n_proteins = 100, weight_missing = 1, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  expected <- .lod_estimate(lfq$data_long(), c("protein_Id", "group_"), "abundance", prob = 0.1, min_values = 100)
  expect_equal(MissingHelpers$new(lfq)$get_lod(), expected$lod)
  expect_equal(.limit_of_detection(lfq)$lod, expected$lod)
  expect_equal(.limit_of_detection(lfq)$tau, expected$tau)
})

test_that("the LOD of an LFQData is one finite number or estimated", {
  sim <- sim_lfq_data(n_proteins = 20, weight_missing = 1, seed = 1)
  lfq <- LFQData$new(sim$data, sim$config)
  expect_equal(.limit_of_detection(lfq, lod = 15)$lod, 15)
  expect_error(.limit_of_detection(lfq, lod = c(1, 2)), class = "prolfqua_error_bad_argument")
  expect_error(.limit_of_detection(lfq, lod = Inf), class = "prolfqua_error_bad_argument")
})

test_that("the LOD rows of a feature are unknown by the geometric mean of tau and the feature's sd", {
  expect_equal(LimitOfDetection$new(lod = 10, tau = 4, tier = "all")$feature_tau(c(1, 4)), c(2, 4))
})

spread <- function(data, at, min_values = 3) {
  .lod_estimate(data, c("protein", "group"), "y", lod = at, min_values = min_values)$tau
}

test_that("tau is the root mean squared distance from the LOD of the values the LOD comes from, in every tier", {
  # groups seen once: 10, 12, 14
  expect_equal(spread(groups(10, 12, 14, c(1, 2), size = 4), at = 12), sqrt(8 / 3))
  # partly observed groups: 10, 4, 6
  expect_equal(spread(groups(10, c(4, 6), c(1, 2, 3)), at = 5), 3)
  # all observed values
  values <- c(10, 1, 2, 3, 4, 5, 6)
  expect_equal(spread(groups(10, c(1, 2, 3), c(4, 5, 6)), at = 2), sqrt(mean((values - 2)^2)))
})

test_that("tau of a given LOD is measured from that LOD", {
  data <- groups(10, 12, 14, c(1, 2), size = 4)
  expect_equal(spread(data, at = 8), sqrt(mean((c(10, 12, 14) - 8)^2)))
})
