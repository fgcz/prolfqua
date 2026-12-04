# Extracted from test-tidyMS_aggregation.R:214

# prequel ----------------------------------------------------------------------
.nr_child_fixture <- function() {
  dd <- prolfqua::sim_lfq_data(level = "peptide")
  prolfqua::LFQData$new(dd$data, dd$config)
}

# test -------------------------------------------------------------------------
withr::local_seed(5)
grid <- expand.grid(feature = paste0("p", 1:4), samples = c("a", "b", "c"), stringsAsFactors = FALSE)
grid$response <- 10 + match(grid$samples, c("a", "b", "c")) + rnorm(nrow(grid), sd = 0.3)
grid <- grid[-2, ]
estimated <- prolfqua:::.linear_model_estimate(grid, "response", "feature", "samples", strategy = "lm")
expect_identical(colnames(estimated), c("samples", "mean.response", "lm", "weights"))
fit <- stats::lm(response ~ -1 + samples + feature, data = grid, contrasts = list(feature = "contr.sum"))
expect_equal(estimated$lm, unname(coef(fit)[paste0("samples", estimated$samples)]))
mean_sq <- tapply(residuals(fit)^2, grid$samples, mean)
expect_equal(estimated$weights, unname(1 / mean_sq[estimated$samples]))
