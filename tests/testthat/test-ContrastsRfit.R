## Tests for the Rfit rank-based regression backend
## (StrategyRfit, S3 glue, ContrastsRfitFacade, build_contrast_analysis dispatch)

RFIT_CONTRASTS <- c("A_vs_Ctrl" = "group_A - group_Ctrl", "B_vs_Ctrl" = "group_B - group_Ctrl")
RFIT_MODELSTR <- "~ group_"


test_that("strategy_rfit constructs a StrategyRfit", {
  skip_if_not_installed("Rfit")
  strat <- strategy_rfit("Intensity ~ group_")
  expect_true(inherits(strat, "StrategyRfit"))
  expect_equal(strat$formula, stats::as.formula("Intensity ~ group_"))
})


test_that("rfit S3 glue: vcov is named, df.residual and sigma resolve", {
  skip_if_not_installed("Rfit")
  withr::local_seed(1)
  d <- data.frame(
    y = rnorm(24),
    Treatment = factor(rep(c("A", "B"), each = 12)),
    Background = factor(rep(c("X", "Z"), times = 12))
  )
  fo <- y ~ Treatment * Background
  strat <- strategy_rfit("y ~ Treatment * Background")
  fit <- strat$model_fun(d)

  expect_true(inherits(fit, "rfit_prolfqua"))
  v <- stats::vcov(fit)
  expect_equal(rownames(v), names(stats::coef(fit)))
  expect_equal(colnames(v), names(stats::coef(fit)))
  expect_equal(stats::df.residual(fit), nrow(d) - length(stats::coef(fit)))
  expect_equal(stats::sigma(fit), fit$tauhat)
})


test_that("linfct_from_model on an rfit fit matches the lm scaffold", {
  skip_if_not_installed("Rfit")
  withr::local_seed(2)
  d <- data.frame(
    y = rnorm(24),
    Treatment = factor(rep(c("A", "B"), each = 12)),
    Background = factor(rep(c("X", "Z"), times = 12))
  )
  fo <- y ~ Treatment * Background
  fit <- strategy_rfit("y ~ Treatment * Background")$model_fun(d)
  m <- lm(fo, data = d)

  lf_rfit <- .linfct_from_model(fit, as_list = FALSE)
  lf_lm <- .linfct_from_model(m, as_list = FALSE)
  expect_equal(lf_rfit, lf_lm)
})


test_that("ContrastsRfitFacade initialises and returns the standard schema", {
  skip_if_not_installed("Rfit")
  lfqdata <- protein_lfqdata_fixture()
  fa <- ContrastsRfitFacade$new(lfqdata, RFIT_MODELSTR, RFIT_CONTRASTS)

  expect_true(inherits(fa, "ContrastsRfitFacade"))
  expect_r6_class(fa$model, "Model")
  expect_r6_class(fa$model$model_strategy, "StrategyRfit")
  expect_r6_class(fa$contrast, "ContrastsModerated")

  res <- fa$get_contrasts()
  expect_true(is.data.frame(res))
  # complete fixture: one row per protein and contrast
  n_proteins <- dplyr::n_distinct(lfqdata$data_long()$protein_Id)
  expect_equal(nrow(res), n_proteins * length(RFIT_CONTRASTS))
  for (col in c("model_name", "estimate_type", "contrast", "estimate", "FDR", "p.value", "statistic", "std.error")) {
    expect_true(col %in% colnames(res), info = paste("missing column:", col))
  }
  expect_false("facade" %in% colnames(res))
  expect_true(!any(is.na(res$estimate)))
  expect_true(!any(is.na(res$statistic)))
  expect_true(all(res$model_name == "rfit"))

  expect_true(is.data.frame(fa$get_missing()))
  expect_equal(nrow(fa$to_wide()), n_proteins)
  expect_r6_class(fa$get_plotter(), "ContrastsPlotter")
})


test_that("rfit fold-changes agree in sign and correlate with lm", {
  skip_if_not_installed("Rfit")
  lfqdata <- protein_lfqdata_fixture()
  res_rfit <- ContrastsRfitFacade$new(lfqdata, RFIT_MODELSTR, RFIT_CONTRASTS)$get_contrasts()
  res_lm <- ContrastsLMFacade$new(lfqdata, RFIT_MODELSTR, RFIT_CONTRASTS)$get_contrasts()

  mrg <- merge(
    res_rfit[, c("protein_Id", "contrast", "estimate")],
    res_lm[, c("protein_Id", "contrast", "estimate")],
    by = c("protein_Id", "contrast"),
    suffixes = c(".rfit", ".lm")
  )
  # both backends estimate every protein and contrast of the complete fixture
  expect_equal(nrow(mrg), dplyr::n_distinct(lfqdata$data_long()$protein_Id) * length(RFIT_CONTRASTS))
  expect_gt(mean(sign(mrg$estimate.rfit) == sign(mrg$estimate.lm)), 0.9)
  expect_gt(cor(mrg$estimate.rfit, mrg$estimate.lm), 0.9)
})


test_that("build_contrast_analysis dispatches method = 'rfit'", {
  skip_if_not_installed("Rfit")
  lfqdata <- protein_lfqdata_fixture()
  fa <- prolfqua::build_contrast_analysis(lfqdata, RFIT_MODELSTR, RFIT_CONTRASTS, method = "rfit")
  expect_true(inherits(fa, "ContrastsRfitFacade"))
  expect_true(all(fa$get_contrasts()$model_name == "rfit"))
})


test_that("rfit facade is registered as needs = 'same'", {
  entry <- prolfqua::lookup_facade("rfit")
  expect_equal(entry$class, "ContrastsRfitFacade")
  expect_equal(entry$needs, "aggregated")
})


test_that("rfit handles per-protein rank deficiency without crashing", {
  skip_if_not_installed("Rfit")
  istar <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 8, with_missing = FALSE)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  # Drop the Treatment=B / Background=Z cell for half the proteins. Those
  # proteins are rank-deficient on the interaction term - lm fills NA; rfit
  # zeros and then vcov() Cholesky-fails. The adapter detects this and
  # marks the affected proteins as failed fits, so contrast construction
  # still succeeds for the rest and the deficient ones surface via
  # get_missing().
  pids <- unique(lfqdata$data_long()$protein_Id)
  deficient_pids <- pids[seq(1, length(pids), by = 2)]
  d <- lfqdata$data_long() |>
    dplyr::filter(!(protein_Id %in% deficient_pids & Treatment == "B" & Background == "Z"))
  lfqdata <- lfqdata$with_data(d)

  contrasts <- c(
    "TB_vs_A" = "TreatmentB - TreatmentA",
    "BgZ_vs_X" = "BackgroundZ - BackgroundX"
  )
  # the deficient proteins are the point of this test: Rfit warns about the collinear design,
  # the adapter about the rank deficiency
  fa <- muffle_warnings_matching(
    ContrastsRfitFacade$new(lfqdata, "~ Treatment * Background", contrasts),
    "'X' matrix was collinear|rank-deficient"
  )
  res <- fa$get_contrasts()
  expect_true(is.data.frame(res))
  # Non-deficient proteins must have estimable contrasts.
  expect_true(any(!is.na(res$statistic)))
  expect_false(any(res$protein_Id %in% deficient_pids))
  # Deficient proteins surface via get_missing for both contrasts.
  missing <- fa$get_missing()
  expect_true(all(deficient_pids %in% missing$protein_Id))
  expect_setequal(unique(missing$contrast), names(contrasts))
})


test_that("rfit restores names when it falls back to the null model", {
  skip_if_not_installed("Rfit")
  # Two groups whose medians do not separate: Rfit's rank fit is no better
  # than the intercept-only model, so rfit() returns the UNNAMED fallback
  # `c(median(y), 0)` at full QR rank. The adapter must restore the
  # coefficient names from the design matrix, otherwise the contrast path
  # cannot match the linear-function columns to the coefficients.
  d <- data.frame(
    y = c(13, 15, 17, 14, 15, 16),
    G_ = factor(rep(c("T", "CT"), each = 3))
  )
  fit <- strategy_rfit("y ~ G_")$model_fun(d)
  expect_true(inherits(fit, "rfit_prolfqua"))
  # Names restored, and the slope was indeed zeroed by the fallback.
  expect_equal(names(stats::coef(fit)), c("(Intercept)", "G_T"))
  expect_equal(unname(stats::coef(fit)[2]), 0)
  # The downstream contrast machinery now works instead of crashing.
  lf <- .linfct_from_model(fit, as_list = FALSE)
  expect_false(is.null(colnames(lf)))
  expect_setequal(colnames(lf), c("(Intercept)", "G_T"))
})


test_that("rfit handles a two-factor design with interactions", {
  skip_if_not_installed("Rfit")
  istar <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 12, with_missing = FALSE)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  contrasts <- c("TB_vs_A" = "TreatmentB - TreatmentA", "BgZ_vs_X" = "BackgroundZ - BackgroundX")
  fa <- ContrastsRfitFacade$new(lfqdata, "~ Treatment * Background", contrasts)
  res <- fa$get_contrasts()
  expect_setequal(unique(res$contrast), names(contrasts))
  expect_true(!any(is.na(res$statistic)))
})

test_that("rfit fails a fit with fewer than 2 residual degrees of freedom", {
  skip_if_not_installed("Rfit")
  # with 1 residual df Rfit's covariance collapses: on null data 97 of 344 such contrasts had p < 1e-6
  data <- data.frame(y = c(10, 11, 12, 15), G_ = factor(c("a", "a", "b", "c")))
  fit <- strategy_rfit("y ~ G_")$model_fun(data)
  expect_type(fit, "character")
  expect_match(fit, "fewer than 2 residual degrees of freedom")
})
