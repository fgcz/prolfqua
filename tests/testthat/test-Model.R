# Test Model and ModelFirth R6 classes

test_that("coefficient tables preserve lm estimates and uncertainty", {
  data <- transform(iris, protein_Id = "p1")
  model <- .build_model_strategy(data, strategy_lm("Sepal.Length ~ Species"), feature_id = "protein_Id")
  fit <- model$model_df$linear_model[[1]]
  actual <- model$get_coefficients()
  expected <- stats::coef(summary(fit))
  expect_equal(actual$estimate, unname(expected[, "Estimate"]))
  expect_equal(actual$std.error, unname(expected[, "Std. Error"]))
  expect_equal(actual$statistic, unname(expected[, "t value"]))
  expect_equal(actual$p.value, unname(expected[, "Pr(>|t|)"]))
  expect_equal(actual$df, rep(stats::df.residual(fit), nrow(actual)))
})

test_that("coefficient tables preserve lmer Satterthwaite inference", {
  skip_if_not_installed("lmerTest")
  data <- transform(lme4::sleepstudy, protein_Id = "p1")
  model <- .build_model_strategy(data, strategy_lmer("Reaction ~ Days + (Days | Subject)"), feature_id = "protein_Id")
  expected <- stats::coef(summary(model$model_df$linear_model[[1]]))
  actual <- model$get_coefficients()
  expect_equal(actual$estimate, unname(expected[, "Estimate"]))
  expect_equal(actual$std.error, unname(expected[, "Std. Error"]))
  expect_equal(actual$df, unname(expected[, "df"]))
  expect_equal(actual$p.value, unname(expected[, "Pr(>|t|)"]))
})

for (method in c("rlm", "rfit")) {
  test_that(paste(method, "coefficient tables support coefficient volcano plots"), {
    if (method == "rfit") {
      skip_if_not_installed("Rfit")
    }
    data <- transform(iris, protein_Id = "p1")
    strategy <- if (method == "rlm") strategy_rlm else strategy_rfit
    model <- .build_model_strategy(data, strategy("Sepal.Length ~ Species"), feature_id = "protein_Id")
    actual <- model$get_coefficients()
    expect_true(all(c("estimate", "p.value", "std.error", "df") %in% names(actual)))
    expect_s3_class(model$coef_volcano()$plot, "ggplot")
  })
}

test_that("Firth coefficient tables skip failed fits", {
  skip_if_not_installed("logistf")
  sim <- sim_lfq_data(n_proteins = 5, weight_missing = 0.5, seed = 3)
  model <- build_model_glm_protein(LFQData$new(sim$data, sim$config), "~ group_")
  before <- model$get_coefficients()
  failed <- model$models$model_df$protein_Id[1]
  model$models$model_df$has_model_fit[1] <- FALSE
  model$models$model_df$linear_model[[1]] <- "failed"
  expect_equal(model$get_coefficients(), before[before$protein_Id != failed, ])
})

test_that("Model (lm strategy)", {
  istar <- sim_lfq_data(level = "peptide", n_proteins = 20)
  config <- istar$config

  modelFunction <- strategy_lm("abundance ~ group_")
  mod <- .build_model_strategy(
    istar$data,
    modelFunction,
    feature_id = config$hierarchy_keys_depth()
  )

  # get_coefficients
  coefs <- mod$get_coefficients()
  expect_s3_class(coefs, "data.frame")
  expect_true("estimate" %in% colnames(coefs))
  expect_true("term" %in% colnames(coefs))

  # get_anova
  anova <- mod$get_anova()
  expect_s3_class(anova, "data.frame")
  expect_true("p.value" %in% colnames(anova))

  # coef_histogram
  ch <- mod$coef_histogram()
  expect_type(ch, "list")
  expect_s3_class(ch$plot, "ggplot")

  # coef_volcano
  cv <- mod$coef_volcano()
  expect_type(cv, "list")
  expect_s3_class(cv$plot, "ggplot")

  # coef_pairs
  cp <- mod$coef_pairs()
  expect_type(cp, "list")
  expect_s3_class(cp$plot, "data.frame")

  # anova_histogram
  ah <- mod$anova_histogram()
  expect_type(ah, "list")
  expect_s3_class(ah$plot, "ggplot")
})

test_that("get_complete_model_fit drops fits with fewer coefficients than the full design", {
  bb <- sim_lfq_data(n_proteins = 10, with_missing = FALSE)
  first <- unique(bb$data$protein_Id)[1]
  bb$data$abundance[bb$data$protein_Id == first & bb$data$group_ == "A"] <- NA
  mod <- .build_model_strategy(bb$data, strategy_lm("abundance ~ group_"), feature_id = bb$config$hierarchy_keys())
  complete <- .get_complete_model_fit(mod$model_df)
  expect_setequal(complete$protein_Id, setdiff(unique(bb$data$protein_Id), first))
  expect_false(first %in% mod$get_anova()$protein_Id)
  expect_false(first %in% mod$get_coefficients()$protein_Id)
})

test_that("strategy_rlm sigma matches the scale embedded in vcov() (moderation coherence)", {
  withr::local_seed(1)
  d <- data.frame(
    abundance = c(stats::rnorm(10), stats::rnorm(10, mean = 2)),
    group_ = rep(c("A", "B"), each = 10)
  )
  strat <- strategy_rlm("abundance ~ group_")
  fit <- strat$model_fun(d)

  # ContrastsModerated rescales the raw Wald statistic by sigma / sqrt(var.post).
  # That is only coherent when the strategy's sigma equals the scale factor
  # embedded in vcov() (i.e. std.error == sigma * unscaled). MASS::rlm builds its
  # vcov()/summary() standard errors from the robust scale fit$s, so the strategy
  # sigma must be fit$s -- not stats::sigma(), which is the larger
  # ordinary-residual scale and would leave a spurious per-protein factor in
  # every moderated rlm p-value.
  se_vcov <- sqrt(diag(vcov(fit)))
  unscaled <- se_vcov / fit$s # scale-free contrast geometry
  expect_equal(strat$sigma(fit) * unscaled, se_vcov)
  expect_equal(strat$sigma(fit), fit$s)
})

test_that("sigma.rlm returns the weighted residual scale", {
  fit <- MASS::rlm(Sepal.Length ~ Species, data = iris)
  expected <- sqrt(sum(fit$w * fit$resid^2) / (sum(fit$w) - fit$rank))
  expect_equal(stats::sigma(fit), expected)
  expect_equal(stats::sigma(fit), 0.4686, tolerance = 1e-4)
})

test_that("Model (lm strategy with weights)", {
  istar <- sim_lfq_data(level = "peptide", n_proteins = 20)
  config <- istar$config

  # Add a weight column with non-uniform weights
  withr::local_seed(42)
  istar$data$wt_col <- runif(nrow(istar$data), min = 0.1, max = 10)

  # Fit unweighted model
  mod_unw <- .build_model_strategy(
    istar$data,
    strategy_lm("abundance ~ group_"),
    feature_id = config$hierarchy_keys_depth()
  )

  # Fit weighted model
  mod_w <- .build_model_strategy(
    istar$data,
    strategy_lm("abundance ~ group_", weights = "wt_col"),
    feature_id = config$hierarchy_keys_depth()
  )

  coefs_unw <- mod_unw$get_coefficients()
  coefs_w <- mod_w$get_coefficients()

  expect_s3_class(coefs_w, "data.frame")
  expect_true("estimate" %in% colnames(coefs_w))

  # Weighted and unweighted estimates should differ
  expect_false(
    all(coefs_unw$estimate == coefs_w$estimate),
    info = "Weighted and unweighted models should produce different estimates"
  )
})

test_that("build_model_logistf requires aggregated input", {
  istar <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = TRUE, weight_missing = 0.5, seed = 3)
  lfq <- LFQData$new(istar$data, istar$config)
  lfq <- lfq$with_data(.encode_bin_resp(lfq))
  lfq <- lfq$with_config("bin_resp", "bin_resp")
  expect_error(.build_model_logistf(lfq, "bin_resp ~ group_"), "requires aggregated LFQData")
})

test_that("ModelFirth", {
  skip_if_not_installed("logistf")
  istar <- sim_lfq_data(n_proteins = 10, with_missing = TRUE, weight_missing = 0.5, seed = 3)
  lfq <- LFQData$new(istar$data, istar$config)
  lfq <- lfq$with_data(.encode_bin_resp(lfq))
  lfq <- lfq$with_config("bin_resp", "bin_resp")
  formula <- paste0(lfq$get_config()$bin_resp, "~ group_")
  mod <- .build_model_logistf(lfq, formula)

  coefs <- mod$get_coefficients()
  expect_s3_class(coefs, "data.frame")
  expect_true("estimate" %in% colnames(coefs))
  expect_equal(nrow(coefs), 30)

  ch <- mod$coef_histogram()
  expect_type(ch, "list")
  expect_s3_class(ch$plot, "ggplot")

  cp <- mod$coef_pairs()
  expect_type(cp, "list")

  cv <- mod$coef_volcano()
  expect_type(cv, "list")
  expect_s3_class(cv$plot, "ggplot")
})

test_that("StrategyLogistf avoids coefficient-wise profile likelihood fits", {
  skip_if_not_installed("logistf")
  data <- data.frame(
    bin_resp = c(1L, 0L, 1L, 0L, 1L, 0L, 0L, 1L),
    condition = rep(c("A", "B"), each = 4)
  )

  fit <- strategy_logistf("bin_resp ~ condition")$model_fun(data)

  expect_setequal(fit$method.ci, "Wald")
})

test_that("build_model_glm_protein returns ModelFirth", {
  skip_if_not_installed("logistf")
  prot <- sim_lfq_data(n_proteins = 10, with_missing = TRUE, weight_missing = 0.5, seed = 7)
  prot_lfq <- LFQData$new(prot$data, prot$config)
  prot_mod <- build_model_glm_protein(prot_lfq, "~ group_")
  expect_true(inherits(prot_mod, "ModelFirth"))
  expect_s3_class(prot_mod$get_coefficients(), "data.frame")
})

test_that("firth contrasts equal logistf::logistf() fitted on one protein's detection pattern", {
  skip_if_not_installed("logistf")
  prot <- sim_lfq_data(n_proteins = 10, with_missing = TRUE, weight_missing = 0.5, seed = 7)
  lfq <- LFQData$new(prot$data, prot$config)
  ct <- ContrastsFirthFacade$new(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"))$get_contrasts()

  data <- lfq$data_long()
  data$detected <- as.integer(!is.na(data[[lfq$response()]]))
  for (protein in ct$protein_Id[order(-abs(ct$estimate))][1:3]) {
    ref <- logistf::logistf(detected ~ group_, data = data[data$protein_Id == protein, ], pl = FALSE)
    # group A is the baseline level, so A - Ctrl is minus the group_Ctrl coefficient
    contrast <- c(0, 0, -1)
    estimate <- sum(contrast * stats::coef(ref))
    std_error <- sqrt(drop(t(contrast) %*% stats::vcov(ref) %*% contrast))
    row <- ct[ct$protein_Id == protein, ]
    expect_equal(row$estimate, estimate, tolerance = 1e-6)
    expect_equal(row$std.error, std_error, tolerance = 1e-6)
    # Wald z, as logistf reports it: the contrast is one coefficient, so its p-value is logistf's own
    expect_equal(row$df, Inf)
    expect_equal(row$p.value, 2 * stats::pnorm(abs(estimate / std_error), lower.tail = FALSE), tolerance = 1e-6)
    expect_equal(row$p.value, unname(ref$prob[3]), tolerance = 1e-6)
  }
})

test_that("build_model() fits the strategy of its method to the response of the LFQData", {
  istar <- sim_lfq_data(n_proteins = 10)
  lfqdata <- LFQData$new(istar$data, istar$config)
  mod <- build_model(lfqdata, "~ group_")
  expected <- .build_model_strategy(lfqdata, strategy_lm(paste(lfqdata$response(), "~ group_")))
  expect_equal(mod$get_coefficients(), expected$get_coefficients())
  expect_identical(mod$feature_id, lfqdata$feature_id())

  mod_rlm <- build_model(lfqdata, "~ group_", method = "rlm", model_name = "robust", control = list(maxit = 50))
  expected_rlm <- .build_model_strategy(
    lfqdata,
    strategy_rlm(paste(lfqdata$response(), "~ group_"), model_name = "robust", control = list(maxit = 50))
  )
  expect_identical(mod_rlm$model_name, "robust")
  expect_equal(mod_rlm$get_coefficients(), expected_rlm$get_coefficients())
})

test_that("build_model() rejects data that is not LFQData, unknown methods and two-sided formulas", {
  istar <- sim_lfq_data(n_proteins = 5)
  lfqdata <- LFQData$new(istar$data, istar$config)
  expect_error(build_model(istar$data, "~ group_"), class = "prolfqua_error_bad_argument")
  expect_error(build_model(lfqdata, "~ group_", method = "binomial"), class = "prolfqua_error_bad_argument")
  expect_error(build_model(lfqdata, "abundance ~ group_"), class = "prolfqua_error_bad_argument")
  expect_error(build_model(lfqdata, "~ group_", method = "lm", trend = TRUE), "unused argument")
})
