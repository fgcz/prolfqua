## Tests for the rfit_impute backend
## (new_imputed_model on an rfit fit, build_model_impute with strategy_rfit,
##  ContrastsRfitImputeFacade, build_contrast_analysis dispatch, registry)

RFITIMP_CONTRASTS <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
RFITIMP_MODELSTR <- "~ group_"


test_that("new_imputed_model wraps an rfit fit, overriding vcov/sigma/df.residual", {
  skip_if_not_installed("Rfit")
  withr::local_seed(1)
  d <- data.frame(
    y = rnorm(12),
    group_ = factor(rep(c("A", "Ctrl"), each = 6))
  )
  fit <- strategy_rfit("y ~ group_")$model_fun(d)
  expect_true(inherits(fit, "rfit_prolfqua"))

  borrowed_vcov <- stats::vcov(fit) * 2
  wrapped <- new_imputed_model(
    fit,
    borrowed_vcov = borrowed_vcov,
    borrowed_sigma = 0.99,
    borrowed_df = 5,
    n_observed = 8
  )

  # Backend-neutral class is prepended; rfit behaviour is preserved underneath.
  expect_s3_class(wrapped, "imputed_model")
  expect_s3_class(wrapped, "rfit_prolfqua")

  # vcov / sigma / df.residual dispatch to the borrowed values.
  expect_equal(stats::vcov(wrapped), borrowed_vcov)
  expect_equal(stats::sigma(wrapped), 0.99)
  expect_equal(stats::df.residual(wrapped), 5)

  # coef / terms fall through to the wrapped rfit fit.
  expect_equal(stats::coef(wrapped), stats::coef(fit))
  expect_equal(stats::terms(wrapped), stats::terms(fit))
})


test_that("build_model_impute rescues failed/singular rfit fits (vcov, fail-hard)", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    lfqdata <- protein_lfqdata_fixture(n_proteins = 50, weight_missing = 0.5)
    strat <- strategy_rfit(paste(lfqdata$response(), RFITIMP_MODELSTR))

    mod_plain <- .build_model_strategy(lfqdata, strat)
    mod_impute <- build_model_impute(
      lfqdata,
      strat,
      borrow_method = "vcov",
      on_misalign = "fail"
    )

    # The rescue adds an `imputed` flag and recovers at least some proteins.
    expect_true("imputed" %in% colnames(mod_impute$model_df))
    n_imputed <- sum(mod_impute$model_df$imputed, na.rm = TRUE)
    expect_gt(n_imputed, 0)
    expect_false("imputed" %in% colnames(mod_plain$model_df))

    n_good_plain <- sum(
      mod_plain$model_df$has_model_fit &
        !is.na(mod_plain$model_df$is_singular) &
        !mod_plain$model_df$is_singular
    )
    n_good_impute <- sum(
      mod_impute$model_df$has_model_fit &
        !is.na(mod_impute$model_df$is_singular) &
        !mod_impute$model_df$is_singular
    )
    expect_gte(n_good_impute, n_good_plain)
  })
})


test_that("ContrastsRfitImputeFacade returns the standard schema with facade tag", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    lfqdata <- protein_lfqdata_fixture(n_proteins = 50, weight_missing = 0.5)
    fa <- ContrastsRfitImputeFacade$new(lfqdata, RFITIMP_MODELSTR, RFITIMP_CONTRASTS)

    expect_true(inherits(fa, "ContrastsRfitImputeFacade"))
    res <- fa$get_contrasts()
    expect_true(is.data.frame(res))
    # every protein observed in at least two groups is estimated, or listed as missing when its rescue failed
    observed <- dplyr::filter(lfqdata$data_long(), !is.na(.data$transformedIntensity))
    n_groups <- tapply(observed$group_, observed$protein_Id, dplyr::n_distinct)
    estimable <- names(n_groups)[n_groups >= 2]
    expect_true(all(estimable %in% c(res$protein_Id, fa$get_missing()$protein_Id)))
    for (col in c(
      "model_name",
      "estimate_type",
      "contrast",
      "estimate",
      "FDR",
      "p.value",
      "statistic",
      "std.error",
      "df",
      "conf.low",
      "conf.high",
      "sigma"
    )) {
      expect_true(col %in% colnames(res), info = paste("missing column:", col))
    }
    expect_false("facade" %in% colnames(res))
    expect_true(!any(is.na(res$estimate)))
    expect_true(all(res$model_name == "rfit_impute"))

    # Interface methods all work.
    expect_true(is.data.frame(fa$get_missing()))
    expect_equal(nrow(fa$to_wide()), dplyr::n_distinct(res$protein_Id))
    expect_s3_class(fa$get_plotter(), "ContrastsPlotter")
  })
})


test_that("rfit_impute flags rescued rows via estimate_type", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    lfqdata <- protein_lfqdata_fixture(n_proteins = 50, weight_missing = 0.5)
    fa <- ContrastsRfitImputeFacade$new(lfqdata, RFITIMP_MODELSTR, RFITIMP_CONTRASTS)
    res <- fa$get_contrasts()
    # model_name is the facade key; rescued rows are tagged in estimate_type.
    expect_setequal(unique(res$model_name), "rfit_impute")
    expect_true("observed" %in% res$estimate_type)
    expect_true("lod_imputed" %in% res$estimate_type)
  })
})


test_that("rfit_impute has fewer or equal missing than plain rfit", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    lfqdata <- protein_lfqdata_fixture(n_proteins = 50, weight_missing = 0.5)
    fa_impute <- ContrastsRfitImputeFacade$new(lfqdata, RFITIMP_MODELSTR, RFITIMP_CONTRASTS)
    fa_rfit <- ContrastsRfitFacade$new(lfqdata, RFITIMP_MODELSTR, RFITIMP_CONTRASTS)

    expect_gte(nrow(fa_impute$get_contrasts()), nrow(fa_rfit$get_contrasts()))
    expect_lte(nrow(fa_impute$get_missing()), nrow(fa_rfit$get_missing()))
  })
})


test_that("rfit_impute is stable under LOD-created ties", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    # High missingness creates whole missing groups; LOD imputation then yields
    # many identical (tied) values whose rank order Rfit resolves with
    # ties.method = "first". Deterministic sample-row ordering must make the
    # facade reproducible across runs.
    lfqdata <- protein_lfqdata_fixture(n_proteins = 40, weight_missing = 1, seed = 7)
    res1 <- ContrastsRfitImputeFacade$new(
      lfqdata,
      RFITIMP_MODELSTR,
      RFITIMP_CONTRASTS
    )$get_contrasts()
    res2 <- ContrastsRfitImputeFacade$new(
      lfqdata,
      RFITIMP_MODELSTR,
      RFITIMP_CONTRASTS
    )$get_contrasts()
    expect_equal(res1, res2)
  })
})


test_that("rfit null-model fallback names survive the imputed wrapper", {
  skip_if_not_installed("Rfit")
  # Two groups whose medians do not separate -> Rfit returns the unnamed
  # intercept-only fallback; the strategy restores names from the design
  # matrix (rfit.R). That fix must hold for refits that get wrapped too.
  d <- data.frame(
    y = c(13, 15, 17, 14, 15, 16),
    group_ = factor(rep(c("A", "Ctrl"), each = 3))
  )
  # Factor levels c("A", "Ctrl") -> reference "A" -> coefficient "group_Ctrl".
  fit <- strategy_rfit("y ~ group_")$model_fun(d)
  expect_equal(names(stats::coef(fit)), c("(Intercept)", "group_Ctrl"))

  wrapped <- new_imputed_model(
    fit,
    borrowed_vcov = stats::vcov(fit),
    borrowed_sigma = stats::sigma(fit),
    borrowed_df = 4,
    n_observed = 4
  )
  expect_equal(names(stats::coef(wrapped)), c("(Intercept)", "group_Ctrl"))
  lf <- .linfct_from_model(wrapped, as_list = FALSE)
  expect_false(is.null(colnames(lf)))
  expect_setequal(colnames(lf), c("(Intercept)", "group_Ctrl"))
})


test_that("build_contrast_analysis dispatches method = 'rfit_impute'", {
  muffle_warnings_matching(one_group_warning, expr = {
    skip_if_not_installed("Rfit")
    lfqdata <- protein_lfqdata_fixture(n_proteins = 50, weight_missing = 0.5)
    fa <- prolfqua::build_contrast_analysis(
      lfqdata,
      RFITIMP_MODELSTR,
      RFITIMP_CONTRASTS,
      method = "rfit_impute"
    )
    expect_true(inherits(fa, "ContrastsRfitImputeFacade"))
    expect_true(all(fa$get_contrasts()$model_name == "rfit_impute"))
  })
})


test_that("rfit_impute facade is registered as needs = 'same'", {
  entry <- prolfqua::lookup_facade("rfit_impute")
  expect_equal(entry$class, "ContrastsRfitImputeFacade")
  expect_equal(entry$needs, "aggregated")
  expect_true("rfit_impute" %in% names(prolfqua::list_facades()))
  expect_equal(
    prolfqua::FACADE_REGISTRY$rfit_impute$class,
    "ContrastsRfitImputeFacade"
  )
})

test_that("a rescue refit that Rfit fits as the intercept-only model fails, and get_missing() lists it", {
  skip_if_not_installed("Rfit")
  lfq <- sim_null_mnar(n_proteins = 400, seed = 1)
  facade <- muffle_warnings_matching(
    suppressMessages(
      build_contrast_analysis(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method = "rfit_impute")
    ),
    "."
  )
  result <- muffle_warnings_matching(facade$get_contrasts(), "zero residual variance")
  rescued <- result[result$estimate_type == "lod_imputed", ]
  # 58 of 72 rescued rows had the fallback's estimate 0 (p > 0.999), none was listed as missing
  expect_false(any(rescued$estimate == 0))
  expect_gt(nrow(facade$get_missing()), 0)
  # the singular fit (fewer than 2 residual df) of a failed rescue is not tested: Rfit gives it p = 0
  wald <- muffle_warnings_matching(facade$contrast$get_contrasts(all = TRUE), "zero residual variance")
  expect_false(any(wald$df < 2 & wald$estimate_type == "observed", na.rm = TRUE))
})

test_that("each rescued protein keeps its own observations when other rescue refits fail", {
  skip_if_not_installed("Rfit")
  lfq <- sim_null_mnar(n_proteins = 60, seed = 3)
  strat <- strategy_rfit(paste(lfq$response(), "~ group_"))
  core <- muffle_warnings_matching(.build_model_core(lfq, strat, lfq$feature_id(), "m"), ".")$model_df
  rescued <- muffle_warnings_matching(
    build_model_impute(lfq, strat, borrow_method = "vcov", on_misalign = "fail"),
    "."
  )$model_df
  # a failed last refit deleted its slot in the result list; the shorter list was recycled onto the proteins, and 3 of
  # the 7 rescued proteins got another protein's data and fit
  for (i in which(rescued$imputed)) {
    own <- core$data[[match(rescued$protein_Id[i], core$protein_Id)]][[lfq$response()]]
    entered <- attr(rescued$linear_model[[i]], "imputed_rows")
    expect_equal(sort(rescued$data[[i]][[lfq$response()]][!entered]), sort(own[!is.na(own)]))
  }
})
