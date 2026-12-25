# Test imputed_model S3 class and build_model_impute

test_that("coefficient tables use the borrowed covariance and df of imputed fits", {
  data <- transform(iris, protein_Id = "p1")
  model <- .build_model_strategy(data, strategy_lm("Sepal.Length ~ Species"), feature_id = "protein_Id")
  fit <- model$model_df$linear_model[[1]]
  covariance <- stats::vcov(fit) * 10
  model$model_df$linear_model[[1]] <- new_imputed_model(
    fit,
    covariance,
    borrowed_sigma = 1,
    borrowed_df = 7,
    n_observed = nrow(data)
  )
  actual <- model$get_coefficients()
  expect_equal(actual$std.error, unname(sqrt(diag(covariance))))
  expect_equal(actual$df, rep(7, nrow(actual)))
  expect_equal(
    actual$p.value,
    unname(2 * stats::pt(-abs(actual$estimate / sqrt(diag(covariance))), df = 7))
  )
})

test_that("imputed_model S3 dispatch works", {
  withr::local_seed(1)
  dat <- data.frame(x = 1:10, y = rnorm(10))
  m <- lm(y ~ x, data = dat)

  borrowed_vcov <- matrix(c(1, 0.1, 0.1, 0.5), nrow = 2, dimnames = list(names(coef(m)), names(coef(m))))
  borrowed_sigma <- 0.42
  borrowed_df <- 7

  wrapped <- new_imputed_model(m, borrowed_vcov, borrowed_sigma, borrowed_df, n_observed = 8)

  expect_s3_class(wrapped, "imputed_model")
  expect_s3_class(wrapped, "lm")
  expect_equal(vcov(wrapped), borrowed_vcov)
  expect_equal(sigma(wrapped), borrowed_sigma)
  expect_equal(df.residual(wrapped), borrowed_df)
  expect_equal(coefficients(wrapped), coefficients(m))
})


test_that("build_model_impute recovers singular proteins", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")

  response <- lfqdata$response()
  strat <- strategy_lm(paste(response, "~ group_"))

  mod_no_impute <- .build_model_strategy(lfqdata, strat)
  mod_impute <- build_model_impute(lfqdata, strat)

  n_good_no_impute <- sum(
    mod_no_impute$model_df$has_model_fit &
      !is.na(mod_no_impute$model_df$is_singular) &
      !mod_no_impute$model_df$is_singular,
    na.rm = TRUE
  )
  n_good_impute <- sum(
    mod_impute$model_df$has_model_fit & !is.na(mod_impute$model_df$is_singular) & !mod_impute$model_df$is_singular,
    na.rm = TRUE
  )
  expect_gte(n_good_impute, n_good_no_impute)
  expect_true(grepl("Imputed", mod_impute$model_name))
})

test_that("the LOD refit leaves observed values below the LOD unchanged", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  response <- lfqdata$response()
  keys <- c("protein_Id", lfqdata$sample_name())
  input <- dplyr::select(lfqdata$data_long(na.omit = TRUE), dplyr::all_of(keys), input = dplyr::all_of(response))
  lod <- stats::median(input$input)

  model <- build_model_impute(lfqdata, strategy_lm(paste(response, "~ group_")), lod = lod)
  refit <- tidyr::unnest(model$model_df[model$model_df$imputed, c("protein_Id", "data")], "data")
  kept <- dplyr::inner_join(
    dplyr::select(refit, dplyr::all_of(keys), refit = dplyr::all_of(response)),
    input,
    by = keys
  )
  expect_gt(sum(kept$input < lod), 0)
  expect_equal(kept$refit, kept$input)

  fa <- build_contrast_analysis(
    lfqdata,
    "~ group_",
    c(AvsCtrl = "group_A - group_Ctrl"),
    method = list(name = "lm_impute", lod = lod)
  )
  values <- dplyr::inner_join(dplyr::filter(fitted(fa), .data$imputed), input, by = keys)
  expect_gt(sum(values$input < lod), 0)
  expect_equal(values$response, values$input)
})


test_that("Contrasts work on imputed model", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")

  strat <- strategy_lm(paste(lfqdata$response(), "~ group_"))
  mod <- build_model_impute(lfqdata, strat)

  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contrastX <- Contrasts$new(mod, Contr)
  res <- contrastX$get_contrasts()

  expect_s3_class(res, "data.frame")
  expect_true(all(c("contrast", "estimate", "statistic", "p.value", "FDR") %in% colnames(res)))
  expect_true(all(!is.na(res$statistic)))
})


test_that("LOD-imputed proteins are flagged via estimate_type", {
  muffle_warnings_matching(one_group_warning, expr = {
    # Fixture chosen to guarantee some singular fits that get rescued via
    # impute_refit_singular. Without the rescue, build_model alone would
    # leave those proteins with NA estimates; with build_model_impute,
    # they fit successfully but should be tagged so consumers can tell
    # rescued rows from clean ones.
    istar <- sim_lfq_data(n_proteins = 50, weight_missing = 0.5, seed = 42)
    lfqdata <- LFQData$new(istar$data, istar$config)
    lfqdata <- lfqdata$rename_response("transformedIntensity")
    strat <- strategy_lm(paste(lfqdata$response(), "~ group_"))

    mod_plain <- .build_model_strategy(lfqdata, strat)
    mod_impute <- build_model_impute(lfqdata, strat)

    # build_model_impute should add an imputed column flagging refit rows.
    expect_true("imputed" %in% colnames(mod_impute$model_df))
    n_imputed <- sum(mod_impute$model_df$imputed, na.rm = TRUE)
    expect_gt(n_imputed, 0)

    # And the underlying plain model_df should not have it (back-compat).
    expect_false("imputed" %in% colnames(mod_plain$model_df))

    Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

    # model_name is the model identity (uniform); the LOD-rescue state lives in
    # the separate estimate_type column ("lod_imputed" for refit proteins).
    ctr_impute <- Contrasts$new(mod_impute, Contr)$get_contrasts()
    expect_setequal(unique(ctr_impute$model_name), "WaldTest")
    expect_true("estimate_type" %in% colnames(ctr_impute))
    expect_setequal(unique(ctr_impute$estimate_type), c("observed", "lod_imputed"))
    # a refit protein's contrast that its observed-data fit estimates comes from that fit
    ctr_plain <- Contrasts$new(mod_plain, Contr)$get_contrasts()
    imputed_ids <- mod_impute$model_df$protein_Id[mod_impute$model_df$imputed]
    plain_estimated <- ctr_plain$protein_Id[!is.na(ctr_plain$estimate)]
    expect_equal(sum(ctr_impute$estimate_type == "lod_imputed"), sum(!imputed_ids %in% plain_estimated))

    # The plain Contrasts path: a single uniform model_name, all observed.
    expect_setequal(unique(ctr_plain$model_name), "WaldTest")
    expect_setequal(unique(ctr_plain$estimate_type), "observed")
  })
})


test_that("lm_impute facade surfaces LOD-rescued rows via estimate_type", {
  muffle_warnings_matching(one_group_warning, expr = {
    istar <- sim_lfq_data(n_proteins = 50, weight_missing = 0.5, seed = 42)
    lfqdata <- LFQData$new(istar$data, istar$config)
    lfqdata <- lfqdata$rename_response("transformedIntensity")
    contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

    fa <- ContrastsLMImputeFacade$new(lfqdata, "~ group_", contrasts)
    res <- fa$get_contrasts()
    # model_name is the facade key; rescued rows are distinguished by estimate_type.
    expect_setequal(unique(res$model_name), "lm_impute")
    expect_true("estimate_type" %in% colnames(res))
    expect_true("observed" %in% res$estimate_type)
    expect_true("lod_imputed" %in% res$estimate_type)
  })
})


test_that("ContrastsLMImputeFacade works end-to-end", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")

  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa_impute <- ContrastsLMImputeFacade$new(lfqdata, "~ group_", contrasts)
  fa_lm <- ContrastsLMFacade$new(lfqdata, "~ group_", contrasts)

  res_impute <- fa_impute$get_contrasts()
  res_lm <- fa_lm$get_contrasts()

  expect_s3_class(res_impute, "data.frame")
  expect_gte(nrow(res_impute), nrow(res_lm))

  missing_impute <- fa_impute$get_missing()
  missing_lm <- fa_lm$get_missing()
  expect_lte(nrow(missing_impute), nrow(missing_lm))

  expect_s3_class(fa_impute$get_plotter(), "ContrastsPlotter")
  tw <- fa_impute$to_wide()
  expect_s3_class(tw, "data.frame")
})


test_that("borrow_method vcov works", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")

  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  # some fits of this fixture lack a coefficient, so vcov borrowing falls back to sigma
  expect_warning(
    fa <- ContrastsLMImputeFacade$new(
      lfqdata,
      "~ group_",
      contrasts,
      borrow_method = "vcov"
    ),
    "using the sigma method instead"
  )
  res <- fa$get_contrasts()
  expect_s3_class(res, "data.frame")
  # imputation gives every protein an estimate
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
})


test_that("the borrowed variance keeps fits missing a whole group as donors", {
  bb <- sim_lfq_data(n_proteins = 10, with_missing = FALSE)
  first <- unique(bb$data$protein_Id)[1]
  bb$data$abundance[bb$data$protein_Id == first & bb$data$group_ == "A"] <- NA
  mod <- .build_model_strategy(bb$data, strategy_lm("abundance ~ group_"), feature_id = "protein_Id")
  md <- mod$model_df
  expect_false(md$is_singular[md$protein_Id == first])
  donors <- .model_donors(md, function(good) lapply(md$linear_model[good], stats::vcov))
  expect_length(donors$sigma, nrow(md))
  borrowed <- .variance_borrowing("sigma")$borrow(donors)
  expect_s3_class(borrowed, "BorrowSigma")
  expect_equal(borrowed$sigma, stats::median(md$sigma))
})

test_that("the borrowed variance gives a borrower's covariance and residual df by its method", {
  bb <- sim_lfq_data(n_proteins = 20, with_missing = FALSE, seed = 3)
  md <- .build_model_strategy(bb$data, strategy_lm("abundance ~ group_"), feature_id = "protein_Id")$model_df
  donors <- .model_donors(md, function(good) lapply(md$linear_model[good], stats::vcov))
  fit <- md$linear_model[[1]]
  coefficients <- names(stats::coefficients(fit))
  by_sigma <- .variance_borrowing("sigma", "observed")$borrow(donors)
  expect_equal(by_sigma$vcov(coefficients, .cov_unscaled(fit)), by_sigma$sigma^2 * .cov_unscaled(fit))
  expect_equal(by_sigma$residual_df(c(0, 4)), c(1, 4))
  by_vcov <- .variance_borrowing("vcov", "borrowed")$borrow(donors)
  expect_s3_class(by_vcov, "BorrowVcov")
  median_vcov <- apply(simplify2array(lapply(md$linear_model, stats::vcov)), c(1, 2), stats::median)
  # the covariance of the borrower's coefficients; with a coefficient the donors lack, its own at the borrowed sigma
  expect_equal(by_vcov$vcov(coefficients, stop("not evaluated")), median_vcov)
  expect_equal(by_vcov$vcov(c(coefficients[1], "other"), diag(2)), by_vcov$sigma^2 * diag(2))
  expect_equal(by_vcov$residual_df(c(0, 4)), rep(stats::median(md$df.residual), 2))
})


test_that("df_method borrowed works", {
  istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 42)
  lfqdata <- LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")

  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- ContrastsLMImputeFacade$new(
    lfqdata,
    "~ group_",
    contrasts,
    df_method = "borrowed"
  )
  res <- fa$get_contrasts()
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
})

test_that("imputed fits identify observed and completed rows", {
  sim <- sim_lfq_data(n_proteins = 12, weight_missing = 0, seed = 42)
  lfq <- LFQData$new(sim$data, sim$config)
  dat <- lfq$data_long()
  protein <- unique(dat$protein_Id)[1]
  lfq <- lfq$with_data(dat[!(dat$protein_Id == protein & dat$group_ == "A"), ])
  model <- build_model_impute(lfq, strategy_lm(paste(lfq$response(), "~ group_")))
  row <- which(model$model_df$protein_Id == protein)
  fit <- model$model_df$linear_model[[row]]
  data <- model$model_df$data[[row]]
  expect_equal(attr(fit, "imputed_rows"), data$group_ == "A")
  expect_equal(sum(!attr(fit, "imputed_rows")), attr(fit, "n_observed"))
})

test_that("rfit reports its fitted observation count", {
  skip_if_not_installed("Rfit")
  dat <- iris
  dat$Sepal.Length[1] <- NA_real_
  fit <- strategy_rfit("Sepal.Length ~ Species")$model_fun(dat)
  expect_equal(stats::nobs(fit), 149L)
})

test_that("build_model_impute rejects input and strategies outside its contract", {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 4, with_missing = FALSE, seed = 1)
  cfg <- sim$config$clone(deep = TRUE)
  cfg$hierarchy_depth <- 1
  peptide_level <- LFQData$new(sim$data, cfg)
  expect_error(
    build_model_impute(peptide_level, strategy_lm(paste(peptide_level$response(), "~ group_"))),
    "requires aggregated LFQData",
    class = "prolfqua_error"
  )

  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  protein_sim <- sim_lfq_data(n_proteins = 4, with_missing = FALSE, seed = 1, paired = TRUE)
  protein_level <- LFQData$new(protein_sim$data, protein_sim$config)
  expect_error(
    build_model_impute(protein_level, strategy_lmer(paste(protein_level$response(), "~ group_ + (1 | subject_)"))),
    class = "prolfqua_error_bad_argument"
  )
})

test_that("build_model_impute returns the imputed column also when no fit needs a refit", {
  istar <- sim_lfq_data(n_proteins = 10, weight_missing = 0, seed = 1)
  lfqdata <- LFQData$new(istar$data, istar$config)
  strategy <- strategy_lm(paste(lfqdata$response(), "~ group_"))
  model <- suppressMessages(build_model_impute(lfqdata, strategy))
  expect_true("imputed" %in% colnames(model$model_df))
  expect_false(any(model$model_df$imputed))
})

null_mnar_contrasts <- function(groups) {
  all <- c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl", A_vs_B = "group_A - group_B")
  if (length(groups) == 2) all[1] else all
}

test_that("lm_impute and limma_impute keep imputed null contrasts near the nominal rate under intensity-dependent loss", {
  for (groups in list(c("Ctrl", "A"), c("Ctrl", "A", "B"))) {
    lfq <- sim_null_mnar(groups = groups, seed = 1)
    for (method in c("lm_impute", "limma_impute")) {
      facade <- suppressMessages(build_contrast_analysis(lfq, "~ group_", null_mnar_contrasts(groups), method = method))
      result <- facade$get_contrasts()
      imputed <- result[result$estimate_type == "lod_imputed", ]
      expect_gt(nrow(imputed), 100)
      # lm_impute 17-24%, limma_impute 22-27% before the LOD spread entered the standard errors
      expect_lte(mean(imputed$p.value <= 0.05), 0.10, label = method)
    }
  }
})

test_that("the rescue enters LOD rows with the typical weight of the protein, also from a custom weight column", {
  lfq <- sim_null_mnar(n_proteins = 300, seed = 2)
  data <- lfq$data_long()
  rescue <- function(data, weights) {
    model <- suppressMessages(
      build_model_impute(LFQData$new(data, lfq$get_config()), strategy_lm("abundance ~ group_", weights = weights))
    )
    model$model_df[model$model_df$imputed, ]
  }
  reference <- rescue(data, "nr_children")
  # scaling every weight leaves the rescue unchanged
  scaled <- data
  scaled$nr_children <- 10 * scaled$nr_children
  expect_equal(
    lapply(rescue(scaled, "nr_children")$linear_model, stats::coefficients),
    lapply(reference$linear_model, stats::coefficients)
  )
  # a weight column other than nr_children, missing where the response is, keeps the LOD rows in the refit
  custom <- data
  custom$w <- ifelse(is.na(custom$abundance), NA, 2)
  refits <- rescue(custom, "w")$linear_model
  expect_true(all(vapply(refits, function(fit) nrow(stats::model.frame(fit)) == 8, logical(1))))
})

test_that("the record keeps the LOD and its spread of an imputing model", {
  lfq <- sim_null_mnar(n_proteins = 200, seed = 3)
  for (method in c("lm_impute", "limma_impute")) {
    facade <- suppressMessages(build_contrast_analysis(
      lfq,
      "~ group_",
      c(A_vs_Ctrl = "group_A - group_Ctrl"),
      method = method
    ))
    steps <- settings(facade)
    args <- steps$args[[which(steps$call == "build_model")]]
    lod <- MissingHelpers$new(lfq)$get_lod()
    expect_equal(args$lod, lod)
    expect_equal(args$lod_spread, .limit_of_detection(lfq)$tau)
    expect_gt(args$lod_spread, 0)
  }
})

test_that("the rescue leaves the contrasts between observed groups as lm estimates them", {
  lfq <- sim_null_mnar(n_proteins = 300, groups = c("Ctrl", "A", "B"), seed = 2)
  contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl", A_vs_B = "group_A - group_B")
  fit <- function(method) {
    muffle_warnings_matching(suppressMessages(build_contrast_analysis(lfq, "~ group_", contrasts, method)), ".")
  }
  lm_result <- fit("lm")$get_contrasts()
  rescue <- fit("lm_impute")
  # proteins refitted with one group without observations: their contrast between the two observed groups
  groups_observed <- lfq$data_long() |>
    dplyr::filter(!is.na(.data$abundance)) |>
    dplyr::summarise(observed = list(unique(.data$group_)), .by = "protein_Id")
  pairs <- list(A_vs_Ctrl = c("A", "Ctrl"), B_vs_Ctrl = c("B", "Ctrl"), A_vs_B = c("A", "B"))
  one_empty <- groups_observed[lengths(groups_observed$observed) == 2, ]
  observed_pair <- vapply(one_empty$observed, function(g) names(pairs)[vapply(pairs, setequal, TRUE, g)], "")
  key <- paste(one_empty$protein_Id, observed_pair)
  result <- rescue$get_contrasts()
  refit <- unique(result$protein_Id[result$estimate_type == "lod_imputed"])
  imputed <- result[paste(result$protein_Id, result$contrast) %in% key & result$protein_Id %in% refit, ]
  # contrasts lm tests; one it estimates without residual degrees of freedom stays with the refit
  tested <- lm_result[!is.na(lm_result$p.value), ]
  imputed <- imputed[paste(imputed$protein_Id, imputed$contrast) %in% paste(tested$protein_Id, tested$contrast), ]
  expect_gt(nrow(imputed), 5)
  expect_true(all(imputed$estimate_type == "observed"))
  reference <- lm_result[
    match(paste(imputed$protein_Id, imputed$contrast), paste(lm_result$protein_Id, lm_result$contrast)),
  ]
  expect_equal(imputed$estimate, reference$estimate, tolerance = 1e-8)
  expect_equal(imputed$std.error.unmoderated, reference$std.error.unmoderated, tolerance = 1e-8)
  expect_equal(imputed$df.unmoderated, reference$df.unmoderated)
})

test_that("a rescued protein's contrast that its observed-data fit cannot test comes from the refit", {
  lfq <- sim_null_mnar(n_proteins = 300, groups = c("Ctrl", "A", "B"), seed = 2)
  contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl", A_vs_B = "group_A - group_B")
  fit <- function(method) {
    muffle_warnings_matching(suppressMessages(build_contrast_analysis(lfq, "~ group_", contrasts, method)), ".")
  }
  lm_result <- fit("lm")$get_contrasts()
  rescue <- fit("lm_impute")$get_contrasts()
  # without residual degrees of freedom lm estimates the contrast but cannot test it; the refit borrows the variance
  untested <- lm_result[!is.na(lm_result$estimate) & is.na(lm_result$p.value), ]
  rows <- rescue[paste(rescue$protein_Id, rescue$contrast) %in% paste(untested$protein_Id, untested$contrast), ]
  expect_gt(nrow(rows), 2)
  expect_false(anyNA(rows$p.value))
  expect_true(all(rows$estimate_type == "lod_imputed"))
})

test_that("a contrast between two groups without observations is not estimated", {
  lfq <- sim_null_mnar(n_proteins = 300, groups = c("Ctrl", "A", "B"), seed = 2)
  contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl", B_vs_Ctrl = "group_B - group_Ctrl", A_vs_B = "group_A - group_B")
  groups_observed <- lfq$data_long() |>
    dplyr::filter(!is.na(.data$abundance)) |>
    dplyr::summarise(observed = list(unique(.data$group_)), .by = "protein_Id")
  only_ctrl <- groups_observed$protein_Id[vapply(groups_observed$observed, identical, TRUE, "Ctrl")]
  expect_gt(length(only_ctrl), 2)
  for (lod_weight in c("rescue", "detection", "tobit", "posterior")) {
    facade <- muffle_warnings_matching(
      suppressMessages(build_contrast_analysis(
        lfq,
        "~ group_",
        contrasts,
        list(name = "lm_impute", lod_weight = lod_weight)
      )),
      "."
    )
    result <- facade$get_contrasts()
    # A and B are both at the LOD: A_vs_B is listed as missing; the contrasts with Ctrl are estimated
    expect_false(any(result$protein_Id %in% only_ctrl & result$contrast == "A_vs_B"), label = lod_weight)
    expect_true(all(only_ctrl %in% result$protein_Id[result$contrast == "A_vs_Ctrl"]), label = lod_weight)
    missing <- facade$get_missing()
    expect_true(all(only_ctrl %in% missing$protein_Id[missing$contrast == "A_vs_B"]), label = lod_weight)
  }
})

test_that("rescue_empty enters the LOD only in groups without observations", {
  lfq <- sim_null_mnar(n_proteins = 300, seed = 2)
  build <- function(lod_weight) {
    method <- list(name = "lm_impute", lod_weight = lod_weight)
    contrasts <- c(A_vs_Ctrl = "group_A - group_Ctrl")
    muffle_warnings_matching(suppressMessages(build_contrast_analysis(lfq, "~ group_", contrasts, method)), ".")
  }
  every_cell <- build("rescue")$model
  empty_only <- build("rescue_empty")$model
  lod_groups_observed <- function(model) {
    groups <- model$cells$annotation$group_
    vapply(
      which(model$model_df$lod_weight_sum > 0),
      function(i) any(groups[model$fit$entered[i, ]] %in% groups[!is.na(model$cells$y[i, ])]),
      logical(1)
    )
  }
  # the rescue enters the LOD also in groups with observations, rescue_empty never
  expect_true(any(lod_groups_observed(every_cell)))
  expect_false(any(lod_groups_observed(empty_only)))
  expect_lt(sum(empty_only$model_df$lod_weight_sum), sum(every_cell$model_df$lod_weight_sum))
  # proteins rescued only for too few residual df keep their observations and the borrowed sigma
  fits <- empty_only$model_df
  no_lod <- fits$sigma_borrowed & fits$lod_weight_sum == 0
  expect_gt(sum(no_lod), 0)
  expect_false(any(fits$imputed[no_lod]))
})

# the refits of an lm_impute matrix model: per refit feature its index, design rows, responses, groups, entered rows,
# weights and the covariance from the unknown level of its LOD rows
matrix_refits <- function(model) {
  fit <- model$fit
  lapply(which(model$refit), function(i) {
    at <- fit$row(i)
    rows <- fit$mask[i, ]
    names <- colnames(at$design$X)
    list(
      i = i,
      x = at$design$X[rows, , drop = FALSE],
      y = fit$y[i, rows],
      group = model$cells$annotation$group_[rows],
      entered = fit$entered[i, rows],
      w = fit$w[i, rows],
      lod_vcov = matrix(at$design$lod_cov[at$row, ], length(names), length(names), dimnames = list(names, names))
    )
  })
}

# tau of the feature squared times the outer product of the coefficients' shift per unit shift of the LOD shares
expected_lod_vcov <- function(refit, share, feature_tau) {
  root_weight <- sqrt(refit$w)
  expected <- feature_tau^2 * tcrossprod(qr.coef(qr(root_weight * refit$x), root_weight * share))
  dimnames(expected) <- list(colnames(refit$x), colnames(refit$x))
  expected
}

# the residual standard deviation of a refit's observed values around their group means; NULL without residual df
observed_group_sd <- function(refit) {
  observed <- !refit$entered
  df <- sum(observed) - dplyr::n_distinct(refit$group[observed])
  y <- refit$y[observed]
  if (df >= 1) sqrt(sum((y - stats::ave(y, refit$group[observed]))^2) / df)
}

test_that("the LOD rows of a refit protein are unknown by sqrt(tau * its own residual standard deviation)", {
  lfq <- sim_null_mnar(n_proteins = 300, seed = 2)
  lod <- .limit_of_detection(lfq)
  for (lod_weight in c("rescue", "rescue_empty", "posterior")) {
    model <- muffle_warnings_matching(
      suppressMessages(.build_model_matrix_lm_impute(
        lfq,
        strategy_lm("abundance ~ group_", weights = NULL),
        detection = .detection_model(lod_weight)
      )),
      "."
    )
    own_sd <- fallback <- 0
    for (refit in matrix_refits(model)) {
      # the curve modes enter some missing values elsewhere than at the LOD
      at_lod <- refit$entered & refit$y == lod$lod
      if (!any(at_lod)) {
        next
      }
      sd_protein <- observed_group_sd(refit)
      if (is.null(sd_protein)) {
        fallback <- fallback + 1
        sd_protein <- model$model_df$sigma[[refit$i]]
      } else {
        own_sd <- own_sd + 1
      }
      expect_equal(
        refit$lod_vcov,
        expected_lod_vcov(refit, at_lod, sqrt(lod$tau * sd_protein)),
        label = lod_weight
      )
    }
    # both cases occur: proteins with residual df of their own, and proteins that use the sigma of their refit
    expect_gt(own_sd, 10, label = lod_weight)
    expect_gt(fallback, 0, label = lod_weight)
  }
})

test_that("the detection modes enter a missing value between the LOD and its group's observed mean", {
  lfq <- sim_null_mnar(n_proteins = 300, seed = 2)
  lod <- .limit_of_detection(lfq)
  for (lod_weight in c("detection", "detection_p0_sample")) {
    model <- muffle_warnings_matching(
      suppressMessages(.build_model_matrix_lm_impute(
        lfq,
        strategy_lm("abundance ~ group_", weights = NULL),
        detection = .detection_model(lod_weight)
      )),
      "."
    )
    partly <- empty <- 0
    for (refit in matrix_refits(model)) {
      missing <- refit$entered
      if (!any(missing)) {
        next
      }
      observed <- !missing
      n_group <- stats::ave(as.numeric(observed), refit$group, FUN = sum)
      sum_group <- stats::ave(ifelse(observed, refit$y, 0), refit$group, FUN = sum)
      # (LOD + N * observed mean) / (N + 1), with N the observed values of the cell's group: the LOD in an empty group
      expect_equal(refit$y[missing], ((lod$lod + sum_group) / (n_group + 1))[missing], label = lod_weight)
      partly <- partly + any(missing & n_group > 0)
      empty <- empty + any(missing & n_group == 0)
      # the LOD term covers the LOD's share 1 / (N + 1) of each entered value, with the protein's tau
      sd_protein <- observed_group_sd(refit) %||% model$model_df$sigma[[refit$i]]
      share <- ifelse(missing, 1 / (n_group + 1), 0)
      expect_equal(refit$lod_vcov, expected_lod_vcov(refit, share, sqrt(lod$tau * sd_protein)), label = lod_weight)
    }
    expect_gt(partly, 10, label = lod_weight)
    expect_gt(empty, 0, label = lod_weight)
  }
})

test_that("the fitted values of a protein that borrows its variance are those of its observed values", {
  sim <- sim_lfq_data(n_proteins = 30, weight_missing = 0.3, seed = 3)
  lfq <- LFQData$new(sim$data, sim$config)
  data <- lfq$data_long()
  constant <- unique(data$protein_Id)[1]
  # a constant response leaves the fit without residual variance, so it borrows the variance
  data$abundance[data$protein_Id == constant] <- 20
  lfq <- lfq$with_data(data)
  strategy <- strategy_lm(paste(lfq$response(), "~ group_"))
  n_observed <- sum(!is.na(data$abundance[data$protein_Id == constant]))
  for (model in list(
    suppressWarnings(suppressMessages(build_model_impute(lfq, strategy))),
    suppressWarnings(suppressMessages(.build_model_matrix_lm_impute(lfq, strategy)))
  )) {
    expect_true(model$model_df$sigma_borrowed[model$model_df$protein_Id == constant])
    values <- .model_values(model, lfq)
    expect_equal(sum(values$protein_Id == constant), n_observed)
    expect_equal(values$fitted[values$protein_Id == constant], rep(20, n_observed))
  }
})
