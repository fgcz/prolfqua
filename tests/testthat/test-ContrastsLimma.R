test_that("strategy_limma returns StrategyLimma R6 object", {
  strat <- strategy_limma("abundance ~ group_")
  expect_true(inherits(strat, "StrategyLimma"))
  expect_true(inherits(strat$formula, "formula"))
  expect_equal(strat$model_name, "limma")
  expect_false(strat$trend)
  expect_false(strat$robust)
})

test_that("build_model_limma returns ModelLimma", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 20)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)

  expect_true(inherits(mod, "ModelLimma"))
  expect_true(inherits(mod, "ModelInterface"))
  # one fit row per protein, one coefficient per level of group_
  expect_s4_class(mod$fit, "MArrayLM")
  expect_equal(dim(mod$fit$coefficients), c(20L, 3L))
  expect_equal(names(stats::coef(mod$dummy_model)), colnames(mod$fit$coefficients))
  expect_equal(mod$rowdata$protein_Id, rownames(mod$fit$coefficients))
})

test_that("ModelLimma$get_coefficients works", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 20)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)

  coeffs <- mod$get_coefficients()
  expect_true(is.data.frame(coeffs))
  expect_true("estimate" %in% colnames(coeffs))
  expect_true("p.value" %in% colnames(coeffs))
  expect_true("term" %in% colnames(coeffs))
  # 20 proteins x 3 coefficients
  expect_equal(nrow(coeffs), 20 * 3)
  expect_setequal(coeffs$term, c("(Intercept)", "group_B", "group_Ctrl"))
})


test_that("ContrastsLimma produces valid results", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)

  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_limma <- ContrastsLimma$new(mod, Contr)

  res <- contr_limma$get_contrasts()
  expect_true(is.data.frame(res))
  expect_true(all(
    c(
      "estimate",
      "FDR",
      "p.value",
      "statistic",
      "std.error",
      "std.error.unmoderated",
      "sigma",
      "df",
      "df.unmoderated",
      "conf.low",
      "conf.high",
      "avg_abundance",
      "model_name",
      "contrast"
    ) %in%
      colnames(res)
  ))
  expect_true(all(res$p.value >= 0 & res$p.value <= 1, na.rm = TRUE))
  expect_true(all(res$FDR >= 0 & res$FDR <= 1, na.rm = TRUE))
  # avg_abundance can be NA for proteins with incomplete data (NA coefficients)
  expect_true(sum(!is.na(res$avg_abundance)) > 0)
  expect_equal(
    unname(res$statistic),
    unname(res$estimate / res$std.error),
    tolerance = 1e-12
  )
  expect_true(any(abs(res$std.error - res$std.error.unmoderated) > 1e-12, na.rm = TRUE))
  expect_true(any(abs(res$df - res$df.unmoderated) > 1e-12, na.rm = TRUE))
})

test_that("ContrastsLimma exposes identical standard and raw pairs without eBayes", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")
  mod <- build_model_limma(
    lProt,
    strategy_limma("transformedIntensity ~ group_")
  )
  contrast <- ContrastsLimma$new(
    mod,
    c("A_vs_Ctrl" = "group_A - group_Ctrl"),
    eBayes = FALSE
  )

  res <- contrast$get_contrasts()

  expect_equal(res$std.error.unmoderated, res$std.error)
  expect_equal(res$df.unmoderated, res$df)
})

test_that("ContrastsLimma fold changes match prolfqua lm", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  # Limma pipeline
  strat <- strategy_limma("transformedIntensity ~ group_")
  mod_limma <- build_model_limma(lProt, strat)
  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_limma <- ContrastsLimma$new(mod_limma, Contr)
  res_limma <- contr_limma$get_contrasts()

  # prolfqua lm pipeline
  modelFunction <- strategy_lm("transformedIntensity ~ group_")
  mod_lm <- .build_model_strategy(lProt, modelFunction)
  contr_lm <- Contrasts$new(mod_lm, Contr)
  res_lm <- contr_lm$get_contrasts()

  merged <- dplyr::inner_join(
    dplyr::select(res_limma, protein_Id, diff_limma = estimate),
    dplyr::select(res_lm, protein_Id, diff_prolfqua = estimate),
    by = "protein_Id"
  )

  # Fold changes should be essentially identical
  cc <- cor(merged$diff_limma, merged$diff_prolfqua, use = "complete.obs")
  expect_gt(cc, 0.99)
})

test_that("limma_impute contrasts use annotation matched to matrix columns", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 8)
  data <- istar$data |>
    dplyr::mutate(
      abundance = dplyr::case_when(
        .data$group_ == "A" ~ 20,
        .data$group_ == "Ctrl" ~ 17,
        TRUE ~ 12
      ) +
        as.numeric(factor(.data$protein_Id)) / 10 +
        as.numeric(factor(.data$sampleName)) / 100
    )
  sample_order <- unique(data$sampleName)
  interleaved <- sample_order[c(9, 2, 10, 1, 11, 3, 5, 12, 4, 6, 7, 8)]
  data <- data |>
    dplyr::mutate(.sample_order = match(.data$sampleName, interleaved)) |>
    dplyr::arrange(.data$.sample_order) |>
    dplyr::select(-".sample_order")

  lProt <- prolfqua::LFQData$new(data, istar$config)
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  fa <- ContrastsLimmaImputeFacade$new(lProt, "~ group_", contrasts, weights = NULL)
  res <- fa$get_contrasts()
  observed <- data |>
    dplyr::filter(.data$group_ %in% c("A", "Ctrl")) |>
    dplyr::summarise(mean_abundance = mean(.data$abundance), .by = c("protein_Id", "group_")) |>
    tidyr::pivot_wider(names_from = "group_", values_from = "mean_abundance") |>
    dplyr::mutate(expected_diff = .data$A - .data$Ctrl)

  comparison <- dplyr::inner_join(
    dplyr::select(res, "protein_Id", diff_limma = "estimate"),
    dplyr::select(observed, "protein_Id", "expected_diff"),
    by = "protein_Id"
  )
  expect_equal(comparison$diff_limma, comparison$expected_diff, tolerance = 1e-8)
})

test_that("ContrastsLimma get_plotter works", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)
  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_limma <- ContrastsLimma$new(mod, Contr)

  pl <- contr_limma$get_plotter()
  expect_true(inherits(pl, "ContrastsPlotter"))
})

test_that("ContrastsLimma to_wide works", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)
  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_limma <- ContrastsLimma$new(mod, Contr)

  wide <- contr_limma$to_wide()
  expect_true(is.data.frame(wide))
  expect_true(ncol(wide) > 2)
})

test_that("merge_contrasts_results works with ContrastsLimma", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.3)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)
  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_limma <- ContrastsLimma$new(mod, Contr)

  imp <- ContrastsLMImputeFacade$new(lProt, "~ group_", Contr)$contrast

  merged <- prolfqua::merge_contrasts_results(contr_limma, imp)
  expect_true(inherits(merged, "ContrastsTable"))
  # limma cannot estimate a protein without group A observations; the imputed lm analysis adds it
  merged_contrasts <- merged$get_contrasts()
  expect_equal(nrow(merged_contrasts), dplyr::n_distinct(lProt$data_long()$protein_Id))
  n_limma_missing <- sum(is.na(contr_limma$get_contrasts()$statistic))
  expect_equal(sum(merged_contrasts$model_name == imp$model_name), n_limma_missing)
  expect_equal(last_step_args(merged)$n_added, n_limma_missing)
})

test_that("ContrastsLimma works with multiple contrasts", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma(lProt, strat)

  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl", "B_vs_Ctrl" = "group_B - group_Ctrl", "A_vs_B" = "group_A - group_B")
  contr_limma <- ContrastsLimma$new(mod, Contr)
  res <- contr_limma$get_contrasts()

  expect_equal(length(unique(res$contrast)), 3)
  # Each contrast should have the same number of proteins
  n_per_contrast <- table(res$contrast)
  expect_true(length(unique(n_per_contrast)) == 1)
})

test_that("build_model_limma passes weights from column name", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  # Add a weight column to the underlying data (per-sample weights)
  withr::local_seed(42)
  sample_ids <- unique(lProt$data_long()$sampleName)
  wt_map <- stats::setNames(runif(length(sample_ids), 0.1, 1.0), sample_ids)
  lProt <- lProt$with_data(
    lProt$data_long() |> dplyr::mutate(sample_weight = wt_map[sampleName])
  )

  # Fit with weights
  strat_wt <- strategy_limma("transformedIntensity ~ group_", weights = "sample_weight")
  mod_wt <- build_model_limma(lProt, strat_wt)

  # Fit without weights
  strat_nw <- strategy_limma("transformedIntensity ~ group_")
  mod_nw <- build_model_limma(lProt, strat_nw)

  # Both should produce valid ModelLimma objects

  expect_true(inherits(mod_wt, "ModelLimma"))
  expect_true(inherits(mod_nw, "ModelLimma"))

  # Contrasts should work with weighted model
  Contr <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  contr_wt <- ContrastsLimma$new(mod_wt, Contr)
  res_wt <- contr_wt$get_contrasts()
  expect_true(is.data.frame(res_wt))
  expect_true(all(c("estimate", "FDR", "p.value", "statistic") %in% colnames(res_wt)))

  contr_nw <- ContrastsLimma$new(mod_nw, Contr)
  res_nw <- contr_nw$get_contrasts()

  # Results should differ (weights are non-uniform)
  merged <- dplyr::inner_join(
    dplyr::select(res_wt, protein_Id, p_wt = p.value),
    dplyr::select(res_nw, protein_Id, p_nw = p.value),
    by = "protein_Id"
  )
  expect_false(all(abs(merged$p_wt - merged$p_nw) < 1e-10))
})

test_that("ContrastsLimma works with 2-factor design", {
  dd <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 30, with_missing = FALSE)
  lProt <- prolfqua::LFQData$new(dd$data, dd$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ Treatment + Background")
  mod <- build_model_limma(lProt, strat)

  Contr <- c("A_vs_B" = "TreatmentA - TreatmentB", "X_vs_Z" = "BackgroundX - BackgroundZ")
  contr_limma <- ContrastsLimma$new(mod, Contr)
  res <- contr_limma$get_contrasts()

  expect_equal(length(unique(res$contrast)), 2)
  expect_true(all(c("estimate", "FDR", "p.value") %in% colnames(res)))
})


# --- build_model_limma_impute tests ---

test_that("build_model_limma_impute recovers failed proteins", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  strat <- strategy_limma("transformedIntensity ~ group_")

  mod_na <- build_model_limma(lfqdata, strat)
  mod_imp <- build_model_limma_impute(lfqdata, strat)

  na_count_plain <- sum(rowSums(is.na(mod_na$fit$coefficients)) > 0)
  na_count_imputed <- sum(rowSums(is.na(mod_imp$fit$coefficients)) > 0)

  # Imputed model should have fewer (ideally zero) NA coefficient rows

  expect_true(na_count_imputed < na_count_plain || na_count_plain == 0)
  expect_equal(na_count_imputed, 0)
})

test_that("build_model_limma_impute leaves observed values below the LOD unchanged", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5, seed = 42)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  strat <- strategy_limma("transformedIntensity ~ group_")

  plain <- build_model_limma(lfqdata, strat)
  lod <- stats::median(plain$E, na.rm = TRUE)
  mod_imp <- build_model_limma_impute(lfqdata, strat, lod = lod)

  refit <- rowSums(is.na(plain$fit$coefficients)) > 0
  observed_refit <- mod_imp$observed & refit
  expect_gt(sum(plain$E[observed_refit] < lod), 0)
  expect_equal(mod_imp$E[observed_refit], plain$E[observed_refit])
})

test_that("ContrastsLimmaImputeFacade end-to-end", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- ContrastsLimmaImputeFacade$new(lfqdata, "~ group_", contrasts)
  res <- fa$get_contrasts()
  # imputation gives every protein an estimate
  n_proteins <- dplyr::n_distinct(lfqdata$data_long()$protein_Id)
  expect_equal(nrow(res), n_proteins)
  expect_true(all(c("estimate", "FDR", "p.value", "statistic") %in% colnames(res)))

  # get_plotter returns a ContrastsPlotter
  pl <- fa$get_plotter()
  expect_true(inherits(pl, "ContrastsPlotter"))

  # to_wide works
  wide <- fa$to_wide()
  expect_equal(nrow(wide), n_proteins)
})

test_that("limma_impute fold changes match plain limma for non-imputed proteins", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.3)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa_plain <- ContrastsLimmaFacade$new(lfqdata, "~ group_", contrasts)
  fa_imp <- ContrastsLimmaImputeFacade$new(lfqdata, "~ group_", contrasts)

  res_plain <- fa_plain$get_contrasts()
  res_imp <- fa_imp$get_contrasts()

  # Imputed should have at least as many rows
  expect_true(nrow(res_imp) >= nrow(res_plain))

  # Fold changes for shared proteins should correlate highly
  merged <- dplyr::inner_join(
    dplyr::select(res_plain, protein_Id, diff_plain = estimate),
    dplyr::select(res_imp, protein_Id, diff_imp = estimate),
    by = "protein_Id"
  )
  if (nrow(merged) >= 3) {
    expect_true(cor(merged$diff_plain, merged$diff_imp, use = "complete.obs") > 0.95)
  }
})

test_that("build_contrast_analysis dispatches limma_impute", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 20, weight_missing = 0.3)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- prolfqua::build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "limma_impute")
  expect_true(inherits(fa, "ContrastsLimmaImputeFacade"))
  res <- fa$get_contrasts()
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
})

test_that("df_method borrowed works for limma_impute", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- ContrastsLimmaImputeFacade$new(
    lfqdata,
    "~ group_",
    contrasts,
    df_method = "borrowed"
  )
  res <- fa$get_contrasts()
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
})

test_that("df correction: imputed proteins do not use inflated df", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  strat <- strategy_limma("transformedIntensity ~ group_")

  mod_na <- build_model_limma(lfqdata, strat)
  mod_imp <- build_model_limma_impute(lfqdata, strat)

  # Identify which proteins were imputed (had NA coefficients in plain fit)
  failed <- which(rowSums(is.na(mod_na$fit$coefficients)) > 0)

  if (length(failed) > 0) {
    p <- ncol(mod_imp$fit$coefficients)
    wide <- lfqdata$data_wide(as.matrix = TRUE)
    n_observed <- rowSums(!is.na(wide$data))
    max_df_full <- ncol(wide$data) - p

    # Imputed proteins should have df < max possible (not counting imputed as real)
    imputed_df <- mod_imp$fit$df.residual[failed]
    expect_true(all(imputed_df <= max_df_full))
    # df should be based on n_observed, not n_total
    expected_df <- pmax(n_observed[failed] - p, 1)
    expect_equal(unname(imputed_df), unname(expected_df))
  }
})


# ---- limma_voom tests ----

test_that("build_model_limma_voom returns ModelLimma", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 20)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")

  strat <- strategy_limma("transformedIntensity ~ group_")
  mod <- build_model_limma_voom(lProt, strat)

  expect_true(inherits(mod, "ModelLimma"))
  expect_true(inherits(mod, "ModelInterface"))
  # one fit row and one row of vooma weights per protein
  expect_s4_class(mod$fit, "MArrayLM")
  expect_equal(dim(mod$fit$coefficients), c(20L, 3L))
  expect_equal(dim(mod$weights), c(20L, dplyr::n_distinct(lProt$data_long()[[lProt$sample_name()]])))
  expect_equal(names(stats::coef(mod$dummy_model)), colnames(mod$fit$coefficients))
})

# complete protein data and the limma::vooma() pipeline that the voom backends must reproduce
vooma_reference <- function() {
  sim <- prolfqua::sim_lfq_data(
    n_proteins = 200,
    weight_missing = 0,
    with_missing = FALSE,
    seed = 5
  )
  lfqdata <- prolfqua::LFQData$new(sim$data, sim$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  wide <- lfqdata$data_wide(as.matrix = TRUE)
  design <- stats::model.matrix(~group_, data = wide$annotation)
  voom <- limma::vooma(wide$data, design, span = 0.5)
  fit <- limma::lmFit(voom, design)
  # A - Ctrl with A as the intercept level
  contrast_matrix <- matrix(c(0, 0, -1), ncol = 1, dimnames = list(colnames(design), "A_vs_Ctrl"))
  top <- limma::topTable(
    limma::eBayes(limma::contrasts.fit(fit, contrast_matrix)),
    number = Inf,
    sort.by = "none"
  )
  list(sim = sim, lfqdata = lfqdata, design = design, voom = voom, fit = fit, top = top)
}

test_that("limma_voom and limma_voom_impute equal limma::vooma() on complete data", {
  ref <- vooma_reference()
  expect_identical(colnames(ref$design), c("(Intercept)", "group_B", "group_Ctrl"))
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  for (facade in list(ContrastsLimmaVoomFacade, ContrastsLimmaVoomImputeFacade)) {
    fa <- facade$new(ref$lfqdata, "~ group_", contrasts, weights = NULL)
    expect_equal(unname(fa$model$weights), unname(ref$voom$weights))
    expect_equal(unname(fa$model$fit$stdev.unscaled), unname(ref$fit$stdev.unscaled))
    res <- fa$get_contrasts()
    expect_equal(res$estimate, ref$top[res$protein_Id, "logFC"])
    expect_equal(res$p.value, ref$top[res$protein_Id, "P.Value"])
  }
})

test_that("deqms_voom fits with the limma::vooma() weights", {
  ref <- vooma_reference()
  fa <- prolfqua::build_contrast_analysis(
    ref$lfqdata,
    "~ group_",
    c("A_vs_Ctrl" = "group_A - group_Ctrl"),
    method = "deqms_voom"
  )
  expect_equal(unname(fa$model$weights), unname(ref$voom$weights))
  expect_equal(unname(fa$model$fit$stdev.unscaled), unname(ref$fit$stdev.unscaled))
})

test_that("vooma weights change p-values but not one-factor fold changes", {
  ref <- vooma_reference()
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  res_limma <- ContrastsLimmaFacade$new(ref$lfqdata, "~ group_", contrasts, weights = NULL)$get_contrasts()
  res_voom <- ContrastsLimmaVoomFacade$new(ref$lfqdata, "~ group_", contrasts, weights = NULL)$get_contrasts()
  res_voom <- res_voom[match(res_limma$protein_Id, res_voom$protein_Id), ]

  # all samples of a group share one weight, so the group means stay unweighted means
  expect_equal(res_voom$estimate, res_limma$estimate)
  expect_gt(max(abs(res_voom$p.value - res_limma$p.value)), 1e-3)
})

test_that("build_contrast_analysis dispatches limma_voom", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 20)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- prolfqua::build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "limma_voom")
  expect_true(inherits(fa, "ContrastsLimmaVoomFacade"))
  res <- fa$get_contrasts()
  # every protein is observed in groups A and Ctrl
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
  expect_equal(unique(res$model_name), "limma_voom")
})

test_that("build_contrast_analysis dispatches limma_voom_impute", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- prolfqua::build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "limma_voom_impute")
  expect_true(inherits(fa, "ContrastsLimmaVoomImputeFacade"))
  res <- fa$get_contrasts()
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
  expect_equal(unique(res$model_name), "limma_voom_impute")
})

test_that("limma_voom_impute recovers more proteins than limma_voom", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa_voom <- ContrastsLimmaVoomFacade$new(lfqdata, "~ group_", contrasts)
  fa_voom_imp <- ContrastsLimmaVoomImputeFacade$new(lfqdata, "~ group_", contrasts)

  res_voom <- fa_voom$get_contrasts()
  res_imp <- fa_voom_imp$get_contrasts()

  expect_true(nrow(res_imp) >= nrow(res_voom))
})

test_that("build_contrast_analysis dispatches deqms_voom", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- prolfqua::build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "deqms_voom")
  expect_true(inherits(fa, "ContrastsDEqMSVoomFacade"))
  expect_no_warning(res <- fa$get_contrasts())
  # one row per protein that can estimate the contrast; get_missing() lists the others (an empty group)
  expect_equal(nrow(res) + nrow(fa$get_missing()), 30)
  expect_false(anyNA(res$estimate))
  expect_equal(unique(res$model_name), "deqms_voom")
  # proteins without residual degrees of freedom get NA p-values, all others finite ones
  no_df <- res$df.unmoderated == 0
  expect_true(all(is.na(res$p.value[no_df])))
  expect_true(all(is.finite(res$p.value[!no_df])))
})

test_that("limma_voom external weights (nr_children) act as relative precisions", {
  ref <- vooma_reference()
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
  res_none <- ContrastsLimmaVoomFacade$new(ref$lfqdata, "~ group_", contrasts, weights = NULL)$get_contrasts()

  # a constant weight rescales the preliminary residual variance and the trend by the same factor
  constant <- ref$sim
  constant$data[[ref$lfqdata$nr_children_col()]] <- 3
  lfq_constant <- prolfqua::LFQData$new(constant$data, constant$config)
  lfq_constant <- lfq_constant$rename_response("transformedIntensity")
  res_constant <- ContrastsLimmaVoomFacade$new(lfq_constant, "~ group_", contrasts)$get_contrasts()
  res_constant <- res_constant[match(res_none$protein_Id, res_constant$protein_Id), ]
  expect_equal(res_constant$p.value, res_none$p.value)

  # varying peptide counts per protein and sample change the fit
  res_counts <- ContrastsLimmaVoomFacade$new(ref$lfqdata, "~ group_", contrasts)$get_contrasts()
  res_counts <- res_counts[match(res_none$protein_Id, res_counts$protein_Id), ]
  expect_gt(max(abs(res_counts$p.value - res_none$p.value)), 1e-3)
})


test_that("limma_impute flags LOD-rescued proteins via estimate_type", {
  # Same fixture as the lm_impute regression test in test-ImputeModel.R;
  # weight_missing = 0.5 guarantees some proteins have NA limma
  # coefficients, which build_model_limma_impute then refits at LOD.
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5, seed = 42)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  # Plain limma: no refit protein, model_name is the facade key, all observed.
  fa_plain <- ContrastsLimmaFacade$new(lfqdata, "~ group_", contrasts)
  res_plain <- fa_plain$get_contrasts()
  expect_setequal(unique(res_plain$model_name), "limma")
  expect_setequal(unique(res_plain$estimate_type), "observed")
  expect_false(any(fa_plain$model$imputed))

  # limma_impute: model_name is the facade key; refit proteins are flagged
  # in estimate_type as "lod_imputed".
  fa_imp <- ContrastsLimmaImputeFacade$new(lfqdata, "~ group_", contrasts)
  expect_true(any(fa_imp$model$imputed))
  res_imp <- fa_imp$get_contrasts()
  expect_setequal(unique(res_imp$model_name), "limma_impute")
  expect_setequal(unique(res_imp$estimate_type), c("observed", "lod_imputed"))
  # one row per refit protein, and we asked for one contrast
  expect_equal(sum(res_imp$estimate_type == "lod_imputed"), sum(fa_imp$model$imputed))
})


test_that("limma_voom_impute also flags LOD-rescued proteins", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 50, weight_missing = 0.5, seed = 42)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

  fa <- ContrastsLimmaVoomImputeFacade$new(lfqdata, "~ group_", contrasts)
  expect_true(any(fa$model$imputed))
  res <- fa$get_contrasts()
  expect_setequal(unique(res$model_name), "limma_voom_impute")
  expect_true("lod_imputed" %in% res$estimate_type)
})

test_that("limma_voom_impute returns an ordinary fit when no rows fail", {
  istar <- prolfqua::sim_lfq_data(
    n_proteins = 30,
    weight_missing = 0,
    seed = 42
  )
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  strategy <- strategy_limma(
    "transformedIntensity ~ group_"
  )

  model <- build_model_limma_voom_impute(
    lfqdata,
    strategy
  )

  expect_s3_class(model, "ModelLimma")
  expect_false(any(model$imputed))
  expect_false(anyNA(model$fit$coefficients))
})

test_that("limma_voom_impute supports borrowed residual degrees of freedom", {
  istar <- prolfqua::sim_lfq_data(
    n_proteins = 50,
    weight_missing = 0.5,
    seed = 42
  )
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  lfqdata <- lfqdata$rename_response("transformedIntensity")
  strategy <- strategy_limma(
    "transformedIntensity ~ group_"
  )

  model <- build_model_limma_voom_impute(
    lfqdata,
    strategy,
    df_method = "borrowed"
  )
  expect_true(any(model$imputed))
  expect_length(
    unique(model$fit$df.residual[model$imputed]),
    1
  )
})

test_that("matrix models retain the inputs and weights used for their coefficients", {
  sim <- sim_lfq_data(n_proteins = 20, weight_missing = 0, seed = 42)
  lfq <- LFQData$new(sim$data, sim$config)
  for (method in c("limma", "limma_voom")) {
    facade <- build_contrast_analysis(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method)
    model <- facade$model
    refit <- limma::lmFit(model$E, model$fit$design, weights = model$weights)
    expect_equal(refit$coefficients, model$fit$coefficients)
    expect_equal(unname(rowSums(model$observed)), rep(ncol(model$E), nrow(model$E)))
    expect_equal(model$annotation[[lfq$sample_name()]], colnames(model$E))
    expect_equal(model$formula, stats::as.formula(paste(lfq$response(), "~ group_")))
  }
})

test_that("limma imputation retains rescued responses and the original observation mask", {
  sim <- sim_lfq_data(n_proteins = 20, weight_missing = 0, seed = 42)
  lfq <- LFQData$new(sim$data, sim$config)
  dat <- lfq$data_long()
  protein <- unique(dat$protein_Id)[1]
  lfq <- lfq$with_data(dat[!(dat$protein_Id == protein & dat$group_ == "A"), ])
  original <- lfq$data_wide(as.matrix = TRUE)$data
  for (method in c("limma_impute", "limma_voom_impute")) {
    facade <- build_contrast_analysis(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method)
    model <- facade$model
    row <- which(model$rowdata$protein_Id == protein)
    expect_equal(model$observed, is.finite(original))
    expect_equal(model$E[-row, ], original[-row, ])
    expect_true(all(is.finite(model$E[row, ])))
    refit <- limma::lmFit(model$E, model$fit$design, weights = model$weights)
    expect_equal(refit$coefficients, model$fit$coefficients)
  }
})

test_that("facades retain a snapshot independent of the caller", {
  sim <- sim_lfq_data(n_proteins = 10, weight_missing = 0, seed = 42)
  lfq <- LFQData$new(sim$data, sim$config)
  facade <- build_contrast_analysis(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"))
  before <- facade$.lfqdata$data_long()
  dat <- lfq$data_long()
  dat[[lfq$response()]] <- dat[[lfq$response()]] + 100
  lfq <- lfq$with_data(dat)
  config <- lfq$get_config()
  config$sample_name <- "changed"
  expect_equal(facade$.lfqdata$data_long(), before)
  expect_false(identical(facade$.lfqdata$sample_name(), "changed"))
})

test_that("build_model_limma weights from a matrix or an annotation column equal limma::lmFit", {
  istar <- prolfqua::sim_lfq_data(n_proteins = 30, weight_missing = 0, seed = 5)
  lProt <- prolfqua::LFQData$new(istar$data, istar$config)
  lProt <- lProt$rename_response("transformedIntensity")
  wide <- lProt$data_wide(as.matrix = TRUE)
  design <- model.matrix(~group_, data = wide$annotation)

  # observation weights as a matrix
  W <- matrix(
    withr::with_seed(1, stats::runif(length(wide$data), 0.2, 1)),
    nrow = nrow(wide$data),
    dimnames = dimnames(wide$data)
  )
  mod <- build_model_limma(lProt, strategy_limma("transformedIntensity ~ group_", weights = W))
  ref <- limma::lmFit(wide$data, design, weights = W)
  expect_equal(unname(mod$fit$coefficients), unname(ref$coefficients))
  expect_equal(unname(mod$fit$stdev.unscaled), unname(ref$stdev.unscaled))

  # per-sample weights from a column of the sample annotation
  w_sample <- stats::setNames(
    withr::with_seed(2, stats::runif(nrow(wide$annotation), 0.2, 1)),
    wide$annotation$sampleName
  )
  data <- lProt$data_long()
  data$sample_weight <- w_sample[data$sampleName]
  config <- lProt$get_config()$clone(deep = TRUE)
  config$factors[["sample_weight"]] <- "sample_weight"
  lw <- LFQData$new(data, config)
  wide_w <- lw$data_wide(as.matrix = TRUE)
  expect_true("sample_weight" %in% colnames(wide_w$annotation))
  mod_w <- build_model_limma(lw, strategy_limma("transformedIntensity ~ group_", weights = "sample_weight"))
  ref_w <- limma::lmFit(
    wide_w$data,
    model.matrix(~group_, data = wide_w$annotation),
    weights = wide_w$annotation$sample_weight
  )
  expect_equal(unname(mod_w$fit$coefficients), unname(ref_w$coefficients))
  expect_equal(unname(mod_w$fit$stdev.unscaled), unname(ref_w$stdev.unscaled))
})

# --- proteins with an empty group or cell: only the estimable contrasts, equal to the observed means ---

# Differences and get_missing() contrasts of one protein, for one method
protein_contrasts <- function(lfq, modelstr, contrasts, method, protein) {
  fa <- suppressMessages(prolfqua::build_contrast_analysis(lfq, modelstr, contrasts, method = method))
  # deqms_voom's variance-by-count loess warns on these small simulations
  res <- suppressWarnings(suppressMessages(fa$get_contrasts()))
  res <- res[res$protein_Id == protein, ]
  missing <- suppressWarnings(suppressMessages(fa$get_missing()))
  list(
    estimate = stats::setNames(res$estimate, res$contrast),
    missing = sort(missing$contrast[missing$protein_Id == protein])
  )
}

one_factor_contrasts <- c(
  A_vs_Ctrl = "group_A - group_Ctrl",
  B_vs_Ctrl = "group_B - group_Ctrl",
  B_vs_A = "group_B - group_A"
)

test_that("a protein without its reference group gets only its estimable contrasts in every method", {
  sim <- prolfqua::sim_lfq_data(n_proteins = 40, weight_missing = 0, seed = 1)
  protein <- sort(unique(sim$data$protein_Id))[1]
  data <- sim$data[!(sim$data$protein_Id == protein & sim$data$group_ == "A"), ]
  lfq <- prolfqua::LFQData$new(data, sim$config)
  observed <- data[data$protein_Id == protein, ]
  means <- tapply(observed$abundance, observed$group_, mean)

  for (method in c("lm", "limma", "limma_voom", "deqms_voom")) {
    res <- protein_contrasts(lfq, "~ group_", one_factor_contrasts, method, protein)
    expect_equal(res$estimate, c(B_vs_Ctrl = unname(means["B"] - means["Ctrl"])), info = method)
    expect_equal(res$missing, c("A_vs_Ctrl", "B_vs_A"), info = method)
  }
})

test_that("a protein without a non-reference group gets only its estimable contrasts in every method", {
  sim <- prolfqua::sim_lfq_data(n_proteins = 40, weight_missing = 0, seed = 1)
  protein <- sort(unique(sim$data$protein_Id))[1]
  data <- sim$data[!(sim$data$protein_Id == protein & sim$data$group_ == "Ctrl"), ]
  lfq <- prolfqua::LFQData$new(data, sim$config)
  observed <- data[data$protein_Id == protein, ]
  means <- tapply(observed$abundance, observed$group_, mean)

  for (method in c("lm", "limma", "limma_voom", "deqms_voom")) {
    res <- protein_contrasts(lfq, "~ group_", one_factor_contrasts, method, protein)
    expect_equal(res$estimate, c(B_vs_A = unname(means["B"] - means["A"])), info = method)
    expect_equal(res$missing, c("A_vs_Ctrl", "B_vs_Ctrl"), info = method)
  }
})

test_that("a 2x2 protein without its reference cell gets the estimable cell contrasts in every method", {
  sim <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 30, with_missing = FALSE)
  protein <- sort(unique(sim$data$protein_Id))[1]
  data <- sim$data[!(sim$data$protein_Id == protein & sim$data$Treatment == "A" & sim$data$Background == "X"), ]
  lfq <- prolfqua::LFQData$new(data, sim$config)
  observed <- data[data$protein_Id == protein, ]
  cells <- tapply(observed$abundance, paste0(observed$Treatment, observed$Background), mean)
  contrasts <- c(
    background_in_A = "`TreatmentA:BackgroundZ` - `TreatmentA:BackgroundX`",
    background_in_B = "`TreatmentB:BackgroundZ` - `TreatmentB:BackgroundX`",
    treatment_in_Z = "`TreatmentB:BackgroundZ` - `TreatmentA:BackgroundZ`",
    treatment = "TreatmentB - TreatmentA"
  )
  expected <- c(
    background_in_B = unname(cells["BZ"] - cells["BX"]),
    treatment_in_Z = unname(cells["BZ"] - cells["AZ"])
  )

  for (method in c("lm", "limma", "limma_voom", "deqms_voom")) {
    res <- protein_contrasts(lfq, "~ Treatment * Background", contrasts, method, protein)
    expect_setequal(names(res$estimate), names(expected))
    expect_equal(res$estimate[names(expected)], expected, info = method)
    # AX is empty, and the main effect averages over it
    expect_equal(res$missing, c("background_in_A", "treatment"), info = method)
  }
})

test_that("limma contrasts and their unmoderated standard errors equal lm's for proteins with missing values", {
  sim <- prolfqua::sim_lfq_data(n_proteins = 100, weight_missing = 0.3, seed = 2)
  lfq <- prolfqua::LFQData$new(sim$data, sim$config)
  fit <- function(method) {
    fa <- suppressMessages(prolfqua::build_contrast_analysis(lfq, "~ group_", one_factor_contrasts, method = method))
    suppressMessages(suppressWarnings(fa$get_contrasts()))
  }
  res_limma <- fit("limma")
  res_lm <- fit("lm")
  joined <- dplyr::inner_join(res_limma, res_lm, by = c("protein_Id", "contrast"), suffix = c(".limma", ".lm"))
  # both report the same protein and contrast pairs
  expect_equal(nrow(joined), nrow(res_limma))
  expect_equal(nrow(joined), nrow(res_lm))
  # the comparison covers proteins with missing values, where contrasts.fit() standard errors are approximate
  long <- lfq$data_long()
  with_missing <- unique(long$protein_Id[is.na(long[[lfq$response()]])])
  expect_gt(sum(joined$protein_Id %in% with_missing), 20)
  expect_equal(joined$estimate.limma, joined$estimate.lm)
  expect_equal(unname(joined$std.error.unmoderated.limma), joined$std.error.unmoderated.lm)
  expect_equal(joined$df.unmoderated.limma, joined$df.unmoderated.lm)
})

test_that("limma linear functions do not depend on the data of one protein when no protein is complete", {
  withr::local_options(prolfqua.verbose = FALSE)
  sim <- sim_lfq_data(n_proteins = 20, with_missing = FALSE, seed = 3)
  lfq <- LFQData$new(sim$data, sim$config)
  ids <- lfq$data_wide()$rowdata$protein_Id
  data <- lfq$data_long()
  response <- lfq$response()
  # the first protein misses group B; every other one misses 4 values spread over the groups
  data[[response]][data$protein_Id == ids[1] & data$group_ == "B"] <- NA
  spread <- data$protein_Id != ids[1] & data$sampleName %in% c("A_V1", "B_V2", "Ctrl_V3", "Ctrl_V4")
  data[[response]][spread] <- NA
  lfq <- LFQData$new(data, lfq$get_config())
  contrasts <- c(B_vs_Ctrl = "group_B - group_Ctrl")
  limma <- build_contrast_analysis(lfq, "~ group_", contrasts, method = "limma")$get_contrasts()
  lm <- suppressMessages(build_contrast_analysis(lfq, "~ group_", contrasts, method = "lm"))$get_contrasts()
  # the dummy model came from the first protein, which has no B level: B_vs_Ctrl was not computed
  expect_setequal(limma$protein_Id, ids[-1])
  expect_equal(limma$estimate[match(lm$protein_Id, limma$protein_Id)], lm$estimate)
})

test_that("the vooma trend is fitted on the proteins that have a residual standard deviation", {
  withr::local_seed(1)
  group <- rep(c("a", "b"), each = 4)
  design <- stats::model.matrix(~group)
  expression <- matrix(stats::rnorm(400 * 8, 20, 1), 400, 8)
  # one value per group: no residual degrees of freedom, sigma NA
  expression[1:10, c(2, 3, 4, 6, 7, 8)] <- NA
  fit <- .fit_vooma(expression, design, weights = NULL, span = 0.5, plot = FALSE)
  preliminary <- limma::lmFit(expression, design)
  finite <- is.finite(preliminary$sigma)
  trend <- stats::approxfun(
    stats::lowess(preliminary$Amean[finite], sqrt(preliminary$sigma[finite]), f = 0.5),
    rule = 2,
    ties = list("ordered", mean)
  )
  coefficients <- preliminary$coefficients
  coefficients[is.na(coefficients)] <- 0
  expected <- 1 / trend(coefficients %*% t(design))^4
  # the NA standard deviations entered the lowess, which bent the trend and left NA in it
  expect_equal(unname(fit$weights), unname(matrix(expected, nrow(expression))))
})

test_that("limma group means and their intervals come from each protein's own observed, weighted rows", {
  withr::local_options(prolfqua.verbose = FALSE)
  sim <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5, seed = 4)
  lfq <- LFQData$new(sim$data, sim$config)
  facade <- build_contrast_analysis(lfq, "~ group_", c(A_vs_Ctrl = "group_A - group_Ctrl"), method = "limma")
  model <- facade$model
  data <- lfq$data_long()
  counts <- dplyr::summarise(data, n_obs = sum(!is.na(abundance)), .by = "protein_Id")
  protein <- counts$protein_Id[counts$n_obs < max(counts$n_obs) & counts$n_obs > 9][1]
  means <- .model_group_means(model, protein)
  rows <- data[data$protein_Id == protein & !is.na(data$abundance), ]
  fit <- limma::eBayes(model$fit, trend = model$trend, robust = model$robust)
  i <- which(model$rowdata$protein_Id == protein)
  for (g in unique(rows$group_)) {
    weight <- sum(rows$nrPeptides[rows$group_ == g])
    expected <- stats::qt(0.975, fit$df.total[i]) * sqrt(fit$s2.post[i]) / sqrt(weight)
    mean_row <- means[means$group == paste0("group_", g), ]
    # contrasts.fit used one coefficient correlation for all proteins
    expect_equal((mean_row$conf.high - mean_row$conf.low) / 2, expected, tolerance = 1e-8)
  }
})

test_that(".batched_linfct_sd equals the per-protein QR and flags a protein without a group", {
  design <- stats::model.matrix(~g, data.frame(g = factor(rep(c("a", "b", "c"), each = 3))))
  withr::local_seed(1)
  weights <- matrix(stats::runif(18, 0.5, 2), 2, 9)
  weights[2, 4:6] <- 0
  linfct <- rbind(c(0, 1, 0), c(0, 1, -1), c(1, 0, 0))
  res <- .batched_linfct_sd(weights, design, linfct)
  expect_equal(res$full_rank, c(TRUE, FALSE))
  expect_equal(res$sd[1, ], .linfct_unscaled_sd(linfct, qr(design * sqrt(weights[1, ]))))
})

# 60 proteins, some without a whole group
limma_impute_fixture <- function() {
  sim <- sim_lfq_data(n_proteins = 60, weight_missing = 0.4, seed = 3)
  LFQData$new(sim$data, sim$config)
}

limma_contrast_table <- function(lfq, method, contrasts = c(A_vs_Ctrl = "group_A - group_Ctrl")) {
  suppressMessages(build_contrast_analysis(lfq, "~ group_", contrasts, method))
}

test_that("the imputing limma methods refit single features when two columns identify a feature", {
  lfq <- limma_impute_fixture()
  # the same values as sites of proteins: four sites share a protein
  data <- lfq$data_long()
  feature <- match(data$protein_Id, unique(data$protein_Id)) - 1
  data$site <- paste0("s", feature %% 4)
  data$protein_Id <- sprintf("P%02d", feature %/% 4)
  config <- lfq$get_config()$clone(deep = TRUE)
  config$hierarchy <- list(protein_Id = "protein_Id", site = "site")
  config$hierarchy_depth <- 2
  sites <- LFQData$new(data, config)
  original <- unique(lfq$data_long()$protein_Id)
  for (method in c("limma_impute", "limma_voom_impute")) {
    one_key <- limma_contrast_table(lfq, method)$get_contrasts()
    two_keys <- limma_contrast_table(sites, method)$get_contrasts()
    same <- match(
      4 * as.integer(sub("P", "", two_keys$protein_Id)) + as.integer(sub("s", "", two_keys$site)) + 1,
      match(one_key$protein_Id, original)
    )
    expect_true("lod_imputed" %in% two_keys$estimate_type)
    columns <- c("estimate_type", "estimate", "std.error", "df", "p.value")
    expect_equal(lapply(two_keys[columns], unname), lapply(one_key[same, columns], unname))
  }
})

test_that("a weight column that is no configured value column weights each observation", {
  lfq <- limma_impute_fixture()
  data <- lfq$data_long()
  data$my_weight <- withr::with_seed(1, sample(c(1, 2, 4, 7, 9), nrow(data), TRUE))
  config <- lfq$get_config()$clone(deep = TRUE)
  config$nr_children <- "my_weight"
  for (method in c("limma", "limma_voom", "limma_impute", "limma_voom_impute")) {
    method <- list(name = method, weights = "my_weight")
    expect_equal(
      limma_contrast_table(lfq$with_data(data), method)$get_contrasts(),
      limma_contrast_table(LFQData$new(data, config), method)$get_contrasts()
    )
  }
})

test_that("the imputing limma methods leave out contrasts that no observed value enters", {
  lfq <- limma_impute_fixture()
  data <- lfq$data_long()
  proteins <- unique(data$protein_Id)
  data$abundance[data$protein_Id == proteins[1]] <- NA
  data$abundance[data$protein_Id == proteins[2] & data$group_ != "Ctrl"] <- NA
  contrasts <- c(A_vs_B = "group_A - group_B", A_vs_Ctrl = "group_A - group_Ctrl")
  for (method in c("limma_impute", "limma_voom_impute")) {
    for (weights in list(NULL, "nr_peptides")) {
      if (!is.null(weights)) {
        weights <- lfq$nr_children_col()
      }
      fa <- limma_contrast_table(lfq$with_data(data), list(name = method, weights = weights), contrasts)
      res <- fa$get_contrasts()
      expect_false(proteins[1] %in% res$protein_Id)
      expect_equal(res$contrast[res$protein_Id == proteins[2]], "A_vs_Ctrl")
      missing <- fa$get_missing()
      expect_setequal(missing$contrast[missing$protein_Id == proteins[1]], names(contrasts))
      expect_equal(missing$contrast[missing$protein_Id == proteins[2]], "A_vs_B")
    }
  }
})

test_that("proteins without residual variance stay out of the voom trend and lend no variance", {
  lfq <- limma_impute_fixture()
  data <- lfq$data_long()
  level <- 15 + match(data$protein_Id, unique(data$protein_Id)) / 7 + 0.3 * (data$group_ == "A")
  noiseless <- data
  noiseless$abundance <- level
  expect_warning(
    res <- limma_contrast_table(lfq$with_data(noiseless), "limma_voom")$get_contrasts(),
    class = "prolfqua_zero_variance"
  )
  expect_equal(unname(res$estimate), rep(0.3, nrow(res)))
  expect_true(all(is.na(res$p.value)))

  # half of the proteins noiseless: the others get the results they get without them
  proteins <- unique(data$protein_Id)
  half <- data$protein_Id %in% proteins[1:30]
  data$abundance[half] <- level[half]
  for (method in c("limma_voom", "limma_voom_impute", "limma_impute")) {
    method <- list(name = method)
    if (method$name != "limma_voom") {
      method$lod <- 14
    }
    with_noiseless <- limma_contrast_table(lfq$with_data(data), method)
    alone <- limma_contrast_table(lfq$with_data(data[!half, ]), method)
    # the residual standard deviations, for refit proteins the borrowed one
    sigma <- stats::setNames(with_noiseless$model$fit$sigma, with_noiseless$model$rowdata$protein_Id)
    expect_equal(unname(sigma[alone$model$rowdata$protein_Id]), unname(alone$model$fit$sigma))
    expect_warning(res <- with_noiseless$get_contrasts(), class = "prolfqua_zero_variance")
    others <- res[!res$protein_Id %in% proteins[1:30] & res$estimate_type == "observed", ]
    reference <- alone$get_contrasts()
    columns <- c("protein_Id", "estimate", "std.error", "p.value")
    reference <- reference[reference$estimate_type == "observed", columns]
    expect_equal(lapply(others[columns], unname), lapply(reference, unname))
  }
})

test_that("a protein without any observation stays out of the variance trend", {
  lfq <- limma_impute_fixture()
  data <- lfq$data_long()
  empty <- data$protein_Id == unique(data$protein_Id)[3]
  data$abundance[empty] <- NA
  for (name in c("limma", "limma_voom", "limma_impute", "limma_voom_impute")) {
    method <- list(name = name, trend = TRUE)
    if (endsWith(name, "impute")) {
      method$lod <- 14
    }
    with_empty <- limma_contrast_table(lfq$with_data(data), method)
    alone <- limma_contrast_table(lfq$with_data(data[!empty, ]), method)
    # tau, the spread of the values near the LOD, counts all proteins; compare the proteins without refit
    observed <- function(fa) {
      res <- fa$get_contrasts()
      lapply(res[res$estimate_type == "observed", c("protein_Id", "estimate", "std.error", "df", "p.value")], unname)
    }
    expect_equal(observed(with_empty), observed(alone))
    for (accessor in list(.model_coef, .model_vcov)) {
      table <- accessor(with_empty$model)
      expect_equal(as.data.frame(table[!is.na(table[[ncol(table)]]), ]), as.data.frame(accessor(alone$model)))
    }
    protein <- alone$model$rowdata$protein_Id[1]
    expect_equal(.model_group_means(with_empty$model, protein), .model_group_means(alone$model, protein))
  }
})
