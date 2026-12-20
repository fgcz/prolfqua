## Tests for ContrastsFacades and build_contrast_analysis

# Shared test data (peptide-level, used for lm / limma / ropeca)
make_peptide_lfqdata <- function(n_proteins = 30) {
  istar <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = n_proteins, with_missing = FALSE, seed = 42)

  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  keep <- lfqdata$data_long() |>
    dplyr::group_by(protein_Id) |>
    dplyr::summarise(n_peptides = dplyr::n_distinct(peptide_Id), .groups = "drop") |>
    dplyr::filter(n_peptides > 1)
  lfqdata <- lfqdata$with_data(dplyr::semi_join(lfqdata$data_long(), keep, by = "protein_Id"))
  lfqdata
}

# Protein-level data with nrPeptides (used for deqms)
make_protein_lfqdata <- function(n_proteins = 30) {
  list(lfqdata = protein_lfqdata_fixture(n_proteins))
}

CONTRASTS <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
MODELSTR <- "~ group_"
MODELSTR_LMER <- "~ group_ + (1 | peptide_Id) + (1 | sampleName)"

# Helper: check that a facade has the required interface
check_facade_interface <- function(fa) {
  res <- fa$get_contrasts()
  expect_true(is.data.frame(res))
  # the fixtures are complete: one row per feature and contrast
  n_features <- dplyr::n_distinct(fa$.lfqdata$data_long()[fa$.lfqdata$feature_id()])
  expect_equal(nrow(res), n_features * length(fa$.contrast_names))
  expected_cols <- c("model_name", "estimate_type", "contrast", "estimate", "FDR", "p.value")
  for (col in expected_cols) {
    expect_true(col %in% colnames(res), info = paste("missing column:", col))
  }
  # clean break: the legacy `facade` column is gone; model_name carries identity
  expect_false("facade" %in% colnames(res))
  # get_contrasts must not contain NA diff
  expect_true(!any(is.na(res$estimate)), info = "get_contrasts() must not return NA estimate rows")

  missing <- fa$get_missing()
  expect_true(is.data.frame(missing))
  expect_true("contrast" %in% colnames(missing))

  wide <- fa$to_wide()
  expect_true(is.data.frame(wide))
  expect_equal(nrow(wide), n_features)

  expect_r6_class(fa$get_plotter(), "ContrastsPlotter")
}

# Regression: get_contrasts(), to_wide(), and get_plotter() must all report the
# selected facade key, not the inner model name (e.g. "WaldTest"). lm wraps
# Contrasts -> ContrastsModerated, the same path that previously leaked.
test_that("facade model_name is consistent across get_contrasts/to_wide/get_plotter", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "lm")

  expect_setequal(unique(fa$get_contrasts()$model_name), "lm")

  wide <- fa$to_wide(columns = "model_name")
  wide_modelname <- unique(unlist(wide[grep("^model_name", names(wide))]))
  expect_setequal(wide_modelname, "lm")

  # the plotter's data, read through one of its plots
  expect_setequal(unique(fa$get_plotter()$histogram_diff()$data$model_name), "lm")
})

# ---- ContrastsLimmaFacade ----

test_that("ContrastsLimmaFacade initialises and returns correct structure", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- ContrastsLimmaFacade$new(lfqdata, MODELSTR, CONTRASTS)

  expect_true(inherits(fa, "ContrastsLimmaFacade"))
  expect_r6_class(fa$model, "ModelLimma")
  expect_r6_class(fa$contrast, "ContrastsLimma")
  check_facade_interface(fa)
  expect_true(all(fa$get_contrasts()$model_name == "limma"))
})

# ---- ContrastsLMFacade ----

test_that("ContrastsLMFacade initialises and returns correct structure", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- ContrastsLMFacade$new(lfqdata, MODELSTR, CONTRASTS)

  expect_true(inherits(fa, "ContrastsLMFacade"))
  expect_r6_class(fa$model, "ModelMatrixLM")
  expect_r6_class(fa$contrast, "ContrastsModerated")
  check_facade_interface(fa)
  expect_true(all(fa$get_contrasts()$model_name == "lm"))
})

# ---- ContrastsRLMFacade ----

test_that("ContrastsRLMFacade initialises and returns correct structure", {
  muffle_warnings_matching(rlm_convergence_warning, expr = {
    lfqdata <- make_protein_lfqdata()$lfqdata
    fa <- ContrastsRLMFacade$new(lfqdata, MODELSTR, CONTRASTS)

    expect_true(inherits(fa, "ContrastsRLMFacade"))
    expect_r6_class(fa$model, "Model")
    expect_r6_class(fa$contrast, "ContrastsModerated")
    check_facade_interface(fa)
    expect_true(all(fa$get_contrasts()$model_name == "rlm"))
  })
})

# ---- ContrastsLmerNestedFacade ----

test_that("ContrastsLmerNestedFacade initialises and returns correct structure", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  lfqdata <- make_peptide_lfqdata()
  fa <- ContrastsLmerNestedFacade$new(lfqdata, MODELSTR_LMER, CONTRASTS)

  expect_true(inherits(fa, "ContrastsLmerNestedFacade"))
  expect_r6_class(fa$model, "Model")
  expect_r6_class(fa$contrast, "Contrasts")
  check_facade_interface(fa)
  expect_true(all(fa$get_contrasts()$model_name == "lmer_nested"))
})

test_that("lmer_nested reports lmerTest's Satterthwaite tests, without a moderation prior on their df", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  lfqdata <- make_peptide_lfqdata()
  fa <- muffle_warnings_matching(
    ContrastsLmerNestedFacade$new(lfqdata, MODELSTR_LMER, CONTRASTS),
    single_peptide_warning
  )
  result <- fa$get_contrasts()
  fits <- fa$model$model_df[fa$model$model_df$has_model_fit, ]
  for (i in seq_len(min(5, nrow(fits)))) {
    fit <- fits$linear_model[[i]]
    linfct <- fa$contrast$get_linfct()
    expected <- lmerTest::contest(fit, linfct[names(CONTRASTS), names(lme4::fixef(fit)), drop = FALSE], joint = FALSE)
    row <- result[result$protein_Id == fits$protein_Id[i], ]
    # moderation used to add limma's df.prior (about 8000) to the Satterthwaite df
    expect_equal(row$df, expected$df)
    expect_equal(row$p.value, expected[["Pr(>|t|)"]])
  }
})

test_that("ContrastsLmerNestedFacade augments fixed-effects-only modelstr with random effects", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  # Caller passes only the fixed effects "~ group_"; facade derives
  # (1 | <deepest child key>) + (1 | <sample name>) from the LFQData.
  lfqdata <- make_peptide_lfqdata()
  fa_auto <- ContrastsLmerNestedFacade$new(lfqdata, "~ group_", CONTRASTS)
  fa_full <- ContrastsLmerNestedFacade$new(lfqdata, MODELSTR_LMER, CONTRASTS)

  expect_true(inherits(fa_auto$model$model_strategy, "StrategyLmer"))
  # Both formulas should be identical after augmentation.
  expect_equal(
    deparse1(fa_auto$model$model_strategy$formula),
    deparse1(fa_full$model$model_strategy$formula)
  )
  # And the contrast results should match.
  expect_equal(
    fa_auto$get_contrasts()$estimate,
    fa_full$get_contrasts()$estimate
  )
})

# ---- ContrastsDEqMSFacade ----

test_that("ContrastsDEqMSFacade initialises and returns correct structure", {
  obj <- make_protein_lfqdata()
  lfqdata <- obj$lfqdata
  fa <- ContrastsDEqMSFacade$new(lfqdata, MODELSTR, CONTRASTS)

  expect_true(inherits(fa, "ContrastsDEqMSFacade"))
  expect_r6_class(fa$model, "ModelMatrixLM")
  expect_r6_class(fa$contrast, "ContrastsModeratedDEqMS")
  expect_equal(fa$contrast$count_column, "nrPeptides")
  check_facade_interface(fa)
  expect_true(all(fa$get_contrasts()$model_name == "deqms"))
})

# ---- ContrastsROPECANestedFacade ----

test_that("ContrastsROPECANestedFacade initialises and returns correct structure", {
  lfqdata <- make_peptide_lfqdata()
  fa <- ContrastsROPECANestedFacade$new(lfqdata, MODELSTR, CONTRASTS)

  expect_true(inherits(fa, "ContrastsROPECANestedFacade"))
  expect_r6_class(fa$model, "Model")
  expect_r6_class(fa$contrast, "ContrastsROPECA")

  # Facade normalises ROPECA output to standard column names
  check_facade_interface(fa)
  expect_true(all(fa$get_contrasts()$model_name == "ropeca_nested"))

  res <- fa$get_contrasts()
  # Heuristically derived columns should have real values (not all NA)
  expect_true(!all(is.na(res$std.error)))
  expect_true(!all(is.na(res$df)))
  expect_true(!all(is.na(res$sigma)))
  expect_true(!all(is.na(res$conf.low)))
  expect_true(!all(is.na(res$conf.high)))
  # std.error = diff / statistic
  nonzero <- res$statistic != 0 & !is.na(res$statistic)
  expect_equal(res$std.error[nonzero], res$estimate[nonzero] / res$statistic[nonzero])
  # df = number of contributing peptides (positive integers)
  expect_true(all(res$df > 0 & res$df == floor(res$df)))
  # ROPECA raw columns should NOT appear in facade output
  expect_false("beta.based.significance" %in% colnames(res))
  expect_false("FDR.beta.based.significance" %in% colnames(res))
  expect_false("mad.estimate" %in% colnames(res))
  expect_false("n_not_na" %in% colnames(res))
})

# ---- ContrastsROPECAV2NestedFacade ----

test_that("ropecaV2_nested is registered and returns the standard schema", {
  entry <- prolfqua::lookup_facade("ropecaV2_nested")
  expect_equal(entry$class, "ContrastsROPECAV2NestedFacade")
  expect_equal(entry$needs, "nested")

  lfqdata <- make_peptide_lfqdata()
  contrasts <- c(CONTRASTS, "B_vs_Ctrl" = "group_B - group_Ctrl")
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, contrasts, method = "ropecaV2_nested")
  expect_true(inherits(fa, "ContrastsROPECAV2NestedFacade"))
  check_facade_interface(fa)

  res <- fa$get_contrasts()
  expect_true(all(res$model_name == "ropecaV2_nested"))
  expect_setequal(unique(res$contrast), names(contrasts))
  standard <- c("avg_abundance", "statistic", "std.error", "df", "conf.low", "conf.high", "sigma")
  expect_true(all(standard %in% colnames(res)))
  expect_true(all(res$p.value >= 0 & res$p.value <= 1))
  expect_true(fa$contrast$rho >= 0 && fa$contrast$rho <= 0.95)
  expect_false(any(c("n_peptides", "median_z", "rho") %in% colnames(res)))
  expect_true(all(c("n_peptides", "median_z", "rho") %in% colnames(fa$get_contrasts(all = TRUE))))
})

test_that("ropecaV2_nested handles missing values and two-factor contrasts", {
  muffle_warnings_matching(one_group_warning, expr = {
    istar <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 20, weight_missing = 0.8, seed = 11)
    istar$data <- istar$data |>
      dplyr::mutate(
        Treatment = dplyr::if_else(.data$group_ == "B", "B", "A"),
        Background = dplyr::if_else(grepl("_V[34]$", .data$sampleName), "Z", "X")
      )
    istar$config$factors <- list(Treatment = "Treatment", Background = "Background")
    istar$config$factor_depth <- 2
    lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
    contrasts <- c(
      "treatment" = "TreatmentB - TreatmentA",
      "background_in_A" = "`TreatmentA:BackgroundZ` - `TreatmentA:BackgroundX`",
      "background_in_B" = "`TreatmentB:BackgroundZ` - `TreatmentB:BackgroundX`",
      "interaction_effect" = "background_in_B - background_in_A"
    )
    fa <- prolfqua::build_contrast_analysis(lfqdata, "~ Treatment * Background", contrasts, method = "ropecaV2_nested")
    res <- fa$get_contrasts()
    expect_setequal(unique(res$contrast), names(contrasts))
    expect_false(anyNA(res$estimate))
    expect_true(all(res$p.value >= 0 & res$p.value <= 1))
  })
})

# ---- build_contrast_analysis ----

test_that("build_contrast_analysis dispatches to ContrastsLMFacade for method='lm'", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "lm")
  expect_true(inherits(fa, "ContrastsLMFacade"))
  check_facade_interface(fa)
})

test_that("build_contrast_analysis dispatches to ContrastsRLMFacade for method='rlm'", {
  muffle_warnings_matching(rlm_convergence_warning, expr = {
    lfqdata <- make_protein_lfqdata()$lfqdata
    fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "rlm")
    expect_true(inherits(fa, "ContrastsRLMFacade"))
    check_facade_interface(fa)
  })
})

test_that("build_contrast_analysis dispatches to ContrastsLmerNestedFacade for method='lmer_nested'", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  lfqdata <- make_peptide_lfqdata()
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR_LMER, CONTRASTS, method = "lmer_nested")
  expect_true(inherits(fa, "ContrastsLmerNestedFacade"))
  check_facade_interface(fa)
})

test_that("build_contrast_analysis dispatches to ContrastsLimmaFacade for method='limma'", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "limma")
  expect_true(inherits(fa, "ContrastsLimmaFacade"))
  check_facade_interface(fa)
})

test_that("build_contrast_analysis dispatches to ContrastsDEqMSFacade for method='deqms'", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "deqms")
  expect_true(inherits(fa, "ContrastsDEqMSFacade"))
  expect_equal(fa$contrast$count_column, "nrPeptides")
  check_facade_interface(fa)
})

test_that("build_contrast_analysis dispatches to ContrastsROPECANestedFacade for method='ropeca_nested'", {
  lfqdata <- make_peptide_lfqdata()
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "ropeca_nested")
  expect_true(inherits(fa, "ContrastsROPECANestedFacade"))
  res <- fa$get_contrasts()
  expect_true(is.data.frame(res))
  expect_equal(nrow(res), dplyr::n_distinct(lfqdata$data_long()$protein_Id))
  # Standard column names, not ROPECA-specific ones
  expect_true("p.value" %in% colnames(res))
  expect_true("FDR" %in% colnames(res))
  expect_false("beta.based.significance" %in% colnames(res))
})

test_that("firth_nested is not a method", {
  lfqdata <- make_peptide_lfqdata()
  expect_null(prolfqua::lookup_facade("firth_nested"))
  expect_error(
    prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS, method = "firth_nested"),
    class = "prolfqua_error_bad_argument"
  )
})

test_that("detection preparation completes sparse LFQData before encoding missingness", {
  istar <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 20, weight_missing = 1, seed = 2)
  lfqdata <- prolfqua::LFQData$new(istar$data, istar$config)
  response <- lfqdata$response()

  lfq_sparse <- lfqdata$get_copy()
  lfq_sparse <- lfq_sparse$with_data(lfq_sparse$data_long()[!is.na(lfq_sparse$data_long()[[response]]), ])
  expect_setequal(unique(.encode_bin_resp(lfq_sparse)$bin_resp), 1L)

  lfq_missing <- prolfqua:::.prepare_detection_lfqdata(lfq_sparse)
  expect_setequal(unique(lfq_missing$data_long()$bin_resp), c(0L, 1L))
})

test_that("build_contrast_analysis defaults to lm when no method specified", {
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- prolfqua::build_contrast_analysis(lfqdata, MODELSTR, CONTRASTS)
  expect_true(inherits(fa, "ContrastsLMFacade"))
})

test_that("aggregated facades error on peptide-level LFQData", {
  lfqdata <- make_peptide_lfqdata()

  expect_error(
    ContrastsLMFacade$new(lfqdata, MODELSTR, CONTRASTS),
    "requires aggregated LFQData"
  )
  expect_error(
    ContrastsRLMFacade$new(lfqdata, MODELSTR, CONTRASTS),
    "requires aggregated LFQData"
  )
  expect_error(
    ContrastsLimmaFacade$new(lfqdata, MODELSTR, CONTRASTS),
    "requires aggregated LFQData"
  )
  expect_error(
    ContrastsDEqMSFacade$new(lfqdata, MODELSTR, CONTRASTS),
    "requires aggregated LFQData"
  )
})

# ---- get_missing with data that has missingness ----

test_that("get_missing returns non-empty for data with missing groups", {
  # Simulate with missingness so some proteins can't be estimated
  istar <- prolfqua::sim_lfq_data(level = "peptide", n_proteins = 80, seed = 42)

  lfq_peptide <- prolfqua::LFQData$new(istar$data, istar$config)
  aggregator <- lfq_peptide$get_aggregator("medpolish", prefix = "protein")
  lfq_protein <- aggregator$aggregate()

  contrasts2 <- c("A_vs_Ctrl" = "group_A - group_Ctrl", "B_vs_Ctrl" = "group_B - group_Ctrl")

  # the fixture has a protein observed in one group only: its lm fit fails
  fa_lm <- muffle_warnings_matching(ContrastsLMFacade$new(lfq_protein, MODELSTR, contrasts2), one_group_warning)
  fa_limma <- ContrastsLimmaFacade$new(lfq_protein, MODELSTR, contrasts2)

  # lm should have missing proteins (it drops unfittable ones)
  missing_lm <- fa_lm$get_missing()
  expect_true(is.data.frame(missing_lm))
  expect_true("protein_Id" %in% colnames(missing_lm))
  expect_true("contrast" %in% colnames(missing_lm))

  # limma should also have missing proteins (NA diff rows are filtered)
  limma_missing <- fa_limma$get_missing()
  expect_true(is.data.frame(limma_missing))
  expect_true("protein_Id" %in% colnames(limma_missing))

  # limma get_contrasts must have no NA diff
  limma_res <- fa_limma$get_contrasts()
  expect_true(!any(is.na(limma_res$estimate)))

  # get_missing + get_contrasts should cover all input proteins x contrasts
  n_input_proteins <- dplyr::n_distinct(lfq_protein$data_long()$protein_Id)
  n_contrasts <- length(contrasts2)
  for (fa in list(fa_lm, fa_limma)) {
    n_estimated <- nrow(fa$get_contrasts())
    n_missing <- nrow(fa$get_missing())
    expect_equal(n_estimated + n_missing, n_input_proteins * n_contrasts)
  }
})

test_that("get_missing returns empty data.frame when all proteins are estimable", {
  # No missingness - all proteins should be estimable
  lfqdata <- make_protein_lfqdata()$lfqdata
  fa <- ContrastsLMFacade$new(lfqdata, MODELSTR, CONTRASTS)
  missing <- fa$get_missing()
  expect_true(is.data.frame(missing))
  expect_equal(nrow(missing), 0)
})

test_that("nested facades error on aggregated LFQData", {
  lfqdata <- make_protein_lfqdata()$lfqdata

  expect_error(
    ContrastsROPECANestedFacade$new(lfqdata, MODELSTR, CONTRASTS),
    "requires LFQData with additional hierarchy below `feature_id\\(\\)`"
  )
  expect_error(
    ContrastsLmerNestedFacade$new(lfqdata, MODELSTR_LMER, CONTRASTS),
    "requires LFQData with additional hierarchy below `feature_id\\(\\)`"
  )
})

test_that("ContrastsROPECANestedFacade get_contrasts(all = TRUE) appends the ROPECA columns", {
  fa <- ContrastsROPECANestedFacade$new(make_peptide_lfqdata(), MODELSTR, CONTRASTS)
  standard <- colnames(fa$get_contrasts())
  everything <- colnames(fa$get_contrasts(all = TRUE))
  expect_equal(everything[seq_along(standard)], standard)
  expect_gt(length(everything), length(standard))
})

test_that("ContrastsTable$new stores a passed ContrastConfiguration", {
  fa <- ContrastsLMFacade$new(make_protein_lfqdata()$lfqdata, MODELSTR, CONTRASTS)
  cfg <- prolfqua::ContrastConfiguration$new(feature_id = "protein_Id", fdr_col = "FDR")
  tab <- ContrastsTable$new(fa$get_contrasts(), feature_id = "protein_Id", config = cfg)
  expect_identical(tab$get_config(), cfg)
  expect_error(
    ContrastsTable$new(fa$get_contrasts(), config = list()),
    class = "prolfqua_error_bad_argument"
  )
})

test_that("a contrast naming a group without samples is a typed error", {
  lfq <- make_protein_lfqdata()$lfqdata
  lfq <- lfq$with_data(dplyr::filter(lfq$data_long(), .data$group_ != "A"))
  expect_error(
    ContrastsLMFacade$new(lfq, MODELSTR, c(AvsCtrl = "group_A - group_Ctrl")),
    regexp = "group_A",
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    prolfqua::build_contrast_analysis(lfq, MODELSTR, c(AvsCtrl = "group_A - group_Ctrl"), method = "limma"),
    class = "prolfqua_error_bad_argument"
  )
  # contrasts between groups with data still work
  fa <- ContrastsLMFacade$new(lfq, MODELSTR, c(BvsCtrl = "group_B - group_Ctrl"))
  expect_gt(nrow(fa$get_contrasts()), 0)
})

test_that("contrasts that are not group arithmetic are refused when the facade is built", {
  lfq <- make_protein_lfqdata()$lfqdata
  refused <- function(contrasts, regexp) {
    expect_error(
      prolfqua::build_contrast_analysis(lfq, MODELSTR, contrasts, method = "lm"),
      regexp = regexp,
      class = "prolfqua_error_bad_argument"
    )
  }
  refused(c(AvsCtrl = "grp_A - group_Ctrl"), "`grp_A`")
  refused(c(AvsA = "group_A - group_A"), "groups cancel")
  refused(c(AvsCtrl = "group_A - group_Ctrl", none = "AvsCtrl - AvsCtrl"), "contrast `none`")
  refused(c(one = "1"), "name at least one group")
  refused(c(AvsCtrl = "group_A - group_Ctrl + Sys.getpid()"), "`Sys.getpid`")
  refused(c(AvsCtrl = "group_A -"), "valid R expressions")
  fa <- prolfqua::build_contrast_analysis(
    lfq,
    MODELSTR,
    c(AvsCtrl = "group_A - group_Ctrl", half = "AvsCtrl / 2", mean = "(group_A + group_B) / 2 - group_Ctrl"),
    method = "lm"
  )
  res <- fa$get_contrasts()
  expect_equal(
    res$estimate[res$contrast == "half"],
    res$estimate[res$contrast == "AvsCtrl"] / 2,
    tolerance = 1e-12
  )
})

test_that("the firth facade keeps a protein key not named protein_Id", {
  skip_if_not_installed("logistf")
  istar <- prolfqua::sim_lfq_data(n_proteins = 20, weight_missing = 0.5, seed = 42)
  data <- dplyr::rename(istar$data, prot = "protein_Id")
  config <- istar$config$clone(deep = TRUE)
  names(config$hierarchy) <- "prot"
  lfq <- prolfqua::LFQData$new(data, config)
  fa <- ContrastsFirthFacade$new(lfq, MODELSTR, CONTRASTS)
  expect_equal(fa$contrast$feature_id, "prot")
  res <- fa$get_contrasts()
  expect_true("prot" %in% colnames(res))
  expect_false("protein_Id" %in% colnames(res))
})

test_that(".compute_missing keys missing pairs by the configured contrast column", {
  lfq <- make_protein_lfqdata()$lfqdata
  proteins <- unique(lfq$data_long()$protein_Id)
  result <- data.frame(protein_Id = proteins[-1], Bait = "AvsCtrl")
  missing <- prolfqua:::.compute_missing(lfq, "AvsCtrl", result, contrast_col = "Bait")
  expect_equal(colnames(missing), c("protein_Id", "Bait"))
  expect_equal(missing$protein_Id, proteins[1])
})

test_that("facade constructors name their arguments instead of taking ...", {
  for (name in names(list_facades())) {
    entry <- lookup_facade(name)
    if (!identical(entry$package, "prolfqua")) {
      next
    }
    generator <- utils::getFromNamespace(entry$class, "prolfqua")
    expect_false("..." %in% names(formals(generator$public_methods$initialize)), label = entry$class)
  }
  lfq <- make_protein_lfqdata()$lfqdata
  contrasts <- c(AvsCtrl = "group_A - group_Ctrl")
  expect_error(
    build_contrast_analysis(lfq, MODELSTR, contrasts, method = list(name = "lm", trend = TRUE)),
    "`trend`",
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    build_contrast_analysis(lfq, MODELSTR, contrasts, method = list(name = "firth", trend = TRUE)),
    "`trend`",
    class = "prolfqua_error_bad_argument"
  )
})

test_that("limma trend and robust and the rlm controls reach the fit", {
  lfq <- make_protein_lfqdata()$lfqdata
  contrasts <- c(AvsCtrl = "group_A - group_Ctrl")
  default <- build_contrast_analysis(lfq, MODELSTR, contrasts, method = "limma")$get_contrasts()
  trended <- build_contrast_analysis(
    lfq,
    MODELSTR,
    contrasts,
    method = list(name = "limma", trend = TRUE)
  )$get_contrasts()
  expect_false(isTRUE(all.equal(default$p.value, trended$p.value)))
  expect_equal(default$estimate, trended$estimate)
  expect_error(
    build_contrast_analysis(lfq, MODELSTR, contrasts, method = list(name = "rlm", control = list(no_such_control = 1))),
    "no_such_control",
    class = "prolfqua_error_bad_argument"
  )
})

test_that("a method string is shorthand for a list holding only the name", {
  lfq <- make_protein_lfqdata()$lfqdata
  by_string <- build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = "limma")$get_contrasts()
  by_list <- build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = list(name = "limma"))$get_contrasts()
  expect_equal(by_list, by_string)
})

test_that("a parameter the method does not take is refused before fitting", {
  lfq <- make_protein_lfqdata()$lfqdata
  local_mocked_bindings(.build_model_strategy = function(...) stop("fitted"))
  expect_error(
    build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = list(name = "lm", lod = 20)),
    "parameters of method `lm`: `weights`",
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = list(name = "ropeca_nested", weights = NULL)),
    "it takes none",
    class = "prolfqua_error_bad_argument"
  )
  for (malformed in list(list("lm"), list(weights = NULL), list(name = "lm", weights = NULL, weights = "x"))) {
    expect_error(
      build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = malformed),
      "uniquely named parameters",
      class = "prolfqua_error_bad_argument"
    )
  }
})

test_that("the analysis record holds the method with every parameter as resolved", {
  lfq <- make_protein_lfqdata()$lfqdata
  fa <- build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = list(name = "lm_impute", lod = 20))
  method <- utils::tail(settings(fa), 1)$args[[1]]$method
  expect_equal(
    method,
    list(
      name = "lm_impute",
      lod = 20,
      borrow_method = "sigma",
      df_method = "observed",
      weights = lfq$nr_children_col(),
      lod_weight = "rescue"
    )
  )
  default <- build_contrast_analysis(lfq, MODELSTR, CONTRASTS, method = "lm")
  expect_equal(utils::tail(settings(default), 1)$args[[1]]$method, list(name = "lm", weights = lfq$nr_children_col()))
})

test_that("list_facades() lists each method's parameters and defaults", {
  facades <- list_facades()
  expect_equal(facades$lm$params, c(weights = "lfqdata$nr_children_col()"))
  expect_equal(names(facades$lm_impute$params), c("lod", "borrow_method", "df_method", "weights", "lod_weight"))
  expect_equal(facades$ropeca_nested$params, stats::setNames(character(0), character(0)))
  expect_null(FACADE_REGISTRY$lm$params)
})
