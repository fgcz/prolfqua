two_factor_models <- function(data = NULL) {
  d <- sim_lfq_data(design = "two_factor", n_proteins = 30, with_missing = FALSE, seed = 1)
  if (!is.null(data)) {
    d$data <- data(d$data)
  }
  lfq <- suppressMessages(LFQData$new(d$data, d$config))
  list(
    lfq = lfq,
    both = suppressMessages(build_model(lfq, "~ Treatment + Background", method = "lm")),
    treatment = suppressMessages(build_model(lfq, "~ Treatment", method = "lm"))
  )
}

peptide_models <- function() {
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  pep <- sim_lfq_data(level = "peptide", n_proteins = 6, with_missing = FALSE, seed = 2)
  lfq <- suppressMessages(LFQData$new(pep$data, pep$config))
  # proteins with a single peptide cannot fit (1 | peptide_Id); keep those with several
  n_pep <- tapply(lfq$data_long()$peptide_Id, lfq$data_long()$protein_Id, function(x) length(unique(x)))
  lfq <- lfq$get_subset(data.frame(protein_Id = names(n_pep)[n_pep > 1]))
  list(
    lmer = suppressMessages(build_model(lfq, "~ group_ + (1 | peptide_Id)", method = "lmer")),
    lmer_null = suppressMessages(build_model(lfq, "~ 1 + (1 | peptide_Id)", method = "lmer")),
    lm = suppressMessages(build_model(lfq, "~ group_", method = "lm"))
  )
}

test_that("lm vs lm without moderation gives the p-values of anova()", {
  m <- two_factor_models()
  res <- nested_model_test(m$both, m$treatment, moderate = FALSE)
  expected <- purrr::map2_dbl(
    m$treatment$model_df$linear_model,
    m$both$model_df$linear_model,
    function(f0, f1) anova(f0, f1)[2, "Pr(>F)"]
  )
  expect_equal(res$p.value, expected[match(res$protein_Id, m$both$model_df$protein_Id)])
  expect_true(all(res$test == "F"))
  expect_equal(unique(res$df1), 1)
  expect_equal(res$FDR, p.adjust(res$p.value, method = "BH"))
  expect_identical(last_step_args(res)$p.adjust, "BH")
  expect_false(dplyr::is_grouped_df(res))
})

test_that("the moderated F-test equals the moderated F of limma", {
  m <- two_factor_models()
  res <- nested_model_test(m$both, m$treatment)
  wide <- m$lfq$data_wide(as.matrix = TRUE)
  annotation <- wide$annotation[match(colnames(wide$data), wide$annotation$sampleName), ]
  design <- model.matrix(~ Treatment + Background, annotation)
  fit <- limma::eBayes(limma::lmFit(wide$data, design))
  top <- limma::topTable(fit, coef = grep("^Background", colnames(design)), number = Inf, sort.by = "none")
  expect_equal(res$p.value, top$P.Value[match(res$protein_Id, rownames(top))], tolerance = 1e-6)
  expect_equal(last_step_args(res)$moderation$df.prior, fit$df.prior, tolerance = 1e-6)
})

test_that("the argument order does not matter", {
  m <- two_factor_models()
  expect_equal(
    drop_record(nested_model_test(m$both, m$treatment)),
    drop_record(nested_model_test(m$treatment, m$both))
  )
  settings <- last_step_args(nested_model_test(m$treatment, m$both))
  expect_equal(settings$complete$formula, "abundance ~ Treatment + Background")
})

test_that("a feature with the same design in both models is not tested and is in the provenance", {
  first <- NULL
  m <- two_factor_models(function(data) {
    # for one protein, Background is confounded with Treatment, so it adds no estimable coefficient
    first <<- data$protein_Id[1]
    confounded <- as.integer(factor(data$Treatment)) != as.integer(factor(data$Background))
    data[!(data$protein_Id == first & confounded), ]
  })
  expect_message(res <- nested_model_test(m$both, m$treatment), "same design in both models")
  expect_true(is.na(res$p.value[res$protein_Id == first]))
  events <- provenance(res)
  same_design <- events$event == "features not tested" & grepl("^same design in both models", events$reason)
  expect_true(first %in% unlist(events$ids[same_design]))
  expect_s3_class(res, "prolfqua_nested_test")
  expect_equal(last_step_args(res)$n_not_tested, 1)

  # the untested feature still enters the moderation prior, as in limma
  wide <- m$lfq$data_wide(as.matrix = TRUE)
  annotation <- wide$annotation[match(colnames(wide$data), wide$annotation$sampleName), ]
  design <- model.matrix(~ Treatment + Background, annotation)
  fit <- suppressWarnings(limma::eBayes(limma::lmFit(wide$data, design)))
  top <- limma::topTable(fit, coef = grep("^Background", colnames(design)), number = Inf, sort.by = "none")
  tested <- res$protein_Id != first
  expect_equal(last_step_args(res)$moderation$df.prior, fit$df.prior, tolerance = 1e-6)
  expect_equal(res$p.value[tested], top$P.Value[match(res$protein_Id[tested], rownames(top))], tolerance = 1e-6)
})

test_that("pairs without a valid test stop", {
  m <- two_factor_models()
  background <- suppressMessages(build_model(m$lfq, "~ Background", method = "lm"))
  expect_error(nested_model_test(m$treatment, background), "Neither model is nested", class = "prolfqua_error")
  expect_error(nested_model_test(m$both, m$both), "same fixed effects", class = "prolfqua_error")
  robust <- suppressMessages(build_model(m$lfq, "~ Treatment", method = "rlm"))
  expect_error(nested_model_test(m$both, robust), "rlm and rfit", class = "prolfqua_error")
  expect_error(nested_model_test(m$both$model_df, m$treatment), "build_model")
})

test_that("lmer vs lmer is the ML likelihood ratio test of anova()", {
  m <- peptide_models()
  res <- nested_model_test(m$lmer, m$lmer_null)
  expected <- suppressMessages(purrr::map2_dbl(
    m$lmer_null$model_df$linear_model,
    m$lmer$model_df$linear_model,
    function(f0, f1) anova(f0, f1)[2, "Pr(>Chisq)"]
  ))
  expect_equal(res$p.value, expected[match(res$protein_Id, m$lmer$model_df$protein_Id)], tolerance = 1e-6)
  expect_true(all(res$test == "LRT"))
  expect_true(last_step_args(res)$ml_refit)
})

test_that("without reduced, lm is compared with its intercept-only model, weights kept", {
  d <- sim_lfq_data(n_proteins = 30, with_missing = TRUE, seed = 3)
  lfq <- suppressMessages(LFQData$new(d$data, d$config))
  lfq_w <- lfq$with_data(dplyr::mutate(lfq$data_long(), w = seq_len(dplyr::n()) %% 3 + 1))
  full <- suppressMessages(build_model(lfq_w, "~ group_", method = "lm", weights = "w"))
  explicit <- suppressMessages(build_model(lfq_w, "~ 1", method = "lm", weights = "w"))
  res <- suppressMessages(nested_model_test(full, moderate = FALSE))
  expected <- suppressMessages(nested_model_test(full, explicit, moderate = FALSE))
  expect_equal(res$p.value, expected$p.value)
  expect_equal(res$protein_Id, expected$protein_Id)
  expect_equal(res$df1, expected$df1)
  expect_equal(max(res$df1, na.rm = TRUE), 2)
  expect_match(last_step_args(res)$reduced$model_name, "_intercept$")
})

test_that("without reduced, lmer keeps its random effects", {
  m <- peptide_models()
  res <- suppressMessages(nested_model_test(m$lmer))
  expected <- suppressMessages(nested_model_test(m$lmer, m$lmer_null))
  expect_equal(res$p.value, expected$p.value)
  expect_true(all(res$test == "LRT"))
})

test_that("lm vs lmer halves the chi-squared p-value of the random effect", {
  m <- peptide_models()
  res <- nested_model_test(m$lm, m$lmer)
  expected <- suppressMessages(purrr::map2_dbl(
    m$lmer$model_df$linear_model,
    m$lm$model_df$linear_model,
    function(f1, f0) anova(f1, f0)[2, "Pr(>Chisq)"] / 2
  ))
  expect_equal(res$p.value, expected[match(res$protein_Id, m$lmer$model_df$protein_Id)], tolerance = 1e-6)
  expect_true(all(res$test == "LRT_boundary"))
  expect_equal(last_step_args(res)$complete$method, "lmer")
  expect_error(nested_model_test(m$lmer_null, m$lm), "differ in their fixed effects", class = "prolfqua_error")
})

test_that("models fitted with different weights stop: their F test compares different residual sums of squares", {
  m <- two_factor_models()
  data <- m$lfq$data_long()
  weighted <- .build_model_strategy(
    data,
    strategy_lm(paste(m$lfq$response(), "~ Treatment"), weights = "nrPeptides"),
    feature_id = m$lfq$feature_id()
  )
  expect_error(nested_model_test(m$both, weighted), "different weights", class = "prolfqua_error")
})
