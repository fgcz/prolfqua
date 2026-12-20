# Reference results of the lm_impute curve modes, pinned by test-ModelMatrixLM.R. Written with prolfqua 1.33.7
# (commit 09bfca714), whose matrix fit gave the numbers of the per-protein lm fits; run from the package root with
#   Rscript tests/testthat/fixtures/make_lm_impute_reference.R <path to the prolfqua source to load>
args <- commandArgs(TRUE)
devtools::load_all(if (length(args)) args[1] else ".", quiet = TRUE)
sim <- sim_lfq_data(n_proteins = 60, weight_missing = 0.7, n_per_group = 3, seed = 11)
lfq <- LFQData$new(sim$data, sim$config)
contrasts <- c(BvsA = "group_B - group_A", CtrlvsA = "group_Ctrl - group_A")
reference <- list()
for (lod_weight in c("detection", "detection_p0_sample", "tobit", "posterior")) {
  for (borrow_method in c("sigma", "vcov")) {
    facade <- suppressWarnings(suppressMessages(build_contrast_analysis(
      lfq,
      "~ group_",
      contrasts,
      method = list(name = "lm_impute", lod_weight = lod_weight, borrow_method = borrow_method)
    )))
    reference[[paste(lod_weight, borrow_method)]] <- list(
      contrasts = as.data.frame(suppressWarnings(facade$get_contrasts())),
      coef = as.data.frame(stats::coef(facade)),
      fitted = as.data.frame(suppressWarnings(stats::fitted(facade)))
    )
  }
}
saveRDS(reference, "tests/testthat/fixtures/lm_impute_reference.rds", version = 2)
