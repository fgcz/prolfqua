test_that("peptide-level simulation keeps null proteins null: one abundance per peptide in every group", {
  sim <- sim_with_truth(n_proteins = 300, peptide = TRUE, seed = 2)
  # every peptide differs between the groups by its protein's difference
  expect_equal(sim$truth$peptide_mean, sim$truth$true_diff)
  proteins <- sim$lfqdata$get_aggregator("medpolish")$aggregate()
  facade <- suppressMessages(build_contrast_analysis(proteins, "~ group_", RECOVERY_CONTRASTS, method = "lm"))
  null <- with_truth(facade$get_contrasts(), sim$truth)
  null <- merge(null[null$true_diff == 0, ], facade$get_contrasts()[c("protein_Id", "contrast", "p.value")])
  expect_gt(nrow(null), 300)
  # 70% before: each peptide had a different true mean in every group
  expect_lte(mean(null$p.value < 0.05), 0.10)
})
