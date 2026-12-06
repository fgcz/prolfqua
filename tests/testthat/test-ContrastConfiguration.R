test_that("ContrastConfiguration constructor uses LM-flavoured defaults", {
  cfg <- ContrastConfiguration$new(feature_id = "protein_Id")
  expect_equal(cfg$feature_id, "protein_Id")
  expect_equal(cfg$contrast_col, "contrast")
  expect_equal(cfg$effect_col, "estimate")
  expect_equal(cfg$score_col, "statistic")
  expect_equal(cfg$pvalue_col, "p.value")
  expect_equal(cfg$fdr_col, "FDR")
  expect_equal(cfg$avg_abundance_col, "avg_abundance")
  expect_true(cfg$supports_dea_qc)
  expect_false(cfg$needs_saint_annotation)
})

test_that("ContrastConfiguration fields are the canonical accessors", {
  cfg <- ContrastConfiguration$new(feature_id = c("p", "q"))
  expect_equal(cfg$feature_id, c("p", "q"))
  expect_equal(cfg$contrast_col, "contrast")
  expect_equal(cfg$effect_col, "estimate")
  expect_equal(cfg$score_col, "statistic")
  expect_equal(cfg$pvalue_col, "p.value")
  expect_equal(cfg$fdr_col, "FDR")
  expect_equal(cfg$model_name_col, "model_name")
  expect_equal(cfg$avg_abundance_col, "avg_abundance")
})

test_that("has_pvalue reflects pvalue_col presence", {
  cfg <- ContrastConfiguration$new(feature_id = "p")
  expect_true(cfg$has_pvalue())

  # NA is stored as "" so the field survives serialization to HDF5, which has
  # no character NA and would read one back as the column name "NA".
  cfg_na <- ContrastConfiguration$new(feature_id = "p", pvalue_col = NA_character_)
  expect_false(cfg_na$has_pvalue())
  expect_equal(cfg_na$pvalue_col, "")

  cfg_empty <- ContrastConfiguration$new(feature_id = "p", pvalue_col = "")
  expect_false(cfg_empty$has_pvalue())
})

test_that("SAINT-flavoured config carries non-default column names and flags", {
  saint <- ContrastConfiguration$new(
    feature_id = "protein_Id",
    contrast_col = "Bait",
    effect_col = "log2_EFCs",
    score_col = "SaintScore",
    pvalue_col = NA_character_,
    fdr_col = "BFDR",
    supports_dea_qc = FALSE,
    needs_saint_annotation = TRUE
  )
  expect_equal(saint$contrast_col, "Bait")
  expect_equal(saint$effect_col, "log2_EFCs")
  expect_equal(saint$score_col, "SaintScore")
  expect_equal(saint$fdr_col, "BFDR")
  expect_false(saint$has_pvalue())
  expect_false(saint$supports_dea_qc)
  expect_true(saint$needs_saint_annotation)
})

test_that("deep clone is independent", {
  cfg <- ContrastConfiguration$new(feature_id = "p")
  cfg2 <- cfg$clone(deep = TRUE)
  cfg2$contrast_col <- "Bait"
  expect_equal(cfg$contrast_col, "contrast")
  expect_equal(cfg2$contrast_col, "Bait")
})
