test_that("main-effect contrasts expose a top-level subtraction", {
  contrasts <- generate_contrasts(primary_levels = c("WT", "KO"), secondary_levels = c("Early", "Late"))
  expect_identical(
    contrasts$Contrast[contrasts$ContrastName == "KO_vs_WT"],
    "(G_KO_Early + G_KO_Late)/2 - (G_WT_Early + G_WT_Late)/2"
  )
})

test_that("generated contrasts give the intended differences of group means", {
  # group means: interaction 2, effect of B 3 at x and 5 at y
  means <- list(G_A_x = 1, G_A_y = 2, G_B_x = 4, G_B_y = 7)
  value <- function(contrast) eval(parse(text = contrast), envir = means)
  res <- generate_contrasts(c("A", "B"), c("x", "y"))
  expect_identical(res$ContrastName, c("B_vs_A", "B_vs_A_at_x", "B_vs_A_at_y", "interaction_B_vs_A_at_y_vs_x"))
  expect_equal(vapply(res$Contrast, value, numeric(1), USE.NAMES = FALSE), c(4, 3, 5, 2))
  no_interaction <- generate_contrasts(c("A", "B"), c("x", "y"), interactions = FALSE)
  expect_identical(no_interaction$ContrastName, res$ContrastName[1:3])
})

test_that("contrast generators cover every pair of levels", {
  level <- generate_contrasts(c("A", "B"), c("x", "y"), interactions = FALSE)
  expect_identical(
    level$Contrast[level$ContrastName %in% c("B_vs_A_at_x", "B_vs_A_at_y")],
    c("G_B_x - G_A_x", "G_B_y - G_A_y")
  )
  three <- generate_contrasts(c("A", "B", "C"), c("x", "y"))
  interaction <- three[startsWith(three$ContrastName, "interaction_"), ]
  expect_identical(
    interaction$ContrastName,
    c("interaction_B_vs_A_at_y_vs_x", "interaction_C_vs_A_at_y_vs_x", "interaction_C_vs_B_at_y_vs_x")
  )
  expect_identical(
    unname(interaction$Contrast),
    c(
      "(G_B_y - G_A_y) - (G_B_x - G_A_x)",
      "(G_C_y - G_A_y) - (G_C_x - G_A_x)",
      "(G_C_y - G_B_y) - (G_C_x - G_B_x)"
    )
  )
})

test_that("annotation_add_contrasts adds the group column and pads the contrast columns", {
  df <- data.frame(
    Sample = paste0("s", 1:6),
    genotype = rep(c("WT", "KO"), each = 3),
    time = rep(c("t1", "t2", "t1"), 2)
  )
  res <- annotation_add_contrasts(df, "genotype", "time", dataset_id = "d1")
  expect_identical(res$name, "DEA_G__d1.csv")
  expect_identical(res$annot$Group, paste(df$genotype, df$time, sep = "_"))
  expect_identical(res$annot$Sample, df$Sample)
  expect_false(any(c("genotype", "time") %in% colnames(res$annot)))
  # levels sorted: KO before WT, t1 before t2
  expect_identical(
    res$annot$ContrastName,
    c("WT_vs_KO", "WT_vs_KO_at_t1", "WT_vs_KO_at_t2", "interaction_WT_vs_KO_at_t2_vs_t1", NA, NA)
  )
  expect_identical(res$annot$Contrast[2], "G_WT_t1 - G_KO_t1")
})

test_that("annotation_add_contrasts pads the samples with NA rows when the contrasts outnumber them", {
  df <- tibble::tibble(
    Sample = paste0("s", 1:8),
    genotype = c("a", "b", "c", "a", "b", "c", "a", "b"),
    bait = rep(c("ctrl", "bait"), each = 4)
  )
  # 3 main + 6 level-specific + 3 interaction contrasts for 8 samples
  annot <- annotation_add_contrasts(df, "genotype", "bait")$annot
  expect_identical(nrow(annot), 12L)
  expect_identical(annot$Sample, c(df$Sample, rep(NA, 4)))
  expect_identical(annot$Group[9:12], rep(NA_character_, 4))
  expect_false(anyNA(annot$ContrastName))
})

test_that("annotation_add_contrasts errors when two factor combinations get the same group name", {
  df <- data.frame(
    Sample = paste0("s", 1:4),
    genotype = c("a_b", "a", "a_b", "a"),
    time = c("c", "b_c", "b_c", "c")
  )
  expect_error(
    annotation_add_contrasts(df, "genotype", "time"),
    "a_b + c as a_b_c, a + b_c as a_b_c",
    fixed = TRUE,
    class = "prolfqua_error_bad_argument"
  )
})
