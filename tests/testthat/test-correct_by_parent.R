parent_child_lfq <- function() {
  child_config <- AnalysisConfiguration$new()
  child_config$file_name <- "run"
  child_config$sample_name <- "sample"
  child_config$hierarchy <- list(protein_Id = "protein_Id", site = "site")
  child_config$set_response("abundance")
  child_config$is_response_transformed <- TRUE
  child <- data.frame(
    run = rep(c("r1", "r2"), 3),
    sample = rep(c("s1", "s2"), 3),
    protein_Id = rep(c("P1", "P1", "P2"), each = 2),
    site = rep(c("P1_S1", "P1_S2", "P2_S1"), each = 2),
    abundance = c(20, 22, 18, NA, 25, 24)
  )
  parent_config <- AnalysisConfiguration$new()
  parent_config$file_name <- "run"
  parent_config$sample_name <- "sample"
  parent_config$hierarchy <- list(protein_Id = "protein_Id")
  parent_config$set_response("protein_abundance")
  parent_config$is_response_transformed <- TRUE
  parent <- data.frame(
    run = c("r1", "r2", "r1"),
    sample = c("s1", "s2", "s1"),
    protein_Id = c("P1", "P1", "P2"),
    protein_abundance = c(10, 12, 16)
  )
  list(child = LFQData$new(child, child_config), parent = LFQData$new(parent, parent_config))
}

test_that("child minus parent plus the sample's median parent value", {
  x <- parent_child_lfq()
  corrected <- correct_by_parent(x$child, x$parent, by = "protein_Id")
  d <- corrected$data_long()
  value <- function(site, sample) d$corrected[d$site == site & d$sample == sample]
  # sample medians of the parent: s1 13, s2 12
  expect_equal(value("P1_S1", "s1"), 20 - 10 + 13)
  expect_equal(value("P1_S1", "s2"), 22 - 12 + 12)
  expect_true(is.na(value("P1_S2", "s2")))
  expect_equal(value("P2_S1", "s1"), 25 - 16 + 13)
  expect_identical(corrected$response(), "corrected")
  expect_identical(corrected$get_config()$work_intensity, c("abundance", "corrected"))
})

test_that("a child row without a parent row in its sample is dropped", {
  x <- parent_child_lfq()
  d <- correct_by_parent(x$child, x$parent, by = "protein_Id")$data_long()
  expect_false(any(d$site == "P2_S1" & d$sample == "s2"))
  expect_equal(nrow(d), 5)
})

test_that("the centre can differ from the subtracted parent", {
  x <- parent_child_lfq()
  centre <- x$parent$with_data(dplyr::mutate(x$parent$data_long(), protein_abundance = protein_abundance + 100))
  d <- correct_by_parent(x$child, x$parent, by = "protein_Id", centre = centre, response = "usage")$data_long()
  expect_equal(d$usage[d$site == "P1_S1" & d$sample == "s1"], 20 - 10 + 113)
})

test_that("inputs that are not LFQData are refused and the step is recorded", {
  x <- parent_child_lfq()
  expect_error(
    correct_by_parent(x$child$data_long(), x$parent, by = "protein_Id"),
    class = "prolfqua_error_bad_argument"
  )
  corrected <- correct_by_parent(x$child, x$parent, by = "protein_Id")
  expect_equal(utils::tail(settings(corrected)$call, 1), "correct_by_parent")
})
