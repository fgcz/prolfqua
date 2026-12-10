hurdle_components_fixture <- function() {
  istar <- sim_lfq_data(level = "peptide", n_proteins = 60, weight_missing = 0.6, seed = 7)
  # Keep complete proteins for the intensity-only test, and make three partially
  # detected proteins absent from A regardless of the simulator's random draw.
  candidates <- istar$data |>
    dplyr::group_by(.data$protein_Id, .data$group_, .data$sampleName) |>
    dplyr::summarise(detected = any(!is.na(.data$abundance)), .groups = "drop") |>
    dplyr::group_by(.data$protein_Id) |>
    dplyr::summarise(
      observed_controls = all(.data$detected[.data$group_ %in% c("Ctrl", "B")]),
      .groups = "drop"
    )
  partially_detected <- istar$data |>
    dplyr::group_by(.data$protein_Id) |>
    dplyr::summarise(missing = anyNA(.data$abundance), .groups = "drop")
  absent_A <- dplyr::inner_join(candidates, partially_detected, by = "protein_Id") |>
    dplyr::filter(.data$observed_controls, .data$missing) |>
    dplyr::slice_head(n = 3) |>
    dplyr::pull("protein_Id")
  stopifnot(length(absent_A) == 3L)
  istar$data <- istar$data[!(istar$data$protein_Id %in% absent_A & istar$data$group_ == "A"), ]
  lfq_peptide <- LFQData$new(istar$data, istar$config)
  lfq_protein <- suppressWarnings(lfq_peptide$get_aggregator()$aggregate())
  contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl", "B_vs_Ctrl" = "group_B - group_Ctrl")
  fit <- function(lfqdata, method) {
    build_contrast_analysis(lfqdata, "~ group_", contrasts, method = method)
  }
  list(
    lfq_peptide = lfq_peptide,
    absent_A = absent_A,
    contrasts = contrasts,
    # a protein observed in one group only has no lm fit
    lm = muffle_warnings_matching(fit(lfq_protein, "lm"), one_group_warning),
    lm_impute = fit(lfq_protein, "lm_impute"),
    binomial_nested = fit(lfq_peptide, "binomial_nested"),
    binomial_firth_nested = fit(lfq_peptide, "binomial_firth_nested")
  )
}

fx <- hurdle_components_fixture()

# proteins detected in every sample once the peptide x sample grid is completed
fully_detected_proteins <- function(lfq_peptide) {
  completed <- lfq_peptide$get_copy()
  completed <- completed$complete_cases()
  completed$data_long() |>
    dplyr::group_by(.data$protein_Id) |>
    dplyr::summarise(full = !anyNA(.data[[completed$response()]]), .groups = "drop") |>
    dplyr::filter(.data$full) |>
    dplyr::pull("protein_Id")
}

# Component get_contrasts() warns about zero sample variances on the simulated data.
new_hurdle <- function(intensity, detection) {
  ContrastsHurdleFacade$new(intensity, detection)
}

test_that("hurdle p-values are Fisher's combination of the component p-values", {
  res <- new_hurdle(fx$lm_impute, fx$binomial_firth_nested)$get_contrasts()
  # fully detected proteins have no detection test; every other row combines both components
  n_intensity_only <- length(fully_detected_proteins(fx$lfq_peptide)) * length(fx$contrasts)
  # lm_impute does not estimate a contrast between two groups without observations: detection only
  no_intensity <- dplyr::anti_join(res, fx$lm_impute$get_contrasts(), by = c("protein_Id", "contrast"))
  expect_true(all(no_intensity$hurdle_components == "detection"))
  both <- res[res$hurdle_components == "both", ]
  expect_equal(nrow(both), nrow(res) - n_intensity_only - nrow(no_intensity))
  chisq <- -2 * (log(both$p.value.intensity) + log(both$p.value.detection))
  expect_equal(both$chisq.hurdle, chisq)
  expect_equal(both$df.hurdle, rep(4, nrow(both)))
  expect_equal(both$p.value, stats::pchisq(chisq, 4, lower.tail = FALSE))

  intensity_only <- res[res$hurdle_components == "intensity", ]
  expect_equal(nrow(intensity_only), n_intensity_only)
  expect_equal(intensity_only$df.hurdle, rep(2, nrow(intensity_only)))
  expect_equal(intensity_only$p.value, intensity_only$p.value.intensity)
})

test_that("proteins absent from lm become detection-only rows", {
  res <- new_hurdle(fx$lm, fx$binomial_firth_nested)$get_contrasts()
  lm_rows <- fx$lm$get_contrasts()
  absent <- dplyr::anti_join(res, lm_rows, by = c("protein_Id", "contrast"))
  expect_true(all(fx$absent_A %in% absent$protein_Id[absent$contrast == "A_vs_Ctrl"]))
  expect_equal(nrow(res), nrow(fx$binomial_firth_nested$get_contrasts()))
  expect_true(all(absent$hurdle_components == "detection"))
  expect_equal(absent$df.hurdle, rep(2, nrow(absent)))
  expect_equal(absent$p.value, absent$p.value.detection)
  expect_true(all(is.na(absent$estimate)))
})

test_that("fully detected proteins keep their intensity p-value", {
  fully_detected <- fully_detected_proteins(fx$lfq_peptide)
  # the seed-7 simulation detects 3 of its 60 proteins in every sample; the loop needs at least one
  expect_length(fully_detected, 3)

  for (detection in list(fx$binomial_nested, fx$binomial_firth_nested)) {
    res <- new_hurdle(fx$lm_impute, detection)$get_contrasts()
    full_rows <- res[res$protein_Id %in% fully_detected, ]
    expect_true(all(full_rows$hurdle_components == "intensity"))
    expect_equal(full_rows$p.value, full_rows$p.value.intensity)
    no_intensity <- dplyr::anti_join(res, fx$lm_impute$get_contrasts(), by = c("protein_Id", "contrast"))
    partly <- dplyr::anti_join(
      res[!res$protein_Id %in% fully_detected, ],
      no_intensity,
      by = c("protein_Id", "contrast")
    )
    expect_true(all(partly$hurdle_components == "both"))
  }
})

test_that("FDR is Benjamini-Hochberg within contrast", {
  res <- new_hurdle(fx$lm, fx$binomial_nested)$get_contrasts()
  expect_setequal(unique(res$contrast), names(fx$contrasts))
  for (ct in names(fx$contrasts)) {
    sub <- res[res$contrast == ct, ]
    expect_equal(sub$FDR, stats::p.adjust(sub$p.value, method = "BH"))
  }
})

test_that("all intensity x detection pairings return the contrast schema", {
  for (intensity in c("lm", "lm_impute")) {
    for (detection in c("binomial_nested", "binomial_firth_nested")) {
      hurdle <- new_hurdle(fx[[intensity]], fx[[detection]])
      res <- hurdle$get_contrasts()
      expect_true(all(hurdle$column_description()$column_name %in% colnames(res)))
      expect_true(all(
        c(
          "p.value.intensity",
          "FDR.intensity",
          "estimate.detection",
          "p.value.detection",
          "FDR.detection",
          "chisq.hurdle",
          "df.hurdle",
          "hurdle_components"
        ) %in%
          colnames(res)
      ))
      expect_setequal(unique(res$model_name), "hurdle")
      expect_false(dplyr::is_grouped_df(res))
      expect_equal(anyDuplicated(res[, c("protein_Id", "contrast")]), 0)
    }
  }
  hurdle <- new_hurdle(fx$lm_impute, fx$binomial_firth_nested)
  expect_equal(hurdle$get_config()$feature_id, "protein_Id")
  wide <- hurdle$to_wide()
  expect_equal(nrow(wide), length(unique(hurdle$get_contrasts()$protein_Id)))
  expect_r6_class(hurdle$get_plotter(), "ContrastsPlotter")
  contrasts <- hurdle$get_contrasts()
  expect_identical(
    hurdle$filter_significant(FDR_threshold = 0.5, diff_threshold = 0),
    contrasts[which(contrasts$FDR < 0.5 & abs(contrasts$estimate) > 0), ]
  )
})

test_that("hurdle supports a two-factor design", {
  istar <- sim_lfq_data(level = "peptide", n_proteins = 20, weight_missing = 0.8, seed = 11)
  istar$data <- istar$data |>
    dplyr::mutate(
      Treatment = dplyr::if_else(.data$group_ == "B", "B", "A"),
      Background = dplyr::if_else(grepl("_V[34]$", .data$sampleName), "Z", "X")
    )
  istar$config$factors <- list(Treatment = "Treatment", Background = "Background")
  istar$config$factor_depth <- 2
  lfq_peptide <- LFQData$new(istar$data, istar$config)
  lfq_protein <- suppressWarnings(lfq_peptide$get_aggregator()$aggregate())
  contrasts <- c(
    "treatment" = "TreatmentB - TreatmentA",
    "background" = "BackgroundZ - BackgroundX"
  )
  modelstr <- "~ Treatment * Background"
  intensity <- build_contrast_analysis(lfq_protein, modelstr, contrasts, method = "lm_impute")
  detection <- build_contrast_analysis(lfq_peptide, modelstr, contrasts, method = "binomial_nested")
  res <- new_hurdle(intensity, detection)$get_contrasts()
  expect_setequal(unique(res$contrast), names(contrasts))
  for (ct in names(contrasts)) {
    sub <- res[res$contrast == ct, ]
    expect_equal(sub$FDR, stats::p.adjust(sub$p.value, method = "BH"))
  }
})

test_that("mismatched components raise errors", {
  one_contrast <- build_contrast_analysis(
    fx$lfq_peptide,
    "~ group_",
    fx$contrasts[1],
    method = "binomial_firth_nested"
  )
  expect_error(new_hurdle(fx$lm, one_contrast), "same contrasts")

  renamed <- dplyr::rename(fx$binomial_firth_nested$get_contrasts(), protein = "protein_Id")
  other_feature <- ContrastsTable$new(renamed, feature_id = "protein", model_name = "binomial_firth_nested")
  expect_error(new_hurdle(fx$lm, other_feature), "same `feature_id`")

  expect_error(new_hurdle(fx$lm, fx$lm_impute), "`binomial_firth_nested` analysis")
})

test_that("hurdle_nested builds both components from peptide input", {
  # the intensity component aggregates the fixture's peptides; medpolish does not converge for two proteins
  facade <- muffle_warnings_matching(
    build_contrast_analysis(fx$lfq_peptide, "~ group_", fx$contrasts, method = "hurdle_nested"),
    "medpolish\\(\\) did not converge"
  )
  expect_r6_class(facade, "ContrastsHurdleNestedFacade")
  res <- facade$get_contrasts()
  expect_setequal(unique(res$model_name), "hurdle_nested")
  expect_true(all(ContrastsInterface$new()$column_description()$column_name %in% colnames(res)))
  expect_true(all(c("p.value.intensity", "p.value.detection", "hurdle_components") %in% colnames(res)))

  manual <- new_hurdle(fx$lm_impute, fx$binomial_firth_nested)$get_contrasts()
  expect_equal(nrow(res), nrow(manual))
  joined <- dplyr::inner_join(res, manual, by = c("protein_Id", "contrast"), suffix = c("", ".manual"))
  expect_equal(nrow(joined), nrow(manual))
  expect_equal(joined$estimate, joined$estimate.manual)
  expect_equal(joined$p.value, joined$p.value.manual)
  expect_equal(joined$FDR, joined$FDR.manual)

  expect_s3_class(facade$get_missing(), "data.frame")
  expect_s3_class(facade$to_wide(), "data.frame")
  expect_r6_class(facade$get_plotter(), "ContrastsPlotter")
  expect_identical(
    facade$filter_significant(FDR_threshold = 0.5, diff_threshold = 0),
    res[which(res$FDR < 0.5 & abs(res$estimate) > 0), ]
  )

  entry <- lookup_facade("hurdle_nested")
  expect_equal(entry$class, "ContrastsHurdleNestedFacade")
  expect_equal(entry$needs, "nested")
  expect_error(
    ContrastsHurdleNestedFacade$new(fx$lm_impute$.lfqdata, "~ group_", fx$contrasts),
    "requires LFQData with additional hierarchy"
  )
})
