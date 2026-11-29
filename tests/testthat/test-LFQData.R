# Test LFQData R6 class and decorator classes

# Shared setup
istar <- sim_lfq_data_peptide_config()
lfqdata <- LFQData$new(istar$data, istar$config)

test_that("LFQData creation and basic accessors", {
  expect_s3_class(lfqdata, "LFQData")
  expect_true("data.frame" %in% class(lfqdata$data_long()))
  expect_s3_class(lfqdata$get_config(), "AnalysisConfiguration")
  expect_type(lfqdata$subject_id(), "character")
  expect_s3_class(lfqdata$hierarchy(), "data.frame")
  expect_s3_class(lfqdata$factors(), "data.frame")
  expect_type(lfqdata$response(), "character")
  expect_false(lfqdata$is_transformed())
})

test_that("LFQData filtering and subsetting", {
  lfq_copy <- lfqdata$get_copy()
  orig_hier <- lfq_copy$hierarchy()
  lfq_copy$filter_proteins_by_peptide_count()
  # After filtering, should have same or fewer hierarchy entries
  expect_true(nrow(lfq_copy$hierarchy()) <= nrow(orig_hier))

  cc <- lfqdata$get_copy()
  cc$complete_cases()
  expect_s3_class(cc, "LFQData")

  rsi <- lfqdata$get_copy()
  rsi$remove_small_intensities()
  expect_s3_class(rsi, "LFQData")

  samp <- lfqdata$get_sample(5, seed = 4)
  expect_s3_class(samp, "LFQData")
  expect_equal(nrow(samp$hierarchy()), 5)

  sub <- lfqdata$get_subset(head(lfqdata$hierarchy(), 3))
  expect_s3_class(sub, "LFQData")
})

test_that("filter_proteins_by_peptide_count counts the second hierarchy level within the first", {
  kept_proteins <- function(lfq) sort(unique(lfq$data_long()$protein_Id))

  by_default <- lfqdata$get_copy()$filter_proteins_by_peptide_count()
  explicit <- lfqdata$get_copy()$filter_proteins_by_peptide_count(
    threshold = 2,
    parent = "protein_Id",
    child = "peptide_Id"
  )
  expect_equal(by_default$data_long(), explicit$data_long())
  peptides_per_protein <- dplyr::summarize(
    by_default$data_long(),
    n = dplyr::n_distinct(peptide_Id),
    .by = "protein_Id"
  )
  expect_true(all(peptides_per_protein$n >= 2))

  # peptide-level modelling (hierarchy_depth 2) used to make this a no-op
  depth2 <- lfqdata$get_copy()
  depth2$set_config_value("hierarchy_depth", 2)
  depth2$filter_proteins_by_peptide_count()
  expect_equal(kept_proteins(depth2), kept_proteins(by_default))

  stricter <- lfqdata$get_copy()$filter_proteins_by_peptide_count(threshold = 3)
  expect_true(all(kept_proteins(stricter) %in% kept_proteins(by_default)))

  prot <- sim_lfq_data_protein_config()
  lfq_prot <- LFQData$new(prot$data, prot$config)
  expect_error(lfq_prot$filter_proteins_by_peptide_count(), class = "prolfqua_error_bad_argument")
  expect_error(
    lfqdata$get_copy()$filter_proteins_by_peptide_count(child = "no_such_column"),
    class = "prolfqua_error_missing_column"
  )

  expect_gt(nrow(prolfqua_data("data_ionstar")$filtered()$data), 0)
})

test_that("the packaged IonStar peptides aggregate to proteins", {
  ionstar <- prolfqua_data("data_ionstar")$filtered()
  peptides <- LFQData$new(ionstar$data, ionstar$config)$get_Transformer()$log2()$lfq
  proteins <- muffle_warnings_matching(peptides$get_Aggregator()$aggregate(), "medpolish")
  n_proteins <- dplyr::n_distinct(ionstar$data[[ionstar$config$hierarchy_keys()[1]]])
  expect_equal(dplyr::n_distinct(proteins$data_long()[[proteins$hierarchy_keys()]]), n_proteins)
  observed <- proteins$data_long()[!is.na(proteins$data_long()[[proteins$response()]]), ]
  expect_true(all(observed[[proteins$get_config()$nr_children]] >= 1))
})

test_that("rename_response and the is_transformed setter return the object", {
  lfq <- lfqdata$get_copy()
  expect_identical(lfq$is_transformed(TRUE), lfq)
  expect_true(lfq$is_transformed())

  old <- lfq$response()
  expect_identical(lfq$rename_response(old), lfq)
  expect_equal(lfq$response(), old)

  expect_error(lfq$rename_response(lfq$file_name()), class = "prolfqua_error_bad_argument")
  expect_equal(lfq$response(), old)

  expect_identical(lfq$rename_response("transformedIntensity"), lfq)
  expect_equal(lfq$response(), "transformedIntensity")
  expect_true("transformedIntensity" %in% colnames(lfq$data_long()))
  expect_false(old %in% colnames(lfq$data_long()))
})

test_that("remove_small_intensities re-establishes explicit missing rows", {
  istar_missing <- sim_lfq_data_peptide_config(n_proteins = 5, weight_missing = 1, seed = 1)
  lfq_missing <- LFQData$new(istar_missing$data, istar_missing$config)

  filtered <- lfq_missing$get_copy()
  filtered$remove_small_intensities()

  response <- filtered$response()
  expect_gt(sum(is.na(filtered$data_long()[[response]])), 0)
  expect_equal(nrow(filtered$data_long()), nrow(.complete_cases(filtered)))
})

test_that("LFQData data_wide conversion", {
  tmp <- lfqdata$data_wide()
  expect_equal(nrow(tmp$data), nrow(tmp$rowdata))
  expect_equal(ncol(tmp$data), nrow(tmp$annotation) + ncol(tmp$rowdata))
  expect_true("data.frame" %in% class(tmp$data))

  tmp_mat <- lfqdata$data_wide(as.matrix = TRUE)
  expect_true("matrix" %in% class(tmp_mat$data))
})

test_that("LFQData data_wide aligns matrix columns and annotation rows", {
  shuffled <- lfqdata$get_copy()
  sample_order <- unique(lfqdata$data_long()$sampleName)
  interleaved <- sample_order[c(9, 2, 10, 1, 11, 3, 5, 12, 4, 6, 7, 8)]
  shuffled$set_data(
    lfqdata$data_long() |>
      dplyr::mutate(.sample_order = match(.data$sampleName, interleaved)) |>
      dplyr::arrange(.data$.sample_order) |>
      dplyr::select(-".sample_order")
  )

  tmp <- shuffled$data_wide()
  sample_cols <- setdiff(colnames(tmp$data), colnames(tmp$rowdata))
  expect_equal(sample_cols, tmp$annotation[[shuffled$sample_name()]])

  tmp_mat <- shuffled$data_wide(as.matrix = TRUE)
  expect_equal(colnames(tmp_mat$data), tmp_mat$annotation[[shuffled$sample_name()]])
})

test_that("LFQData get_copy and rename", {
  copy <- lfqdata$get_copy()
  expect_s3_class(copy, "LFQData")
  # Verify it's independent
  old_response <- copy$response()
  copy$rename_response("test_intensity")
  expect_equal(copy$response(), "test_intensity")
  # Original unchanged
  expect_equal(lfqdata$response(), old_response)

  hc <- lfqdata$hierarchy_counts()
  expect_s3_class(hc, "data.frame")

  sh <- lfqdata$summarize_hierarchy()
  expect_s3_class(sh, "data.frame")
})

test_that("LFQData decorator factory methods", {
  expect_s3_class(lfqdata$get_Transformer(), "LFQDataTransformer")
  expect_s3_class(lfqdata$get_Stats(), "LFQDataStats")
  expect_s3_class(lfqdata$get_Summariser(), "LFQDataSummariser")
  expect_s3_class(lfqdata$get_Plotter(), "LFQDataPlotter")
  expect_warning(
    expect_s3_class(lfqdata$get_Aggregator("medpolish"), "AggregateMedpolish"),
    "did not transform the intensities"
  )
})

test_that("LFQDataTransformer", {
  lfq_copy <- lfqdata$get_copy()
  tr <- lfq_copy$get_Transformer()
  expect_false(tr$lfq$is_transformed())

  tr$log2()
  expect_true(tr$lfq$is_transformed())

  scales <- tr$get_scales()
  expect_true("medians" %in% names(scales))
  expect_true("mads" %in% names(scales))

  before_scales <- tr$get_scales()
  tr$robscale()
  after_scales <- tr$get_scales()
  # robscale with preserveMean=TRUE keeps the original mean
  expect_true(abs(mean(before_scales$medians) - mean(after_scales$medians)) < 1e-8)

  # Test intensity_array
  lfq_copy2 <- lfqdata$get_copy()
  tr2 <- lfq_copy2$get_Transformer()
  tr2$intensity_array(log2)
  expect_true(tr2$lfq$is_transformed())
})

test_that("sample offsets adjust the log2 response by sample ID", {
  cfg <- AnalysisConfiguration$new()
  cfg$file_name <- "run"
  cfg$sample_name <- "sample_id"
  cfg$hierarchy <- list(feature = "feature")
  cfg$set_response("log2_intensity")
  cfg$is_response_transformed <- TRUE
  data <- data.frame(
    feature = rep(c("p1", "p2", "p3"), each = 2),
    run = rep(c("a.raw", "b.raw"), 3),
    sample_id = factor(rep(c("A", "B"), 3)),
    log2_intensity = c(9, 5, 13, NA, 7, 10),
    log2_intensity_offset_adjusted = 0
  )
  lfq <- LFQData$new(data, cfg, prefix = "protein_")
  tr <- lfq$get_Transformer()

  result <- withVisible(tr$subtract_sample_offsets(c(B = -2, A = 1)))
  expect_identical(result$value, tr)
  expect_false(result$visible)
  expect_identical(tr$lfq$response(), "log2_intensity_offset_adjusted.1")
  adjusted <- tr$lfq$data_long()
  expect_equal(adjusted[[tr$lfq$response()]], c(8, 7, 12, NA, 6, 12))
  expect_equal(diff(adjusted[[tr$lfq$response()]][c(1, 3, 5)]), diff(data$log2_intensity[c(1, 3, 5)]))
  expect_identical(adjusted[names(data)], tibble::as_tibble(data))
  expect_true(tr$lfq$is_transformed())
  expect_identical(tr$lfq$prefix, "protein_")
  expect_identical(lfq$data_long(), tibble::as_tibble(data))
  expect_identical(lfq$get_config()$work_intensity, "log2_intensity")
})

test_that("sample offsets require one finite numeric value per sample ID", {
  logged <- lfqdata$get_Transformer()$log2()$lfq
  tr <- logged$get_Transformer()
  sample_ids <- unique(logged$data_long()[[logged$sample_name()]])
  offsets <- setNames(numeric(length(sample_ids)), sample_ids)
  invalid <- list(
    as.character(offsets),
    as.matrix(offsets),
    unname(offsets),
    offsets[-1],
    setNames(offsets, replace(sample_ids, 1, sample_ids[2])),
    setNames(offsets, replace(sample_ids, 1, "")),
    setNames(offsets, replace(sample_ids, 1, NA_character_)),
    c(offsets, unexpected_sample = 0),
    replace(offsets, 1, NA_real_),
    replace(offsets, 1, Inf)
  )
  for (value in invalid) {
    expect_error(tr$subtract_sample_offsets(value), class = "prolfqua_error_bad_argument")
  }
  expect_identical(tr$lfq$data_long(), logged$data_long())
  expect_identical(tr$lfq$response(), logged$response())
})

test_that("LFQDataStats", {
  lfq_copy <- lfqdata$get_copy()
  stats <- lfq_copy$get_Stats()
  expect_equal(stats$stat, "CV")

  sdf <- stats$stats()
  expect_s3_class(sdf, "data.frame")
  expect_true("sd" %in% colnames(sdf) || "CV" %in% colnames(sdf))

  sw <- stats$stats_wide()
  expect_s3_class(sw, "data.frame")

  sq <- stats$stats_quantiles()
  expect_true(all(c("long", "wide") %in% names(sq)))

  # With transformed data, stat should be "sd"
  lfq_t <- lfqdata$get_copy()
  lfq_t$is_transformed(TRUE)
  stats_t <- lfq_t$get_Stats()
  expect_equal(stats_t$stat, "sd")
})

test_that("AggregateMedpolish", {
  lfq_copy <- lfqdata$get_copy()
  tr <- lfq_copy$get_Transformer()
  tr$log2()
  tr$robscale()

  agg <- AggregateMedpolish$new(tr$lfq, "protein")
  result <- agg$aggregate()
  expect_s3_class(result, "LFQData")
  expect_true(nrow(result$data_long()) < nrow(lfqdata$data_long()))
  expect_equal(nrow(result$data_long()), nrow(result$factors()) * nrow(result$hierarchy()))

  pl <- agg$plot()
  expect_true("plots" %in% names(pl))
})

test_that("AggregateLinearModel with the rlm and the lm strategy", {
  lfq_copy <- lfqdata$get_copy()
  tr <- lfq_copy$get_Transformer()
  tr$log2()
  tr$robscale()

  for (strategy in c("rlm", "lm")) {
    agg <- AggregateLinearModel$new(tr$lfq$get_copy(), "protein", strategy = strategy)
    result <- suppressWarnings(agg$aggregate())
    expect_s3_class(result, "LFQData")
    expect_equal(result$response(), c(rlm = "lmrob", lm = "lm")[[strategy]])
    expect_true("consistency_factor_rel" %in% colnames(result$data_long()), info = strategy)
  }
  expect_identical(tr$lfq$get_Aggregator("lm")$strategy, "lm")
  expect_error(AggregateLinearModel$new(tr$lfq$get_copy(), strategy = "glm"), class = "prolfqua_error_bad_argument")
})

test_that("AggregateTopN", {
  lfq_raw <- lfqdata$get_copy()
  agg <- AggregateTopN$new(lfq_raw, "protein", N = 3, func = "sum")
  result <- agg$aggregate()
  expect_s3_class(result, "LFQData")

  pl <- agg$plot()
  expect_true("plots" %in% names(pl))

  agg_mean <- AggregateTopN$new(lfqdata$get_copy(), "protein", func = "mean")
  result_mean <- agg_mean$aggregate()
  expect_s3_class(result_mean, "LFQData")

  # invalid func must error via match.arg, not be silently accepted
  expect_error(AggregateTopN$new(lfqdata$get_copy(), "protein", func = "median"), "should be one of")
})

test_that("Transformer and Summariser deep-clone their input", {
  lfq_copy <- lfqdata$get_copy()
  expect_false(lfq_copy$is_transformed())

  tr <- lfq_copy$get_Transformer()
  tr$log2()
  # decorator's in-place ops must not mutate the caller's LFQData
  expect_false(lfq_copy$is_transformed())
  expect_true(tr$lfq$is_transformed())

  sm <- lfq_copy$get_Summariser()
  expect_false(identical(sm$lfq, lfq_copy))
})

test_that("tidy_to_wide_config takes the row keys", {
  default <- .tidy_to_wide_config(lfqdata, as.matrix = TRUE)
  expect_equal(colnames(default$rowdata), lfqdata$hierarchy_keys())
  united <- do.call(paste, c(default$rowdata, sep = "~lfq~"))
  expect_identical(rownames(default$data), united)

  # a reduced key set must still identify one value per sample
  expect_error(
    .tidy_to_wide_config(lfqdata, row_keys = lfqdata$hierarchy_keys()[1]),
    class = "prolfqua_error_bad_argument"
  )
})

test_that("get_Aggregator offers limpa", {
  skip_if_not_installed("limpa")
  lfq_log2 <- lfqdata$get_Transformer()$log2()$lfq
  expect_s3_class(lfq_log2$get_Aggregator("limpa"), "AggregateLimpa")
  expect_error(lfq_log2$get_Aggregator("nope"), class = "prolfqua_error_bad_argument")
})

test_that("lfqdata_to_summarized_experiment returns a SummarizedExperiment", {
  skip_if_not_installed("SummarizedExperiment")
  se <- lfqdata_to_summarized_experiment(lfqdata)
  expect_s4_class(se, "SummarizedExperiment")
  expect_equal(ncol(se), nrow(lfqdata$data_wide()$annotation))
})

test_that("lfqdata_from_wide inverts .tidy_to_wide_config", {
  istar <- sim_lfq_data_peptide_config(n_proteins = 10)
  lfq <- LFQData$new(istar$data, istar$config)
  wide <- .tidy_to_wide_config(lfq, as.matrix = TRUE)
  nr <- .tidy_to_wide_config(lfq, as.matrix = TRUE, value = lfq$nr_children_col())
  values <- stats::setNames(list(wide$data, nr$data), c(lfq$response(), lfq$nr_children_col()))
  back <- lfqdata_from_wide(values, wide$rowdata, wide$annotation, lfq$get_config())
  expect_s3_class(back, "LFQData")

  keys <- c(lfq$hierarchy_keys(), lfq$sample_name())
  cols <- c(keys, lfq$file_name(), lfq$factor_keys(), lfq$response(), lfq$nr_children_col())
  tidy <- function(x) {
    x <- dplyr::select(x$data_long(), dplyr::all_of(cols))
    as.data.frame(dplyr::arrange(x, dplyr::across(dplyr::all_of(keys))))
  }
  expect_equal(tidy(back), tidy(lfq))

  single <- lfqdata_from_wide(wide$data, wide$rowdata, wide$annotation, lfq$get_config())
  expect_equal(single$response(), lfq$response())

  expect_error(
    lfqdata_from_wide(wide$data, wide$rowdata[-1, ], wide$annotation, lfq$get_config()),
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    lfqdata_from_wide(wide$data, wide$rowdata, wide$annotation[-1, ], lfq$get_config()),
    class = "prolfqua_error_bad_argument"
  )
  expect_error(
    lfqdata_from_wide(wide$data, wide$rowdata[, "protein_Id", drop = FALSE], wide$annotation, lfq$get_config()),
    class = "prolfqua_error_missing_column"
  )

  duplicated_rowdata <- wide$rowdata
  duplicated_rowdata[2, ] <- duplicated_rowdata[1, ]
  expect_error(
    lfqdata_from_wide(wide$data, duplicated_rowdata, wide$annotation, lfq$get_config()),
    class = "prolfqua_error_bad_argument"
  )
  renamed <- nr$data
  rownames(renamed) <- rev(rownames(renamed))
  expect_error(
    lfqdata_from_wide(
      stats::setNames(list(wide$data, renamed), c(lfq$response(), lfq$nr_children_col())),
      wide$rowdata,
      wide$annotation,
      lfq$get_config()
    ),
    class = "prolfqua_error_bad_argument"
  )
})

test_that("intensity_array can mark a back-transform as untransformed", {
  logged <- lfqdata$get_Transformer()$intensity_array(log)$lfq
  expect_true(logged$is_transformed())
  back <- logged$get_Transformer()$intensity_array(exp, force = TRUE, transformed = FALSE)$lfq
  expect_false(back$is_transformed())
  still <- logged$get_Transformer()$intensity_array(exp, force = TRUE)$lfq
  expect_true(still$is_transformed())
})

test_that("is_aggregatable tells whether there is a level below the modelled one", {
  expect_true(lfqdata$is_aggregatable())
  prot <- sim_lfq_data_protein_config()
  expect_false(LFQData$new(prot$data, prot$config)$is_aggregatable())
  depth2 <- lfqdata$get_copy()
  depth2$set_config_value("hierarchy_depth", 2)
  expect_false(depth2$is_aggregatable())
})

test_that("hierarchy counts work without an nr_children column", {
  sim <- sim_lfq_data_peptide_config(n_proteins = 5, with_missing = FALSE)
  data <- sim$data
  data[[sim$config$nr_children]] <- NULL
  lfq <- LFQData$new(data, sim$config)
  summariser <- lfq$get_Summariser()
  counts <- summariser$hierarchy_counts_sample("long")
  expect_gt(nrow(counts), 0)
  expect_s3_class(summariser$plot_hierarchy_counts_sample(), "ggplot")
  expect_error(summariser$hierarchy_counts_sample(nr_children = 2), class = "prolfqua_error_missing_column")
})

test_that("LFQDataSummariser$percentage_abundance gives each protein's share of the total mean abundance", {
  x <- sim_lfq_data_protein_config(n_proteins = 5, with_missing = TRUE, seed = 1)
  lfq <- LFQData$new(x$data, x$config)
  res <- lfq$get_Summariser()$percentage_abundance()
  expect_setequal(unique(res$interaction), c("All", "group_A", "group_B", "group_Ctrl"))

  data <- lfq$data_long()
  all_means <- vapply(split(data$abundance, data$protein_Id), mean, numeric(1), na.rm = TRUE)
  all <- res[res$interaction == "All", ]
  expect_equal(all$meanAbundance, unname(all_means[all$protein_Id]))
  expect_equal(all$abundance_percent, unname(all_means[all$protein_Id] / sum(all_means) * 100))

  a <- data[data$group_ == "A", ]
  a_means <- vapply(split(a$abundance, a$protein_Id), mean, numeric(1), na.rm = TRUE)
  group_a <- res[res$interaction == "group_A", ]
  expect_equal(group_a$meanAbundance, unname(a_means[group_a$protein_Id]))

  for (part in split(res, res$interaction)) {
    expect_false(is.unsorted(part$meanAbundance))
    expect_equal(sum(part$abundance_percent), 100)
    expect_equal(part$abundance_percent_cumulative, cumsum(part$abundance_percent))
    expect_equal(part$percent_prot, seq_len(nrow(part)) / nrow(part) * 100)
  }
})
