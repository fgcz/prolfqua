# Record: each result records the steps that produced it and the problems and dropped items on the way; one
# summary per step.

prov_peptide <- function(n_proteins = 10, seed = 42) {
  sim <- sim_lfq_data(level = "peptide", n_proteins = n_proteins, with_missing = FALSE, seed = seed)
  LFQData$new(sim$data, sim$config)
}

test_that("Record records events of its last step, skips empty ones and reports each event once", {
  record <- Record$new()
  record$add_step("step_a")
  record$record("features removed", c("p1", "p2", "p2"), "decoy")
  record$record("features removed", character(0), "none")
  record$add_step("step_b")
  record$record("fit failed", "p3", "singular design")
  events <- record$events()
  expect_equal(events$call, c("step_a", "step_b"))
  expect_equal(events$step_id, record$steps()$step_id)
  expect_equal(events$n, c(2L, 1L))
  expect_equal(events$ids[[1]], c("p1", "p2"))
  expect_equal(events$failure, c(FALSE, TRUE))
  expect_message(
    expect_warning(record$report(), "step_b: 1 fit failed .*singular design", class = "prolfqua_fit_failed"),
    "step_a: 2 features removed \\(e.g. p1, p2\\): decoy",
    class = "prolfqua_message"
  )
  expect_silent(record$report())
})

test_that("Record rejects unknown events and events recorded before any step", {
  record <- Record$new()
  expect_error(record$record("features removed", "p1", "decoy"), "before any step", class = "prolfqua_error")
  record$add_step("a")
  expect_error(record$record("rows removed", "p1", "decoy"), "unknown record event", class = "prolfqua_error")
})

test_that("a step links to its parents; merging keeps each step and its events once", {
  base <- Record$new()
  base$add_step("base")
  base$record("values set to NA", "p1", "zero")
  left <- base$clone(deep = TRUE)
  left$add_step("left")
  right <- base$clone(deep = TRUE)
  right$add_step("right")
  merged <- Record$new()
  merged$add_step("merge", inputs = list(left, right))
  steps <- merged$steps()
  expect_equal(steps$call, c("base", "left", "right", "merge"))
  expect_equal(steps$parents[[4]], c(left$head(), right$head()))
  expect_equal(steps$parents[[2]], base$head())
  expect_equal(nrow(merged$events()), 1L)
  expect_silent(merged$report())
})

test_that("a copied record is independent of the original", {
  record <- Record$new()
  record$add_step("a")
  record$record("features removed", "p1", "r")
  copy <- record$clone(deep = TRUE)
  copy$add_step("b")
  copy$record("features removed", "p2", "r")
  expect_equal(nrow(record$events()), 1L)
  expect_equal(nrow(copy$events()), 2L)
  expect_equal(nrow(record$steps()), 1L)
})

test_that("step ids do not use the random number generator", {
  set.seed(1)
  seed <- .Random.seed
  record <- Record$new()
  record$add_step("a", list(x = 1))
  record$add_step("b")
  expect_identical(.Random.seed, seed)
  expect_equal(length(unique(record$steps()$step_id)), 2L)
})

test_that("step arguments are encoded for JSON and other objects stop", {
  args <- .step_args(list(
    contrasts = c(AvsB = "group_A - group_B"),
    level = factor("a"),
    control = list(maxit = 10L, nested = list(tol = 1e-3)),
    table = data.frame(a = 1:3, b = 1:3),
    none = NULL
  ))
  expect_equal(args$contrasts, c(AvsB = "group_A - group_B"))
  expect_equal(args$level, "a")
  expect_equal(args$control$nested$tol, 1e-3)
  expect_equal(args$table, list(class = "data.frame", nrow = 3L, ncol = 2L))
  expect_error(.step_args(list(f = mean)), "cannot record an argument", class = "prolfqua_error")
  expect_error(.step_args(list(x = prov_peptide(3))), "cannot record an argument", class = "prolfqua_error")
})

test_that("remove_small_intensities records values set to NA and features removed in a new object", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  response <- lfq$response()
  features <- unique(data$peptide_Id)
  data[[response]][data$peptide_Id == features[1]] <- 1
  data[[response]][data$peptide_Id == features[2]][1] <- 1
  lfq <- LFQData$new(data, lfq$get_config())
  expect_message(
    filtered <- lfq$remove_small_intensities(threshold = 4),
    "values set to NA",
    class = "prolfqua_message"
  )
  events <- provenance(filtered)
  set_na <- events[events$event == "values set to NA", ]
  removed <- events[events$event == "features removed", ]
  n_samples <- length(unique(data$sampleName))
  expect_equal(set_na$n, n_samples + 1L)
  expect_equal(removed$n, 1L)
  expect_match(removed$ids[[1]], features[1], fixed = TRUE)
  expect_equal(set_na$response, response)
  expect_equal(set_na$call, "remove_small_intensities")
  expect_equal(utils::tail(settings(filtered), 1)$args[[1]], list(threshold = 4))
  # the original is unchanged
  expect_equal(nrow(provenance(lfq)), 0L)
  expect_identical(lfq$data_long(), data)
  expect_equal(settings(lfq)$call, "LFQData$new")
})

test_that("filter_qvalue records values set to NA and features removed in a new object", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  response <- lfq$response()
  features <- unique(data$peptide_Id)
  data$qValue[data$peptide_Id == features[1]] <- 0.5
  above_row <- which(data$peptide_Id == features[2])[1]
  data$qValue[above_row] <- 0.5
  na_row <- which(data$peptide_Id == features[3])[1]
  data$qValue[na_row] <- NA
  lfq <- LFQData$new(data, lfq$get_config())
  expect_message(
    filtered <- lfq$filter_qvalue(threshold = 0.01),
    "values set to NA",
    class = "prolfqua_message"
  )
  events <- provenance(filtered)
  set_na <- events[events$event == "values set to NA", ]
  removed <- events[events$event == "features removed", ]
  n_samples <- length(unique(data$sampleName))
  expect_equal(set_na$n, n_samples + 1L)
  expect_equal(removed$n, 1L)
  expect_match(removed$ids[[1]], features[1], fixed = TRUE)
  expect_equal(set_na$reason, "qValue above 0.01")
  expect_equal(set_na$response, response)
  expect_equal(set_na$call, "filter_qvalue")
  expect_equal(utils::tail(settings(filtered), 1)$args[[1]], list(threshold = 0.01, column = "qValue"))
  # the row above the threshold comes back with NA response, the row without q-value keeps its response
  kept <- filtered$data_long()
  expect_false(features[1] %in% kept$peptide_Id)
  expect_equal(nrow(kept), nrow(data) - n_samples)
  above <- kept[kept$peptide_Id == features[2] & kept$sampleName == data$sampleName[above_row], ]
  expect_true(is.na(above[[response]]))
  no_qvalue <- kept[kept$peptide_Id == features[3] & kept$sampleName == data$sampleName[na_row], ]
  expect_equal(no_qvalue[[response]], data[[response]][na_row])
  # the original is unchanged
  expect_equal(nrow(provenance(lfq)), 0L)
  expect_identical(lfq$data_long(), data)
  expect_equal(settings(lfq)$call, "LFQData$new")
})

test_that("filter_qvalue and filter_proteotypic stop on a missing column or a bad threshold", {
  lfq <- prov_peptide(3)
  expect_error(lfq$filter_qvalue(0.01, column = "q"), "`q`", class = "prolfqua_error_missing_column")
  expect_error(lfq$filter_qvalue("0.01"), "threshold", class = "prolfqua_error_bad_argument")
  expect_error(lfq$filter_proteotypic(), "`proteotypic`", class = "prolfqua_error_missing_column")
})

test_that("filter_proteotypic removes FALSE and NA rows and records the features removed in a new object", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  peptides <- dplyr::distinct(data, protein_Id, peptide_Id)
  proteins <- unique(peptides$protein_Id)
  multi <- dplyr::count(peptides, protein_Id) |>
    dplyr::filter(n > 1L, protein_Id != proteins[1])
  na_peptide <- peptides$peptide_Id[peptides$protein_Id == multi$protein_Id[1]][1]
  data$proteotypic <- data$protein_Id != proteins[1]
  data$proteotypic[data$peptide_Id == na_peptide] <- NA
  lfq <- LFQData$new(data, lfq$get_config())
  expect_message(
    filtered <- lfq$filter_proteotypic(),
    "features removed",
    class = "prolfqua_message"
  )
  kept <- filtered$data_long()
  expect_true(all(kept$proteotypic))
  expect_equal(nrow(kept), sum(data$proteotypic %in% TRUE))
  expect_false(na_peptide %in% kept$peptide_Id)
  expect_true(multi$protein_Id[1] %in% kept$protein_Id)
  events <- provenance(filtered)
  expect_equal(events$call, "filter_proteotypic")
  expect_equal(events$event, "features removed")
  removed_rows <- data[!(data$proteotypic %in% TRUE), ]
  expect_setequal(events$ids[[1]], .key_ids(removed_rows, lfq$hierarchy_keys()))
  expect_equal(events$n, dplyr::n_distinct(removed_rows$protein_Id, removed_rows$peptide_Id))
  expect_equal(events$reason, "not proteotypic (proteotypic)")
  expect_equal(utils::tail(settings(filtered), 1)$args[[1]], list(column = "proteotypic"))
  # the original is unchanged
  expect_equal(nrow(provenance(lfq)), 0L)
  expect_identical(lfq$data_long(), data)
})

test_that("functional methods leave the original LFQData unchanged", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  config <- lfq$get_config()
  renamed <- lfq$rename_response("intensity")
  expect_equal(renamed$response(), "intensity")
  expect_equal(lfq$response(), config$get_response())
  depth <- lfq$with_config("hierarchy_depth", 1L)
  expect_equal(depth$get_config()$hierarchy_depth, 1L)
  expect_equal(lfq$get_config()$hierarchy_depth, config$hierarchy_depth)
  subset <- lfq$with_data(data[data$protein_Id == data$protein_Id[1], ])
  expect_lt(nrow(subset$data_long()), nrow(data))
  expect_identical(lfq$data_long(), data)
  copied_config <- lfq$get_config()
  copied_config$hierarchy_depth <- 1L
  expect_equal(lfq$get_config()$hierarchy_depth, config$hierarchy_depth)
  expect_equal(settings(lfq)$call, "LFQData$new")
  expect_equal(settings(subset)$call, c("LFQData$new", "with_data"))
})

test_that("remove_decoys and remove_contaminants continue the record and leave the original unchanged", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  proteins <- unique(data$protein_Id)
  data$protein_Id[data$protein_Id == proteins[1]] <- paste0("REV_", proteins[1])
  data$protein_Id[data$protein_Id == proteins[2]] <- paste0("zz|CON_", proteins[2])
  lfq <- LFQData$new(data, lfq$get_config())
  withr::local_options(prolfqua.verbose = FALSE)
  targets <- lfq$remove_decoys()$remove_contaminants()
  events <- provenance(targets)
  expect_equal(events$call, c("remove_decoys", "remove_contaminants"))
  expect_equal(events$event, c("features removed", "features removed"))
  expect_equal(events$ids, list(paste0("REV_", proteins[1]), paste0("zz|CON_", proteins[2])))
  expect_equal(nrow(provenance(lfq)), 0L)
})

test_that("filter_proteins_by_peptide_count records the proteins removed", {
  lfq <- prov_peptide()
  withr::local_options(prolfqua.verbose = FALSE)
  counts <- table(unique(lfq$data_long()[c("protein_Id", "peptide_Id")])$protein_Id)
  lfq <- lfq$filter_proteins_by_peptide_count(threshold = 2)
  events <- provenance(lfq)
  expect_equal(events$call, "filter_proteins_by_peptide_count")
  expect_equal(events$event, "features removed")
  expect_setequal(events$ids[[1]], names(counts)[counts < 2])
})

test_that("a log transform records zeros set to NA; the record continues through transforms and subsets", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  data[[lfq$response()]][1:3] <- 0
  lfq <- LFQData$new(data, lfq$get_config())$with_config("is_response_transformed", FALSE)
  expect_message(
    transformed <- LFQDataTransformer$new(lfq)$log2()$robscale()$lfq,
    "transform_lfqdata: 3 values set to NA",
    class = "prolfqua_message"
  )
  events <- provenance(transformed)
  expect_equal(events$n, 3L)
  expect_equal(events$response, lfq$response())
  expect_equal(nrow(provenance(lfq)), 0L)
  subset <- transformed$get_subset(transformed$data_long()[1, ])
  expect_equal(provenance(subset), events)
  expect_equal(provenance(transformed$get_copy()), events)
  expect_equal(utils::tail(settings(subset)$call, 3), c("transform_lfqdata", "transform_lfqdata", "get_subset"))
})

test_that("prolfqua.verbose = FALSE silences the record message, not the record", {
  lfq <- prov_peptide()
  data <- lfq$data_long()
  data[[lfq$response()]][1] <- 0
  lfq <- LFQData$new(data, lfq$get_config())$with_config("is_response_transformed", FALSE)
  withr::local_options(prolfqua.verbose = FALSE)
  expect_silent(transformed <- LFQDataTransformer$new(lfq)$log2()$lfq)
  expect_equal(nrow(provenance(transformed)), 1L)
})

test_that("rlm aggregation gives one warning naming the non-converged proteins and records them", {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 20, seed = 42)
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- LFQData$new(sim$data, sim$config)
  n_warnings <- 0L
  protein <- withCallingHandlers(
    lfq$get_aggregator("rlm")$aggregate(),
    prolfqua_fit_failed = function(w) {
      n_warnings <<- n_warnings + 1L
      expect_match(conditionMessage(w), "'rlm' failed to converge")
      invokeRestart("muffleWarning")
    }
  )
  expect_equal(n_warnings, 1L)
  events <- provenance(protein)
  expect_equal(events$call, "aggregate")
  expect_equal(events$event, "fit warning")
  expect_true(events$failure)
  expect_true(all(events$ids[[1]] %in% protein$data_long()$protein_Id))
  expect_equal(utils::tail(settings(protein), 1)$args[[1]]$method, "rlm")
  expect_equal(nrow(provenance(lfq)), 0L)
})

test_that("an analysis built from filtered, transformed and aggregated data lists those steps in order", {
  lfq <- prov_peptide(20)
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- lfq$remove_small_intensities(threshold = 4)
  lfq <- transform_lfqdata(lfq, method = "robscale")
  protein <- lfq$get_aggregator("medpolish", prefix = "protein")$aggregate()
  facade <- build_contrast_analysis(protein, "~ group_", c(AvsC = "group_A - group_Ctrl"), "lm")
  steps <- settings(facade)
  expect_equal(
    steps$call,
    c(
      "LFQData$new",
      "remove_small_intensities",
      "transform_lfqdata",
      "aggregate",
      "build_model",
      "build_contrast_analysis"
    )
  )
  last <- utils::tail(steps, 1)
  expect_equal(last$args[[1]]$method$name, "lm")
  expect_equal(last$args[[1]]$contrasts, c(AvsC = "group_A - group_Ctrl"))
  expect_equal(last$parents[[1]], steps$step_id[5])
  expect_true(all(c("R", "prolfqua") %in% names(last$versions[[1]])))
})

# protein-level data where the first protein is observed in group Ctrl only
prov_one_group <- function() {
  sim <- sim_lfq_data(n_proteins = 10, with_missing = FALSE, seed = 42)
  data <- sim$data
  target <- unique(data$protein_Id)[1]
  data$abundance[data$protein_Id == target & data$group_ != "Ctrl"] <- NA
  lfq <- LFQData$new(data, sim$config)
  list(lfq = lfq, target = target)
}

prov_fit_warnings <- function(expr) {
  messages <- character(0)
  result <- withCallingHandlers(
    expr,
    prolfqua_fit_failed = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(result = result, messages = messages)
}

test_that("a failed fit gives one warning per step and an event with its reason", {
  withr::local_options(prolfqua.verbose = FALSE)
  fixture <- prov_one_group()
  res <- prov_fit_warnings(.build_model_strategy(fixture$lfq, strategy_lm(paste(fixture$lfq$response(), "~ group_"))))
  expect_length(res$messages, 1L)
  expect_match(res$messages, "contrasts can be applied only to factors with 2 or more levels")
  events <- provenance(res$result)
  failed <- events[events$event == "fit failed", ]
  expect_equal(failed$ids, list(fixture$target))
  expect_true(failed$failure)
  expect_equal(failed$call, "build_model")
  dropped <- events[events$event == "responses dropped", ]
  expect_equal(nrow(dropped), 0L)
})

test_that("missing responses dropped per fit are counted (G2.14b)", {
  withr::local_options(prolfqua.verbose = FALSE)
  fixture <- prov_one_group()
  data <- fixture$lfq$data_long()
  second <- unique(data$protein_Id)[2]
  data[[fixture$lfq$response()]][data$protein_Id == second][1:2] <- NA
  lfq <- LFQData$new(data, fixture$lfq$get_config())
  n_target <- sum(is.na(data[[fixture$lfq$response()]][data$protein_Id == fixture$target]))
  # lm: the one-group protein fails to fit, so none of its responses count as dropped; limma fits it with NA
  # coefficients and drops its missing responses
  expected <- list(lm = list(n = 2L, ids = second), limma = list(n = 2L + n_target, ids = c(fixture$target, second)))
  for (method in names(expected)) {
    facade <- suppressWarnings(build_contrast_analysis(lfq, "~ group_", c(AvsC = "group_A - group_Ctrl"), method))
    dropped <- provenance(facade$model)
    dropped <- dropped[dropped$event == "responses dropped", ]
    expect_equal(dropped$n, expected[[method]]$n, label = method)
    expect_setequal(dropped$ids[[1]], expected[[method]]$ids)
  }
})

test_that("limma records non-estimable coefficients as singular fits; lm_impute records the LOD refit", {
  withr::local_options(prolfqua.verbose = FALSE)
  fixture <- prov_one_group()
  contrasts <- c(AvsC = "group_A - group_Ctrl")
  limma <- prov_fit_warnings(build_contrast_analysis(fixture$lfq, "~ group_", contrasts, "limma"))
  expect_length(limma$messages, 0L)
  singular <- provenance(limma$result$model)
  expect_equal(singular$ids[singular$event == "fit singular"], list(fixture$target))
  # limma's warning about the NA coefficients is the singular-fit event, not a second one
  expect_false("fit warning" %in% singular$event)
  expect_false(any(singular$failure))
  for (method in c("lm_impute", "limma_impute")) {
    imputed <- prov_fit_warnings(build_contrast_analysis(fixture$lfq, "~ group_", contrasts, method))
    expect_length(imputed$messages, 0L)
    events <- provenance(imputed$result$model)
    lod <- events[events$event == "features imputed", ]
    expect_equal(lod$ids, list(fixture$target), label = method)
    expect_match(lod$reason, "^refit at the limit of detection", label = method)
    expect_false("fit warning" %in% events$event)
  }
})

test_that("a limma warning without singular rows is a fit warning with limma's text as the reason", {
  withr::local_options(prolfqua.verbose = FALSE)
  sim <- sim_lfq_data(n_proteins = 10, with_missing = FALSE, seed = 3)
  lfq <- LFQData$new(sim$data, sim$config)
  fit_limma <- .fit_limma
  local_mocked_bindings(.fit_limma = function(...) {
    warning("limma trouble")
    fit_limma(...)
  })
  expect_warning(
    facade <- build_contrast_analysis(lfq, "~ group_", c(AvsC = "group_A - group_Ctrl"), "limma"),
    "limma trouble",
    class = "prolfqua_fit_failed"
  )
  events <- provenance(facade$model)
  failed <- events[events$event == "fit warning", ]
  expect_equal(nrow(failed), 1L)
  expect_true(failed$failure)
  expect_equal(failed$reason, "limma: limma trouble")
  expect_equal(failed$n, 10L)
})

test_that("rlm non-convergence and lmer failures each give one warning for the fitting step", {
  withr::local_options(prolfqua.verbose = FALSE)
  sim <- sim_lfq_data(level = "peptide", n_proteins = 20, seed = 42)
  peptide <- LFQData$new(sim$data, sim$config)
  protein <- suppressWarnings(peptide$get_aggregator()$aggregate())
  rlm <- prov_fit_warnings(build_contrast_analysis(protein, "~ group_", c(AvsC = "group_A - group_Ctrl"), "rlm"))
  expect_length(rlm$messages, 1L)
  expect_match(rlm$messages, "fit warning.*'rlm' failed to converge")
  skip_if_not_installed("lme4")
  skip_if_not_installed("lmerTest")
  lmer <- suppressMessages(prov_fit_warnings(build_contrast_analysis(
    peptide,
    "~ group_ + (1 | peptide_Id) + (1 | sampleName)",
    c(AvsC = "group_A - group_Ctrl"),
    "lmer_nested"
  )))
  expect_length(lmer$messages, 1L)
  expect_match(lmer$messages, "fit failed")
})

test_that("an analysis lists a protein observed in one group only as not tested, with the reason", {
  withr::local_options(prolfqua.verbose = FALSE)
  fixture <- prov_one_group()
  contrasts <- c(AvsC = "group_A - group_Ctrl")
  lm <- prov_fit_warnings(build_contrast_analysis(fixture$lfq, "~ group_", contrasts, "lm"))$result
  events <- provenance(lm)
  absent <- events[events$event == "features not tested", ]
  expect_equal(absent$ids, list(fixture$target))
  expect_equal(absent$call, "build_contrast_analysis")
  expect_match(absent$reason, "^absent from contrast AvsC: fit failed: .*contrasts can be applied only to factors")
  expect_true(fixture$target %in% events$ids[[which(events$call == "build_model" & events$event == "fit failed")]])
  limma <- provenance(build_contrast_analysis(fixture$lfq, "~ group_", contrasts, "limma"))
  absent <- limma[limma$event == "features not tested", ]
  expect_equal(absent$ids, list(fixture$target))
  expect_equal(absent$reason, "absent from contrast AvsC: contrast not estimable")
})

test_that("an analysis reads the input data record, e.g. zeros set to NA by log2", {
  sim <- as_untransformed(sim_lfq_data(n_proteins = 10, with_missing = FALSE, seed = 42))
  sim$data$abundance[1:2] <- 0
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- LFQDataTransformer$new(LFQData$new(sim$data, sim$config))$log2()$lfq
  facade <- build_contrast_analysis(lfq, "~ group_", c(AvsC = "group_A - group_Ctrl"), "lm")
  events <- provenance(facade)
  zeros <- events[events$event == "values set to NA", ]
  expect_equal(zeros$call, "transform_lfqdata")
  expect_equal(zeros$n, 2L)
  expect_setequal(zeros$ids[[1]], sim$data$protein_Id[1:2])
})

test_that("hurdle_nested holds the steps of both component models", {
  sim <- sim_lfq_data(level = "peptide", n_proteins = 20, weight_missing = 0.4, seed = 42)
  withr::local_options(prolfqua.verbose = FALSE)
  lfq <- LFQData$new(sim$data, sim$config)
  facade <- build_contrast_analysis(
    lfq,
    "~ group_",
    c(AvsC = "group_A - group_Ctrl"),
    "hurdle_nested"
  )
  steps <- settings(facade)
  expect_equal(sum(steps$call == "build_model"), 2L)
  expect_equal(sum(steps$call == "LFQData$new"), 1L)
  last <- utils::tail(steps, 1)
  expect_equal(last$call, "build_contrast_analysis")
  expect_length(last$parents[[1]], 2L)
  expect_setequal(last$parents[[1]], steps$step_id[steps$call == "build_model"])
})

test_that("print() and summary() show a one-line record summary", {
  withr::local_options(prolfqua.verbose = FALSE)
  fixture <- prov_one_group()
  facade <- prov_fit_warnings(
    build_contrast_analysis(fixture$lfq, "~ group_", c(AvsC = "group_A - group_Ctrl"), "lm")
  )$result
  expect_output(print(facade), "Record: [0-9]+ steps; 1 failures and [0-9]+ other events; see settings\\(\\)")
  expect_output(print(summary(facade)), "Record: [0-9]+ steps; 1 failures and [0-9]+ other events")
  expect_output(print(fixture$lfq), "Record: 1 steps; 0 failures and 0 other events")
  expect_output(print(summary(facade$model)), "Steps:")
  expect_output(print(facade$model), "Last step: build_model")
})

test_that("write_record() output validates against the schema for every result type", {
  skip_if_not_installed("jsonvalidate")
  withr::local_options(prolfqua.verbose = FALSE)
  schema <- system.file("schema", "analysis_record.schema.json", package = "prolfqua")
  expect_true(nzchar(schema))
  fixture <- prov_one_group()
  lfq <- fixture$lfq
  contrasts <- c(AvsC = "group_A - group_Ctrl")
  model <- suppressWarnings(build_model(lfq, "~ group_"))
  reduced <- suppressWarnings(build_model(lfq, "~ 1"))
  lm <- suppressWarnings(build_contrast_analysis(lfq, "~ group_", contrasts, "lm"))
  limma <- suppressWarnings(build_contrast_analysis(lfq, "~ group_", contrasts, "limma"))
  results <- list(
    lfqdata = lfq$remove_small_intensities(threshold = 4),
    model = model,
    analysis = lm,
    nested_test = suppressWarnings(nested_model_test(model, reduced)),
    comparison = ContrastsComparison$new(list(lm = lm, limma = limma)),
    merged = merge_contrasts_results(lm$contrast, limma$contrast)
  )
  for (name in names(results)) {
    path <- write_record(results[[name]], withr::local_tempfile(fileext = ".json"))
    expect_true(jsonvalidate::json_validate(path, schema, engine = "ajv"), label = name)
    written <- jsonlite::read_json(path)
    expect_equal(length(written$steps), nrow(settings(results[[name]])), label = name)
    expect_equal(length(written$events), nrow(provenance(results[[name]])), label = name)
  }
})
