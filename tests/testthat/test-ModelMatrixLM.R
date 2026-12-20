# The matrix fit of the lm, deqms and lm_impute facades gives the numbers of the per-protein lm fits

matrix_lm_input <- function(design = "one_factor", weight_missing = 0.6, seed = 11) {
  sim <- sim_lfq_data(n_proteins = 60, weight_missing = weight_missing, n_per_group = 3, design = design, seed = seed)
  LFQData$new(sim$data, sim$config)
}

matrix_lm_contrasts <- list(
  one_factor = c(BvsA = "group_B - group_A", CtrlvsA = "group_Ctrl - group_A"),
  two_factor = c(BvsA = "TreatmentB - TreatmentA", ZvsX = "BackgroundZ - BackgroundX")
)

matrix_lm_formula <- c(one_factor = "~ group_", two_factor = "~ Treatment + Background")

# the events of a model's record, without the step ids each run gives anew
record_events <- function(model) model$get_record()$events()[c("event", "ids", "reason")]

# numbers within rounding, every other column and every NA identical
expect_same_table <- function(actual, expected) {
  actual <- as.data.frame(actual)
  expected <- as.data.frame(expected)
  expect_identical(names(actual), names(expected))
  for (column in names(expected)) {
    expect_identical(is.na(actual[[column]]), is.na(expected[[column]]), label = column)
    if (is.numeric(expected[[column]])) {
      expect_equal(actual[[column]], expected[[column]], tolerance = 1e-10, label = column)
    } else {
      expect_identical(actual[[column]], expected[[column]], label = column)
    }
  }
}

test_that("the matrix fit gives the contrasts and accessors of the per-protein lm fits", {
  for (design in names(matrix_lm_formula)) {
    lfq <- matrix_lm_input(design)
    for (weights in list(NULL, lfq$nr_children_col())) {
      strategy <- strategy_lm(paste(lfq$response(), matrix_lm_formula[[design]]), weights = weights)
      # both report the proteins whose fit fails
      per_protein <- suppressWarnings(suppressMessages(.build_model_strategy(lfq, strategy)))
      matrix_fit <- suppressWarnings(suppressMessages(.build_model_matrix_lm(lfq, strategy)))
      contrasts <- matrix_lm_contrasts[[design]]
      expect_same_table(
        suppressWarnings(ContrastsMatrixLM$new(matrix_fit, contrasts)$get_contrasts(all = TRUE)),
        suppressWarnings(Contrasts$new(per_protein, contrasts)$get_contrasts(all = TRUE))
      )
      expect_same_table(matrix_fit$model_df, per_protein$model_df[names(matrix_fit$model_df)])
      expect_same_table(.model_coef(matrix_fit), .model_coef(per_protein))
      expect_same_table(.model_vcov(matrix_fit), .model_vcov(per_protein))
      expect_same_table(.model_nobs(matrix_fit), .model_nobs(per_protein))
      expect_same_table(.model_values(matrix_fit, lfq), .model_values(per_protein, lfq))
      # predict.lm() warns for rank-deficient fits, and qt() for group means without residual df
      expect_same_table(
        .model_predict(matrix_fit, lfq$data_long()),
        suppressWarnings(.model_predict(per_protein, lfq$data_long()))
      )
      features <- unique(lfq$data_long()$protein_Id)[1:5]
      expect_same_table(
        .model_group_means(matrix_fit, features),
        suppressWarnings(.model_group_means(per_protein, features))
      )
      expect_identical(record_events(matrix_fit), record_events(per_protein))
    }
  }
})

test_that("a protein whose lm fails keeps the error message of lm()", {
  lfq <- matrix_lm_input()
  data <- lfq$data_long()
  protein <- unique(data$protein_Id)[1]
  data$abundance[data$protein_Id == protein & data$group_ != "A"] <- NA
  lfq <- lfq$with_data(data)
  strategy <- strategy_lm(paste(lfq$response(), "~ group_"))
  matrix_fit <- suppressWarnings(suppressMessages(.build_model_matrix_lm(lfq, strategy)))
  per_protein <- suppressWarnings(suppressMessages(.build_model_strategy(lfq, strategy)))
  expect_false(matrix_fit$model_df$has_model_fit[matrix_fit$model_df$protein_Id == protein])
  failed <- function(model) {
    events <- model$get_record()$events()
    events[events$event == "fit failed", c("ids", "reason")]
  }
  expect_identical(failed(matrix_fit), failed(per_protein))
})

test_that("lm_impute on the matrix fit gives the contrasts of build_model_impute() in every mode", {
  lfq <- matrix_lm_input(weight_missing = 0.7)
  strategy <- strategy_lm(paste(lfq$response(), "~ group_"), weights = lfq$nr_children_col())
  contrasts <- matrix_lm_contrasts$one_factor
  for (lod_weight in c("rescue", "rescue_empty", "detection", "detection_p0_sample", "tobit", "posterior")) {
    for (borrow_method in c("sigma", "vcov")) {
      per_protein <- suppressWarnings(suppressMessages(
        build_model_impute(lfq, strategy, borrow_method = borrow_method, lod_weight = lod_weight)
      ))
      matrix_fit <- suppressWarnings(suppressMessages(
        .build_model_matrix_lm_impute(lfq, strategy, borrow_method = borrow_method, lod_weight = lod_weight)
      ))
      expect_same_table(
        suppressWarnings(ContrastsMatrixLM$new(matrix_fit, contrasts)$get_contrasts(all = TRUE)),
        suppressWarnings(Contrasts$new(per_protein, contrasts)$get_contrasts(all = TRUE))
      )
      expect_same_table(matrix_fit$model_df, per_protein$model_df[names(matrix_fit$model_df)])
      expect_same_table(.model_coef(matrix_fit), .model_coef(per_protein))
      expect_same_table(.model_values(matrix_fit, lfq), .model_values(per_protein, lfq))
      expect_identical(record_events(matrix_fit), record_events(per_protein))
    }
  }
})

test_that("impute_from_model() fills the cells of the lm_impute matrix fit as those of build_model_impute()", {
  lfq <- matrix_lm_input(weight_missing = 0.7)
  strategy <- strategy_lm(paste(lfq$response(), "~ group_"), weights = lfq$nr_children_col())
  per_protein <- suppressMessages(build_model_impute(lfq, strategy))
  matrix_fit <- suppressMessages(.build_model_matrix_lm_impute(lfq, strategy))
  filled <- function(model) suppressMessages(impute_from_model(model, lfq))$data_long()
  expect_same_table(filled(matrix_fit), filled(per_protein))
})
