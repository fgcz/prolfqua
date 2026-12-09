#' Generate random identifier strings of a fixed length
#' @param N number of identifiers to generate
#' @param str_length length of each generated identifier
#' @noRd
.generate_random_string <- function(N, str_length) {
  random_string <- vector(mode = "character", length = N)
  digits <- 0:9
  for (i in seq_len(N)) {
    random_string[i] <- paste(sample(digits, str_length, replace = TRUE), collapse = "")
  }
  random_string
}


#' Simulate raw protein- or peptide-level data
#'
#' Draws protein abundances from a log-normal distribution and shifts them by group-specific fold changes for
#' down-, up- and not-regulated proteins; with `peptide = TRUE`, each protein gets a geometric number of peptides,
#' each with its own log-normal abundance around the protein's, shifted by the protein's fold changes.
#' @return A data frame containing simulated LFQ data.
#' @param n_proteins one positive whole number of proteins
#' @param n_per_group one positive whole number of samples per group
#' @param fc named list with one named numeric vector per group: fold changes of the down (D), up (U) and not (N)
#'   regulated proteins
#' @param prop named list with one named numeric vector per group: percentages of down (D), up (U) and not (N)
#'   regulated proteins
#' @param mean_prot one positive number, the mean protein abundance on the natural scale
#' @param sdlog one non-negative number, the standard deviation of the log-normal abundance distribution
#' @param probability_of_success one number in (0, 1], the probability of success of the geometric distribution of
#'   peptide counts
#' @param peptide one TRUE/FALSE: TRUE simulates peptide-level data, FALSE protein-level data
#' @noRd
.sim_lfq_data_raw <- function(
  n_proteins = 20,
  n_per_group = 4,
  fc = list(A = c(D = -2, U = 2, N = 0), B = c(D = 1, U = -4)),
  prop = list(A = c(D = 10, U = 10), B = c(D = 5, U = 20)),
  mean_prot = 20,
  sdlog = log(1.2),
  probability_of_success = 0.3,
  peptide = FALSE
) {
  n_proteins <- .assert_count(n_proteins)
  n_per_group <- .assert_count(n_per_group)
  .assert_number(mean_prot, "be one positive number", function(v) v > 0)
  .assert_number(sdlog, "be one non-negative number", function(v) v >= 0)
  .assert_number(probability_of_success, "be one number in (0, 1]", function(v) v > 0 && v <= 1)
  .assert_flag(peptide)
  proteins <- stringi::stri_rand_strings(n_proteins, 6)
  idtype2 <- .generate_random_string(n_proteins, 4)
  # simulate number of peptides per protein
  nrpeptides <- rgeom(n = n_proteins, probability_of_success) + 1

  prot <- data.frame(
    proteinID = proteins,
    idtype2 = idtype2,
    nrPeptides = nrpeptides,
    average_prot_abundance = rlnorm(n_proteins, log(mean_prot), sdlog = sdlog),
    mean_Ctrl = 0,
    N_Ctrl = n_per_group,
    sd = 1
  )

  for (i in seq_along(fc)) {
    name <- names(fc)[i]
    fcx <- fc[[i]]
    propx <- prop[[i]]
    if (!"N" %in% names(fcx)) {
      fcx["N"] <- 0
    }
    if (!"N" %in% names(propx)) {
      propx["N"] <- 100 - sum(propx)
    }

    FC <- rep(fcx, ceiling(propx / 100 * n_proteins)) |> head(n = n_proteins)

    # add regulation to group A.
    group_mean <- paste0("mean_", name)
    group_size <- paste0("N_", name)
    prot <- prot |> dplyr::mutate(!!group_mean := FC, !!group_size := n_per_group)
  }

  if (peptide) {
    # add row for each protein
    peptide_df <- prot |> tidyr::uncount(nrPeptides)
    # create peptide ids
    peptide_df$peptideID <- stringi::stri_rand_strings(sum(prot$nrPeptides), 8)
    # one abundance per peptide, the same in every group: the groups differ by the protein's fold change only
    peptide_df$avg_peptide_abd <- rlnorm(
      nrow(peptide_df),
      meanlog = log(peptide_df$average_prot_abundance),
      sdlog = sdlog
    )
  } else {
    peptide_df <- prot
  }

  # transform into long format
  peptide_df2 <- peptide_df |>
    tidyr::pivot_longer(cols = dplyr::starts_with(c("mean", "N_")), names_to = "group", values_to = "mean")
  peptide_df2 <- peptide_df2 |> tidyr::separate_wider_delim(group, delim = "_", names = c("what", "group"))
  peptide_df2 <- peptide_df2 |> tidyr::pivot_wider(names_from = "what", values_from = mean)

  nrpep <- nrow(peptide_df2)
  sampled_data <- matrix(nrow = nrpep, ncol = n_per_group)
  colnames(sampled_data) <- paste0("V", seq_len(ncol(sampled_data)))

  peptide_df2$average_prot_abundance <- peptide_df2$average_prot_abundance - peptide_df2$mean
  means <- peptide_df2$average_prot_abundance
  if (peptide) {
    peptide_df2$avg_peptide_abd <- peptide_df2$avg_peptide_abd - peptide_df2$mean
    means <- peptide_df2$avg_peptide_abd
  }
  for (i in seq_len(nrpep)) {
    sampled_data[i, ] <- rnorm(peptide_df2$N[i], means[i], peptide_df2$sd[i])
  }

  x <- dplyr::bind_cols(peptide_df2, sampled_data)

  peptide_abundances <- x |>
    tidyr::pivot_longer(
      dplyr::starts_with("V"),
      names_to = "Replicate",
      values_to = "abundance"
    )
  peptide_abundances <- peptide_abundances |>
    tidyr::unite("sample", group, Replicate, remove = FALSE)
  peptide_abundances
}


#' Simulate LFQ data with its configuration
#'
#' Simulated protein or peptide intensities with missing values that are more likely at low intensity, returned with
#' a matching [AnalysisConfiguration], ready for `LFQData$new()`. Protein abundances are log-normal and shifted by
#' group-specific fold changes for down-, up- and not-regulated proteins; at peptide level each protein gets a
#' geometric number of peptides, each with its own abundance, shifted by the protein's fold changes.
#'
#' @param level one of `"protein"` (default) or `"peptide"`
#' @param design `"one_factor"` (default): one factor `group_` with the groups A, B and Ctrl; `"two_factor"`: a 2 x 2
#'   design of `Treatment` and `Background`
#' @param n_proteins one positive whole number of proteins to simulate
#' @param n_per_group one positive whole number of samples per group
#' @param with_missing one TRUE/FALSE: add missing values (default TRUE)
#' @param weight_missing one number in \[0, 1\]; greater weight means more missingness
#' @param paired one TRUE/FALSE: add a factor `subject_` pairing the samples across groups; `"one_factor"` only
#' @param seed NULL or one whole number; NULL sets no seed
#' @return A list with the simulated `data` and its analysis `config`. The abundances are log2 intensities, and the
#'   configuration marks the response as transformed.
#' @export
#' @examples
#' x <- sim_lfq_data()
#' stopifnot("data.frame" %in% class(x$data))
#' stopifnot("AnalysisConfiguration" %in% class(x$config))
#' x <- sim_lfq_data(with_missing = FALSE)
#' stopifnot(sum(is.na(x$data$abundance)) == 0)
#' xp <- sim_lfq_data(with_missing = FALSE, paired = TRUE)
#' stopifnot(length(xp$config$factors) == 2)
#' stopifnot(nrow(xp$data) == nrow(x$data))
#' pep <- sim_lfq_data(level = "peptide", n_proteins = 5)
#' head(pep$data)
#' two <- sim_lfq_data(design = "two_factor")
#' table(two$data$Treatment, two$data$Background)
#' @srrstats {G2.0a} The help pages state the expected length of every vector input of the simulators,
#'   `LFQData$new()`, `null_split_check()`, the sample-size methods and the strategies ("one TRUE/FALSE", "one positive
#'   whole number", "numeric vector").
#' @srrstats {G2.4a} Counts (`n_proteins`, `n_per_group`, `n_splits`, `n_features`) must be whole numbers and are
#'   converted with `as.integer()` (`.assert_count()`, test-input-types.R).
#' @srrstats {G5.1} Documented simulators and bundled datasets are publicly available for tests and examples.
#' @srrstats {G5.5} `sim_lfq_data()` takes a seed (default 1234) and restores the calling RNG state; the
#'   internal raw generator draws from the caller's RNG, and the tests seed it with `withr::with_seed()`.
sim_lfq_data <- function(
  level = "protein",
  design = "one_factor",
  n_proteins = 10,
  n_per_group = 4,
  with_missing = TRUE,
  weight_missing = 0.2,
  paired = FALSE,
  seed = 1234
) {
  level <- .arg_match_prolfqua(level, c("protein", "peptide"), "level")
  design <- .arg_match_prolfqua(design, c("one_factor", "two_factor"), "design")
  .assert_simulation_args(n_proteins, weight_missing)
  n_per_group <- .assert_count(n_per_group)
  .assert_flag(with_missing)
  .assert_flag(paired)
  .assert_seed(seed)
  if (paired && design == "two_factor") {
    abort_bad_argument("paired", "be FALSE for `design = \"two_factor\"`")
  }
  peptide <- level == "peptide"
  .with_sim_seed(seed, {
    if (design == "one_factor") {
      data <- .sim_lfq_data_raw(n_proteins = n_proteins, n_per_group = n_per_group, peptide = peptide)
      factors <- list(group_ = "group")
    } else {
      data <- .sim_lfq_data_raw(
        n_proteins = n_proteins,
        n_per_group = n_per_group,
        peptide = peptide,
        fc = list(A = c(D = -2, U = 2, N = 0), B = c(D = 1, U = -4), C = c(D = -1, U = -4)),
        prop = list(A = c(D = 10, U = 10), B = c(D = 5, U = 20), C = c(D = 15, U = 25))
      )
      data <- data |>
        mutate(
          Treatment = case_when(group %in% c("Ctrl", "A") ~ "A", TRUE ~ "B"),
          Background = case_when(group %in% c("Ctrl", "C") ~ "Z", TRUE ~ "X")
        )
      factors <- list(Treatment = "Treatment", Background = "Background")
    }
    if (paired) {
      annot <- data |> select(sample, group) |> distinct()
      annot <- annot |> mutate(subject = paste0("P", row_number()), .by = "group")
      data <- inner_join(annot, data, by = c("group", "sample"), relationship = "one-to-many")
      factors <- c(factors, list(subject_ = "subject"))
    }
    if (peptide) {
      data$nr_children <- 1
    }
    if (with_missing) {
      data <- data[!which_missing(data$abundance, weight_missing = weight_missing), ]
    }
    .sim_setup(
      data,
      factors,
      peptide = peptide,
      nr_children = if (peptide) "nr_children" else "nrPeptides",
      factor_depth = if (design == "two_factor") 2 else 1
    )
  })
}


#' Draw missing values for an intensity vector based on its values
#'
#' Each value goes missing at random with a probability that falls with its intensity (through its normal
#' quantile), so low intensities go missing more often, as in LFQ data.
#' @return A logical vector indicating which values are missing.
#' @param x numeric vector of intensities without NA
#' @param weight_missing one number in \[0, 1\]; greater weight means more missing values
#' @examples
#' which_missing(2**rnorm(10,2,0.4))
#'
#' @noRd
which_missing <- function(x, weight_missing = 0.2) {
  if (!is.numeric(x) || anyNA(x)) {
    abort_bad_argument("x", "be a numeric vector without NA")
  }
  .assert_number(weight_missing, "be one number in [0, 1]", function(v) v >= 0 && v <= 1)
  missing_prop <- pnorm(x, mean = mean(x), sd = sd(x))
  # sample TRUE or FALSE with propability in missing_prop
  samplemiss <- function(missing_prop) {
    mp <- c((1 - missing_prop) * weight_missing, missing_prop * 3)
    mp <- mp / sum(mp)
    sample(c(TRUE, FALSE), size = 1, replace = TRUE, prob = mp)
  }

  missing_values <- vapply(missing_prop, samplemiss, logical(1))
  missing_values
}

#' Evaluates code with a fixed seed, or with the current RNG state when seed is NULL.
#' @param seed random seed or NULL
#' @param code expression evaluated with the selected random-number state
#' @noRd
.with_sim_seed <- function(seed, code) {
  if (is.null(seed)) code else withr::with_seed(seed, code)
}

#' Shared tail of sim_lfq_data(): configuration of the simulated columns and setup_analysis().
#' @param data long-format measurement data frame
#' @param factors named list of explanatory-variable columns
#' @param peptide whether the input contains peptide-level measurements
#' @param nr_children column tracking measured child-feature counts
#' @param factor_depth number of configured factors included in summaries and plots
#' @noRd
.sim_setup <- function(data, factors, peptide, nr_children = "nr_children", factor_depth = 1) {
  data$qValue <- 0
  config <- AnalysisConfiguration$new()
  config$file_name <- "sample"
  config$nr_children <- nr_children
  config$factors <- factors
  config$factor_depth <- factor_depth
  config$hierarchy[["protein_Id"]] <- c("proteinID", "idtype2")
  if (peptide) {
    config$hierarchy[["peptide_Id"]] <- "peptideID"
  }
  config$set_response("abundance")
  # the simulated abundances are log2 intensities
  config$is_response_transformed <- TRUE
  list(data = setup_analysis(data, config), config = config)
}


#' Shared body of sim_build_models_lm() and sim_build_models_lmer(). mixed = TRUE simulates peptides, adds the random
#'
#' effects (1|peptide_Id) + (1|sampleName) and fits with strategy_lmer(); its "parallel3" data ignores n_proteins,
#' with_missing and weight_missing.
#' @param model model or model specification used by the operation
#' @param n_proteins number of simulated proteins
#' @param with_missing include simulated missing measurements
#' @param weight_missing weight controlling simulated missingness
#' @param mixed fit a nested mixed model rather than an aggregated linear model
#' @noRd
.sim_build_models <- function(model, n_proteins, with_missing, weight_missing, mixed) {
  if (model != "parallel3") {
    istar <- sim_lfq_data(
      level = if (mixed) "peptide" else "protein",
      design = "two_factor",
      n_proteins = n_proteins,
      with_missing = with_missing,
      weight_missing = weight_missing
    )
  } else if (mixed) {
    istar <- sim_lfq_data(level = "peptide")
  } else {
    istar <- sim_lfq_data(n_proteins = n_proteins, with_missing = with_missing, weight_missing = weight_missing)
  }
  istar <- prolfqua::LFQData$new(istar$data, istar$config)
  rhs <- c(
    factors = "~ Treatment + Background",
    interaction = "~ Treatment * Background",
    parallel2 = "~ Treatment",
    parallel3 = "~ group_"
  )[[model]]
  if (mixed) {
    rhs <- paste0(rhs, " + (1|peptide_Id) + (1|sampleName)")
  }
  strategy <- if (mixed) strategy_lmer else strategy_lm
  .build_model_strategy(istar, strategy(paste0(istar$response(), rhs)))
}

#' Build linear models on simulated data for testing
#' @param model design: `"parallel2"`, `"parallel3"`, `"factors"` or `"interaction"`
#' @param n_proteins number of simulated proteins
#' @param with_missing include simulated missing measurements
#' @param weight_missing weight controlling simulated missingness
#' @return a `Model` object with one linear model per simulated protein, fitted with [build_model()]
#' @noRd
.sim_build_models_lm <- function(
  model = c("parallel2", "parallel3", "factors", "interaction"),
  n_proteins = 10,
  with_missing = TRUE,
  weight_missing = 1
) {
  .sim_build_models(match.arg(model), n_proteins, with_missing, weight_missing, mixed = FALSE)
}

#' Build mixed-effects models on simulated data for testing
#' @return a `Model` object with one mixed-effects model per simulated protein, fitted with [build_model()]
#' @noRd
.sim_build_models_lmer <- function(
  model = c("parallel2", "parallel3", "factors", "interaction"),
  n_proteins = 10,
  with_missing = TRUE,
  weight_missing = 1
) {
  .sim_build_models(match.arg(model), n_proteins, with_missing, weight_missing, mixed = TRUE)
}


#' Fit a linear model to simulated data for examples
#' @param model design: `"parallel2"`, `"parallel3"`, `"factors"` or `"interaction"`
#' @return an `lm` object fitted to one simulated protein
#' @noRd
.sim_make_model_lm <- function(model = c("parallel2", "parallel3", "factors", "interaction")) {
  .sim_build_models_lm(model = match.arg(model), n_proteins = 1, with_missing = FALSE)$model_df$linear_model[[1]]
}


#' Fit a mixed-effects model to simulated data for examples
#' @param model design: `"parallel2"`, `"parallel3"`, `"factors"` or `"interaction"`
#' @return an `lmerModLmerTest` object, the first successful fit among ten simulated proteins
#' @noRd
.sim_make_model_lmer <- function(model = c("parallel2", "parallel3", "factors", "interaction")) {
  model_df <- .sim_build_models_lmer(model = match.arg(model), n_proteins = 10, with_missing = FALSE)$model_df
  # first protein with a successful fit (is_singular is NA where the fit failed)
  model_df$linear_model[!is.na(model_df$is_singular)][[1]]
}
