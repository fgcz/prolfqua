# Null data with intensity-dependent loss, for the calibration of the missing-data methods.
# Protein means N(22, 1.5), residual sd from a scaled inverse chi-square (0.2, 8 df) rising up to 3x at low
# intensity, no true difference between the groups. Values are lost at random (5%) and below the 25% quantile
# (logistic, scale 0.5); peptides seen per sample (`nr_children`) fall at low intensity.
sim_null_mnar <- function(n_proteins = 1000, groups = c("Ctrl", "A"), n_per_group = 4, seed = 1) {
  withr::local_seed(seed)
  samples <- data.frame(
    sample = sprintf("%s_V%d", rep(groups, each = n_per_group), rep(seq_len(n_per_group), length(groups))),
    group = rep(groups, each = n_per_group)
  )
  mu <- stats::rnorm(n_proteins, 22, 1.5)
  sd_base <- sqrt(0.2^2 * 8 / stats::rchisq(n_proteins, 8))
  proteins <- data.frame(
    proteinID = sprintf("P%05d", seq_len(n_proteins)),
    idtype2 = "x",
    mu = mu,
    sd = sd_base * (1 + 2 * stats::plogis((20.5 - mu) / 0.7)),
    n_pep = pmin(1 + stats::rgeom(n_proteins, 0.3), 20)
  )
  cells <- merge(proteins, samples, by = NULL)
  cells$abundance <- cells$mu + stats::rnorm(nrow(cells), 0, cells$sd)
  threshold <- stats::quantile(cells$abundance, 0.25)
  lost <- stats::runif(nrow(cells)) < 0.05 + 0.95 * stats::plogis((threshold - cells$abundance) / 0.5)
  cells$nr_children <- pmax(
    1,
    stats::rbinom(nrow(cells), cells$n_pep, stats::plogis((cells$abundance - threshold + 1) / 0.7))
  )
  observed <- cells[!lost, c("proteinID", "idtype2", "sample", "group", "abundance", "nr_children")]
  setup <- .sim_setup(observed, list(group_ = "group"), peptide = FALSE, nr_children = "nr_children")
  LFQData$new(setup$data, setup$config)
}
