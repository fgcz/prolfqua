# Extracted from test-transform_lfqdata.R:63

# prequel ----------------------------------------------------------------------
transform_sim <- function() {
  sim <- sim_lfq_data(n_proteins = 20, with_missing = FALSE)
  LFQData$new(sim$data, sim$config)
}

# test -------------------------------------------------------------------------
skip_if_not_installed("vsn")
lfq <- transform_sim()
res <- suppressMessages(transform_lfqdata(lfq, "vsn"))
