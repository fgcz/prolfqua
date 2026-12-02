# Deprecated arguments

These arguments were renamed or retired. The old names still work and
warn; following the policy in
[prolfqua-package](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md),
they call [`.Defunct()`](https://rdrr.io/r/base/Defunct.html) in a later
release.

## Details

Simulator arguments of
[`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md),
[`sim_lfq_data_peptide_config()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data_peptide_config.md),
[`sim_lfq_data_protein_config()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data_protein_config.md)
and
[`sim_lfq_data_2factor_config()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data_2factor_config.md):

- `Nprot`: use `n_proteins`

- `N`: use `n_per_group`

- `PEPTIDE`: use `peptide`

- `TWO`: use `two_factor`

Argument of
[`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md):

- `.data`: use `data`

Argument of
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md):

- `model_name`: never used; the merged model is named after its inputs,
  `<prefer>_<add>`
