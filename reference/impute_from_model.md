# Fill missing responses with predictions from per-subject linear models

Completes the data to every subject x every sample and fills each
missing response cell with
[`predict()`](https://rdrr.io/r/stats/predict.html) of that subject's
fitted `lm`, on the response scale. Observed values are left unchanged.
The imputed values carry no noise.

## Usage

``` r
impute_from_model(model, lfqdata)
```

## Arguments

- model:

  a `Model` with `lm` fits, as returned by
  [`build_model`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  or the `model` of a
  [`build_contrast_analysis`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)`(method = "lm_impute")`
  result

- lfqdata:

  the [`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md)
  the model was fitted on (same response and subject_id)

## Value

list with `lfqdata`, a new
[`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md)
holding every subject x sample row with missing responses filled, and
`summary`, a tibble with the subject_id columns and `n_observed`,
`n_imputed` and `route` per subject

## Details

Each subject gets one route, checked in this order:

- complete:

  no missing cell.

- lod_refit:

  the subject was refitted at the LOD by the `lm_impute` facade
  (`model_df$imputed`); that fit's predictions fill the missing cells.

- fitted:

  the observed-data fit has no NA coefficient and knows every factor
  level of the missing cells; its predictions fill them.

- none:

  no usable fit; the missing cells stay NA.

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`pivot_model_contrasts_to_wide()`](https://fgcz.github.io/prolfqua/reference/pivot_model_contrasts_to_wide.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> setup_analysis: added 89 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
mod <- build_model(lfqdata, "~ group_")
#> fit (Model): 2 singular fits (e.g. LlQY7I~3486, kuzwUH~9404): coefficients not estimable or fewer than 2 residual df
#> fit (Model): 89 missing responses dropped (e.g. 0m5WN4~6730, 7QuTub~6175, 7cbcrd~2687, 9VUkAq~3402, BEJI92~2727, ...): NA response (missing observation) left out of the fit
#> See $provenance().
res <- impute_from_model(mod, lfqdata)
table(res$summary$route)
#> 
#> complete   fitted     none 
#>        8       18        4 
n_missing <- function(x) sum(is.na(x$data_long()$abundance))
stopifnot(n_missing(res$lfqdata) <= n_missing(lfqdata))
```
