# Fill missing responses with predictions from per-feature linear models

Completes the data to every feature x every sample and fills each
missing response cell with
[`predict()`](https://rdrr.io/r/stats/predict.html) of that feature's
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
  the model was fitted on (same response and feature_id)

## Value

a new [`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md)
holding every feature x sample row with missing responses filled, and
two added columns: `imputed`, TRUE for a filled cell, and
`imputation_route`, the route of the row's feature. Its
[`provenance`](https://fgcz.github.io/prolfqua/reference/settings.md)
lists the features imputed per route.

## Details

Each feature gets one route, checked in this order:

- complete:

  no missing cell.

- lod_refit:

  the feature was refitted at the LOD by the `lm_impute` facade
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
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 30, weight_missing = 0.5)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 89 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
mod <- build_model(lfqdata, "~ group_")
#> build_model: 2 fit singular (e.g. LlQY7I~3486, kuzwUH~9404): coefficients not estimable or fewer than 2 residual df
#> build_model: 89 responses dropped (e.g. 0m5WN4~6730, 7QuTub~6175, 7cbcrd~2687, 9VUkAq~3402, BEJI92~2727, ...): NA response (missing observation) left out of the fit
#> See provenance().
filled <- impute_from_model(mod, lfqdata)
#> impute_from_model: 18 features imputed (e.g. 0m5WN4~6730, 7QuTub~6175, 7cbcrd~2687, 9VUkAq~3402, BEJI92~2727, ...): missing responses predicted by the observed-data fit
#> See provenance().
table(filled$data_long()$imputation_route)
#> 
#> complete   fitted     none 
#>       96      216       48 
n_missing <- function(x) sum(is.na(x$data_long()$abundance))
stopifnot(n_missing(filled) <= n_missing(lfqdata))
provenance(filled)
#> # A tibble: 3 × 8
#>   step_id          call              event       n ids   reason failure response
#>   <chr>            <chr>             <chr>   <int> <lis> <chr>  <lgl>   <chr>   
#> 1 654b8cf0df7bee7c build_model       fit si…     2 <chr> coeff… FALSE   NA      
#> 2 654b8cf0df7bee7c build_model       respon…    89 <chr> NA re… FALSE   NA      
#> 3 5398c949e1254287 impute_from_model featur…    18 <chr> missi… FALSE   abundan…
```
