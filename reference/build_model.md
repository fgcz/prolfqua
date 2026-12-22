# Build protein models from data

Fits one model per feature (by default per protein) and returns the fits
with their status. Failed fits are kept as rows without a model. Use it
for coefficients and ANOVA tables; for contrasts use
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).

## Usage

``` r
build_model(lfqdata, modelstr, method = "lm", ...)
```

## Arguments

- lfqdata:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

- modelstr:

  right-hand side of the model formula, e.g. `"~ group_"`; the response
  of `lfqdata` is prepended

- method:

  model fitted per feature: `"lm"` (linear model), `"lmer"` (linear
  mixed model, [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html)),
  `"rlm"` (robust linear model,
  [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html)) or `"rfit"`
  (rank-based regression,
  [`Rfit::rfit`](https://rdrr.io/pkg/Rfit/man/rfit.html))

- ...:

  arguments of the method:

  all

  :   `model_name`, name of the model in the results

  `"lm"`

  :   `weights`, a column of `lfqdata` with observation weights (default
      none)

  `"lmer"`

  :   `control`, arguments of
      [`lme4::lmerControl()`](https://rdrr.io/pkg/lme4/man/lmerControl.html),
      e.g. `list(optimizer = "bobyqa")`

  `"rlm"`

  :   `control`, `maxit` (default 20) and `acc` (default 1e-4, relative
      change of the IRLS residuals)

  `"rfit"`

  :   `control`, `maxit` (default 200) and `reltol` (default
      `.Machine$double.eps^(3/4)`) of the minimisation of Jaeckel's
      dispersion

## Value

a model object with the methods of
[ModelInterface](https://fgcz.github.io/prolfqua/reference/ModelInterface.md)
(`$get_coefficients()`) and the table of fits `$model_df`; compare
models with
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 34 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
mod <- build_model(lfqdata, "~ group_")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(mod$get_coefficients())
#> # A tibble: 6 × 7
#>   protein_Id  term        estimate std.error    df statistic  p.value
#>   <chr>       <chr>          <dbl>     <dbl> <dbl>     <dbl>    <dbl>
#> 1 0EfVhX~5954 (Intercept)   24.6       0.805     9    30.5   2.12e-10
#> 2 0EfVhX~5954 group_B        2.42      1.14      9     2.13  6.23e- 2
#> 3 0EfVhX~5954 group_Ctrl    -2.72      1.14      9    -2.39  4.06e- 2
#> 4 0m5WN4~1448 (Intercept)   17.7       0.599     5    29.5   8.45e- 7
#> 5 0m5WN4~1448 group_B       -0.924     0.848     5    -1.09  3.25e- 1
#> 6 0m5WN4~1448 group_Ctrl    -0.600     0.734     5    -0.817 4.51e- 1
head(nested_model_test(mod))
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
#> # A tibble: 6 × 7
#> # Record:   4 steps; 0 failures and 2 other events; see settings() and
#> #   provenance()
#>   protein_Id  test  statistic   df1   df2  p.value      FDR
#>   <chr>       <chr>     <dbl> <dbl> <dbl>    <dbl>    <dbl>
#> 1 0EfVhX~5954 F        23.0       2  262. 6.06e-10 4.04e- 9
#> 2 0m5WN4~1448 F         0.409     2  258. 6.65e- 1 8.18e- 1
#> 3 7cbcrd~8305 F         8.83      2  262. 1.94e- 4 7.78e- 4
#> 4 9VUkAq~4562 F         0.918     2  260. 4.01e- 1 6.16e- 1
#> 5 At886V~3296 F         1.92      2  259. 1.49e- 1 4.31e- 1
#> 6 BEJI92~9143 F        41.5       2  261. 2.26e-16 2.26e-15
mod_rlm <- build_model(lfqdata, "~ group_", method = "rlm", model_name = "robust")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
stopifnot(identical(mod_rlm$model_name, "robust"))
```
