# Build protein models from data

Fits one model per subject (by default per protein) and returns the fits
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

  model fitted per subject: `"lm"` (linear model), `"lmer"` (linear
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
(`$get_coefficients()`, `$get_anova()`, their plots) and the table of
fits `$model_df`

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`pivot_model_contrasts_to_wide()`](https://fgcz.github.io/prolfqua/reference/pivot_model_contrasts_to_wide.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> setup_analysis: added 34 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
mod <- build_model(lfqdata, "~ group_")
#> fit (Model): 34 missing responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See $provenance().
head(mod$get_coefficients())
#> # A tibble: 6 × 9
#> # Groups:   protein_Id [2]
#>   protein_Id  factor      Estimate Std..Error    df t.value Pr...t.. isSingular
#>   <chr>       <chr>          <dbl>      <dbl> <int>   <dbl>    <dbl> <lgl>     
#> 1 0EfVhX~5954 (Intercept)   24.6        0.805     9  30.5   2.12e-10 FALSE     
#> 2 0EfVhX~5954 group_B        2.42       1.14      9   2.13  6.23e- 2 FALSE     
#> 3 0EfVhX~5954 group_Ctrl    -2.72       1.14      9  -2.39  4.06e- 2 FALSE     
#> 4 0m5WN4~1448 (Intercept)   17.7        0.599     5  29.5   8.45e- 7 FALSE     
#> 5 0m5WN4~1448 group_B       -0.924      0.848     5  -1.09  3.25e- 1 FALSE     
#> 6 0m5WN4~1448 group_Ctrl    -0.600      0.734     5  -0.817 4.51e- 1 FALSE     
#> # ℹ 1 more variable: nr_coef <int>
head(mod$get_anova())
#> # A tibble: 6 × 10
#>   protein_Id  factor    Df Sum.Sq Mean.Sq F.value   p.value isSingular nr_coef
#>   <chr>       <chr>  <int>  <dbl>   <dbl>   <dbl>     <dbl> <lgl>        <int>
#> 1 0EfVhX~5954 group_     2 53.0    26.5    10.2   0.00484   FALSE            3
#> 2 0m5WN4~1448 group_     2  0.892   0.446   0.621 0.574     FALSE            3
#> 3 7cbcrd~8305 group_     2 19.1     9.56   14.6   0.00149   FALSE            3
#> 4 9VUkAq~4562 group_     2  2.01    1.01    1.02  0.410     FALSE            3
#> 5 At886V~3296 group_     2  4.23    2.12    1.50  0.296     FALSE            3
#> 6 BEJI92~9143 group_     2 90.2    45.1    60.6   0.0000147 FALSE            3
#> # ℹ 1 more variable: FDR <dbl>
mod_rlm <- build_model(lfqdata, "~ group_", method = "rlm", model_name = "robust")
#> fit (robust): 34 missing responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See $provenance().
stopifnot(identical(mod_rlm$model_name, "robust"))
```
