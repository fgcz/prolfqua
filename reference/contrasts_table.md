# Contrast object from a ready-made contrast table

Wraps a table of contrast results, for example the result of
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md)
or of another tool, into a contrast object with the shared methods of
[ContrastsInterface](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.md)
(plots, wide format, ranking). It has no linear functions, because no
model stands behind it.

## Usage

``` r
contrasts_table(
  contrastsdf,
  feature_id = "protein_Id",
  model_name = "ContrastTable",
  config = NULL
)
```

## Arguments

- contrastsdf:

  data.frame with one row per feature and contrast

- feature_id:

  feature columns, default `"protein_Id"`

- model_name:

  model name, default `"ContrastTable"`

- config:

  optional
  [ContrastConfiguration](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md)
  describing the result columns; default `NULL` builds an LM-flavoured
  one on demand

## Value

a contrast object; see
[ContrastsInterface](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.md)
for its methods

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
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
istar <- sim_lfq_data(n_proteins = 30)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 39 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
lfqdata$rename_response("transformedIntensity")
#> LFQData: 12 samples
#> Response: transformedIntensity (transformed) 
#> Hierarchy: protein_Id 30 
#> Samples per group_: A 4, B 4, Ctrl 4
#> Response range: 13.4 to 32.5; missing 39 of 360 (10.8%)
#> Record: 2 steps; 0 failures and 0 other events; see settings() and provenance() 
contrasts <- c(aC = "group_A - group_Ctrl", bC = "group_B - group_Ctrl")
fa <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#> build_model: 39 responses dropped (e.g. 0m5WN4~6730, 7QuTub~6175, 9VUkAq~3402, DuwH7n~2082, FVUJxd~9571, ...): NA response (missing observation) left out of the fit
#> See provenance().
xcx <- contrasts_table(fa$get_contrasts(), feature_id = fa$contrast$feature_id,
  model_name = "TableTest")
xcx$get_contrasts()
#> # A tibble: 59 × 16
#>    model_name estimate_type protein_Id  contrast estimate avg_abundance
#>    <chr>      <chr>         <chr>       <chr>       <dbl>         <dbl>
#>  1 lm         observed      0EfVhX~2956 aC         1.24            22.6
#>  2 lm         observed      0m5WN4~6730 aC        -0.0361          20.8
#>  3 lm         observed      7QuTub~6175 aC        -0.680           16.6
#>  4 lm         observed      7cbcrd~2687 aC         0.704           22.0
#>  5 lm         observed      9VUkAq~3402 aC         0.768           20.0
#>  6 lm         observed      At886V~7759 aC        -1.86            29.1
#>  7 lm         observed      BEJI92~2727 aC        -0.721           22.1
#>  8 lm         observed      CGzoYe~0821 aC        -0.389           21.1
#>  9 lm         observed      CtOJ9t~9170 aC        -0.0717          27.8
#> 10 lm         observed      DoWup2~2837 aC        -1.82            26.1
#> # ℹ 49 more rows
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <int>,
#> #   std.error <dbl>, statistic <dbl>, df <dbl>, p.value <dbl>, conf.low <dbl>,
#> #   conf.high <dbl>, sigma <dbl>, FDR <dbl>
xcx$get_plotter()$volcano()
#> $p.value

#> 
#> $FDR

#> 
stopifnot(is.null(xcx$get_linfct()))
stopifnot(ncol(xcx$to_wide()) == 9)
```
