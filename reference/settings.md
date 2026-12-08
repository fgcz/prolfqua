# How an analysis result was produced and what went wrong on the way

Every prolfqua analysis result keeps a record: `settings()` lists the
steps that produced it, one row per call of a factory or method, from
[`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
on, with the call's arguments, the package versions and the steps it was
computed from; `provenance()` lists the problems and dropped items
recorded on the way (failed or singular fits, values set to NA, features
removed, not tested or imputed), one row per event.

## Usage

``` r
settings(x)

provenance(x)
```

## Arguments

- x:

  an [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md), a
  model from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  an analysis from
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  a
  [ContrastsComparison](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
  a contrast table, or the result of
  [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  or
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)

## Value

`settings()`: tibble with one row per step: `step_id`, `call`, `args`
(list), `parents` (list of step ids), `versions` (list of named package
versions) and `time` (UTC). `provenance()`: tibble with one row per
event: `step_id`, `call`, `event`, `n`, `ids` (list), `reason`,
`failure` and `response`. `event` is one of "fit failed", "fit not
converged", "fit warning", "comparison failed" (the failures), "fit
singular", "responses dropped", "values set to NA", "features removed",
"features not tested" and "features imputed".

## Details

The steps form a graph: an analysis fitted on two models, or a test
comparing two models, holds the steps of both.
[`write_record()`](https://fgcz.github.io/prolfqua/reference/write_record.md)
writes both tables as JSON.

## See also

Other record:
[`record_summary`](https://fgcz.github.io/prolfqua/reference/record_summary.md),
[`write_record()`](https://fgcz.github.io/prolfqua/reference/write_record.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 34 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
lfqdata <- lfqdata$remove_small_intensities(threshold = 12)
contrasts <- c(AvsCtrl = "group_A - group_Ctrl")
fa <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
settings(fa)[, c("call", "args")]
#> # A tibble: 4 × 2
#>   call                     args            
#>   <chr>                    <list>          
#> 1 LFQData$new              <named list [2]>
#> 2 remove_small_intensities <named list [1]>
#> 3 build_model              <named list [5]>
#> 4 build_contrast_analysis  <named list [4]>
provenance(fa)[, c("call", "event", "n", "reason")]
#> # A tibble: 1 × 4
#>   call        event                 n reason                                    
#>   <chr>       <chr>             <int> <chr>                                     
#> 1 build_model responses dropped    34 NA response (missing observation) left ou…
```
