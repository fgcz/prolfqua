# Apply a function to every response value of LFQData

Applies `fun` elementwise to the response and returns a new
[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) whose
response is the new column `<fun>_<response>`; `lfqdata` is not changed.
Use it for transformations that are not a normalization, e.g. `log` and
`exp` around an aggregation, or `sqrt` for counts. For normalization use
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md).

## Usage

``` r
transform_response(lfqdata, fun, transformed = TRUE)
```

## Arguments

- lfqdata:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

- fun:

  function taking and returning a numeric vector, e.g. `log2`, `log`,
  `exp`, `sqrt`, `asinh`

- transformed:

  whether the result counts as transformed (`lfqdata$is_transformed()`);
  `FALSE` for a back-transformation such as `exp`

## Value

a new [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md)
with the transformed response

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md),
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
[`AggregateTopN`](https://fgcz.github.io/prolfqua/reference/AggregateTopN.md),
[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md),
[`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md),
[`LFQDataPlotter`](https://fgcz.github.io/prolfqua/reference/LFQDataPlotter.md),
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md),
[`LFQDataSummariser`](https://fgcz.github.io/prolfqua/reference/LFQDataSummariser.md),
[`lfqdata_from_wide()`](https://fgcz.github.io/prolfqua/reference/lfqdata_from_wide.md),
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)

## Examples

``` r
sim <- sim_lfq_data(n_proteins = 10)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> setup_analysis: added 16 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(sim$data, sim$config)
logged <- transform_response(lfqdata, log)
#> Transformed response column added: log_abundance
logged$response()
#> [1] "log_abundance"
back <- transform_response(logged, exp, transformed = FALSE)
#> Transformed response column added: exp_log_abundance
stopifnot(isFALSE(back$is_transformed()))
```
