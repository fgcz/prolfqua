# Aggregate or impute intensities with limpa's DPC quantification

Aggregates peptide/precursor intensities to protein level using limpa's
probabilistic DPC-based quantification
([`limpa::dpcQuant`](https://rdrr.io/pkg/limpa/man/dpcQuant.html)). With
`impute_only = TRUE`, performs same-level imputation without aggregation
using
[`limpa::dpcQuantByRow`](https://rdrr.io/pkg/limpa/man/dpcQuant.html).

The output LFQData contains three value columns:

- intensity (`"limpa"`) - protein-level log-expression (complete, no
  NAs)

- standard error (in `config$opt_se`) - per-protein, per-sample
  posterior SEs

- observation count (in `config$nr_children`) - number of observed
  precursors

limpa's iterative steps run with limpa's defaults:
[`limpa::dpc()`](https://rdrr.io/pkg/limpa/man/dpc.html) estimates the
detection probability curve in 2 iterations on a subset of 2000 rows,
and [`limpa::dpcQuant()`](https://rdrr.io/pkg/limpa/man/dpcQuant.html)
optimises each protein with its own settings. Only the slope bound
`dpc_slope` is exposed. limpa returns no convergence status for these
fits, so a changed setting could not be checked; the fit status of limpa
analyses reports `not_converged` as NA.

## Value

An R6 class generator.

## See also

Other LFQData:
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
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Super class

[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md)
-\> `AggregateLimpa`

## Public fields

- `dpc_result`:

  estimated DPC object from limpa::dpc

- `dpc_slope`:

  DPC slope parameter (default 0.8)

- `impute_only`:

  if TRUE use dpcQuantByRow (no aggregation)

## Methods

### Public methods

- [`AggregateLimpa$new()`](#method-AggregateLimpa-initialize)

- [`AggregateLimpa$aggregate()`](#method-AggregateLimpa-aggregate)

- [`AggregateLimpa$plot()`](#method-AggregateLimpa-plot)

- [`AggregateLimpa$write_plots()`](#method-AggregateLimpa-write_plots)

- [`AggregateLimpa$clone()`](#method-AggregateLimpa-clone)

------------------------------------------------------------------------

### `AggregateLimpa$new()`

initialize

#### Usage

    AggregateLimpa$new(
      lfq,
      prefix = "protein",
      dpc_slope = 0.8,
      impute_only = FALSE
    )

#### Arguments

- `lfq`:

  LFQData with log2-transformed intensities

- `prefix`:

  default "protein"

- `dpc_slope`:

  DPC slope parameter passed to limpa (default 0.8)

- `impute_only`:

  if TRUE, use dpcQuantByRow instead of dpcQuant

------------------------------------------------------------------------

### `AggregateLimpa$aggregate()`

run limpa DPC-based aggregation (or imputation)

#### Usage

    AggregateLimpa$aggregate()

#### Returns

LFQData

------------------------------------------------------------------------

### `AggregateLimpa$plot()`

creates aggregation plots (only for aggregation mode, not impute_only)

#### Usage

    AggregateLimpa$plot(subset = NULL, show.legend = FALSE)

#### Arguments

- `subset`:

  create plots for a subset of the data only

- `show.legend`:

  default FALSE

#### Returns

data.frame

------------------------------------------------------------------------

### `AggregateLimpa$write_plots()`

writes plots to folder

#### Usage

    AggregateLimpa$write_plots(
      qcpath,
      subset = NULL,
      show.legend = FALSE,
      width = 6,
      height = 6
    )

#### Arguments

- `qcpath`:

  qcpath

- `subset`:

  write plots only for some

- `show.legend`:

  legend

- `width`:

  figure width

- `height`:

  figure height

#### Returns

file path

------------------------------------------------------------------------

### `AggregateLimpa$clone()`

The objects of this class are cloneable with this method.

#### Usage

    AggregateLimpa$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- prolfqua::sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 6 unconfigured columns: average_prot_abundance, sd, mean, N, avg_peptide_abd, Replicate.
#> setup_analysis: added 36 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)

agg <- lfqdata$get_aggregator("limpa", prefix = "protein")
agg$aggregate()
agg$lfq_agg$data_wide()
#> $data
#> # A tibble: 10 × 13
#>    protein_Id   A_V1  A_V2  A_V3  A_V4  B_V1  B_V2  B_V3  B_V4 Ctrl_V1 Ctrl_V2
#>    <chr>       <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl> <dbl>   <dbl>   <dbl>
#>  1 0EfVhX~0087  18.1 -3.42 17.8  -6.08  23.4  22.5  23.1  25.7   17.4     20.5
#>  2 7cbcrd~5725  29.1 29.1  28.3  26.6   13.0  20.9  20.3  20.4   18.4     15.0
#>  3 9VUkAq~4703  16.8 16.9  18.5  18.3   16.1  12.8  17.0  17.2   24.8     27.3
#>  4 BEJI92~5282  17.6 18.4   1.94  1.94  20.5  19.5  19.5  18.7    1.79    20.2
#>  5 CGzoYe~2147  23.3 23.4  24.1  23.1   13.8  30.0  29.8  29.8   27.3     30.5
#>  6 DoWup2~5896  23.4 23.5  22.5  22.6   18.0  18.1  18.0  17.3   18.7     18.8
#>  7 Fl4JiV~8625  19.3 19.8  18.8  -1.28  22.1  22.6  23.3  22.7   20.0     18.3
#>  8 HvIpHG~9079  15.8 18.1  16.3  17.6   24.2  24.7  24.5  24.2   22.2     22.1
#>  9 JcKVfU~9653  32.1 32.6  32.6  33.0   37.9  38.0  37.7  39.1   35.4     34.5
#> 10 SGIVBl~5782  24.7 24.1  26.2  25.6   25.8  25.1  25.5  25.9   25.2     24.1
#> # ℹ 2 more variables: Ctrl_V3 <dbl>, Ctrl_V4 <dbl>
#> 
#> $annotation
#> # A tibble: 12 × 3
#>    sampleName sample  group_
#>    <chr>      <chr>   <chr> 
#>  1 A_V1       A_V1    A     
#>  2 A_V2       A_V2    A     
#>  3 A_V3       A_V3    A     
#>  4 A_V4       A_V4    A     
#>  5 B_V1       B_V1    B     
#>  6 B_V2       B_V2    B     
#>  7 B_V3       B_V3    B     
#>  8 B_V4       B_V4    B     
#>  9 Ctrl_V1    Ctrl_V1 Ctrl  
#> 10 Ctrl_V2    Ctrl_V2 Ctrl  
#> 11 Ctrl_V3    Ctrl_V3 Ctrl  
#> 12 Ctrl_V4    Ctrl_V4 Ctrl  
#> 
#> $rowdata
#> # A tibble: 10 × 1
#>    protein_Id 
#>    <chr>      
#>  1 0EfVhX~0087
#>  2 7cbcrd~5725
#>  3 9VUkAq~4703
#>  4 BEJI92~5282
#>  5 CGzoYe~2147
#>  6 DoWup2~5896
#>  7 Fl4JiV~8625
#>  8 HvIpHG~9079
#>  9 JcKVfU~9653
#> 10 SGIVBl~5782
#> 
#> $config
#> <AnalysisConfiguration>
#>   Public:
#>     annotation_vars: function () 
#>     bin_resp: 
#>     clone: function (deep = FALSE) 
#>     factor_depth: 1
#>     factor_keys: function () 
#>     factor_keys_depth: function () 
#>     factors: list
#>     file_name: sample
#>     get_response: function () 
#>     hierarchy: list
#>     hierarchy_depth: 1
#>     hierarchy_keys: function () 
#>     hierarchy_keys_depth: function (names = TRUE) 
#>     id_vars: function () 
#>     ident_q_value: qValue
#>     ident_score: 
#>     is_response_transformed: TRUE
#>     min_peptides_protein: 2
#>     norm_value: NULL
#>     nr_children: nr_children_protein_Id
#>     opt_mz: 
#>     opt_rt: 
#>     opt_se: limpa_se
#>     pattern_contaminants: NULL
#>     pattern_decoys: NULL
#>     pop_response: function () 
#>     sample_name: sampleName
#>     sep: ~
#>     set_response: function (col_name) 
#>     value_vars: function () 
#>     work_intensity: limpa
#> 
```
