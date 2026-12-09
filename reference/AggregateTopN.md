# Aggregate peptide intensities from the top N peptides

Aggregates peptide intensities to protein level using top N peptides.
Works with raw (untransformed) intensities.

## Value

An R6 class generator.

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md),
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md),
[`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md),
[`LFQDataPlotter`](https://fgcz.github.io/prolfqua/reference/LFQDataPlotter.md),
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md),
[`LFQDataSummariser`](https://fgcz.github.io/prolfqua/reference/LFQDataSummariser.md),
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Super class

[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md)
-\> `AggregateTopN`

## Public fields

- `N`:

  top N peptides by intensity

- `func`:

  aggregation function name: "sum" or "mean"

## Methods

### Public methods

- [`AggregateTopN$new()`](#method-AggregateTopN-initialize)

- [`AggregateTopN$aggregate()`](#method-AggregateTopN-aggregate)

- [`AggregateTopN$clone()`](#method-AggregateTopN-clone)

Inherited methods

- [`AggregatorBase$plot()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-plot)
- [`AggregatorBase$write_plots()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-write_plots)

------------------------------------------------------------------------

### `AggregateTopN$new()`

initialize

#### Usage

    AggregateTopN$new(lfq, prefix = "protein", N = 3, func = "sum")

#### Arguments

- `lfq`:

  LFQData

- `prefix`:

  default protein

- `N`:

  top N peptides (default 3)

- `func`:

  "sum" or "mean" (default "sum")

------------------------------------------------------------------------

### `AggregateTopN$aggregate()`

run top N aggregation

#### Usage

    AggregateTopN$aggregate()

#### Returns

LFQData

------------------------------------------------------------------------

### `AggregateTopN$clone()`

The objects of this class are cloneable with this method.

#### Usage

    AggregateTopN$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- prolfqua::sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 30 rows with NA response for feature and sample combinations absent from the input.
data <- istar$data |> dplyr::filter(protein_Id %in% sample(protein_Id, 100))
lfqdata <- LFQData$new(data, istar$config)

agg <- lfqdata$get_aggregator("topN", prefix = "protein", N = 3, func = "sum")
#> Warning: You did transform the intensities. top N works with raw data. abundance
agg$aggregate()
#> Columns added : srm_meanInt srm_meanIntRank
p <- agg$plot()
p$plots[[1]]


agg_mean <- lfqdata$get_aggregator("topN", prefix = "protein", N = 3, func = "mean")
#> Warning: You did transform the intensities. top N works with raw data. abundance
agg_mean$aggregate()
#> Columns added : srm_meanInt srm_meanIntRank
protPlotter <- agg_mean$lfq_agg$get_plotter()
protPlotter$heatmap()

agg_mean$write_plots(tempdir())
#> Warning: Removed 4 rows containing missing values or values outside the scale range
#> (`geom_line()`).
#> Warning: Removed 4 rows containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_line()`).
#> Warning: Removed 1 row containing missing values or values outside the scale range
#> (`geom_point()`).
#> Warning: Removed 3 rows containing missing values or values outside the scale range
#> (`geom_line()`).
#> Warning: Removed 5 rows containing missing values or values outside the scale range
#> (`geom_point()`).
```
