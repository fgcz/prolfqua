# Aggregate peptide intensities by median polish

Aggregates peptide intensities to protein level using median polish.
Works best with variance-stabilized (log-transformed) intensities. A
peptide observed in one sample only is left out, as it says nothing
about how the samples differ; a sample with only such peptides has no
protein value. A protein observed in one sample keeps its peptides.

## Value

An R6 class generator.

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateLinearModel`](https://fgcz.github.io/prolfqua/reference/AggregateLinearModel.md),
[`AggregateTopN`](https://fgcz.github.io/prolfqua/reference/AggregateTopN.md),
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
-\> `AggregateMedpolish`

## Public fields

- `control`:

  convergence controls of
  [`stats::medpolish`](https://rdrr.io/r/stats/medpolish.html):
  `maxiter` (default 10) and `eps` (default 0.01; the polish stops when
  the sum of absolute residuals changes by less than `eps` times that
  sum)

## Methods

### Public methods

- [`AggregateMedpolish$new()`](#method-AggregateMedpolish-initialize)

- [`AggregateMedpolish$aggregate()`](#method-AggregateMedpolish-aggregate)

- [`AggregateMedpolish$clone()`](#method-AggregateMedpolish-clone)

Inherited methods

- [`AggregatorBase$plot()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-plot)
- [`AggregatorBase$write_plots()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-write_plots)

------------------------------------------------------------------------

### `AggregateMedpolish$new()`

initialize

#### Usage

    AggregateMedpolish$new(lfq, prefix = "protein", control = list())

#### Arguments

- `lfq`:

  LFQData

- `prefix`:

  default protein

- `control`:

  named list merged over the defaults; convergence controls of
  [`stats::medpolish`](https://rdrr.io/r/stats/medpolish.html):
  `maxiter` (default 10) and `eps` (default 0.01; the polish stops when
  the sum of absolute residuals changes by less than `eps` times that
  sum)

------------------------------------------------------------------------

### `AggregateMedpolish$aggregate()`

run median polish aggregation

#### Usage

    AggregateMedpolish$aggregate()

#### Returns

LFQData

------------------------------------------------------------------------

### `AggregateMedpolish$clone()`

The objects of this class are cloneable with this method.

#### Usage

    AggregateMedpolish$clone(deep = FALSE)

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
lfqTrans <- transform_lfqdata(lfqdata$clone(), "robscale")

agg <- lfqTrans$get_aggregator("medpolish", prefix = "protein")
agg$aggregate()
p <- agg$plot()
p$plots[[1]]

```
