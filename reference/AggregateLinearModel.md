# Aggregate peptide intensities by a linear model of sample and peptide effects

Aggregates peptide intensities to protein level with one linear model
per protein, the response on sample and peptide effects (peptide effects
with sum contrasts, so a sample effect is the mean over the peptides).
The `strategy` fits it by robust regression (`"rlm"`,
[`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html), column `lmrob`) or
by least squares (`"lm"`,
[`stats::lm.fit`](https://rdrr.io/r/stats/lmfit.html), column `lm`).
Works best with variance-stabilized (log-transformed) intensities.

The aggregated data carry the peptide consistency columns and weight
variants of
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
computed from the residuals of the fit.

## Value

An R6 class generator.

## See also

Other LFQData:
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md),
[`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md),
[`AggregateTopN`](https://fgcz.github.io/prolfqua/reference/AggregateTopN.md),
[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md),
[`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md),
[`LFQDataPlotter`](https://fgcz.github.io/prolfqua/reference/LFQDataPlotter.md),
[`LFQDataStats`](https://fgcz.github.io/prolfqua/reference/LFQDataStats.md),
[`LFQDataSummariser`](https://fgcz.github.io/prolfqua/reference/LFQDataSummariser.md),
[`lfqdata_from_wide()`](https://fgcz.github.io/prolfqua/reference/lfqdata_from_wide.md),
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md)

## Super class

[`AggregatorBase`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.md)
-\> `AggregateLinearModel`

## Public fields

- `strategy`:

  fit of the linear model: `"rlm"` (robust regression) or `"lm"` (least
  squares)

- `control`:

  convergence controls: for `"rlm"`, `maxit` (default 20) and `acc`
  (default 1e-4, relative change of the IRLS residuals) of
  [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html); none for `"lm"`

- `consistency_priors`:

  prior df and variance of the peptide consistency, set by
  [`aggregate()`](https://rdrr.io/r/stats/aggregate.html); see
  [`AggregateMedpolish`](https://fgcz.github.io/prolfqua/reference/AggregateMedpolish.md)

## Methods

### Public methods

- [`AggregateLinearModel$new()`](#method-AggregateLinearModel-initialize)

- [`AggregateLinearModel$aggregate()`](#method-AggregateLinearModel-aggregate)

- [`AggregateLinearModel$clone()`](#method-AggregateLinearModel-clone)

Inherited methods

- [`AggregatorBase$plot()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-plot)
- [`AggregatorBase$write_plots()`](https://fgcz.github.io/prolfqua/reference/AggregatorBase.html#method-write_plots)

------------------------------------------------------------------------

### `AggregateLinearModel$new()`

initialize

#### Usage

    AggregateLinearModel$new(
      lfq,
      prefix = "protein",
      strategy = c("rlm", "lm"),
      control = list()
    )

#### Arguments

- `lfq`:

  LFQData

- `prefix`:

  default protein

- `strategy`:

  `"rlm"` (default) or `"lm"`

- `control`:

  named list merged over the defaults; for `"rlm"` the convergence
  controls of [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html):
  `maxit` (default 20) and `acc` (default 1e-4, relative change of the
  IRLS residuals); `"lm"` takes none

------------------------------------------------------------------------

### `AggregateLinearModel$aggregate()`

run the linear model aggregation

#### Usage

    AggregateLinearModel$aggregate()

#### Returns

LFQData

------------------------------------------------------------------------

### `AggregateLinearModel$clone()`

The objects of this class are cloneable with this method.

#### Usage

    AggregateLinearModel$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- prolfqua::sim_lfq_data_peptide_config()
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 6 unconfigured columns: average_prot_abundance, sd, mean, N, avg_peptide_abd, Replicate.
#> setup_analysis: added 36 rows with NA response for feature and sample combinations absent from the input.
data <- istar$data |> dplyr::filter(protein_Id %in% sample(protein_Id, 100))
lfqdata <- LFQData$new(data, istar$config)
lfqTrans <- lfqdata$clone()$get_Transformer()$log2()$robscale()$lfq
#> Transformed response column added: log2_abundance

agg <- AggregateLinearModel$new(lfqTrans, "protein", strategy = "rlm")
agg$aggregate()
p <- agg$plot()
p$plots[[1]]


agg_lm <- AggregateLinearModel$new(lfqTrans, "protein", strategy = "lm")
agg_lm$aggregate()
```
