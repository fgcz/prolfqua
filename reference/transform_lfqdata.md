# Normalize the response of LFQData

Log2-transforms untransformed intensities and normalizes them. The
result is a new
[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) whose
response is the normalized column; `lfqdata` is not changed.

## Usage

``` r
transform_lfqdata(
  lfqdata,
  method = "robscale",
  reference = NULL,
  offsets = NULL
)
```

## Arguments

- lfqdata:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

- method:

  one of `"robscale"` (default), `"vsn"`, `"log2"`, `"none"`,
  `"center_to_reference"`, `"subtract_offsets"`

- reference:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) subset
  of `lfqdata` (same transformation state), e.g. from
  `lfqdata$get_subset()`; required for `"center_to_reference"`, optional
  for `"robscale"`

- offsets:

  named numeric vector with one finite log2 offset per sample, named by
  the sample IDs; required for `"subtract_offsets"`

## Value

a new [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md)
with the normalized response

## Details

- `"robscale"`:

  log2, then each sample is centred at its median and scaled by its MAD,
  with the overall mean added back; with `reference`, the medians and
  MADs come from the reference features

- `"vsn"`:

  variance-stabilizing normalization of the intensity matrix,
  [`vsn::justvsn()`](https://rdrr.io/pkg/vsn/man/justvsn.html); with
  fewer than 2 samples log2 only, with a warning

- `"log2"`, `"none"`:

  log2 only, no normalization

- `"center_to_reference"`:

  subtracts from each sample the median of the `reference` features in
  that sample; stops if a sample has no finite reference value

- `"subtract_offsets"`:

  subtracts one given log2 offset per sample, e.g. from external
  calibrants

`"robscale"`, `"vsn"`, `"log2"` and `"none"` expect untransformed
intensities and warn on transformed ones. `"center_to_reference"` and
`"subtract_offsets"` work on log2 data: untransformed data are
log2-transformed first, transformed data (for example after
`"robscale"`) are shifted as they are.

## Centring and contrasts

Centring is an explicit transformation step, never applied by a model.
`"robscale"` centres each sample at its median (and scales it by its
MAD) and adds the overall mean back, so abundances stay on the original
level. `"center_to_reference"` and `"subtract_offsets"` shift each
sample by one offset. A per-sample shift moves every feature of that
sample by the same amount: a contrast between groups changes by the
difference of the mean offsets of the groups, and a shift common to all
samples changes the average abundance (`avgAbd`) but not the contrast
estimates, standard errors or p-values.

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
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Examples

``` r
sim <- sim_lfq_data(level = "peptide", n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 6 unconfigured columns: average_prot_abundance, sd, mean, N, avg_peptide_abd, Replicate.
#> setup_analysis: added 110 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(sim$data, sim$config)
normalized <- transform_lfqdata(lfqdata, "robscale")
#> Transformed response column added: log2_abundance
normalized$response()
#> [1] "transformedIntensity"
logged <- transform_lfqdata(lfqdata, "log2")
#> Transformed response column added: log2_abundance
reference <- lfqdata$get_subset(head(lfqdata$hierarchy(), 5))
centred <- transform_lfqdata(lfqdata, "center_to_reference", reference = reference)
#> Transformed response column added: log2_abundance
#> Transformed response column added: log2_abundance
samples <- unique(logged$data_long()[[logged$sample_name()]])
offsets <- setNames(numeric(length(samples)), samples)
offsets[1] <- 1
shifted <- transform_lfqdata(lfqdata, "subtract_offsets", offsets = offsets)
#> Transformed response column added: log2_abundance
```
