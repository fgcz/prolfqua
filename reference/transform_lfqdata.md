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

  A string from
  [`list_normalization_methods()`](https://fgcz.github.io/prolfqua/reference/list_normalization_methods.md).
  Defaults to `"robscale"`. Loading prolfquanormalization adds matrix
  normalization methods. Its raw-scale methods require untransformed
  input. Its log2 methods accept raw or logged intensities. The returned
  response is on the log2 scale in either case.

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

  log2 (untransformed data only), then each sample is centred at its
  median and scaled by its MAD, with the overall mean added back; with
  `reference`, the medians and MADs come from the reference features

- `"robscale_lowcv"`:

  as `"robscale"`, with the medians and MADs from the low-CV features,
  selected without group labels as DIA-NN's global normalization selects
  them: each sample is centred on its median, and of the features
  observed in every sample the half with the lowest standard deviation
  across samples is kept. As the reference features are observed in
  every sample, a sample that detects fewer low-intensity features gets
  no offset, unlike with `"robscale"`

- `"vsn"`:

  variance-stabilizing normalization of the intensity matrix,
  [`vsn::justvsn()`](https://rdrr.io/pkg/vsn/man/justvsn.html); with
  fewer than 2 samples log2 only, with a warning. As for the log
  transforms, a zero intensity means not detected and becomes `NA`

- `"log2"`:

  log2 only, no normalization

- `"none"`:

  no normalization; log2 for untransformed data

- `"center_to_reference"`:

  subtracts from each sample the median of the `reference` features in
  that sample; stops if a sample has no finite reference value

- `"subtract_offsets"`:

  subtracts one given log2 offset per sample, e.g. from external
  calibrants

`"vsn"` and `"log2"` expect untransformed intensities and warn on
transformed ones. `"robscale"`, `"robscale_lowcv"`, `"none"`,
`"center_to_reference"` and `"subtract_offsets"` work on log2 data:
untransformed data are log2-transformed first, transformed data (for
example from
[`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md))
are used as they are.

## Centring and contrasts

Centring is an explicit transformation step, never applied by a model.
`"robscale"` centres each sample at its median (and scales it by its
MAD) and adds the overall mean back, so abundances stay on the original
level. `"center_to_reference"` and `"subtract_offsets"` shift each
sample by one offset. A per-sample shift moves every feature of that
sample by the same amount: a contrast between groups changes by the
difference of the mean offsets of the groups, and a shift common to all
samples changes the average abundance (`avg_abundance`) but not the
contrast estimates, standard errors or p-values.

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
[`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md),
[`plot.LFQData()`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md),
[`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)

## Examples

``` r
sim <- sim_lfq_data(level = "peptide", n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 114 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(sim$data, sim$config)
normalized <- transform_lfqdata(lfqdata, "robscale")
normalized$response()
#> [1] "transformedIntensity"
lowcv <- transform_lfqdata(lfqdata, "robscale_lowcv")
#> robscale_lowcv: 16 low-CV features of 31 features observed in all samples.
reference <- lfqdata$get_subset(head(lfqdata$hierarchy(), 5))
centred <- transform_lfqdata(lfqdata, "center_to_reference", reference = reference)
samples <- unique(lfqdata$data_long()[[lfqdata$sample_name()]])
offsets <- setNames(numeric(length(samples)), samples)
offsets[1] <- 1
shifted <- transform_lfqdata(lfqdata, "subtract_offsets", offsets = offsets)
```
