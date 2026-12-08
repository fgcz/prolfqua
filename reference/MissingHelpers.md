# Group statistics and limit of detection

Computes per-group statistics of the abundances and, from them, the
limit of detection (LOD) used by the `_impute` methods of
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
to impute groups without observations.

## Value

An R6 class generator.

## Public fields

- `data`:

  long-format data of the LFQData

- `config`:

  AnalysisConfiguration of the LFQData

- `prob`:

  quantile of the values of the groups at most half observed that is the
  LOD

- `stats`:

  data.frame with group statistics

## Methods

### Public methods

- [`MissingHelpers$new()`](#method-MissingHelpers-initialize)

- [`MissingHelpers$get_stats()`](#method-MissingHelpers-get_stats)

- [`MissingHelpers$get_lod()`](#method-MissingHelpers-get_lod)

- [`MissingHelpers$clone()`](#method-MissingHelpers-clone)

------------------------------------------------------------------------

### `MissingHelpers$new()`

initialize

#### Usage

    MissingHelpers$new(lfqdata, prob = 0.1)

#### Arguments

- `lfqdata`:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object

- `prob`:

  default 0.1, the 10% quantile of the values of the groups at most half
  observed

------------------------------------------------------------------------

### `MissingHelpers$get_stats()`

get data.frame with statistics

#### Usage

    MissingHelpers$get_stats()

#### Returns

data.frame

------------------------------------------------------------------------

### `MissingHelpers$get_lod()`

determine limit of detection A group is a feature in one combination of
factor levels. The observed values of the groups at most half observed
are collected, groups seen once first, then twice, and so on, until
there are at least 100; the LOD is their `prob` quantile. If these
groups hold fewer than 100 values, the partly observed groups are
collected the same way and the LOD is the 5% quantile; if these too hold
fewer, it is the 1% quantile of all observed values.

#### Usage

    MissingHelpers$get_lod()

#### Returns

numeric LOD

------------------------------------------------------------------------

### `MissingHelpers$clone()`

The objects of this class are cloneable with this method.

#### Usage

    MissingHelpers$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
dd <- prolfqua::sim_lfq_data(n_proteins = 100,weight_missing = 1)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 406 rows with NA response for feature and sample combinations absent from the input.
mh <- prolfqua::MissingHelpers$new(LFQData$new(dd$data, dd$config), prob = 0.8)
xx <- mh$get_stats()
xx <- mh$get_lod()

dd <- prolfqua::sim_lfq_data(design = "two_factor", n_proteins = 100,weight_missing = 0.1)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, group, mean, N, Replicate.
#> build_lfqdata: added 97 rows with NA response for feature and sample combinations absent from the input.
mh <- prolfqua::MissingHelpers$new(LFQData$new(dd$data, dd$config), prob = 0.8)
mh$get_stats()$interaction |> table()
#> 
#> TreatmentA:BackgroundX TreatmentB:BackgroundX TreatmentA:BackgroundZ 
#>                    100                    100                    100 
#> TreatmentB:BackgroundZ             TreatmentA             TreatmentB 
#>                    100                    100                    100 
#>            BackgroundX            BackgroundZ 
#>                    100                    100 
mh$get_lod()
#> [1] 14.21728
```
