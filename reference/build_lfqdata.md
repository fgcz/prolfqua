# Build LFQData from a long table and its configuration

The entry point for quantification data in long format, one row per
feature (e.g. peptide) and sample: keeps the columns the
[`AnalysisConfiguration`](https://fgcz.github.io/prolfqua/reference/AnalysisConfiguration.md)
names, prepares them as described below and returns an
[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) whose
record
([`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md))
starts with a `build_lfqdata` step holding the configuration. Wide
matrices are converted to long format first, e.g. with
[`tidyr::pivot_longer()`](https://tidyr.tidyverse.org/reference/pivot_longer.html);
data already prepared, such as the output of
[`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md),
go to `LFQData$new()` directly.

## Usage

``` r
build_lfqdata(data, config, prefix = "ms_")
```

## Arguments

- data:

  a data.frame, tibble or data.table with the configured source
  hierarchy, factor, file-name and numeric response columns

- config:

  AnalysisConfiguration

- prefix:

  output prefix of the LFQData, e.g. `"peptide"`

## Value

[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) with the
configured analysis columns (sample, hierarchy, factor and response).
Stops if any hierarchy-key/sample combination is observed more than
once.

## Details

Each step that changes the data says so with a message (class
`prolfqua_message`) or warning:

- several configured hierarchy or factor source columns are united into
  one key column (separator `configuration$sep`); avoid by configuring
  one column per key;

- factor source columns of class factor stay factors, so their level
  order sets the reference level of the design; an ordered factor
  becomes unordered and unused levels are dropped (both announced);
  numeric or logical source columns are converted to character labels
  (announced), whose reference level is the first sorted label; avoid by
  supplying character or unordered factor columns; names of
  `configuration$factors` become the predictor column names;

- a missing sample name is derived from the file name; avoid by
  supplying the sample name column;

- missing identification q-values and child counts receive default
  values (child counts of one with a warning); avoid by supplying these
  columns;

- unconfigured columns and their attributes are dropped; the returned
  table keeps only configured analysis columns;

- feature and sample combinations absent from the input are added as
  rows with NA response, so every feature has a row in every sample.

## See also

Other configuration:
[`AnalysisConfiguration`](https://fgcz.github.io/prolfqua/reference/AnalysisConfiguration.md),
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`list_to_contrast_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_contrast_configuration.md),
[`r6_extract_values()`](https://fgcz.github.io/prolfqua/reference/r6_extract_values.md)

## Examples

``` r
# Example with a normValue column (e.g., creatinine)
data <- sim_lfq_data(level = "peptide", n_proteins = 10, with_missing = FALSE)$data
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, mean, N, avg_peptide_abd, Replicate.
data$sampleName <- NULL
set.seed(1234)

# Add creatinine values per sample (not per protein/peptide)
sample_creatinine <- data |> dplyr::select(sample) |> dplyr::distinct() |>
  dplyr::mutate(creatinine = rnorm(dplyr::n(), mean = 100, sd = 10))
data <- dplyr::inner_join(data, sample_creatinine, by = "sample")

config <- AnalysisConfiguration$new()
config$file_name = "sample"
config$factors["group_"] = "group_"
config$hierarchy[["protein_Id"]] = "protein_Id"
config$hierarchy[["peptide_Id"]] = "peptide_Id"
config$set_response("abundance")
config$norm_value = "creatinine"

lfqdata <- build_lfqdata(data, config)
#> creating sampleName from file_name column
settings(lfqdata)$call
#> [1] "build_lfqdata"
```
