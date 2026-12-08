# Write the record of an analysis result as JSON

Writes `settings(x)` and `provenance(x)` to one JSON file with a
`schema_version`, so a run can be documented next to its result tables.
The format is described by the JSON Schema in
`system.file("schema", "analysis_record.schema.json", package = "prolfqua")`.
Result tables (contrasts, coefficients) are not included.

## Usage

``` r
write_record(x, path)
```

## Arguments

- x:

  analysis result, see
  [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)

- path:

  file to write

## Value

`path`, invisibly

## See also

Other record:
[`record_summary`](https://fgcz.github.io/prolfqua/reference/record_summary.md),
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 10)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 16 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
fa <- build_contrast_analysis(lfqdata, "~ group_", c(AvsCtrl = "group_A - group_Ctrl"))
#> build_model: 16 responses dropped (e.g. 0EfVhX~0087, 7cbcrd~5725, 9VUkAq~4703, BEJI92~5282, DoWup2~5896, ...): NA response (missing observation) left out of the fit
#> See provenance().
path <- write_record(fa, tempfile(fileext = ".json"))
str(jsonlite::read_json(path), max.level = 1)
#> List of 3
#>  $ schema_version: chr "1.0.0"
#>  $ steps         :List of 3
#>  $ events        :List of 2
```
