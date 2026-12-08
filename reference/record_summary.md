# Print and summarise an analysis result's record

[`summary()`](https://rdrr.io/r/base/summary.html) of an
[LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md), a
model, a
[ContrastsComparison](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
a contrast table or a tibble result lists the steps that produced it
(call and arguments) and counts its events;
[`print()`](https://rdrr.io/r/base/print.html) of a model, a comparison
or a contrast table shows what the object is, its last step and a
one-line record summary. Analyses from
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
have their own methods, see
[prolfqua_analysis_methods](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md).

## Usage

``` r
# S3 method for class 'LFQData'
summary(object, ...)

# S3 method for class 'ModelInterface'
summary(object, ...)

# S3 method for class 'ContrastsComparison'
summary(object, ...)

# S3 method for class 'ContrastsInterface'
summary(object, ...)

# S3 method for class 'prolfqua_result'
summary(object, ...)

# S3 method for class 'prolfqua_record_summary'
print(x, ...)

# S3 method for class 'ModelInterface'
print(x, ...)

# S3 method for class 'ContrastsComparison'
print(x, ...)

# S3 method for class 'ContrastsInterface'
print(x, ...)
```

## Arguments

- ...:

  unused

- x, object:

  analysis result

## Value

[`summary()`](https://rdrr.io/r/base/summary.html): object of class
`prolfqua_record_summary` with `object` (class), `steps` (call and
arguments) and `events` (counts per event and failure);
[`print()`](https://rdrr.io/r/base/print.html): `x`, invisibly

## See also

Other record:
[`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md),
[`write_record()`](https://fgcz.github.io/prolfqua/reference/write_record.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 10)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 16 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
summary(lfqdata$remove_small_intensities(threshold = 12))
#> Record of LFQData 
#> Steps:
#> # A tibble: 2 × 2
#>   call                     args                              
#>   <chr>                    <chr>                             
#> 1 LFQData$new              config = <17 values>; prefix = ms_
#> 2 remove_small_intensities threshold = 12                    
#> Events:
#> # A tibble: 0 × 3
#> # ℹ 3 variables: event <chr>, failure <lgl>, n <int>
model <- build_model(lfqdata, "~ group_")
#> build_model: 16 responses dropped (e.g. 0EfVhX~0087, 7cbcrd~5725, 9VUkAq~4703, BEJI92~5282, DoWup2~5896, ...): NA response (missing observation) left out of the fit
#> See provenance().
model
#> prolfqua model: Model (Model), 10 features 
#> Last step: build_model (model_name = Model; formula = abundance ~ group_; strategy = StrategyLM; control = <0 values>; weights = ) 
#> Record: 2 steps; 0 failures and 1 other events; see settings() and provenance() 
```
