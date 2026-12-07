# R6 interface class representing modelling result

Defines the methods every model class provides: coefficients, ANOVA
tables, their plots and the provenance log of the fit. `Model`,
`ModelFirth` and the limma-based models implement it.

## Value

An R6 class generator.

## Methods

### Public methods

- [`ModelInterface$provenance()`](#method-ModelInterface-provenance)

- [`ModelInterface$get_provenance_log()`](#method-ModelInterface-get_provenance_log)

- [`ModelInterface$get_coefficients()`](#method-ModelInterface-get_coefficients)

- [`ModelInterface$get_anova()`](#method-ModelInterface-get_anova)

- [`ModelInterface$coef_histogram()`](#method-ModelInterface-coef_histogram)

- [`ModelInterface$coef_volcano()`](#method-ModelInterface-coef_volcano)

- [`ModelInterface$coef_pairs()`](#method-ModelInterface-coef_pairs)

- [`ModelInterface$anova_histogram()`](#method-ModelInterface-anova_histogram)

- [`ModelInterface$clone()`](#method-ModelInterface-clone)

------------------------------------------------------------------------

### `ModelInterface$provenance()`

problems recorded while fitting: failed fits, fit warnings (e.g.
non-convergence), singular fits, fits refit at the limit of detection,
missing responses dropped

#### Usage

    ModelInterface$provenance()

#### Returns

tibble with columns step, event, n, ids (list), reason, failure,
response

------------------------------------------------------------------------

### `ModelInterface$get_provenance_log()`

internal: the model's provenance record

#### Usage

    ModelInterface$get_provenance_log()

#### Returns

Provenance object

------------------------------------------------------------------------

### `ModelInterface$get_coefficients()`

return model coefficients

#### Usage

    ModelInterface$get_coefficients()

#### Returns

data.frame

------------------------------------------------------------------------

### `ModelInterface$get_anova()`

perform ANOVA analysis

#### Usage

    ModelInterface$get_anova()

#### Returns

data.frame

------------------------------------------------------------------------

### `ModelInterface$coef_histogram()`

histogram of coefficient p-values

#### Usage

    ModelInterface$coef_histogram()

#### Returns

list with `plot` (ggplot) and file `name`

------------------------------------------------------------------------

### `ModelInterface$coef_volcano()`

volcano plot of non-intercept coefficients

#### Usage

    ModelInterface$coef_volcano()

#### Returns

list with `plot` (ggplot) and file `name`

------------------------------------------------------------------------

### `ModelInterface$coef_pairs()`

coefficient estimates in wide format, one column per coefficient, for a
pairs plot

#### Usage

    ModelInterface$coef_pairs()

#### Returns

list with `plot` (data.frame) and file `name`

------------------------------------------------------------------------

### `ModelInterface$anova_histogram()`

histogram of ANOVA p-values or FDR

#### Usage

    ModelInterface$anova_histogram(what = c("p.value", "FDR"))

#### Arguments

- `what`:

  show either "p.value" or "FDR"

#### Returns

list with `plot` (ggplot) and file `name`

------------------------------------------------------------------------

### `ModelInterface$clone()`

The objects of this class are cloneable with this method.

#### Usage

    ModelInterface$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 10)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> setup_analysis: added 16 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
mod <- build_model(lfqdata, "~ group_")
#> fit (Model): 16 missing responses dropped (e.g. 0EfVhX~0087, 7cbcrd~5725, 9VUkAq~4703, BEJI92~5282, DoWup2~5896, ...): NA response (missing observation) left out of the fit
#> See $provenance().
stopifnot(inherits(mod, "ModelInterface"))
head(mod$get_coefficients())
#> # A tibble: 6 × 9
#> # Groups:   protein_Id [2]
#>   protein_Id  term       estimate std.error    df statistic  p.value is_singular
#>   <chr>       <chr>         <dbl>     <dbl> <int>     <dbl>    <dbl> <lgl>      
#> 1 0EfVhX~0087 (Intercep…    19.8      0.499     8     39.6  1.82e-10 FALSE      
#> 2 0EfVhX~0087 group_B        6.29     0.660     8      9.52 1.22e- 5 FALSE      
#> 3 0EfVhX~0087 group_Ctrl     2.62     0.660     8      3.96 4.16e- 3 FALSE      
#> 4 7cbcrd~5725 (Intercep…    22.1      0.295     6     74.9  3.83e-10 FALSE      
#> 5 7cbcrd~5725 group_B       -4.65     0.659     6     -7.06 4.03e- 4 FALSE      
#> 6 7cbcrd~5725 group_Ctrl    -2.80     0.417     6     -6.72 5.28e- 4 FALSE      
#> # ℹ 1 more variable: nr_coef <int>
```
