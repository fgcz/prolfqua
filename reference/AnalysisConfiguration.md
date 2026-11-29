# Analysis Configuration

Analysis Configuration - holds all table annotations, hierarchy
definitions, factor definitions, and analysis parameters in a single
flat object.

## Value

An R6 class generator.

## See also

Other configuration:
[`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`list_to_contrast_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_contrast_configuration.md),
[`r6_extract_values()`](https://fgcz.github.io/prolfqua/reference/r6_extract_values.md),
[`setup_analysis()`](https://fgcz.github.io/prolfqua/reference/setup_analysis.md)

## Public fields

- `sep`:

  separator to use when uniting columns is necessary

- `file_name`:

  column name of column containing raw file names

- `sample_name`:

  (will be generated from factors or file_name)

- `norm_value`:

  optional column with normalization values (e.g., Creatinine)

- `identification_confidence`:

  column with the identification confidence of each feature in each
  sample, in \[0, 1\], larger is better (e.g. 1 - PEP); used as model
  weight

- `identification_confidence_feature`:

  column with one identification confidence per feature, the maximum of
  `identification_confidence` over samples

- `use_identification_confidence`:

  do the models use the identification confidence (default `TRUE`)?
  `FALSE` leaves it out of the facades' default weights and lets the
  detection models count every observation once, as in prolfqua 1.9.10;
  the confidence columns stay in the data. An explicit `weights`
  argument is still used.

- `ident_score`:

  column with identification score (larger better)

- `opt_rt`:

  optional column with rt information

- `opt_mz`:

  optional column with mz information

- `opt_se`:

  optional column with standard errors (e.g. from limpa aggregation)

- `nr_children`:

  optional column containing for instance the number of peptides

- `nr_children_feature`:

  column with one child count per feature, the maximum of `nr_children`
  over samples

- `weight_columns`:

  further protein x sample value columns usable as weights, included in
  `value_vars()`. The medpolish, rlm and lm aggregations set them to
  their peptide consistency columns (`consistency_sigma2`,
  `consistency_factor`, `consistency_factor_rel`) and weight variants
  (`weight_count`, `weight_count_conf`, `weight_protein_ivw`,
  `weight_sample_ivw`, `weight_sample_ivw_conf`, `weight_sample_rel`,
  `weight_sample_rel_conf`).

- `consistency_factor`:

  column with the peptide consistency factor that the facades' default
  weights multiply in: `"consistency_factor_rel"` after medpolish, rlm
  or lm aggregation, `NULL` otherwise

- `use_peptide_consistency`:

  do the facades' default weights use the peptide consistency factor
  (default `TRUE`)? `FALSE` leaves it out; the consistency columns stay
  in the data, and an explicit `weights` argument is still used.

- `work_intensity`:

  column which contains the intensities

- `is_response_transformed`:

  are the intensities transformed for constant variance

- `bin_resp`:

  column with encoded missing information

- `pattern_decoys`:

  optional regex identifying decoy / reverse-database ids, unioned with
  the built-in default prefixes (see
  [`is_decoy`](https://fgcz.github.io/prolfqua/reference/is_decoy.md)).
  `NULL` (default) leaves decoy handling off; set it (even to `""` for
  defaults only) to opt into flagging and the targets-only model fit.

- `pattern_contaminants`:

  optional regex identifying contaminant ids (keratin, trypsin, BSA,
  ...). `NULL` (default) means contaminants are not flagged; set it to
  enable contaminant flagging / removal.

- `factors`:

  Names of columns containing factors (annotations)

- `factor_depth`:

  number of relevant factors (used by plotting functions etc)

- `hierarchy`:

  list with columns describing the measurement hierarchy (i.e. protein
  peptide precursor fragment)

- `hierarchy_depth`:

  At which depth do you want to model i.e. protein than 1

- `min_peptides_protein`:

  minimum number of peptides per protein

## Methods

### Public methods

- [`AnalysisConfiguration$set_response()`](#method-AnalysisConfiguration-set_response)

- [`AnalysisConfiguration$get_response()`](#method-AnalysisConfiguration-get_response)

- [`AnalysisConfiguration$pop_response()`](#method-AnalysisConfiguration-pop_response)

- [`AnalysisConfiguration$factor_keys()`](#method-AnalysisConfiguration-factor_keys)

- [`AnalysisConfiguration$factor_keys_depth()`](#method-AnalysisConfiguration-factor_keys_depth)

- [`AnalysisConfiguration$hierarchy_keys()`](#method-AnalysisConfiguration-hierarchy_keys)

- [`AnalysisConfiguration$hierarchy_keys_depth()`](#method-AnalysisConfiguration-hierarchy_keys_depth)

- [`AnalysisConfiguration$id_vars()`](#method-AnalysisConfiguration-id_vars)

- [`AnalysisConfiguration$value_vars()`](#method-AnalysisConfiguration-value_vars)

- [`AnalysisConfiguration$annotation_vars()`](#method-AnalysisConfiguration-annotation_vars)

- [`AnalysisConfiguration$clone()`](#method-AnalysisConfiguration-clone)

------------------------------------------------------------------------

### `AnalysisConfiguration$set_response()`

Add name of intensity column

#### Usage

    AnalysisConfiguration$set_response(col_name)

#### Arguments

- `col_name`:

  name of intensity column

------------------------------------------------------------------------

### `AnalysisConfiguration$get_response()`

Get name of working intensity column

#### Usage

    AnalysisConfiguration$get_response()

------------------------------------------------------------------------

### `AnalysisConfiguration$pop_response()`

Remove last name in array of working intensity column names

#### Usage

    AnalysisConfiguration$pop_response()

------------------------------------------------------------------------

### `AnalysisConfiguration$factor_keys()`

Get factor keys

#### Usage

    AnalysisConfiguration$factor_keys()

#### Returns

array with keys

------------------------------------------------------------------------

### `AnalysisConfiguration$factor_keys_depth()`

Get the first `factor_depth` factor keys

#### Usage

    AnalysisConfiguration$factor_keys_depth()

#### Returns

character vector of factor column names

------------------------------------------------------------------------

### `AnalysisConfiguration$hierarchy_keys()`

get hierarchy keys

#### Usage

    AnalysisConfiguration$hierarchy_keys()

#### Returns

array of column names

------------------------------------------------------------------------

### `AnalysisConfiguration$hierarchy_keys_depth()`

get hierarchy keys up to depth

#### Usage

    AnalysisConfiguration$hierarchy_keys_depth(names = TRUE)

#### Arguments

- `names`:

  if TRUE names only if FALSE key value pairs

#### Returns

array of column names

------------------------------------------------------------------------

### `AnalysisConfiguration$id_vars()`

get names of columns annotating values (e.g. intensities)

#### Usage

    AnalysisConfiguration$id_vars()

#### Returns

character array

------------------------------------------------------------------------

### `AnalysisConfiguration$value_vars()`

get names of columns containing observations e.g. (intensity,
identification confidence, mz or rt)

#### Usage

    AnalysisConfiguration$value_vars()

------------------------------------------------------------------------

### `AnalysisConfiguration$annotation_vars()`

get names of columns with sample annotations

#### Usage

    AnalysisConfiguration$annotation_vars()

------------------------------------------------------------------------

### `AnalysisConfiguration$clone()`

The objects of this class are cloneable with this method.

#### Usage

    AnalysisConfiguration$clone(deep = FALSE)

#### Arguments

- `deep`:

  Whether to make a deep clone.

## Examples

``` r
istar <- sim_lfq_data_peptide_config()
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> setup_analysis: dropped 6 unconfigured columns: average_prot_abundance, sd, mean, N, avg_peptide_abd, Replicate.
#> setup_analysis: added 36 rows with NA response for feature and sample combinations absent from the input.
config <- istar$config
stopifnot("AnalysisConfiguration" %in% class(config))
stopifnot(length(config$hierarchy_keys()) > 0)
stopifnot(length(config$factor_keys()) > 0)
stopifnot(length(config$get_response()) == 1)
```
