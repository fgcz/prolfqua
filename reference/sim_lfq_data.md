# Simulate LFQ data with its configuration

Simulated protein or peptide intensities with missing values that are
more likely at low intensity, returned with a matching
[AnalysisConfiguration](https://fgcz.github.io/prolfqua/reference/AnalysisConfiguration.md),
ready for `LFQData$new()`. Protein abundances are log-normal and shifted
by group-specific fold changes for down-, up- and not-regulated
proteins; at peptide level each protein gets a geometric number of
peptides, each with its own abundance, shifted by the protein's fold
changes.

## Usage

``` r
sim_lfq_data(
  level = "protein",
  design = "one_factor",
  n_proteins = 10,
  n_per_group = 4,
  with_missing = TRUE,
  weight_missing = 0.2,
  paired = FALSE,
  seed = 1234
)
```

## Arguments

- level:

  one of `"protein"` (default) or `"peptide"`

- design:

  `"one_factor"` (default): one factor `group_` with the groups A, B and
  Ctrl; `"two_factor"`: a 2 x 2 design of `Treatment` and `Background`

- n_proteins:

  one positive whole number of proteins to simulate

- n_per_group:

  one positive whole number of samples per group

- with_missing:

  one TRUE/FALSE: add missing values (default TRUE)

- weight_missing:

  one number in \[0, 1\]; greater weight means more missingness

- paired:

  one TRUE/FALSE: add a factor `subject_` pairing the samples across
  groups; `"one_factor"` only

- seed:

  NULL or one whole number; NULL sets no seed

## Value

A list with the simulated `data` and its analysis `config`. The
abundances are log2 intensities, and the configuration marks the
response as transformed.

## Examples

``` r
x <- sim_lfq_data()
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 16 rows with NA response for feature and sample combinations absent from the input.
stopifnot("data.frame" %in% class(x$data))
stopifnot("AnalysisConfiguration" %in% class(x$config))
x <- sim_lfq_data(with_missing = FALSE)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
stopifnot(sum(is.na(x$data$abundance)) == 0)
xp <- sim_lfq_data(with_missing = FALSE, paired = TRUE)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
stopifnot(length(xp$config$factors) == 2)
stopifnot(nrow(xp$data) == nrow(x$data))
pep <- sim_lfq_data(level = "peptide", n_proteins = 5)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 49 rows with NA response for feature and sample combinations absent from the input.
head(pep$data)
#> # A tibble: 6 × 8
#>   sample sampleName group_ protein_Id  peptide_Id abundance qValue nr_children
#>   <chr>  <chr>      <chr>  <chr>       <chr>          <dbl>  <dbl>       <dbl>
#> 1 A_V1   A_V1       A      0EfVhX~1732 4nKkahQL        20.3      0           1
#> 2 A_V1   A_V1       A      0EfVhX~1732 4x1qdJkd        28.6      0           1
#> 3 A_V1   A_V1       A      0EfVhX~1732 E5qEzbzN        18.3      0           1
#> 4 A_V1   A_V1       A      0EfVhX~1732 PCzZHBkZ        NA       NA          NA
#> 5 A_V1   A_V1       A      0EfVhX~1732 TMcjZyZR        NA       NA          NA
#> 6 A_V1   A_V1       A      0EfVhX~1732 YQZQD5dQ        NA       NA          NA
two <- sim_lfq_data(design = "two_factor")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, group, mean, N, Replicate.
#> build_lfqdata: added 22 rows with NA response for feature and sample combinations absent from the input.
table(two$data$Treatment, two$data$Background)
#>    
#>      X  Z
#>   A 40 40
#>   B 40 40
```
