# Build a contrast analysis using one of several statistical methods

The factory of prolfqua's modelling: `method` selects a facade class
from the facade registry, and the facade runs the full pipeline from
strategy construction through modelling to contrast computation. Every
facade returns its results through the same interface
(`get_contrasts()`, `get_plotter()`, `get_missing()`, `to_wide()`), so
the results of different methods have the same columns and can be
compared or combined.

## Usage

``` r
build_contrast_analysis(lfqdata, modelstr, contrasts, method = "lm")
```

## Arguments

- lfqdata:

  [LFQData](https://fgcz.github.io/prolfqua/reference/LFQData.md) object
  with the data and its configuration

- modelstr:

  one right-hand-side formula string without the response variable (e.g.
  `"~ group_"`). The response is taken automatically from
  `lfqdata$get_config()$get_response()`.

- contrasts:

  nonempty named character vector of contrast expressions (e.g.
  `c("A_vs_B" = "group_A - group_B")`)

- method:

  the method and its parameters as one named list: element `name` is a
  registered facade key, every other element a parameter of that method,
  e.g. `list(name = "limma", weights = NULL)`. One string is shorthand
  for `list(name = <string>)`. The built-in keys are: linear models
  `"lm"`, `"rlm"`, `"rfit"`; limma `"limma"`, `"limma_voom"`, `"deqms"`,
  `"deqms_voom"`, `"limpa"`, `"limpa_nested"`; limit-of-detection
  imputation `"lm_impute"`, `"limma_impute"`, `"limma_voom_impute"`,
  `"rfit_impute"`; peptide-level models `"lmer_nested"`,
  `"ropeca_nested"`, `"ropecaV2_nested"`; detection models `"firth"`,
  `"binomial_nested"`, `"binomial_firth_nested"`; the hurdle model
  `"hurdle_nested"`, combining intensity and detection. Downstream
  packages may add more via
  [`register_facade`](https://fgcz.github.io/prolfqua/reference/register_facade.md).
  Method names are case sensitive and must match exactly, as must the
  factor and column names in `modelstr` and `contrasts`. The
  authoritative list is
  `names(`[`list_facades`](https://fgcz.github.io/prolfqua/reference/list_facades.md)`())`;
  its element `params` gives each method's parameters and defaults. A
  parameter the method does not take is an error before fitting. The
  analysis record
  ([`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md))
  holds the method with every parameter as the method resolved it.
  Defaults to `"lm"`.

## Value

a facade object of the class registered for `method`, see
[`lookup_facade`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md).

## Details

Methods ending in `_nested` take peptide- or precursor-level input and
report protein-level contrasts; the others take input at the level they
report, usually aggregated proteins. `"limpa"` needs input aggregated
with
[`AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md).

The formula is translated into a design matrix with R's current contrast
options (normally treatment coding). Configured predictors are
categorical labels; their reference level is the first level of a factor
column, or the first sorted label of a character column. Each contrast
expression combines group-level coefficient weights, rather than
referring directly to design-matrix coefficient names. For example,
`"group_A - group_Ctrl"` subtracts the control group mean from the A
group mean, including the reference coefficient as needed. Interaction
cell means are named with a colon and quoted with backticks inside
expressions. See the *Under the hood* article for worked one-factor and
`~ A * B` design matrices and linear functions.

Internally, `limpa_nested` and `hurdle_nested` aggregate child features
to proteins. Detection methods (`binomial_nested`,
`binomial_firth_nested`, `firth`, and the detection component of
`hurdle_nested`) encode intensities as detected/not detected. These
aggregation and detection steps have no inverse. The analysis keeps its
input in `analysis$.lfqdata`; for aggregated input this is already at
the modelled hierarchy.
[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
[`residuals()`](https://rdrr.io/r/stats/residuals.html) expose the
modelled observed responses (inspect each hurdle component separately).
Intensity effects are differences on the modelled scale, hence log2 fold
changes for log2 responses; detection effects are log odds ratios, with
fitted responses reported as probabilities. Transformations performed
before this call retain their input columns in LFQData; this call does
not record a transformation history or infer inverse transformations.

With a fixed design and fixed observations per protein, the per-protein
`lm` and `lmer_nested` fitting loops grow approximately linearly with
the number of proteins and run sequentially. `limma` fits the expression
matrix in one call and has lower per-protein overhead. Single-run
elapsed seconds for 500, 1000 and 2000 proteins were respectively 0.317,
0.429 and 0.911 for `lm`; 0.061, 0.057 and 0.059 for `limma`; and 8.18,
15.76 and 31.50 for `lmer_nested` (R 4.6.2, arm64 macOS, 12 samples,
three peptides per protein for the nested model, no missing responses).
These timings cover facade construction, including fitting, but exclude
lazy contrast extraction. They are illustrative timings, not guarantees:
sample count, design width, missingness and mixed-model convergence
affect cost. Some mixed fits in this run emitted convergence warnings.
Reproduction code and environment details are in
`srr/benchmark-runtime.R` in the source repository.

## Method parameters

- `weights`:

  `lm`, `lm_impute`, `limma`, `limma_impute`, `limma_voom`,
  `limma_voom_impute`, `deqms`: column with per-observation weights,
  default `lfqdata$nr_children_col()`; `NULL` for unweighted fits. The
  fits leave out a value with weight 0 or without weight; the `_impute`
  methods model it as a missing value

- `trend`, `robust`:

  limma and limpa methods: passed to the empirical Bayes moderation,
  [`eBayes`](https://rdrr.io/pkg/limma/man/ebayes.html); default `FALSE`

- `span`, `plot`:

  voom, `deqms_voom` and limpa methods: lowess span of the mean-variance
  trend (default 0.5; limpa `NULL`, chosen automatically) and whether to
  plot the trend (default `FALSE`)

- `lod`:

  `_impute` methods: limit of detection on the response scale; `NULL`
  (default) estimates it from the data

- `df_method`:

  `_impute` methods: residual degrees of freedom of imputed proteins,
  `"observed"` (default, `max(n_observed - p, 1)`) or `"borrowed"`
  (median of the complete fits)

- `borrow_method`:

  `lm_impute`: `"sigma"` (default) borrows the residual standard
  deviation and keeps each protein's inverse cross-product of the design
  matrix; `"vcov"` borrows the element-wise median covariance matrix

- `lod_weight`:

  `lm_impute`: weight P and value of each missing value. `"rescue"`
  (default) enters them at the LOD only for proteins whose fit on the
  observed values fails, usually because a group has none, with P = 1,
  in every missing cell of that protein. The refit serves only the
  contrasts with such a group; the others come from the fit on the
  observed values, as in `lm`. `"rescue_empty"` refits the same proteins
  but enters the LOD only in the groups (for interaction terms, the
  level combinations) without observations; missing values of observed
  groups are left out, and a protein rescued only for too few residual
  degrees of freedom keeps its observations and the borrowed variance;
  its contrasts come from the refit or the fit on the observed values as
  for `"rescue"`. `"detection"` enters them at the LOD for every protein
  with missing values, P from a logistic curve of missingness on the
  value of the protein's fit to its observed values at the missing cell
  (in `~ group_` the observed mean of the cell's group); a cell in a
  group without observations gets P = 1. P counts only missingness that
  depends on intensity: p0, the missing rate of the cells in the top
  quarter of these values, is taken as random loss and P becomes
  `max(0, (P - p0) / (1 - p0))`. `"detection_p0_sample"` takes p0 per
  sample. `"tobit"` adds the sample to the curve, takes p0 per sample
  and enters a missing value at the mean of the protein's normal below
  the sample's detection threshold instead of the LOD (vignette
  "lm_impute: the models"). `"posterior"` fits a probit curve with a
  random-loss floor per sample and enters a missing value at its mean
  given that it is missing; it counts as one observation in the estimate
  and by its information in the standard errors, and P is the
  probability that it was censored rather than lost at random. Refitted
  proteins keep `n_observed - p` residual degrees of freedom, the
  entered values add none. The column `lod_weight_sum` of the results
  sums P per protein; in the curve modes a missing value counts P
  typical observations of its protein

- `prefix`:

  `limpa_nested`: name of the protein level (default `"protein"`)

- `prior_count`:

  `binomial_nested`: symmetric pseudo-count of detections (default 0.1)

- `binomial_bound`:

  `binomial_nested`, `binomial_firth_nested`: bound the posterior
  dispersion below by one (default `TRUE`). With `FALSE` the dispersion
  prior can collapse towards zero when many proteins have the same
  detection pattern; in null simulations of the review of 1.17.1, 6 of
  12 runs gave a false discovery

- `control`:

  `rlm`, `rfit`, `rfit_impute`, `lmer_nested`, `firth`,
  `binomial_nested`, `binomial_firth_nested`: named list of convergence
  controls merged over the defaults; see the section Convergence
  controls

## Convergence controls

Defaults of `control`, chosen so that the stopping rule does not depend
on the scale of the data:

- `rlm`:

  `maxit` (default 20) and `acc` (default 1e-4), the iteration limit and
  the relative change of the IRLS residuals that stops
  [`rlm`](https://rdrr.io/pkg/MASS/man/rlm.html); relative, so
  independent of the intensity scale, and 1e-4 is far below the
  precision of log2 intensities

- `rfit`, `rfit_impute`:

  `maxit` (default 200) and `reltol` (default
  `.Machine$double.eps^(3/4)`) of the minimisation of Jaeckel's
  dispersion, Rfit's own defaults; relative, so independent of the
  intensity scale

- `lmer_nested`:

  arguments of
  [`lmerControl`](https://rdrr.io/pkg/lme4/man/lmerControl.html), e.g.
  `list(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))`; default
  lme4's defaults (nloptwrap, gradient tolerance 0.002), which suit
  per-protein models of a few dozen observations

- `binomial_nested`:

  `epsilon` (default 1e-8) and `maxit` (default 25) of
  [`glm.control`](https://rdrr.io/r/stats/glm.control.html): the
  relative deviance change that stops IRLS and its iteration limit;
  relative, so independent of the number of detections, and glm's own
  defaults

- `binomial_firth_nested`:

  `maxit` (default 100) and `tol` (default 1e-8): iteration limit of the
  Firth adjustment and the largest coefficient change (log odds) that
  stops it; log odds of detection range over about -10 to 10, so 1e-8 is
  far below any reported precision

- `firth`:

  arguments of
  [`logistf.control`](https://rdrr.io/pkg/logistf/man/logistf.control.html),
  e.g. `list(maxit = 50)`; default logistf's defaults (25 iterations,
  convergence criteria 1e-5 on the log likelihood, the score and the
  coefficients), suited to log odds of detection

## ropeca_nested and PECA

`ropeca_nested` is a derivation of PECA and ROPECA (Suomi and Elo 2017,
Scientific Reports 7, 5869; Bioconductor package PECA,
[doi:10.18129/B9.bioc.PECA](https://doi.org/10.18129/B9.bioc.PECA) ). It
fits one linear model per peptide, computes the contrast, takes the
median of the signed peptide p-values per protein and corrects it with
the beta distribution of the median of `n` uniform p-values, `n` being
the number of peptides with a p-value, at most 10. The protein fold
change is the median peptide fold change. What differs from PECA and
ROPECA:

- no ROTS (reproducibility-optimized test statistic) step: peptide
  p-values come from ordinary linear models;

- any fixed-effect design and contrast, not only two groups;

- `n` is capped at 10, so proteins with more peptides get larger
  p-values than in PECA;

- with an even number of peptides, the median is taken of the signed
  p-values, not of the t-statistics.

The beta law of the median p-value holds for independent peptides, and
there the test is conservative. The peptides of a protein share its
sample-to-sample variation, and then the test is anti-conservative: in
prolfquabenchmark's calibration simulation 1.4% of the null proteins
reach p \< 0.05 with independent peptides, 7.8% when the shared part is
half of the residual variance and 11.7% at 80% (`ropecaV2_nested` 5.4%,
5.6% and 5.1%). Use `ropecaV2_nested`, which allows for the correlation.

On the IonStar data (`data_ionstar`, dilutions a and e, 767 peptides
observed in all 8 samples, 123 proteins), `ropeca_nested` and
`PECA::PECA_df(test = "t", type = "median")` give the same fold changes
(largest difference 1e-14) and the same p-values for the 58 proteins
with an odd number of peptides up to 10 (largest difference 3e-14). For
the 50 proteins with an even number, the median ratio of the p-values is
1.02 (Spearman correlation 0.99); for the 15 proteins with more than 10
peptides, prolfqua's p-values are larger by a median factor of 1.43
(Spearman correlation 0.87), because of the cap. Code:
`data-raw/compare_peca.R` in the source repository.

## Prior art

- Improvements on existing R implementations, applied per protein behind
  one interface: `lm` (stats), `rlm` (MASS), `rfit` (Rfit), `limma` and
  `limma_voom` (limma), `deqms` (DEqMS), `limpa` and `limpa_nested`
  (limpa), `lmer_nested` (lme4, lmerTest), `firth` (logistf).

- Derivation of a published method: `ropeca_nested` follows the
  peptide-median method of PECA and ROPECA (Suomi and Elo 2017,
  Bioconductor package PECA) without its ROTS step, on per-peptide
  linear models of any design; the section "ropeca_nested and PECA"
  lists what differs and compares it with PECA.

- First implementations of new methods: the `_impute` methods
  (`lm_impute`, `rfit_impute`, `limma_impute`, `limma_voom_impute`),
  which refit groups without observations at the limit of detection with
  a borrowed variance (Wolski et al. 2023); `ropecaV2_nested`, a median
  peptide z-score with a correlation-aware null; `binomial_nested` and
  `binomial_firth_nested`, per-protein models of peptide detection.

- `hurdle_nested` combines the intensity and detection tests as
  msqrob2's `hypothesisTestHurdle` does, on prolfqua's own components.

The Comparing methods article on the package website compares these
implementations on one dataset. Comparisons with MSstats, msqrob2 and
proDA are in the companion package prolfquabenchmark.

## See also

Other modelling:
[`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md),
[`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md),
[`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md),
[`INTERNAL_FUNCTIONS_BY_FAMILY`](https://fgcz.github.io/prolfqua/reference/INTERNAL_FUNCTIONS_BY_FAMILY.md),
[`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
[`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md),
[`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md),
[`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md),
[`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md),
[`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md),
[`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md),
[`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
[`prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md),
[`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)

## Examples

``` r
istar <- sim_lfq_data(n_proteins = 20)
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 5 unconfigured columns: average_prot_abundance, sd, mean, N, Replicate.
#> build_lfqdata: added 34 rows with NA response for feature and sample combinations absent from the input.
lfqdata <- LFQData$new(istar$data, istar$config)
lfqdata$rename_response("transformedIntensity")
#> LFQData: 12 samples
#> Response: transformedIntensity (transformed) 
#> Hierarchy: protein_Id 20 
#> Samples per group_: A 4, B 4, Ctrl 4
#> Response range: 14.8 to 30; missing 34 of 240 (14.2%)
#> Record: 2 steps; 0 failures and 0 other events; see settings() and provenance() 
contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")

fa_lm    <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa_lm$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name estimate_type protein_Id  contrast  estimate avg_abundance
#>   <chr>      <chr>         <chr>       <chr>        <dbl>         <dbl>
#> 1 lm         observed      0EfVhX~5954 A_vs_Ctrl   2.72            23.2
#> 2 lm         observed      0m5WN4~1448 A_vs_Ctrl   0.600           17.4
#> 3 lm         observed      7cbcrd~8305 A_vs_Ctrl   2.59            27.0
#> 4 lm         observed      9VUkAq~4562 A_vs_Ctrl   0.0679          19.4
#> 5 lm         observed      At886V~3296 A_vs_Ctrl  -1.01            19.1
#> 6 lm         observed      BEJI92~9143 A_vs_Ctrl  -0.873           20.9
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <int>,
#> #   std.error <dbl>, statistic <dbl>, df <dbl>, p.value <dbl>, conf.low <dbl>,
#> #   conf.high <dbl>, sigma <dbl>, FDR <dbl>

fa_limma <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "limma")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa_limma$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name estimate_type protein_Id  contrast  estimate    FDR
#>   <chr>      <chr>         <chr>       <chr>        <dbl>  <dbl>
#> 1 limma      observed      0EfVhX~5954 A_vs_Ctrl   2.72   0.188 
#> 2 limma      observed      0m5WN4~1448 A_vs_Ctrl   0.600  0.623 
#> 3 limma      observed      7cbcrd~8305 A_vs_Ctrl   2.59   0.0271
#> 4 limma      observed      9VUkAq~4562 A_vs_Ctrl   0.0679 0.967 
#> 5 limma      observed      At886V~3296 A_vs_Ctrl  -1.01   0.623 
#> 6 limma      observed      BEJI92~9143 A_vs_Ctrl  -0.873  0.623 
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <dbl>,
#> #   std.error <dbl>, statistic <dbl>, p.value <dbl>, sigma <dbl>, df <dbl>,
#> #   conf.low <dbl>, conf.high <dbl>, avg_abundance <dbl>

fa_deqms <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "deqms")
#> build_model: 34 responses dropped (e.g. 0m5WN4~1448, 9VUkAq~4562, At886V~3296, BEJI92~9143, CtOJ9t~2837, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa_deqms$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name estimate_type contrast  protein_Id  estimate avg_abundance
#>   <chr>      <chr>         <chr>     <chr>          <dbl>         <dbl>
#> 1 deqms      observed      A_vs_Ctrl 0EfVhX~5954   2.72            23.2
#> 2 deqms      observed      A_vs_Ctrl 0m5WN4~1448   0.600           17.4
#> 3 deqms      observed      A_vs_Ctrl 7cbcrd~8305   2.59            27.0
#> 4 deqms      observed      A_vs_Ctrl 9VUkAq~4562   0.0679          19.4
#> 5 deqms      observed      A_vs_Ctrl At886V~3296  -1.01            19.1
#> 6 deqms      observed      A_vs_Ctrl BEJI92~9143  -0.873           20.9
#> # ℹ 10 more variables: std.error.unmoderated <dbl>, df.unmoderated <int>,
#> #   std.error <dbl>, statistic <dbl>, df <dbl>, p.value <dbl>, conf.low <dbl>,
#> #   conf.high <dbl>, sigma <dbl>, FDR <dbl>

istar_pep <- sim_lfq_data(level = "peptide")
#> `protein_Id`: columns `proteinID`, `idtype2` united with separator '~'.
#> creating sampleName from file_name column
#> build_lfqdata: dropped 6 unconfigured columns: average_prot_abundance, sd, avg_peptide_abd, mean, N, Replicate.
#> build_lfqdata: added 30 rows with NA response for feature and sample combinations absent from the input.
lfqdata_pep <- LFQData$new(istar_pep$data, istar_pep$config)

fa_lmer <- build_contrast_analysis(
  lfqdata_pep,
  "~ group_ + (1 | peptide_Id) + (1 | sampleName)",
  contrasts,
  method = "lmer_nested"
)
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
#> Warning: build_model: 4 fit failed (e.g. 7cbcrd~5725, 9VUkAq~4703, CGzoYe~2147, DoWup2~5896): Error: grouping factors must have > 1 sampled level
#> See provenance().
#> build_model: 3 fit singular (e.g. BEJI92~5282, JcKVfU~9653, SGIVBl~5782): coefficients not estimable or fewer than 2 residual df
#> build_model: 20 responses dropped (e.g. 0EfVhX~0087, BEJI92~5282, Fl4JiV~8625, HvIpHG~9079, JcKVfU~9653, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa_lmer$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name  estimate_type protein_Id  contrast  estimate   FDR std.error    df
#>   <chr>       <chr>         <chr>       <chr>        <dbl> <dbl>     <dbl> <dbl>
#> 1 lmer_nested observed      0EfVhX~0087 A_vs_Ctrl   -1.59  0.139     0.640  8.61
#> 2 lmer_nested observed      BEJI92~5282 A_vs_Ctrl   -0.452 0.642     0.535  6.53
#> 3 lmer_nested observed      Fl4JiV~8625 A_vs_Ctrl    0.949 0.233     0.549  9.43
#> 4 lmer_nested observed      HvIpHG~9079 A_vs_Ctrl    0.355 0.660     0.782  9.41
#> 5 lmer_nested observed      JcKVfU~9653 A_vs_Ctrl    0.122 0.660     0.275 74.0 
#> 6 lmer_nested observed      SGIVBl~5782 A_vs_Ctrl   -0.717 0.139     0.352 57.0 
#> # ℹ 8 more variables: statistic <dbl>, conf.low <dbl>, conf.high <dbl>,
#> #   p.value <dbl>, sigma <dbl>, avg_abundance <dbl>,
#> #   std.error.unmoderated <dbl>, df.unmoderated <dbl>

fa_ropeca <- build_contrast_analysis(lfqdata_pep, "~ group_", contrasts, method = "ropeca_nested")
#> build_model: 30 responses dropped (e.g. 0EfVhX~0087~ITLb4x1q, 7cbcrd~5725~D5dQ4nKk, 9VUkAq~4703~eIC06D7g, BEJI92~5282~HBkZvdhT, BEJI92~5282~qQ1GK8Un, ...): NA response (missing observation) left out of the fit
#> See provenance().
head(fa_ropeca$get_contrasts())
#> # A tibble: 6 × 14
#>   model_name    estimate_type protein_Id  contrast  avg_abundance estimate   FDR
#>   <chr>         <chr>         <chr>       <chr>             <dbl>    <dbl> <dbl>
#> 1 ropeca_nested observed      0EfVhX~0087 A_vs_Ctrl          22.5   -1.62  0.109
#> 2 ropeca_nested observed      7cbcrd~5725 A_vs_Ctrl          18.0    3.56  0.109
#> 3 ropeca_nested observed      9VUkAq~4703 A_vs_Ctrl          25.0   -0.245 0.998
#> 4 ropeca_nested observed      BEJI92~5282 A_vs_Ctrl          19.9   -0.465 0.998
#> 5 ropeca_nested observed      CGzoYe~2147 A_vs_Ctrl          34.6    0.221 0.998
#> 6 ropeca_nested observed      DoWup2~5896 A_vs_Ctrl          20.4    0.136 0.998
#> # ℹ 7 more variables: statistic <dbl>, std.error <dbl>, df <int>,
#> #   p.value <dbl>, conf.low <dbl>, conf.high <dbl>, sigma <dbl>

fa_firth <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "firth")
head(fa_firth$get_contrasts())
#> # A tibble: 6 × 16
#>   model_name estimate_type protein_Id  contrast  sigma    df  estimate   FDR
#>   <chr>      <chr>         <chr>       <chr>     <dbl> <dbl>     <dbl> <dbl>
#> 1 firth      observed      0EfVhX~5954 A_vs_Ctrl     1   Inf  4.27e-16 1    
#> 2 firth      observed      0m5WN4~1448 A_vs_Ctrl     1   Inf -2.20e+ 0 0.878
#> 3 firth      observed      7cbcrd~8305 A_vs_Ctrl     1   Inf  4.27e-16 1    
#> 4 firth      observed      9VUkAq~4562 A_vs_Ctrl     1   Inf -1.35e+ 0 1    
#> 5 firth      observed      At886V~3296 A_vs_Ctrl     1   Inf  5.58e-16 1    
#> 6 firth      observed      BEJI92~9143 A_vs_Ctrl     1   Inf -1.35e+ 0 1    
#> # ℹ 8 more variables: std.error <dbl>, statistic <dbl>, p.value <dbl>,
#> #   conf.low <dbl>, conf.high <dbl>, avg_abundance <dbl>,
#> #   std.error.unmoderated <dbl>, df.unmoderated <dbl>
```
