# Changelog

## prolfqua 1.35.3

### Bug fixes

- `binomial_nested` and `binomial_firth_nested` test every protein whose
  samples have the same number of detected peptides within each group.
  Before, rounding left the fitted dispersion of some of them at exactly
  0, and they got no standard error, p-value or FDR. A protein with
  every peptide detected in every sample now always has p-value 1, and a
  protein with a constant difference between the groups gets its
  p-value. The FDR of the other proteins can change, because more tests
  are counted.
- `hurdle_nested` uses the detection p-value of such a protein, unless
  every peptide is detected in every sample. Before, a missing one left
  the protein with its intensity p-value alone.

## prolfqua 1.35.2

### New features

- Modelling facades now publish display names, descriptions and whether
  they provide standard differential-expression contrasts. Extensions
  can supply this information when registering a method.

- [`list_normalization_methods()`](https://fgcz.github.io/prolfqua/reference/list_normalization_methods.md)
  lists the names accepted by
  [`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md).
  Loading prolfquanormalization adds TIC, median, PQN, RLR, RlrMA and
  LoessF. The default remains `robscale`.

### Bug fixes

- `limma_impute` and `limma_voom_impute` with features identified by two
  columns, e.g. protein and site: one refitted site marked all sites of
  its protein as `lod_imputed` and took their degrees of freedom, which
  changed the moderated values of all features. Now only the refitted
  site is marked.
- `limma`, `limma_voom` and their imputing versions use a weight column
  that is not a value column of the configuration for each observation.
  Before, the first weight of each sample was used for all proteins.
- `limma_impute` and `limma_voom_impute` no longer estimate a contrast
  that no observed value enters, e.g. two groups without observations or
  a protein never observed; `get_missing()` lists it, as for
  `lm_impute`. Before, it had difference 0 and p-value 1 and counted in
  the FDR.
- `limma_voom` and `limma_voom_impute`: proteins without residual
  variance (constant response) stay out of the variance trend. Before,
  their rounding noise entered it, and data in which no protein had
  residual variance got p-values near 0 instead of `NA`.
- `trend = TRUE` in the limma methods works on data with a protein that
  has no observation. Before, limma stopped with “prior.weights contain
  NA values”.
- `lm_impute` with `lod_weight = "tobit"`, `limma_impute` and
  `limma_voom_impute` recognize a protein with a constant response also
  when rounding leaves it a residual standard deviation of about 1e-15;
  it no longer enters the medians these methods borrow.
- `lm_impute` with `borrow_method = "vcov"`: a protein with a
  coefficient that none of the lending proteins has borrows sigma.
  Before, the variance of that coefficient was left out and the standard
  error was too small.
- The aggregator `"limpa"` takes data in which every protein has one
  peptide; before, it stopped.
- An aggregation of peptides completed by limpa (`impute_only = TRUE`)
  no longer keeps the name of their standard error column, with which
  the method `limpa` stopped.
- Contrasts with the same name, or with the name `avg_x` next to a
  contrast `x`, are rejected before fitting. Before, `limma` returned a
  wrong `avg_abundance` for `x`, and `lm` stopped with an unclear error.

## prolfqua 1.35.1

### New features

- [`facade_schema()`](https://fgcz.github.io/prolfqua/reference/facade_schema.md)
  describes the named method settings accepted by
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  as JSON Schema, including choices and defaults for each method.

### Bug fixes

- `lm_impute`, `limma_impute` and `limma_voom_impute` treat a value with
  weight 0 or without weight as missing. Before, `lm_impute` lost the
  contrasts of a protein with such a value and an empty group, and
  `limma_impute` and `limma_voom_impute` stopped with “missing value
  where TRUE/FALSE needed”. This happened with proteins aggregated by
  limpa, which reports 0 peptides for the values it imputes: on 1500
  simulated proteins, `lm_impute` now returns 2994 of 2998 contrasts
  instead of 2952. Results without such weights are unchanged.

## prolfqua 1.35.0

### Breaking changes

- [`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)
  takes the name of the function instead of the function: `"log2"`,
  `"log"`, `"exp"`, `"exp2"` (2^x), `"sqrt"` or `"asinh"`,
  e.g. `transform_response(lfqdata, "log")`. The new response column is
  named as before, `log_<response>`.
- [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
  loses its `p.adjust` argument: the FDR is always Benjamini-Hochberg,
  which was the default.

## prolfqua 1.34.1

### Breaking changes

- [`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md)
  loses its `df` argument: the degrees of freedom are always
  Welch-Satterthwaite. The `"minimum"` rule is removed; in simulations
  and on public data it lost most power with three replicates.

## prolfqua 1.34.0

### New features

- [`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md)
  tests the difference between the contrasts of child features and those
  of their parent, e.g. the change of a modification site not explained
  by its protein (differential PTM usage, “model first”). The standard
  error is that of two independent estimates; the degrees of freedom
  follow `df = "welch"` (Welch-Satterthwaite) or `df = "minimum"` (the
  smaller of the two, more conservative when the child’s variance rests
  on few degrees of freedom). `variance` selects the moderated or the
  unmoderated standard errors. The result is a contrast object with the
  usual methods.
- [`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md)
  subtracts from each child value its parent’s value in the same sample
  and adds back the sample’s median parent value (“correct first”); any
  facade of
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  then fits the corrected values.

### Documentation

- The `lm_impute` article (`LMImputeModels`) goes from known to new: it
  opens with the problem and one line per mode, then the observed-data
  fit, the LOD, `"rescue"`, the refit, the detection curve, per-sample
  curves, the Tobit value and the posterior, and ends with the mode
  table as a summary. “The detection curve” shows the share of missing
  values per protein and group, one sample in bins, and the per-sample
  `"tobit"` curves; the detection value and the threshold $`t_j`$ are
  defined where they are first used. Notation lists every symbol, and
  symbols that meant two things are renamed: the LOD sensitivity
  $`\mathbf u_i`$, the posterior’s censoring probability $`\omega_{ij}`$
  and sharpness $`\kappa_i`$, and one count $`n_{ig}`$ for the observed
  values of a group.

## prolfqua 1.33.8

### Performance

- `lm_impute` and `limma_impute` are faster, with identical results. The
  limit of detection and its spread come from one pass over the data
  instead of two, the detection curves and the value “between the LOD
  and the observed mean of the group” are computed on the protein x
  sample matrices, and one refit computes both its covariance and the
  covariance of its LOD rows from one QR decomposition. At 4000 proteins
  in 12 samples, fit and `get_contrasts()` (fastest of 6 runs, 1.33.7 to
  1.33.8, both loaded from source): `lm_impute` rescue 0.42 to 0.25 s,
  detection 1.04 to 0.65 s, tobit 0.95 to 0.76 s, posterior 1.86 to 1.50
  s; `limma_impute` 0.55 to 0.37 s; `lm` and `deqms` unchanged.
  Contrasts, coefficients, covariances, fitted values, predictions,
  imputed data and record events are
  [`identical()`](https://rdrr.io/r/base/identical.html) to those of
  1.33.7 for `lm`, `deqms`, `lm_impute` (all six `lod_weight` modes,
  both `borrow_method`s, both `df_method`s), `limma_impute` and
  `rfit_impute`, on one-factor, two-factor, paired, weighted and sparse
  designs.

### Bug fixes

- `limma_impute` accepted a `lod` of several values and recycled them
  over the missing cells; it now refuses anything but one finite number
  or NULL, as `lm_impute` does.

## prolfqua 1.33.7

### Performance

- `lm`, `deqms` and every `lm_impute` mode fit all proteins on the wide
  response matrix, as limma does, instead of building one `lm` object
  per protein. Each protein is still fitted on its own observed samples
  with [`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html) /
  [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html), and its contrasts
  use its own covariance; the detection curves of the `lm_impute` modes
  are unchanged. At 4000 proteins in 12 samples, fit and
  `get_contrasts()` (fastest of 6 runs, 1.33.6 to 1.33.7): `lm` 1.37 to
  0.18 s, `deqms` 1.45 to 0.21 s, `lm_impute` rescue 2.14 to 0.40 s,
  detection 4.43 to 0.94 s, tobit 4.38 to 0.84 s, posterior 5.28 to 1.81
  s; `limma` takes 0.20 s. Contrast tables equal those of 1.33.6 within
  1e-15 (identical on 46 of 54 benchmark tables), with the same rows and
  NAs, for these methods on one-factor, two-factor, paired, weighted and
  sparse designs.

### Breaking changes

- The model of the `lm`, `deqms` and `lm_impute` facades (`fa$model`) is
  a `ModelMatrixLM` instead of a `Model`: its `model_df` keeps one row
  per protein with the fit summaries but no `lm` objects
  (`linear_model`, `data` and `fit_warnings` are gone).
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html),
  [`residuals()`](https://rdrr.io/r/stats/residuals.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  work on these analyses as before.
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  and `build_model_impute()` still return per-protein `lm` fits.

### Bug fixes

- [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) of an
  `lm_impute` analysis failed with “invalid argument type” when a
  protein’s response had no residual variance (e.g. a constant
  response), whose fit then borrows the variance; they now return its
  observed values.

### Documentation

- The low-level API article takes the per-protein `lm` fit it explains
  from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md).

## prolfqua 1.33.6

### Performance

- `lm`, `deqms` and `lm_impute` are about 1.4 times as fast, with
  identical results. Features observed in the same samples share their
  model frame and design matrix: the first is fitted with
  [`lm()`](https://rdrr.io/r/stats/lm.html), the others with
  [`lm.fit()`](https://rdrr.io/r/stats/lmfit.html) /
  [`lm.wfit()`](https://rdrr.io/r/stats/lmfit.html) on its design, which
  gives the same fit objects. The rescue and detection refits of
  `lm_impute` go through the same path, and the contrasts compute the
  covariance of an `lm` fit directly and the linear functions of the
  rescued proteins’ observed-data fits once per pattern. At 4000
  proteins in 12 samples, fit and `get_contrasts()` (median of 3 runs):
  `lm` 2.36 to 1.75 s, `lm_impute` 3.65 to 2.52 s, `lm_impute` with
  `lod_weight = "detection"` 6.97 to 5.27 s. Contrast tables are
  identical ([`identical()`](https://rdrr.io/r/base/identical.html)) to
  those of 1.33.5 for `lm`, `deqms`, `lm_impute` (all six `lod_weight`
  modes), `rlm`, `rfit`, `rfit_impute`, `ropeca_nested` and
  `ropecaV2_nested`, on one-factor, two-factor, paired, weighted and
  sparse designs.

## prolfqua 1.33.5

### Bug fixes

- `get_aggregator("topN")` aggregates data whose configuration names no
  q-value column (`ident_q_value` empty), as median polish does; it
  failed with “Must subset the data pronoun with a string, not an empty
  character vector”. With a q-value column, the aggregate’s q-value is
  the smallest of its top features, as before.

## prolfqua 1.33.4

### New features

- `LFQData$filter_qvalue(threshold, column = NULL)` sets the response of
  rows whose identification q-value (by default the configured
  `ident_q_value` column) is above `threshold` to NA and drops the
  features left without any row; rows without a q-value are kept.
  `LFQData$filter_proteotypic(column = "proteotypic")` keeps the rows
  whose logical flag is TRUE and removes those with FALSE or NA; the
  flag column need not be configured. Both return a new `LFQData` and
  record the step, its arguments, the removed values and features and
  the reason, so that
  [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  and
  [`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  show the filter.

## prolfqua 1.33.3

### Behaviour changes

- Median polish aggregation (`get_aggregator("medpolish")`, also inside
  `hurdle_nested`) leaves out the peptides observed in one sample only,
  unless the protein is observed in one sample only. Such a peptide says
  nothing about how the samples differ, but its residual of 0 pulled its
  sample towards the protein’s overall level, and a sample with only
  such peptides got that level whatever its peptides; now that sample
  has no protein value, a missing value for the models. The per-sample
  peptide count counts the peptides the polish used. On the ProteoBench
  Astral DIA-NN data of prolfquabenchmark, 1031 of 10707 proteins had a
  sample that shares no peptide with another sample.

### Documentation

- “Changes by version” of the `lm_impute` vignette (`LMImputeModels`)
  has the subsection for 1.33.3 (`#change-1-33-3`).

## prolfqua 1.33.2

### Behaviour changes

- Every `lm_impute` mode, `hurdle_nested` and `rfit_impute`: a protein
  whose observed values the fit matches exactly, so that its residual
  standard deviation is 0, borrows the residual variance as a refit with
  fewer than 2 residual degrees of freedom does (the median of the other
  fits), and its contrasts are tested; moderated, its variance is the
  prior. This holds for the fits the refits keep and for the
  observed-data fit of a rescued protein, from which the contrasts it
  tests come. Before, their tests were NA, and a rescued protein whose
  observed values were all equal took these contrasts from the refit.
  Median polish gives a protein such values when its peptides are seen
  in samples that share none of them: on the ProteoBench Astral DIA-NN
  data of prolfquabenchmark, `lm_impute` gave no p-value for 77 of 10707
  protein and contrast pairs, `lm_impute` with `"tobit"` for 32. `lm`,
  `limma` and the other methods still set these tests to NA.

### Documentation

- “Changes by version” of the `lm_impute` vignette (`LMImputeModels`)
  has the subsection for 1.33.2 (`#change-1-33-2`).

## prolfqua 1.33.1

### Bug fixes

- `lm_impute` with `lod_weight = "tobit"` no longer fails (“logical
  subscript too long”) on a protein whose observed values fit its model
  exactly, e.g. the same median-polished value in every sample: its
  missing values take the truncated-normal mean with the median residual
  standard deviation of the other proteins, as for a protein without
  residual standard deviation. Before, a residual standard deviation of
  exactly 0 gave these values NaN, and the refit dropped their rows.
  Found on the ProteoBench DDA Astral DIA-NN data of prolfquabenchmark.

### Documentation

- “Changes by version” of the `lm_impute` vignette (`LMImputeModels`)
  has the subsection for 1.33.1 (`#change-1-33-1`).

## prolfqua 1.33.0

### Behaviour changes

- `lm_impute` with `lod_weight = "rescue"` or `"rescue_empty"`,
  `hurdle_nested` and `rfit_impute`: a rescued protein’s contrasts that
  its fit to the observed values estimates and tests come from that fit,
  with its own residual variance and degrees of freedom, as in `lm`;
  only the contrasts with a group without observations, and those the
  observed-data fit cannot test, come from the LOD refit with the
  borrowed variance. Before, all its contrasts came from the refit, with
  every missing value at the LOD. prolfquabenchmark, spike-in datasets,
  `prolfqua_lm_impute` at an FDR of 5%: true positives 5092 to 5248 at a
  false discovery proportion of 2.8% and 2.9%; IonStar_FragPipe_protein
  1311 to 1414 (false positives 25 and 26).
- Every `lm_impute` mode, `hurdle_nested` and `rfit_impute`: a contrast
  that no observed value enters, e.g. of two groups both without
  observations and both at the LOD, is not estimated and `get_missing()`
  lists it; before, it was reported with estimate 0. `lm_impute` drops
  these rows as `lm` does. prolfquabenchmark, spike-in datasets: 2150
  fewer contrasts, pAUC_10 of every `lm_impute` mode 2.3 to 2.5 points
  higher.

### Documentation

- “Changes by version” of the `lm_impute` vignette (`LMImputeModels`)
  has the subsection for 1.33.0 (`#change-1-33-0`); its mode table has a
  row for the contrasts the observed-data fit tests.

## prolfqua 1.32.4

### Documentation

- The `lm_impute` vignette (`LMImputeModels`) refers to its figures by
  position (“the figure below”) instead of bookdown cross-references,
  which the pkgdown site printed as
  `Figure `[`@ref`](https://github.com/ref)`(fig:...)`.

## prolfqua 1.32.3

### Documentation

- “Changes by version” of the `lm_impute` vignette lists `limpa_nested`
  among the methods of the limma changes in 1.21.0 and 1.23.0.

## prolfqua 1.32.2

### Documentation

- The `lm_impute` vignette (`LMImputeModels`) has a section “Changes by
  version”: every change since 1.13.0 that can move a result of the
  prolfquabenchmark methods, newest first, with the formulas before and
  after and the methods it touches. Each change has its own anchor
  (`#change-1-32-0`), which the prolfquabenchmark article “Score
  history” links to next to the change’s effect on the benchmark.

## prolfqua 1.32.1

### Bug fixes

- [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  of `lm_impute` with `lod_weight = "detection"` or
  `"detection_p0_sample"` records the missing responses as entered
  between the LOD and the observed mean of their group, as they are
  since 1.32.0, not at the LOD.

### Documentation

- The `lm_impute` vignette (`LMImputeModels`) compares the `lod_weight`
  modes step by step: a table with one column per mode and one row per
  step (proteins refitted, missing values entered, detection curve,
  random loss, value, weight in the estimate and in the standard errors,
  residual variance, LOD term), followed by what changes from one mode
  to the next.

## prolfqua 1.32.0

### Behaviour changes

- `lm_impute` with `lod_weight = "detection"` or `"detection_p0_sample"`
  enters a missing value at (LOD + N m) / (N + 1), with N and m the
  number and mean of the observed values of its group (the protein in
  one combination of factor levels, as for the LOD), instead of the LOD:
  the LOD counts as one more value of the group, and a group without
  observations gets the LOD. The LOD term of the standard errors, with
  the protein’s tau_i = sqrt(tau \* s_i), covers the LOD’s share 1 /
  (N + 1) of each value. Before, a missing value of a partly observed
  group entered several log2 units below its group, and its residual
  inflated the protein’s standard deviation: on IonStar_MaxQuant_protein
  the median residual standard deviation of partly observed proteins was
  0.82 (`"rescue"` 0.36), now 0.43. Benchmark (prolfquabenchmark
  0.3.24), true positives at an FDR of 5%, before and now:
  IonStar_MaxQuant_protein 837 and 964 (false discovery proportion 1.1%
  and 4.5%), IonStar_FragPipe_protein 1045 and 1218 (1.2% and 2.6%),
  IonStar_FragPipe_MSstats 1303 and 1378, SingleCell_DIANN 1077 and
  1181; pAUC_10 0.2 to 4.4 points higher. Calibration simulation, true
  nulls with p \< 0.05 among partly missing proteins: 1.5% and 1.0%
  before, 7.1% and 5.4% now (LOD 2 x 4 and 3 x 4), true discoveries 151
  and 461, 410 and 934. In paired designs every group of the subject
  factor has one sample, so the value stays the LOD there.

## prolfqua 1.31.0

### Behaviour changes

- `lm_impute`, in every `lod_weight` mode, and `rfit_impute` enter the
  LOD rows of a refit protein with the unknown level tau_i = sqrt(tau \*
  s_i) instead of the dataset’s tau: the geometric mean of tau, the
  spread of the values near the LOD, and s_i, the protein’s residual
  standard deviation of a typical observation from its observed values
  (the standard deviation of the refit’s variance where these leave no
  residual degrees of freedom). A protein whose observations vary little
  gets a smaller LOD term in its standard errors. `limma_impute` and
  `limma_voom_impute` keep the dataset’s tau. Simulated null proteins
  with intensity-dependent loss (1000 proteins, 2 x 4 and 3 x 4
  samples), imputed contrasts with p \<= 0.05: `"rescue"` 0.0% and 0.0%
  before, 5.8% and 1.7% now; `"rescue_empty"` 0.0% and 2.2% before, 2.9%
  and 4.9% now; `"posterior"` 7.4% and 3.8% before, 8.5% and 7.0% now.
- Benchmark (prolfquabenchmark 0.3.22), pAUC_10 of `lm_impute`:
  SingleCell_DIANN 67.8 before, 86.8 now (`"tobit"` 68.9 and 87.9,
  `"posterior"` 67.7 and 87.3); CPTAC_MaxQuant 68.9 and 74.2; the
  IonStar datasets 1.4 to 4.1 points higher. The false discovery
  proportion at an FDR of 5% stays at most 4.7% for `"rescue"` on
  IonStar and CPTAC (`"posterior"` on IonStar_MaxQuant_protein: 6.4%,
  2.3% before). Calibration simulation, true nulls with p \< 0.05 among
  the contrasts of an empty group: 0.0% before in every mode, now 5.2%
  (2 x 4) and 3.8% (3 x 4) with `"rescue"`, 3.8% to 8.2% across the
  modes. In a paired design with values lost at random (subject SD 2),
  `"rescue"`, which enters the LOD also in the missing values of
  observed groups, rejects 13.5% of the partly missing nulls (7.7%
  before; false discovery proportion 22.8%, 9.1% before);
  `"rescue_empty"` 6.2% and `"detection"` 5.4%, as before.

### Documentation

- The `lm_impute` vignette (`LMImputeModels`) tabulates for every
  `lod_weight` mode which proteins are refitted, which missing values
  enter, with which weight and value, and whether the LOD term enters:
  the detection modes enter the LOD, with its term, in every protein
  with missing values; `"tobit"` and `"posterior"` do so only in
  proteins without a complete observed-data fit.

## prolfqua 1.30.0

### New features

- `transform_lfqdata(method = "robscale_lowcv")` normalizes on the
  low-CV features, selected without group labels as DIA-NN’s global
  normalization selects them: each sample is centred on its median, and
  of the features observed in every sample the half with the lowest
  standard deviation across samples is the reference of the robust
  scaling. The reference features are observed in every sample, so a
  group that detects fewer low-intensity features gets a smaller offset
  than with `"robscale"`, whose sample medians rise when the low end is
  lost. ProteoBench single-cell peptides (DIA-NN; 240 pg human in A, 200
  pg in B, so B detects about 1800 fewer human peptides per sample):
  median human log2 fold change B − A, expected 0, is −0.182 with
  `"robscale"` and −0.061 with `"robscale_lowcv"`; yeast 1.72 and 1.84.
  Selecting by the standard deviation keeps part of the offset: in a
  simulation where scaling on all features observed in every sample
  leaves 0.009, `"robscale_lowcv"` leaves −0.058 and `"robscale"`
  −0.151.

## prolfqua 1.29.1

### Bug fixes

- The help examples of `LFQData` and the Firth detection models called
  `summarize_hierarchy()` on the data object, removed in 1.28.0; they
  use `get_summariser()$summarize_hierarchy()`.

## prolfqua 1.29.0

### New features

- `lm_impute` has `lod_weight = "rescue_empty"`: it refits the same
  proteins as the default `"rescue"`, but enters the LOD only in the
  groups (for interaction terms, the level combinations) without
  observations and leaves the missing values of observed groups out; a
  protein rescued only for too few residual degrees of freedom keeps its
  observations with the borrowed variance. `"rescue"` still enters the
  LOD in every missing value of a rescued protein.

## prolfqua 1.28.0

### Breaking changes

- Removed the deprecated interfaces, without a further deprecation
  period: the functions `pivot_model_contrasts_to_wide()` (use
  `$to_wide()`), `table_facade()` (use
  [`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md))
  and `nr_children_experiment()` (use
  `get_summariser()$summarize_hierarchy()`); the LFQData methods
  `subject_id()`, `hierarchy_counts()`, `summarize_hierarchy()`,
  `get_Plotter()`, `get_Summariser()`, `get_Stats()` and
  `get_Aggregator()`, and `get_Plotter()` of the contrast objects; the
  arguments `.data`, `proteinID` and `group` of
  [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md),
  `fcthresh`, `modelName`, `diff`, `avg.abundance`, `group` and
  `subject_id` of `ContrastsPlotter$new()`, `subject_id` of
  [`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md)
  and `ContrastConfiguration$new()`, `subject` of
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
  analysis and `top_n` of `get_plotter()$heatmap()`. Saved contrast
  configurations with the key `subject_id` are still read. No maintained
  package of the ecosystem used them.

## prolfqua 1.27.0

### Breaking changes

- The contrast objects no longer have `get_contrast_sides()` and
  `contrast_summary_table()`. No analysis returned by
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  could call `get_contrast_sides()` (it stopped with “not implemented”),
  and only tests called `contrast_summary_table()`; `get_contrasts()`
  holds the same columns.

## prolfqua 1.26.1

### Other changes

- Facades check their input shape against the `needs` their method is
  registered with in
  [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md);
  a facade class for nested input no longer declares a private `.needs`
  field as well. The internal `unregister_facade()` is removed.

## prolfqua 1.26.0

### Breaking changes

- `firth` models are `Model` objects like the other per-feature models:
  the model table is `analysis$model$model_df` (was
  `analysis$model$models$model_df`) and the strategy
  `analysis$model$model_strategy` (was `$models$strategy`). Their
  contrasts use the same Wald test code as `lm`; `get_linfct()` of Firth
  contrasts returns one matrix per fit, as
  `Contrasts$get_linfct(global = FALSE)` does. Results are unchanged. No
  package of the ecosystem read `$models`.

## prolfqua 1.25.1

### Performance

- Per-feature fits, contrasts and aggregation fits no longer capture
  output and warnings of every fit; only a fit that warns runs a second
  time with capture, so its warnings are recorded as before. At 2000
  proteins: `lm_impute` build 1.24 to 0.93 s and `get_contrasts()` 0.69
  to 0.49 s, `lm` 0.95 to 0.74 s and 0.69 to 0.42 s, `rlm` (54 fits
  warn) 2.18 to 1.99 s and 0.65 to 0.44 s. Results and recorded warnings
  are unchanged. The strategies’ `model_fun()` no longer takes a
  progress bar; the fit loop advances it.

## prolfqua 1.25.0

### Breaking changes

- The model objects
  ([`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  `facade$model`) no longer have `coef_histogram()`, `coef_volcano()`
  and `coef_pairs()`. No package of the ecosystem called them.
- `get_coefficients()` is one method for all model classes: the
  coefficients of every successful fit as
  [`coef()`](https://rdrr.io/r/stats/coef.html) of an analysis reports
  them, with the Wald `statistic` and `p.value`. It no longer has the
  columns `is_singular` and `nr_coef`, is not grouped, includes fits
  that lack a coefficient, and for Firth models `statistic` is the Wald
  z instead of its square; estimates, standard errors and p-values are
  unchanged.

## prolfqua 1.24.6

### Bug fixes

- `lm_impute` and `rfit_impute`, LOD rescue: when the refit of the last
  rescued protein failed, the shorter list of refits was assigned to the
  rescued proteins in turn, so a protein could get another protein’s
  data, fit and contrasts, and a protein whose refit failed was reported
  as rescued. Since 1.20.0 every Rfit refit that returns the
  intercept-only model fails, so `rfit_impute` was affected in most
  data: in null simulations with 60 proteins, 7 of 12 seeds, up to 3 of
  7 rescued proteins. The rescue and the weighted refits now share one
  write-back.

## prolfqua 1.24.5

### Performance

- limma-based contrasts (`limma`, `limma_impute`, `limma_voom`,
  `limma_voom_impute`, `deqms_voom`, `limpa`, `limpa_nested`) compute
  the standard errors of all proteins with full rank in one pass; only
  proteins without a group still get their own QR decomposition.
  `get_contrasts()` at 8000 proteins: `limma` 0.23 to 0.09 s,
  `limma_voom` 0.22 to 0.07 s, `deqms_voom` 0.28 to 0.15 s. Results are
  unchanged (checked with `all.equal`, standard errors within 4e-15
  relative, also for two-factor and paired designs).

## prolfqua 1.24.4

### Performance

- `hurdle_nested` and `ContrastsHurdleFacade` compute their contrast
  table once and return it on later calls of `get_contrasts()`,
  `to_wide()` and the other accessors, as the other contrast classes do;
  a repeated call at 2000 peptide-level proteins takes 0.01 s instead of
  0.24 s. Results are unchanged.

## prolfqua 1.24.3

### Performance

- `lm_impute` with `lod_weight` “detection”, “detection_p0_sample”,
  “tobit” or “posterior”: every protein is completed to all samples in
  one join, not one join and one table per protein; the build at 2000
  proteins takes 5.14 to 2.22 s, 5.17 to 2.14 s, 5.27 to 2.24 s and 5.81
  to 3.11 s. Results are unchanged (checked with `all.equal`).

## prolfqua 1.24.2

### Performance

Results are unchanged (checked with `all.equal`):

- `ropecaV2_nested`: the terms of the null distribution of an even
  number of peptides that do not depend on the number are computed once,
  and the protein medians for all proteins at once; the protein summary
  1.77 to 0.35 s, `get_contrasts()` 4.37 to 2.55 s at 2000 peptide-level
  proteins.
- `deqms`: the variance trend is fitted without the exact trace of the
  smoother matrix, which DEqMS does not use; `get_contrasts()` 2.10 to
  1.82 s at 6000 proteins.

## prolfqua 1.24.1

### Performance

Results are unchanged (checked with `all.equal`); 2000 simulated
proteins:

- `get_contrasts()`: the linear functions of fits that miss a factor
  level are built once per pattern of coefficients and levels
  (`get_linfct()` 0.78 to 0.11 s), and each fit’s contrast table without
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html) (`lm` 1.09 to
  0.82 s, `lm_impute` 1.00 to 0.72 s).
- [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) and
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) of an
  analysis: 0.67 to 0.12 s, 1.29 to 0.11 s and 0.87 to 0.29 s.
- `get_aggregator("lm")` and `"rlm"`: 3.95 to 1.97 s and 5.13 to 2.82 s
  (1000 peptide-level proteins: one feature key is no longer united).
- `get_stats()$power_t_test()`: the smallest resolvable standard
  deviation is computed once per effect size, not per row; 9.4 to 5.4 s
  at 1000 peptide-level proteins.

## prolfqua 1.24.0

### Breaking changes

- `AggregateLimpa` and `limpa_nested` no longer take `dpc_slope`. limpa
  uses the slope only without an estimated detection probability curve,
  and prolfqua always passes the estimated one, so the argument had no
  effect; the record listed it all the same.

### Bug fixes

- `avg_abundance` is the mean of the groups a contrast compares, each
  weighted by the share of its absolute weight in the contrast. It was
  built by replacing `-` with `+` and halving: right for `A - B`, but
  the sum of four group means over 2 for an interaction
  `(A - B) - (C - D)`, and a difference of differences for a contrast of
  earlier contrasts.
- Detection models (`binomial_nested`, `binomial_firth_nested`,
  `hurdle_nested`, `firth`) count a zero intensity on untransformed data
  as not detected, as the log transforms read it; it counted as
  detected.
- [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
  stops for models fitted with different weights, whose F-test compares
  residual sums of squares on different scales; it tested them.
- `get_stats()$power_t_test_quantiles()` and `$power_t_test()` use the
  within-group standard deviations only. They also gave sample sizes for
  an “All” group, whose standard deviation over all samples includes the
  differences between the groups; prolfquapp’s QC report showed it as a
  group.
- `plot(<analysis>, type = "fitted")` of limma analyses: group means and
  their intervals come from each protein’s own observed, weighted rows,
  as the contrasts do since 1.9.6; they used
  [`limma::contrasts.fit()`](https://rdrr.io/pkg/limma/man/contrasts.fit.html)’s
  one coefficient correlation for all proteins, wrong for proteins with
  missing values or other weights.
- Help: `binomial_bound = FALSE` can let the dispersion prior collapse;
  the likelihood ratio test of
  [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
  is anti-conservative with few samples.

## prolfqua 1.23.0

### Bug fixes

- `transform_lfqdata(method = "vsn")`: a zero intensity means not
  detected and becomes `NA`, as with the log transforms, and the record
  lists it as “zero intensity (not detected)”; vsn mapped it to a value
  among the measured ones.
- `get_aggregator("topN")`: the peptides are ranked within the unit they
  are aggregated into. At hierarchy depth 2 (precursors to peptides)
  they were ranked within the protein, so every peptide without one of
  the protein’s top precursors was dropped. The `nr_children` of a topN
  aggregate counts the peptides that entered it, at most N; it counted
  all observed peptides, which weighted topN aggregates in the fits by
  peptides they do not contain.
- `get_aggregator("lm")` and `get_aggregator("rlm")`: a protein without
  any observation aborted the whole aggregation; it is now handled as
  `"medpolish"` handles it.
- `limma`, `limma_voom`, `limma_impute` and `limma_voom_impute`: the
  linear functions of the contrasts came from the data of the first
  complete protein, or with none complete, from the protein with the
  fewest missing values. When that protein missed a whole group, a
  contrast of that group was not computed at all; they now come from the
  design.
- `limma_voom` and `limma_voom_impute`: the abundance-variance trend is
  fitted on the proteins that have a residual standard deviation.
  Proteins without residual degrees of freedom entered it as NA, which
  bent the trend and so the weights of every protein.

## prolfqua 1.22.0

### Bug fixes

- `lmer_nested` reports lmerTest’s Satterthwaite tests as they are. The
  variance moderation applied to them added limma’s prior degrees of
  freedom (about 8000) to the Satterthwaite degrees of freedom, which
  made the tests z-tests: with a random sample effect, 8.6% of the null
  proteins reached p \< 0.05 (lmerTest 5.2%) and the 95% intervals
  covered 91%. The degrees of freedom and p-values now equal those of
  [`lmerTest::contest()`](https://rdrr.io/pkg/lmerTest/man/contest.html).
- Help of
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md):
  `ropeca_nested` was called conservative. That holds for independent
  peptides only (1.4% of the null proteins at p \< 0.05 in
  prolfquabenchmark’s calibration simulation); when the peptides of a
  protein share sample-to-sample variation it is anti-conservative (7.8%
  and 11.7% with half and 80% of the residual variance shared;
  `ropecaV2_nested` 5.6% and 5.1%). The help recommends
  `ropecaV2_nested`.

## prolfqua 1.21.0

### Bug fixes

- `sim_lfq_data(level = "peptide")` drew each peptide’s abundance anew
  in every group, so the peptides of a protein without fold change
  differed between the groups: after median polish, `lm` gave p \< 0.05
  for 72% of these null proteins. Each peptide now has one abundance,
  shifted by its protein’s fold changes, and the null proteins reject at
  about the nominal rate. Simulated peptide data change, and with them
  the examples and vignettes built on them.
- [`vcov()`](https://rdrr.io/r/stats/vcov.html) of the analyses on limma
  models left out a protein with an empty group, although
  [`coef()`](https://rdrr.io/r/stats/coef.html) reports its estimable
  coefficients; it now lists their covariance.
- limma moderation: a protein without residual variance stayed out of
  the prior but still added its residual degrees of freedom to the
  pooled degrees of freedom that cap the total degrees of freedom of the
  other proteins. It no longer does; with a large prior the other
  proteins’ p-values changed in the fourth significant digit.
- Vignette “Quality control and sample size estimation”: the number of
  samples for a two-fold change at 90% of the proteins is read from its
  table (178 for this simulation); the text stated 10, also with the
  former simulation (166).

## prolfqua 1.20.0

Estimates refit at the limit of detection carry the uncertainty of the
LOD in their standard errors: under the null the `_impute` methods
reject at the nominal rate or below, where the rescue rejected 17-27% of
its contrasts.

### Behaviour changes

- `lm_impute` (every `lod_weight`), `limma_impute`, `limma_voom_impute`,
  `rfit_impute` and `hurdle_nested`: the LOD stands for a mean the data
  never saw, unknown by about tau, the root mean squared distance from
  the LOD of the values it is estimated from (also for a LOD given with
  `lod =`). The covariance of a refit protein gains tau^2 a a’, with a
  the shift of its coefficients per unit shift of its values at the LOD
  (with `"tobit"` and `"posterior"` the groups without observations); a
  contrast of an empty group against a complete one gains tau^2. The
  variance moderation adds this term after squeezing, unscaled.
  [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  lists `lod` and `lod_spread` (tau) under the `build_model` step.
- A borrowed residual standard deviation (every rescued protein, and
  refits below 2 residual degrees of freedom) has no degrees of freedom
  of its own in the moderation: its moderated variance is the prior,
  with the prior’s degrees of freedom, and it no longer enters the
  estimate of the prior. Also `limma_impute` and `limma_voom_impute`.
- The rescue enters a missing value as a typical observation of its
  protein, weighted by the harmonic mean of the protein’s observed
  weights, no longer with weight 1, as the curve modes since 1.17.0:
  multiplying every weight by a constant no longer changes the rescue,
  and a weight column other than `nr_children` no longer drops the rows
  entered at the LOD. Also `limma_impute` and `limma_voom_impute`.
- Calibration on simulated data (prolfquabenchmark
  `Calibration_simulation`, 2000 proteins, 3 simulations,
  intensity-dependent loss, sd rising at low intensity), true nulls with
  p \< 0.05 for 2 x 4 and 3 x 4 samples: `lm_impute` 8.0% and 7.0%
  before, 4.4% and 4.0% now (false discovery proportion at FDR 5%: 11.2%
  and 8.6% before, 3.8% and 3.6% now); `limma_impute` 7.6% and 7.0%
  before, 5.2% and 4.3% now; `"posterior"` 7.8% and 8.1% before, 5.5%
  and 4.6% now; `"tobit"` 6.0% and 7.3% before, 3.9% and 3.5% now. In a
  paired design `lm_impute` falls from 7.6% and 9.1% to 5.6% and 6.9%.
  On the rescued contrasts alone the rescue errs conservative: 0-0.6% of
  the null contrasts reach p \< 0.05 (17-24% before), `limma_impute` 0%
  (22-27%).
- prolfquabenchmark (prolfqua 1.17.1 to 1.20.0), `lm_impute` at FDR 5%,
  false discovery proportion: IonStar_FragPipe_protein 17.4% to 1.6%
  (true positives 1567 to 1229), IonStar_MaxQuant_protein 27.5% to 1.8%
  (1244 to 977), CPTAC_MaxQuant 18.2% to 0% (18 to 16); `lm` without
  imputation finds 1326, 1028 and 16 at 2.0%, 3.2% and 5.9%.
  `"posterior"` and `"tobit"` fall from 19-32% to 1.5-2.3% on the two
  protein tables, `hurdle_nested` on CPTAC_MaxQuant from 19.2% to 0%.
  The standard deviation of the t-statistics of the imputed true
  negatives is 1.03, 0.68 and 0.83 (was 4.96, 3.03 and 2.71). The price
  is the ranking of imputed true positives below observed ones: pAUC_10
  of the p-values of `lm_impute` falls on IonStar_FragPipe_protein from
  82.9 to 78.6, IonStar_MaxQuant_protein 65.6 to 64.9, CPTAC_MaxQuant
  79.4 to 68.9 and SingleCell_DIANN 92.6 to 67.8, the mean over the six
  datasets from 80.4 to 72.8 (`hurdle_nested` 84.2 to 79.8).
  SingleCell_DIANN keeps a false discovery proportion of 32%, from a
  normalization offset of its background that affects every method.

### Bug fixes

- `rfit_impute`: a refit that
  [`Rfit::rfit()`](https://rdrr.io/pkg/Rfit/man/rfit.html) fitted as the
  intercept-only model reported every effect as 0 with p near 1 (58 of
  72 rescued contrasts in a null simulation) and was not listed as
  missing. The rescue now counts it as failed, and `get_missing()` lists
  the protein.
- `rfit` and `rfit_impute`: a protein with fewer than 2 residual degrees
  of freedom has no fit. Rfit’s covariance collapses there: under the
  null 97 of 344 such contrasts had p \< 1e-6, 97 of the 100 false
  discoveries of `rfit`. `get_missing()` lists these proteins;
  `rfit_impute` rescues them at the LOD.
- Vignettes “lm_impute: the models for missing values” and “Model-based
  imputation” no longer say that observed values below the LOD are
  raised to it (removed in 1.17.1); “Model-based imputation” states the
  LOD rule of 1.14.0. “lm_impute: the models for missing values”
  describes tau.

## prolfqua 1.19.0

Group means and contrasts average over every combination of the factor
levels, as emmeans does, also where a protein or the design misses a
sample.

### Bug fixes

- Contrasts of
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  (all facades on `lm`, `rlm`, `rfit`, `firth`, `lmer` and `limma`
  fits): a factor level’s mean averaged only the factor combinations
  observed in one protein’s fit, and the fit of the first protein with
  all coefficients supplied the weights of every protein. In a paired
  design `~ group_ + subject_`, one missing value in that protein, or a
  pair incomplete in the design, put subject effects into the group
  contrasts of all proteins. The weights now come from the design rows
  of every combination of the fit’s factor levels (the reference grid):
  a level mean averages over the same levels of the other factors in
  every protein, and a contrast in an additive model equals its
  coefficient. Results change for designs with more than one factor
  where some combination is unobserved; complete designs and one-factor
  models do not change. Simulated paired design (2000 proteins, 2 x 4
  samples, 5% of the values lost at random), true nulls with p \< 0.05
  at subject SD 1 and 2: `lm` 13.1% and 36.7% before, 5.4% and 6.3% now;
  `deqms` 13.7% and 37.0% before, 5.1% and 6.0% now; 95% interval
  coverage 86.7% and 63.2% before, 94.7% and 93.7% now (`lm`).
  `lm_impute` falls from 15.3% and 38.9% to 7.6% and 9.1%; the rest is
  its LOD rescue of partly missing proteins.
- `lmer_nested` and other `lmer` fits whose fixed effects are
  rank-deficient (an empty cell in an interaction model): a contrast
  that needs the dropped coefficient is `NA` and listed by
  `get_missing()`; before, the level means averaged the observed cells
  only. The contrasts that do not need it are estimated; before, a
  linear function wider than the fixed effects made the whole protein
  `NA`.
- Level means are exact for level names with characters special in
  regular expressions (`a-b` took the mean of `a.b`) and for formulas
  without intercept (`~ 0 + group_` gave wrong means); both came from
  matching coefficient names to cells by regular expression.
- `plot(<analysis>, type = "fitted")` shows a model mean for every
  factor combination, also those without observations.

## prolfqua 1.18.0

The per-protein ANOVA tables are gone;
[`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
without a reduced model gives the F-test of a model against its
intercept-only model.

### New

- `nested_model_test(complete)` without `reduced` compares each
  feature’s model with its intercept-only model, refitted to the same
  data with the same method, weights, controls and random effects: the
  test whether any fixed effect besides the intercept differs from zero.
  For a one-factor model it gives the p-values of the former
  `get_anova()`.

### Breaking changes

- `get_anova()` and `anova_histogram()` are removed from the models of
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  and the limma, Firth and binomial models, together with the
  `AnovaExtractor` behind them and the `p.adjust` field and argument of
  these models, which only `get_anova()` used. Their p-values were wrong
  for `lm_impute` (they ignored the borrowed variance and the
  information weights), for `rlm` (weighted and unweighted sums mixed)
  and for limma with missing values or weights (one coefficient
  correlation for all proteins); `rfit` failed and Firth returned
  `NULL`. Use
  [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
  which reproduces the `lm` F-test exactly and adds variance moderation
  and the likelihood ratio test for `lmer`.

## prolfqua 1.17.1

### Bug fixes

- `lm_impute` (default `lod_weight = "rescue"`), `rfit_impute`,
  `limma_impute`, `limma_voom_impute` and `hurdle_nested`: the
  limit-of-detection refit no longer raises observed values below the
  LOD to the LOD. Only missing values are filled; observed values enter
  the refit, [`fitted()`](https://rdrr.io/r/stats/fitted.values.html)
  and [`residuals()`](https://rdrr.io/r/stats/residuals.html) unchanged.
  Results change for refit proteins with observed values below the LOD;
  on simulated data the rescue’s group-mean bias falls from 0.22 to
  0.18. The weighted modes (`"detection"`, `"detection_p0_sample"`,
  `"tobit"`, `"posterior"`) never changed observed values and are
  unchanged.

## prolfqua 1.17.0

`lm_impute` has a posterior mode, which enters each missing value at its
mean given that it is missing, and the weighted modes no longer depend
on the scale of the observation weights.

### New

- `lm_impute` takes `lod_weight = "posterior"`. A probit detection curve
  with a random-loss floor per sample,
  `p0_j + (1 - p0_j) * pnorm(a + s_j + b * x)`, is fitted by maximum
  likelihood. Each missing value enters at its mean given that it is
  missing: near the sample’s threshold below the observed mean, far
  above it (lost at random) at the observed mean. It counts as one
  observation in the estimate and by its information in the standard
  errors, and adds nothing to the residual variance; P
  (`lod_weight_sum`) is the probability that it was censored rather than
  lost at random. Groups without observations keep the LOD. On simulated
  data (3000 proteins, 2 x 4 samples, 5 runs) its mean pAUC at 10% FPR
  over the 8 scenarios is 86.9 (`"tobit"` 86.5, rescue 85.6), above
  rescue in every scenario, including random loss only (93.3 against
  91.2; `"tobit"` 89.3). On the six prolfquabenchmark datasets the mean
  is 79.3 (rescue 80.5, `"tobit"` 78.8): above rescue on CPTAC_MaxQuant
  and SingleCell_DIANN, 1.3-3.3 below it on the four IonStar datasets.
- Vignette “lm_impute: the models for missing values”: section on the
  posterior of a missing cell, with a figure of the entered value and
  its information against the distance to the threshold; the per-sample
  curves add the posterior’s censoring curve, whose floor takes up the
  random loss that moves the threshold of `"tobit"`; the refit of one
  protein adds the posterior mean and its residual standard deviation;
  the notation gives the variance of an observation of weight w as
  sigma^2 / w.

### Bug fixes

- `lm_impute` with `lod_weight = "detection"`, `"detection_p0_sample"`
  or `"tobit"` and observation weights (by default the number of
  peptides): a missing value now counts P typical observations of its
  protein, P times the harmonic mean of its observed weights; before it
  counted P observations of weight 1, so its influence shrank with the
  peptide count. `"tobit"` takes the standard deviation of a typical
  observation, the residual standard deviation over the square root of
  that weight; before it took the residual standard deviation per unit
  weight, which grows with the peptide count, and entered the values of
  proteins with many peptides far below the LOD (down to 5.7 log2 in
  IonStar FragPipe). Multiplying every weight by a constant no longer
  changes the results. Unweighted fits, as in the simulation, do not
  change. On the six prolfquabenchmark datasets the mean pAUC at 10% FPR
  falls from 79.0 to 78.2 (`"detection"`) and from 79.1 to 78.8
  (`"tobit"`), on the two peptide-weighted protein tables by up to 2.7:
  a missing value now carries its full weight, and its residual inflates
  the variance more.

## prolfqua 1.16.0

`lm_impute` has a Tobit mode, which enters each missing value below the
detection threshold of its own sample instead of at the one limit of
detection (LOD), and a new vignette states the models of `lm_impute` in
formulas.

### New

- `lm_impute` takes `lod_weight = "tobit"`: the detection curve has a
  sample term and p0 is taken per sample; each missing value enters at
  the mean of the protein’s normal (its observed-data fit and residual
  standard deviation) cut at the sample’s threshold, where the sample’s
  curve less p0 crosses 1/2, kept within the range of the observed-data
  values. On simulated data (3000 proteins, 2 x 4 samples, 5 runs) pAUC
  at 10% FPR is above the default rescue under intensity-dependent loss
  (88.1 against 86.8) and with one to three samples censored deeper
  (86.3, 86.4, 83.9 against 84.7, 84.2, 81.6), below it under random
  loss only (89.3 against 91.2). On the six prolfquabenchmark datasets
  the mean is 79.1 (rescue 80.5, `"detection"` 79.0).
- `lod_weight = "detection_p0_sample"`: as `"detection"`, with p0 per
  sample.
- New vignette “lm_impute: the models for missing values”: the
  observed-data fit, the LOD, the weighted refit, the rescue, the
  detection curve with its random-loss rate p0, and the Tobit value, in
  formulas. Figures on one simulated dataset show the detection curve
  with p0 and the threshold, the per-sample curves of `"tobit"` (a
  sample with more random loss gets a higher threshold too), the Tobit
  value against the LOD, and the refit of one protein, whose entered
  value raises the residual standard deviation.

### Breaking changes

- `lod_weight = "detection_sample"` is removed. Its curve per sample
  gave the missing values of a sample censored deeper more weight, at
  the one LOD below their true values; in the simulation it ranked below
  `"detection"` in every scenario (72.7 against 77.3 with three samples
  censored deeper). `"tobit"` takes the curve per sample with a value
  per sample.

## prolfqua 1.15.0

The detection modes of `lm_impute` give values missing at random no
weight at the LOD.

### Behaviour changes

- `lm_impute` with `lod_weight = "detection"` or `"detection_sample"`: P
  counts only the missingness that depends on intensity,
  `max(0, (P - p0) / (1 - p0))`, with p0 the missing rate of the cells
  in the top quarter of the observed-data values (per sample with
  `"detection_sample"`). Before, values lost at random entered the LOD
  with about the overall missing rate as weight. On simulated data (3000
  proteins, 2 x 4 samples) pAUC at 10% FPR of `"detection"` rises from
  60.9 to 92.3 with 20% random loss and from 72.8 to 84.0 with half
  random, half intensity-dependent loss; with intensity-dependent loss
  only it stays at 82.5, and on the six prolfquabenchmark datasets it
  changes by at most 0.2.

## prolfqua 1.14.0

The limit of detection (LOD) that the imputing methods enter for missing
values is estimated anew, lower and closer to where values go missing.

### Behaviour changes

- `MissingHelpers$get_lod()`, and with it the LOD of `lm_impute`,
  `limma_impute`, `limma_voom_impute`, `rfit_impute` and `hurdle_nested`
  when no `lod` is given: the observed values of the groups (a protein
  in one combination of factor levels) at most half observed are
  collected, groups seen once first, then twice, until there are at
  least 100; the LOD is their 10% quantile (`prob`, default 0.1, was
  0.5). If these groups hold fewer than 100 values, the partly observed
  groups are collected the same way and the LOD is their 5% quantile; if
  these too hold fewer, the 1% quantile of all observed values. Before,
  the LOD was the median of the groups seen once, which lies above most
  values that go missing. In the six prolfquabenchmark datasets the LOD
  now sits at 0.4-0.8% of the observed values (was 4.5-25.6%), and the
  spiked-in proteins rank better: pAUC at 10% FPR of `lm_impute` +0.1 to
  +13.7 (mean 75.1 to 80.5), of `hurdle_nested` +1.3 to +9.2 (mean 79.3
  to 84.3).

## prolfqua 1.13.0

[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
takes the method and its parameters as one named list, and `lm_impute`
can weight the values it enters at the limit of detection (LOD) by their
detection probability.

### New

- `lm_impute` takes `lod_weight`. `"rescue"` (default) gives the results
  of earlier versions: missing values enter at the LOD only for proteins
  whose fit on the observed values fails, usually because a group has
  none. `"detection"` enters them for every protein with missing values,
  each with weight P from a logistic curve of missingness on the value
  of the protein’s observed-data fit at the missing cell (in a
  one-factor design, the observed mean of the cell’s group); cells of
  groups without observations get P = 1. `"detection_sample"` adds the
  sample to that curve. Refitted proteins keep the residual degrees of
  freedom of their observed values. On simulated intensity-dependent
  dropout the detection modes reduce the upward bias of partly observed
  group means from 0.17-0.32 to at most 0.11 (log2).
- `lm_impute` and `rfit_impute` results have the column
  `lod_weight_sum`: the summed weight of a protein’s values at the LOD,
  their number in the rescue.
- [`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
  gives each method’s parameters and their defaults in `params`.
- The `build_contrast_analysis` step of
  [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  holds the method as a list of its name and every parameter as the
  method resolved it.

### Breaking changes

- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  has no `...`: method parameters go into `method` as a named list,
  e.g. `method = list(name = "limma", weights = NULL)`; a string is
  shorthand for `list(name = <string>)`. A parameter the method does not
  take is an error before fitting.
- [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  has no `...`; pass method parameters in its `method` list.

## prolfqua 1.12.0

Every analysis result keeps a record of how it was produced and what
went wrong on the way, and `LFQData` is functional: methods that change
data return a new object and leave the original unchanged. Removed and
renamed functions are gone without a deprecation period.

### New

- `settings(x)` lists the steps that produced a result, one row per call
  from the data object on, with arguments, package versions and the
  steps each was computed from; `provenance(x)` lists the problems and
  dropped items, each with the step that recorded it. Both work on
  `LFQData`, models from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  analyses from
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  `ContrastsComparison`, contrast tables and the results of
  [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  and
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md).
- `write_record(x, path)` writes both as JSON; the format is described
  by the JSON Schema in `inst/schema/analysis_record.schema.json`
  (`schema_version` 1.0.0).
- `build_lfqdata(data, config)` builds an `LFQData` from a long table
  and its configuration; it replaces `setup_analysis()` followed by
  `LFQData$new()`.
- `LFQData$with_data(new_data)` and `LFQData$with_config(field, value)`
  return a new `LFQData` with other data or one configuration field
  changed.
- [`summary()`](https://rdrr.io/r/base/summary.html) of an `LFQData`, a
  model, a `ContrastsComparison`, a contrast table or a tibble result
  lists its steps and counts its events; models, comparisons and
  contrast tables print their last step and a one-line record summary;
  tibble results show the record line in their header.

### Breaking changes

- `LFQData$remove_small_intensities()`,
  `$filter_proteins_by_peptide_count()`, `$complete_cases()` and
  `$rename_response()` return a new `LFQData` and leave the original
  unchanged: assign the result, `lfq <- lfq$remove_small_intensities()`.
  A call without assignment no longer changes anything.
- Removed: `LFQData$set_data()` (use `with_data()`),
  `LFQData$set_config_value()` and the setter form of `is_transformed()`
  (use `with_config()`,
  e.g. `with_config("is_response_transformed", TRUE)`), the `setup`
  argument of `LFQData$new()` (use
  [`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)),
  `LFQData$provenance()`, `$provenance()` of models and analyses (use
  [`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)),
  and the `settings` and `provenance` attributes of tibble results (use
  [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  and
  [`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)).
- `LFQData$get_config()` returns a copy; changing it no longer changes
  the data object.
- `setup_analysis()` is no longer exported;
  [`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
  runs it. `lfqdata_from_wide()` is removed: convert wide matrices to a
  long table, e.g. with
  [`tidyr::pivot_longer()`](https://tidyr.tidyverse.org/reference/pivot_longer.html),
  and pass it to
  [`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md).
- Provenance events have one fixed vocabulary: “fit failed”, “fit not
  converged”, “fit warning”, “comparison failed” (failures, reported as
  one warning) and “fit singular”, “responses dropped”, “values set to
  NA”, “features removed”, “features not tested”, “features imputed”
  (reported as one message). The specific cause is in `reason`. The
  `step` and `source` columns are replaced by `step_id` and `call`.
- [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  returns the imputed `LFQData`, with the columns `imputed` (filled
  cell) and `imputation_route` (route of the row’s feature); it returned
  `list(lfqdata, summary)`.
- [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md)
  returns the merged `ContrastsTable`; it returned a list of three
  tables (`merged`, `more`, `same`). Its ignored argument `model_name`
  is removed.
- [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  and
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  return tibbles of class `prolfqua_nested_test`,
  `prolfqua_variance_explained` and `prolfqua_null_split`.
- Aggregated data continue the record of their input, so
  [`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  of a protein-level analysis also lists what happened to the peptides.

### Fixes

- [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md):
  rows taken from `add` no longer get NA as `model_name` when the `add`
  analysis’s name differs from its `model_name` column (e.g. the
  `lm_impute` facade).

## prolfqua 1.11.2

- [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
  estimates the variance prior of the moderated F-test from every
  complete fit with a residual variance, as limma does; before, features
  without a parameter to test were left out, which shifted the prior
  slightly.
- The two-factor vignette tests the genotype main effect (`~ Condition`
  against `~ Condition + Genotype`) and the interaction
  (`~ Condition + Genotype` against `~ Condition * Genotype`) with
  [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md),
  and shows that the interaction test gives the p-values of the
  difference-of-differences contrast.

## prolfqua 1.11.1

- The “Low-level API” article uses the 1.11.0 column names
  (`is_singular`, `estimate`); it stopped on `isSingular`.
- The `ContrastsPlotter` example runs its plotly plots only when plotly
  is installed.

## prolfqua 1.11.0

The public API follows one naming scheme: snake_case functions, methods,
arguments and result columns, broom’s column names where broom has one,
and UpperCamelCase only for R6 class names. Renamed functions, methods
and arguments keep working for one Bioconductor release with a
deprecation warning; renamed result columns change without warning.

### Breaking changes

- Result columns: contrasts `diff`, `modelName`, `avgAbd` are now
  `estimate`, `model_name`, `avg_abundance`; the hurdle column
  `diff.detection` is `estimate.detection`. `get_coefficients()` returns
  `term`, `estimate`, `std.error`, `df`, `statistic`, `p.value`,
  `is_singular` (was `factor`, `Estimate`, `Std..Error`, `t.value`,
  `Pr...t..`, `isSingular`); Firth coefficients use the same names.
  `get_anova()` returns `term`, `df`, `sumsq`, `meansq`, `statistic`,
  `p.value`, `FDR` (was `factor`, `Df`, `Sum.Sq`, `Mean.Sq`, `F.value`);
  lmer and glm tables use `df.residual`, `deviance` and
  `deviance.residual` for their other columns.
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  returns `term`, `df`, `sumsq`, `sumsq_total` (was `factor`, `Df`,
  `Sum.Sq`, `SS_total`), and
  [`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md)
  `term`. The model table column `isSingular` is `is_singular`.
- `ContrastConfiguration` defaults follow the new columns:
  `effect_col = "estimate"`, `model_name_col = "model_name"`,
  `avg_abundance_col = "avg_abundance"`.
- `subject_id` is `feature_id` everywhere: arguments, the
  `ContrastConfiguration` and model fields, messages and provenance
  (“features”, not “subjects”). `LFQData$subject_id()`,
  `ContrastConfiguration$new(subject_id = )`,
  `contrasts_table(subject_id = )`,
  `ContrastsPlotter$new(subject_id = )` and `plot(subject = )` warn and
  keep working;
  [`list_to_contrast_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_contrast_configuration.md)
  reads the key `subject_id` of configurations saved before 1.11.0.
- Every `modelstr` is the right-hand side only (`"~ group_"`).
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  took a full formula with the response; it now takes the right-hand
  side like
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  and
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).
  Formula terms may use only `+ * : - / |` and parentheses on columns of
  the data: a formula can no longer call R functions (these ran once per
  protein) or pick up objects outside the data.
- [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  and
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  stop on a response that is not log-transformed, except for methods on
  detection (`binomial_nested`, `binomial_firth_nested`, `firth`).
  [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
  takes `needs_log` (default `TRUE`) for methods registered by other
  packages.
  [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md)
  marks its log2 abundances as transformed.
  [`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)
  with `"robscale"` or `"none"` log2-transforms only untransformed data
  and normalizes transformed data as they are, like
  `"center_to_reference"`; before, it warned and skipped the log2 step.
- `MissingHelpers$new(lfqdata, prob)` takes an `LFQData` instead of a
  data table and its configuration.

### Renamed, old name deprecated

- `LFQData` getters are lowercase: `get_plotter()`, `get_summariser()`,
  `get_stats()`, `get_aggregator()`; contrast objects have
  `get_plotter()`. The upper-case names warn.
- `ContrastsPlotter$new()` arguments: `fc_threshold` (was `fcthresh`),
  `color` (was `modelName`, it names the colour column), `estimate` (was
  `diff`), `avg_abundance` (was `avg.abundance`), `crosstalk_group` (was
  `group`, default `"contrast_plots"`, was `"BB"`), `feature_id` (was
  `subject_id`). Its fields have the same names.
- [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md)
  defaults follow prolfqua’s contrast tables (`effect = "estimate"`,
  `significance = "FDR"`, `contrast = "contrast"`,
  `feature_id = "protein_Id"`); they were those of SAINT results.
  `proteinID` is `feature_id`, `group` is `crosstalk_group`.
- `table_facade()` is
  [`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md).
- `hierarchy_counts()` moves to the summariser,
  `lfqdata$get_summariser()$hierarchy_counts()`.
  `LFQData$summarize_hierarchy()` and `nr_children_experiment()` are
  replaced by `lfqdata$get_summariser()$summarize_hierarchy()`, which
  adds the column `nr_child_exp`, the largest number of observed
  children in any sample.
- `pivot_model_contrasts_to_wide()` is deprecated; use the `$to_wide()`
  method of the contrasts. Its defaults now match the contrast tables
  (`contrast`, `estimate`, `p.value`, `FDR`).

### Other changes

- [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  records the formula and the features left out in the attributes
  `settings` and `provenance`;
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  records its settings. The provenance of the `LFQData` returned by
  [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  lists the features of each imputation route.
- The help page of the package states the naming rule (Glossary).

## prolfqua 1.10.3

- `lr_test()` is renamed
  `nested_model_test(complete, reduced, moderate = TRUE)`. It takes the
  two models from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  finds which one is nested in the other and stops when neither is.
  Pairs of `lm` fits get the F-test, by default with the residual
  variance moderated across subjects as in limma; `moderate = FALSE`
  gives the p-values of [`anova()`](https://rdrr.io/r/stats/anova.html).
  Pairs of `lmer` fits get the likelihood ratio test after refitting by
  maximum likelihood. An `lm` and an `lmer` that differ by one random
  intercept get the likelihood ratio test with the boundary correction
  (half the chi-squared p-value); before, this pair returned `NA` for
  every protein. The result has the columns `test`, `statistic`, `df1`,
  `df2`, `p.value` and `FDR`, and records the formulas, the test and its
  reference distribution in the attribute `settings`. The `path`
  argument and its PDF of diagnostic plots are gone.

## prolfqua 1.10.2

- [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md),
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md),
  [`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md)
  and `lr_test()` are exported again; 1.10.0 made them internal although
  no entry point reaches them. The vignette “Transforming and
  calibrating LFQ data” compares two normalizations with the first
  three, and the two-factor vignette tests whether a factor matters at
  all with `lr_test()`.
- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  documents the arguments of each method, the defaults of its
  convergence controls and how `ropeca_nested` differs from PECA; this
  was on the facade and strategy help pages that 1.10.0 removed.

## prolfqua 1.10.1

- Same code as 1.10.0; replaces the 1.99.0 tag of 2026-12-05, so the
  version stays on the 1.10 line.

## prolfqua 1.10.0

### New features

- New aggregation `get_Aggregator("lm")`: the linear model of rlm
  aggregation, sample and peptide effects with sum contrasts, fitted by
  least squares; the protein estimate is the column `lm`. `AggregateRlm`
  is replaced by `AggregateLinearModel` with a `strategy` argument
  (`"rlm"` or `"lm"`); `get_Aggregator("rlm")` is unchanged.
- New
  [`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md)
  wraps a ready-made contrast table, for example another tool’s results
  or the result of
  [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
  into a contrast object with the methods of `ContrastsInterface`.
- New `transform_lfqdata(lfqdata, method, reference, offsets)`
  normalizes the response, moved from prolfquapp: `"robscale"`
  (optionally with the scales of a `reference` subset), `"vsn"`,
  `"log2"`, `"none"`, `"center_to_reference"` and `"subtract_offsets"`.
  New `transform_response(lfqdata, fun, transformed)` applies a function
  such as `log`, `exp` or `sqrt` to every response value. Both return a
  new `LFQData`.

### Changed

- [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  is a factory like
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md):
  `build_model(lfqdata, modelstr, method = "lm", ...)` takes an
  `LFQData`, the right-hand side of the model formula and one of the
  methods `"lm"`, `"lmer"`, `"rlm"` or `"rfit"`; `...` goes to the
  method (`model_name`, `weights` for lm, `control` for the others). It
  no longer takes a strategy object.
- [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md)
  returns simulated data with its `AnalysisConfiguration` and replaces
  `sim_lfq_data_protein_config()`, `sim_lfq_data_peptide_config()` and
  `sim_lfq_data_2factor_config()`: `level` is `"protein"` (default) or
  `"peptide"`, `design` is `"one_factor"` (default) or `"two_factor"`,
  and `paired` adds a subject factor to a one-factor design at both
  levels. With the same arguments it returns the same data as the
  function it replaces, except that two-factor peptide data counts the
  children in `nr_children` instead of `nrPeptides`. The previous
  [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md),
  which returned the unconfigured table, is internal, and the deprecated
  arguments `Nprot`, `N`, `PEPTIDE` and `TWO` are removed.
- Centring to a reference stops and names the samples without a finite
  reference value, instead of setting their intensities to `NA`.

### Removed

- 63 functions and classes that are reached through an entry point are
  no longer exported: the 19 facade classes behind
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  (use its `method` argument), the `Strategy*` classes and
  `strategy_binomial()`, `strategy_binomial_firth()`,
  `strategy_limpa()`, `strategy_logistf()`, `strategy_rfit()`,
  `strategy_rlm()`, the `build_model_*()` variants other than
  `build_model_limma()`, `AnovaExtractor`, `ContrastsFirth`,
  `ContrastsModeratedDEqMS`, `ContrastsROPECAV2`, `ModelFirth`,
  `ModelLimma`, `ModelInterface`, the classes returned by the `LFQData`
  getters (`AggregateTopN`, `LFQDataPlotter`, `LFQDataStats`,
  `LFQDataSummariser`, `LFQDataTransformer`; their help pages stay),
  `HierarchyCountsSample`, and `center_to_reference_cfg()`, `lr_test()`,
  `nr_features_experiment()`, `nr_obs_sample()`,
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md),
  [`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md),
  `summarize_stats_factors()`,
  [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md),
  `which_missing()`.
- `Contrasts`, `ContrastsModerated`, `ContrastsLimma`, `ContrastsROPECA`
  and `ContrastsTable` are no longer exported; contrasts come from
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  whose results keep the methods documented on `ContrastsInterface` and
  `ContrastsFacadeBase`. Use
  [`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md)
  instead of `ContrastsTable$new()`.
- `strategy_lm()`, `strategy_lmer()`, `strategy_limma()` and
  `build_model_limma()` are no longer exported; use
  `build_model(method = )` or
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).
- `get_uniprot_id_from_fasta_header()` is removed.
- `AggregateMedpolish`, `AggregateLimpa`, `ContrastsLMFacade`,
  `ContrastsLMImputeFacade` and `Model` are no longer exported:
  aggregators come from `LFQData$get_Aggregator()` (help pages stay),
  the facades from `build_contrast_analysis(method = "lm")` and
  `"lm_impute"`, models from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md).
- `LFQData$get_Transformer()` is removed and `LFQDataTransformer` is no
  longer exported; use
  [`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)
  and
  [`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md).
- `generate_contrasts()`, `main_effect_contrasts()`,
  `level_specific_contrasts()`, `interaction_contrasts()` and
  `group_label()` are no longer exported and
  `generate_contrasts_for_factor()` is removed;
  [`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
  generates the contrasts of a two-factor design. The vignette
  “Contrasts from factors” fits them with
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).

## prolfqua 1.9.13

### Removed

- The 80 functions deprecated in 1.9.5 are removed: the old names
  (`R6_extract_values()`, `list_to_AnalysisConfiguration()`, `LR_test()`
  and others), the helpers whose public route is a method of `LFQData`
  or its plotter, stats, transformer, aggregator and summariser objects
  (`plot_pca()`, `summarize_stats()`, `robust_scale()`,
  `estimate_intensity()` and others), the modelling helpers replaced by
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  and the `Model` and `Contrasts` classes (`contrasts_linfct()`,
  `moderated_p_limma()`, `multigroup_volcano()` and others), the
  `sim_build_models_*()` and `sim_make_model_*()` simulators, and
  `separate_hierarchy()`, `script_copy_helper_vec()`, `get_contrast()`
  and `matrix_to_tibble()`. The `prolfqua-deprecated` help page lists
  the deprecated arguments only. `LFQDataPlotter$missigness_histogram()`
  is removed; use `$missingness_histogram()`.

## prolfqua 1.9.12

### Documentation

- The package title is “Differential Abundance Analysis for Proteomics”
  (was “Proteomics Label Free Quantification”), and the description
  opens with differential abundance analysis.

## prolfqua 1.9.11

### Withdrawn

- The identification-confidence and peptide-consistency weights
  committed after 1.9.10 are withdrawn from this branch, and results are
  again those of 1.9.10: the `ident_q_value` column (not
  `identification_confidence`), unweighted default model weights, no
  `use_identification_confidence` or `use_peptide_consistency` options,
  no `AggregateLinearModel` and no `robscale_lowcv()`. The work
  continues on a separate development branch.

### Documentation

- The article “Comparing modelling methods on one dataset” fits every
  method of
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  (all 20, taken from
  [`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md))
  and compares them with `ContrastsComparison`: the status of each
  protein and contrast pair per method, the pairs each method estimates
  (`$coverage()`, `$upset()`), the pairs of one method (`$pairs()`), the
  log2 fold changes and statistics on the pairs all intensity methods
  share, the significant calls, and the sign, significance and coverage
  conflicts (`$conflicts()`). A last section compares plain limma, run
  as its User’s Guide recommends, as a `ContrastsTable` with its own
  column names: prolfqua’s `limma` without weights reproduces it.

## prolfqua 1.9.10

### Removed

- `ropeca_impute_nested` and `ropecaV2_impute_nested`, added in 1.9.9,
  are removed without deprecation, because no package used them. In
  prolfquabenchmark they ranked last or next to last on all three
  peptide datasets (pAUC_5 by scaled p-value, CPTAC: 25.7 and 37.5,
  median of all methods 73.7): the peptides refit at the limit of
  detection weaken the median peptide statistic of truly changed
  proteins. Use `ropeca_nested` or `ropecaV2_nested`; for proteins
  without observations in a group, `lm_impute`. The fix of
  `impute_refit_singular()` from 1.9.9 stays.

## prolfqua 1.9.9

### New features

- New methods `ropeca_impute_nested` and `ropecaV2_impute_nested`:
  ROPECA and ROPECA V2 on peptide models fitted as in `lm_impute`. A
  peptide with a group without observations is refit at the limit of
  detection with a borrowed variance instead of being left out, so more
  peptides contribute and proteins whose peptides all miss a group get a
  result; such results have `estimate_type = "lod_imputed"`. V2
  estimates the peptide correlation from the observed peptide models
  only. `ropeca_nested` and `ropecaV2_nested` are unchanged. The factory
  figure and `facade_styles.tsv` list the 22 methods.

### Bug fixes

- `impute_refit_singular()`, and so `build_model_impute()`, always
  returns the `imputed` column in the model table; before, it was
  missing when no fit needed a refit at the limit of detection.

## prolfqua 1.9.8

### New features

- New `ContrastsComparison`: aligns the contrasts of several methods on
  protein and contrast, from facades or from `ContrastsTable`s holding
  other tools’ results (their `ContrastConfiguration` names the
  columns). `$coverage()` and `$upset()` show which pairs each method
  estimates; `$conflicts()` flags pairs where the methods contradict
  each other at an FDR threshold: significant in opposite directions,
  significant in one method but not in another that tested the pair, or
  significant in one and not estimated by another; `$pairs()` returns
  the pairs of one method with given columns defined. See the section
  “Comparing methods” of the vignette `ModellingMethods`.

## prolfqua 1.9.7

### Bug fixes

- `rlm` no longer fails with “subscript out of bounds” when its robust
  weights leave a coefficient of a protein aliased (a regression in
  1.9.6, found with the IonStar data of prolfquabenchmark). Contrasts of
  `lm`, `rlm` and the binomial methods are estimable when they lie in
  the row space of the weighted design the fit used; contrasts against
  observations the robust fit weights near zero are not estimable.

## prolfqua 1.9.6

### Behaviour changes

- Proteins with an empty group get exactly the contrasts they can
  estimate, equal to the differences of their observed group means, in
  every method. Before, `limma` reported a wrong contrast when the empty
  group was the reference level (or cell) of the design, e.g. B − Ctrl
  under the name B − A, with its p-value, and lost the estimable one;
  `limma_voom` and `deqms_voom` lost every contrast of a protein with
  any empty group. Subgroup models (`~ subgroup`) were affected for
  proteins absent from the alphabetically first subgroup. Contrasts a
  protein cannot estimate have no row in `limma`, `limma_voom`,
  `deqms_voom`, `lm` and `deqms` (`deqms_voom` and, in `a * b` models,
  `lm` and `deqms` reported NA rows) and are listed by `get_missing()`.
  The limma methods (`limma`, `limma_voom`, `deqms_voom`, `limpa` and
  the impute variants) now compute each protein’s contrast standard
  errors from its own observed, weighted samples;
  [`limma::contrasts.fit()`](https://rdrr.io/pkg/limma/man/contrasts.fit.html)
  approximated them for proteins with missing values or sample-varying
  weights (on simulated data 0.8 to 1.4 times the exact value), so their
  p-values change. `lm` and `deqms` in `a * b` models with an empty cell
  now report the cell contrasts that do not need the empty cell (e.g. BZ
  − BX without AX), which they dropped before.

## prolfqua 1.9.5

### New features

- `inst/extdata/facade_styles.tsv` lists every method of
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  with its family in the factory figure of the README (linear models,
  limma, limpa, LOD imputation, peptide level, detection, hurdle), the
  family’s colour, and a point shape and line type per method within the
  family, so plots comparing methods (as in prolfquabenchmark) style
  each method the same way. The factory figure is drawn from it.
- `LFQDataPlotter$heatmap(row_order = )` draws exactly the given
  features, in the given order and without row clustering, so two
  heatmaps of the same features can be compared row by row, e.g. before
  and after imputation (imputation changes the per-feature sd, so the
  most variable features and their clustering would differ). `row_order`
  cannot be combined with `n_most_variable`; an unknown feature ID is an
  error that names it.

### Behaviour changes

- prolfqua is label-free only: the isotope label is gone.
  `setup_analysis()` no longer adds an `isotopeLabel` column, so
  `data_long()`, the wide rowdata and annotation, `hierarchy_counts()`,
  `summarize_stats()`, the missingness tables and every result table
  come without it, and `data_wide(as.matrix = TRUE)` row names are the
  united hierarchy keys (`P1`, not `P1~lfq~light`). An `isotopeLabel`
  column in the input is an unconfigured column and is dropped; input
  with two labels per feature and sample fails as duplicate
  observations. `hierarchy_counts()` returns one row, also for empty
  input (counts of 0).
- Removed without deprecation, because no package used them: the
  `AnalysisConfiguration$isotope_label` field,
  `LFQData$isotope_label()`, and the `isotope_label` argument of
  `hierarchy_counts()` and `summarize_hierarchy()` (pass `hierarchy` and
  `factors` by name).
  [`list_to_analysis_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_analysis_configuration.md)
  still loads stored configurations that carry the `isotope_label` key
  and ignores it.
- prolfqua now requires dplyr \>= 1.1.1, ggplot2 \>= 3.4.0 and purrr \>=
  1.0.0; earlier versions lacked functions and arguments prolfqua
  already used (joins pass `relationship =`, added in dplyr 1.1.1).
- `table_facade(kable = FALSE)` returns the data frame instead of
  `NULL`. `table_facade()` and `plot_sample_correlation()` (also
  `LFQDataPlotter$sample_correlation()`) name the Suggests package to
  install (knitr, corrplot) instead of failing with “there is no package
  called …”, and every help-page example runs without the Suggests
  packages.
- [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
  refuses the names of built-in methods (`"lm"`, `"limma"`, …). Before,
  registering such a name silently replaced the built-in entry, and the
  built-in facade then rejected valid input with an error naming the
  wrong class. Built-in facades check their input shape themselves
  instead of reading it from the registry.
- Error messages state the problem in their first line (“`method` must
  be one of …”, “Can’t find column `x` in `data`.”) and name the
  function you called instead of prolfqua’s internal checker. Condition
  classes are unchanged; about 30 error and warning messages were
  reworded. A misspelt `method` lists the methods once and names the
  value given; before, the list appeared twice.
- Joins inside prolfqua check that their lookup keys are unique: a
  duplicated subject, contrast or sample key in an input (for instance
  two rows for one protein and contrast passed to
  [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md))
  raises an error instead of silently multiplying rows.
- [`list_to_analysis_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_analysis_configuration.md)
  stops with a prolfqua error naming the keys that are not configuration
  fields (also method names such as `hierarchy_keys`); before, it failed
  with base R’s “cannot add bindings to a locked environment”. In the
  older nested format, keys of the `parameter` block that are not fields
  (also method names such as `set_response`) are skipped, as other
  unknown keys there always were; before, a method name failed with
  “cannot change value of locked binding”.
- `moderated_p_deqms_long()` (used by the deqms methods) reports
  problems of its per-contrast variance fits as a `prolfqua_fit_failed`
  warning, like the other fitting steps; before, the warning had no
  class. In the limma methods, limma’s warning about proteins without
  estimable coefficients is their “singular fits” (or “refit at the
  limit of detection”) entry in `$provenance()`, found from the
  coefficients, not from limma’s text; any other limma warning while
  fitting is a `prolfqua_fit_failed` warning with limma’s text as the
  reason, where before it was a message hidden by
  `prolfqua.verbose = FALSE`. The variance moderation of
  `binomial_firth_nested` and `hurdle_nested` reports zero dispersions
  as a message instead of limma’s unclassed “Zero sample variances
  detected” warning (a warning of class `prolfqua_fit_failed` when more
  than half are zero); results are unchanged.
- The `deqms` and `deqms_voom` methods and `ContrastsModeratedDEqMS`
  stop with a `prolfqua_error_constant_counts` error naming the count
  column when every protein has the same count, e.g. protein data
  without peptide counts, where `nr_children` is 1; the
  variance-by-count trend cannot be fitted then. Before,
  `get_contrasts()` failed inside `predict.loess()` with “NA/NaN/Inf in
  foreign function call”, or returned NaN p-values for every protein.
- Plots: volcano, MA and score plots draw smaller, more transparent
  points, so dense regions stay readable;
  `ContrastsPlotter$barplot_threshold()` fills bars with the
  colour-blind safe palette; score-plot reference lines are black and
  red regardless of the global
  [`palette()`](https://rdrr.io/r/grDevices/palette.html). `plot_pca()`
  shapes the second factor with 19 distinguishable shapes and, when that
  factor has more levels, drops the shape mapping with a message;
  before, factors with more than 25 levels drew invalid shapes or no
  points.
- Bad input fails where it enters, with a classed error
  (`prolfqua_error_bad_argument` unless noted), instead of giving wrong
  numbers or failing later:
  - `robscale()`, `robscale_subset()` and `get_scales()` stop and name
    the samples without any measured value; before, one such sample made
    every scaled value `NA`, without a warning.
  - `LFQData$new()` without setup stops on missing key columns and on
    more than one row per sample and hierarchy key
    (`prolfqua_error_duplicate_keys`); before, `get_Stats()` counted the
    duplicates as replicates.
  - [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
    and the facades check the contrasts when the analysis is built. A
    name that is neither a group (a factor key followed by a level) nor
    an earlier contrast (e.g. the typo `grp_A`), a contrast whose groups
    cancel (`group_A - group_A`), a constant, and anything other than
    `+ - * /` and parentheses (e.g. a function call) are errors. Before,
    a misspelt group was dropped with a warning and the analysis then
    failed with an unclassed error, and a contrast string could call any
    R function.
  - Single-valued arguments are checked: those of the simulators
    (`n_proteins`, `n_per_group`, `seed`, `with_missing`, …),
    `which_missing()`, `LFQData$new()` (`prefix`, `setup`),
    `setup_analysis(debug)`,
    [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
    (`n_splits`, `n_features`, `seed`), the sample-size methods
    (`delta`, `power`, `sig.level`, `probs`) and the strategies
    (`model_name`, `trend`, `robust`). Counts must be whole numbers.
  - List columns holding the response or a hierarchy, factor or sample
    column are refused.
  - `lfqdata_from_wide()` stops when `rowdata` repeats a hierarchy key
    or the value matrices have different row names; before, repeated
    keys failed later in `LFQData$new()` with a message about samples,
    and differing row names went unnoticed.
- `setup_analysis()` keeps factor columns as factors, so their level
  order sets the reference level of the design and the order of the
  groups; an ordered factor becomes unordered and unused levels are
  dropped, both with a message. Before, factor columns became character
  labels in sorted order. Contrasts do not change; the coefficients of
  factor input are relative to its first level.
- `LFQData$new()` stores its data as a tibble, also for data.frame and
  data.table input, and stores the response as double, also when it is
  an integer.
- Facade constructors name their arguments instead of taking `...`: the
  limma and limpa methods take `trend` and `robust`, the iterative fits
  (`rlm`, `rfit`, `rfit_impute`, `lmer_nested`, `binomial_nested`,
  `binomial_firth_nested`, `firth`) take `control`.
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  passes its `...` to them, so an argument the method does not take is
  an error; before, `firth` and `hurdle_nested` ignored every further
  argument, including `control`.
- A Suggests package a method needs (lme4 and lmerTest, logistf, Rfit)
  is checked once, before any protein is fitted; before, a missing
  package failed inside the fit of the first protein.
- The `firth` method tests contrasts with the normal distribution (Wald
  z, `df = Inf`), as its coefficient table,
  [`confint()`](https://rdrr.io/r/stats/confint.html) and logistf do;
  before, contrasts used t with n - p degrees of freedom. p-values are
  smaller, most with few samples; the test stays conservative at small
  sample sizes. `binomial_firth_nested` and `hurdle_nested`, which
  moderate an estimated dispersion, keep their t tests.
- The fit status of limpa analyses reports `not_converged` as `NA`
  instead of 0: limpa returns no convergence status.
- Informative messages name their operation: “Transformed response
  column added”, “filter_proteins_by_peptide_count: column added”,
  “write_boxplots: writing”, “write_pdf: writing”.
- Plots of data with expected missing values leave them out without
  ggplot2’s “Removed … rows” warning: the intensity density plot
  (`LFQDataPlotter$intensity_distribution_density()`), the aggregation
  plots (`AggregatorBase$plot()`, `plot_estimate()`; lines still break
  at missing values), the plots of `LFQDataStats` (`violin()`,
  [`density()`](https://rdrr.io/r/stats/density.html), `stdv_vs_mean()`;
  sd and CV are `NA` for features with fewer than two values) and
  `missingness_histogram()`.
- Log transforms (`LFQDataTransformer$log2()`, `$intensity_array()`) of
  negative intensities give one warning of class
  `prolfqua_negative_intensity` and `NaN`; before, an unclassed warning
  was followed by R’s “NaNs produced”.
- `LFQDataPlotter$na_heatmap()` (more than 10,000 rows with missing
  values) and `LFQDataPlotter$pairs_smooth()` (more than `max` samples)
  show evenly spaced rows or samples instead of a random selection, so
  the plot is the same on every call.

### Bug fixes

- [`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
  handles designs with more contrasts than samples (e.g. 5 x 2 levels
  with interactions: 40 contrasts for 30 samples) by appending `NA`
  sample rows that carry only a contrast, as it already padded the
  contrast columns for designs with fewer contrasts; before, it failed
  in `bind_cols()` with “Can’t recycle”. It stops with a
  `prolfqua_error_bad_argument` error when two combinations of factor
  levels get the same group name (`a_b` + `c` and `a` + `b_c` are both
  `a_b_c`); before, their samples were merged into one group.
- [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  no longer adds `pseudo_group_` to the configuration of the `LFQData`
  passed in; before, later calls on that object such as `data_wide()`
  and `get_Stats()$stats()` failed.
- `build_model_impute()` stops with an error for input that is not
  aggregated (subject equals the hierarchy) and for strategies other
  than `strategy_lm()` and `strategy_rfit()`. Before, peptide-level
  input was refitted with one placeholder row per missing sample, and
  mixed models failed with “\$ operator not defined for this S4 class”.
- `missingness_histogram()` facets by the `factors` it is given; before,
  it summarised by `factors` but faceted by all configured factors, and
  failed when `factors` was a subset.
- `table_factors_size()` returns an ungrouped tibble when the design has
  two or more factors.
- `summarize_stats_quantiles()` (and `LFQDataStats$stats_quantiles()`)
  return `long` as an ungrouped tibble.
- `summary_ropeca_median_p_scaled()` stops with an error when the
  `statistic` column is missing; before, it filled the summary’s
  `statistic` column with the column name.
- Hierarchy counts per sample (`HierarchyCountsSample`,
  `LFQDataSummariser$hierarchy_counts_sample()` and its plot) work
  without an `nr_children` column, counting every feature once, and stop
  with an error when `nr_children > 1` is requested without that column.
- `LFQDataPlotter$pca_plotly()` plots the principal components given in
  `PC`; before, it always plotted the first two.
- `plot_heatmap_cor()` colours by its `color` argument, spread from the
  lowest to the highest correlation (default white to red, as before);
  before, `color` was ignored.
- `AggregatorBase$write_plots()` (and the aggregators’ `write_plots()`)
  uses its `show.legend` argument; before, the legend was never shown.
- `linfct_matrix_contrasts()` names an unnamed contrast `contrast_<i>`;
  before, it dropped it with the warning “LHS of `:=` must be a string”.
- Aggregation plots from `plot_estimate()` and `AggregatorBase$plot()`,
  and boxplots from `LFQDataPlotter$boxplots()`, no longer carry the
  whole data set: [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) of
  one aggregation plot of 300 proteins writes 11 MB instead of 2 GB.
- `null_split_check(n_splits = 2.5)` stops with an error; before, it ran
  98 splits.
- The packaged IonStar peptides (`prolfqua_data("data_ionstar")`) carry
  the `nr_children` column their configuration names, so they aggregate
  to proteins; before, aggregation stopped with “Column `nr_children`
  not found”.

### Performance

- The duplicate-key check run before modelling and aggregation
  ([`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  `build_model_limma()`, the facades and the aggregators), and
  [`print()`](https://rdrr.io/r/base/print.html) of an `LFQData`, count
  distinct keys by hashing instead of comparing rows; on precursor-level
  tables with millions of rows this takes a fraction of a second instead
  of seconds and no longer needs several GB of extra memory.
- `write_plots()` of the aggregators and
  `LFQDataPlotter$write_boxplots()` build and write one protein at a
  time, so their memory use no longer grows with the number of proteins
  (300 proteins: peak 0.33 GB instead of 0.84 GB).
- `summarize_stats()`, and with it `get_Stats()`, the heatmap feature
  selection and the limit of detection of the impute methods, computes
  all groups in one pass: 0.2 s instead of 10.5 s for 67,000 peptides in
  12 samples.
- Median-polish aggregation is about 4.5 times faster (2,000 proteins:
  1.6 s instead of 7.4 s); rlm aggregation fits each protein in base R
  and is about 3.4 times faster than in the earlier development versions
  (2,000 proteins: 2.2 s instead of 7.5 s).
- Precursor-scale input (4.8 million rows) no longer makes a copy of the
  long table in the checks every analysis runs before fitting: the
  full-rank check of the design takes 0.04 s and no extra memory instead
  of 2.4 s and 1.4 GB, the check of the contrast groups needs 0.1 GB
  instead of 0.3 GB, and `nr_obs_sample()` 0.45 GB instead of 0.65 GB.
  `LFQDataTransformer$robscale()` scales in long format: 0.5 s and 0.25
  GB instead of 3.9 s and 1.6 GB. Results are unchanged.
- `LFQDataStats$power_fdr_pilot()` pools the variances of all features
  at once: 0.1 s instead of 67 s for 100,000 peptides.
  `Model$get_coefficients()` binds the coefficients of all fits once and
  is about twice as fast (5,000 proteins: 1.6 s instead of 3.6 s).
- Wald contrasts of the methods that fit one model per protein (lm, rlm,
  rfit, lm_impute, rfit_impute, deqms, ropeca) are computed once per
  protein instead of once per contrast row, and contrasts naming a group
  a protein lacks are skipped without raising and catching an error; the
  lm method on 5,000 proteins takes 4.9 s instead of 9.4 s.

### Deprecated

- Renamed to snake_case:
  [`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md)
  (was `LFQDataToSummarizedExperiment()`), `lr_test()` (`LR_test()`),
  `lfq_power_t_test_quantiles()` (`lfq_power_t_test_quantiles_V2()`),
  [`r6_extract_values()`](https://fgcz.github.io/prolfqua/reference/r6_extract_values.md)
  (`R6_extract_values()`),
  [`list_to_analysis_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_analysis_configuration.md)
  (`list_to_AnalysisConfiguration()`),
  [`list_to_contrast_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_contrast_configuration.md)
  (`list_to_ContrastConfiguration()`),
  `summary_ropeca_median_p_scaled()`
  (`summary_ROPECA_median_p_scaled()`), and the misspelt
  `missigness_histogram()` and `LFQDataPlotter$missigness_histogram()`
  to `missingness_histogram()`. The old names still work and warn; see
  `?"prolfqua-deprecated"`.
- Simulator arguments renamed: `Nprot` to `n_proteins`, `N` to
  `n_per_group`, `PEPTIDE` to `peptide`, `TWO` to `two_factor` in
  [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md),
  `sim_lfq_data_peptide_config()`, `sim_lfq_data_protein_config()`,
  `sim_lfq_data_2factor_config()` and `sim_build_models_lm()`,
  `_lmer()`, `_logistf()`. The old arguments still work and warn.
- [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md)
  and `multigroup_volcano()` take their data as `data`; `.data`, which
  shadowed the tidy-eval pronoun, still works and warns.
- `merge_contrasts_results(model_name = )` is deprecated: it was never
  used, and the merged model keeps its name `<prefer>_<add>`. Passing it
  warns.
- The 73 functions that were exported but documented only on internal
  help pages are deprecated and will be removed from the exports;
  prolfqua’s interface is
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  `LFQData` with its `get_*()` objects, and the model and contrast
  classes. Each still works, warns, and names its public route,
  e.g. `summarize_stats()`: `LFQData$get_Stats()$stats()`; `plot_pca()`:
  `LFQData$get_Plotter()$pca()`; `estimate_intensity()`:
  `LFQData$get_Aggregator("medpolish")$aggregate()`;
  `compute_contrast()`, `linfct_from_model()`:
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  and `Contrasts$get_linfct()`. The full list, grouped by route, is in
  `?"prolfqua-deprecated"`. This includes
  `lfq_power_t_test_quantiles()`, `summary_ropeca_median_p_scaled()` and
  `missingness_histogram()`, the new names of three functions renamed
  above; their old names now point to the R6 methods as well.
- `script_copy_helper_vec()` and `separate_hierarchy()` moved to
  prolfquapp; `get_contrast()` is deprecated without replacement (only
  prolfquatakeoutmissing used it, which has its own copy); for
  `matrix_to_tibble()` use `tibble::as_tibble(x, rownames = )`.
- `LFQDataPlotter$heatmap(top_n = )` is renamed `n_most_variable`, since
  it keeps the features with the largest sd (or CV); `top_n` still works
  and warns.

### Removed

- The example dataset `x5463yzwer453bbb` (an annotation table of 36
  samples). The
  [`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
  example and the article “Contrasts from factors” build their
  annotation table with
  [`expand.grid()`](https://rdrr.io/r/base/expand.grid.html).
- The old test script in `inst/issue71` is no longer installed.

### Documentation

- [`?ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md)
  is a public help page: how a facade for a new modelling backend is
  written and registered with
  [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md),
  with a working example.
- The reference index of the pkgdown site groups the help pages by
  topic. The article “Under the hood” explains how contrast strings
  become weights on the model coefficients with
  `Contrasts$get_linfct()`, and the imputation vignette draws its before
  and after heatmaps with `LFQDataPlotter$heatmap(row_order = )`.
- Help pages render Markdown, so code and links that showed as literal
  backticks or brackets now format; every exported function documents
  its return value; titles are in sentence case and `lfqdata` arguments
  share one description.
- Every argument of the exported functions is documented, and the
  `sim_build_models_logistf()` example checks the fitted models instead
  of a field that does not exist.
- [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  has a section “Input types and conversion”: which table classes are
  accepted, and how the response, factor and hierarchy columns are
  converted.
  [`?AggregateLimpa`](https://fgcz.github.io/prolfqua/reference/AggregateLimpa.md)
  documents the defaults of limpa’s iterative steps and why they are not
  exposed; `?ContrastsFirthFacade` documents its Wald z test. The help
  pages of the simulators, `LFQData$new()`,
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  and the sample-size methods state the type and length of each
  argument.
- The maintainer is Witold Wolski, the copyright holder the University
  of Zurich; Christian Panse and Jonas Grossmann are listed as
  contributors. prolfqua follows the rOpenSci Code of Conduct.
- [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  has a Resources section: memory per row, run time per protein for the
  matrix and per-subject backends, retained fitted models, and the cost
  of
  [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md).
  `LFQData$get_config()` says it returns the configuration of the object
  itself, not a copy, and the ignored `all` argument (kept for the
  `ContrastsInterface` signature) and `global` argument (kept for
  compatibility with `Contrasts$get_linfct()`) say so.
- `?build_model_limma_voom` derives the vooma precision weights and the
  external weights (peptide counts per protein and sample), and states
  when the fit equals
  [`limma::vooma()`](https://rdrr.io/pkg/limma/man/vooma.html) followed
  by [`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html).
- `ropeca_nested` is documented as a derivation of PECA and ROPECA:
  `?ContrastsROPECANestedFacade` lists what differs (no ROTS step, any
  design, at most 10 peptides in the beta correction) and compares it
  with PECA on the IonStar data: the same fold changes, and the same
  p-values for proteins with an odd number of peptides up to 10. The
  script is `data-raw/compare_peca.R`.
- Every public help page has a description, and the return values of the
  contrast generators,
  [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md),
  `pivot_model_contrasts_to_wide()`,
  [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md)
  and 15 other functions say what they return. The contrast generator
  examples and the article “Contrasts from factors” use neutral level
  names (genotype WT, KO).
- The README is built from `README.Rmd`, so its examples run; it has a
  statement of need, a list of related packages and the same install
  command as the vignettes. The vignette “Importing your data” points to
  the prolfquapp readers for DIA-NN, MaxQuant, Spectronaut and FragPipe
  output, shows `lfqdata_from_wide()`, and its text matches its code.
  The reading lists include “Transforming and calibrating LFQ data”.
- Vignettes no longer hide warnings. The remaining ones are fits that
  fail for single proteins (for example `lmer_nested` on proteins with
  one peptide); the vignettes explain them and show the record in
  `$provenance()`.
- Corrected help texts: the medpolish `eps` is a relative change of the
  sum of absolute residuals;
  [`?prolfqua_analysis_methods`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  says where each backend keeps `converged` and `iterations`.
- The run times in
  [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  (Resources) and
  [`?build_contrast_analysis`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  are measured again on this version, and the Resources section adds
  aggregation and the QC writers.
- The GitHub install instructions in the README and the introduction
  vignette install the remotes package, which
  `BiocManager::install("fgcz/prolfqua")` needs; before, they failed on
  an R installation without remotes. The README also says how to check
  the R version, what to do when prolfqua is not available for the
  installed Bioconductor version, and that the GitHub version is ahead
  of the Bioconductor release.

## prolfqua 1.9.4

### New features

- `plot_heatmap_cor()`, `plot_sample_correlation()` and the plotter’s
  `$heatmap_cor()` and `$sample_correlation()` take `method`: a
  [`stats::cor()`](https://rdrr.io/r/stats/cor.html) method
  (`"pearson"`, `"spearman"`, `"kendall"`) or a function returning a
  sample correlation matrix.

- [`predict()`](https://rdrr.io/r/stats/predict.html) on fitted analyses
  returns predictions for any combination of subject and group (default:
  every subject in every input sample, including samples with missing
  responses), on the fitting scale. Groups absent from a subject’s fit
  are predicted from the limit-of-detection refit of the `_impute`
  methods and are `NA` otherwise; ROPECA predicts per peptide, mixed
  models at population level, detection models as probabilities, and
  hurdle analyses per component.

- `LFQData` prints a summary (samples, response and whether it is
  transformed, hierarchy counts, samples per factor level, response
  range, missing responses, provenance), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on an
  `LFQData` shows the response distribution per sample.

- `digits` controls the significant digits of numbers printed by
  [`print()`](https://rdrr.io/r/base/print.html) of `LFQData`, of fitted
  analyses and of their
  [`summary()`](https://rdrr.io/r/base/summary.html) (default 3), and of
  `contrast_summary_table(digits = )`.

- Convergence controls: `strategy_rlm()`, `strategy_lmer()`,
  `strategy_binomial()`, `strategy_binomial_firth()`,
  `strategy_logistf()`, `strategy_rfit()`, the `medpolish` and `rlm`
  aggregators (`get_Aggregator(method, control = )`) and
  `estimate_intensity()` take a `control` list (iteration limit,
  tolerance), which `build_contrast_analysis(..., control = )` passes
  on, also for `firth`. Defaults are unchanged and documented with their
  reasons; unknown names raise `prolfqua_error_bad_argument`.

- Convergence statistics: model tables keep `converged` and `iterations`
  per subject (rlm, glm and Firth, lmer, logistf; `NA` where the backend
  keeps no status), the fit status of
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) counts
  `not_converged`, and a fit that stops at its iteration limit without a
  backend warning is recorded in `$provenance()`.

- Provenance: `LFQData`, models and analyses record problems and dropped
  items, read with `$provenance()`: values set to `NA`, removed rows,
  features and proteins, aggregation warnings, failed, warned, singular
  and LOD-refit fits, missing responses dropped per fit, and subjects
  absent from the contrasts with the reason. Each step reports its new
  entries in one message (failures: one warning);
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) of an analysis show
  a one-line summary.

- [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  checks the calibration of normalization and model together: it splits
  the samples within each group at random into two pseudo-groups, tests
  them against each other with any
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  method, and returns per split the share of p \< 0.05 and p \< 0.01,
  the number of FDR \< 0.05 hits and the Kolmogorov-Smirnov distance
  from uniform, with the sample assignment and the contrasts. No feature
  differs between pseudo-groups, so a calibrated pipeline gives about 5%
  of p \< 0.05 and no FDR hits.

- [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  fits a least-squares model per feature of a log-transformed `LFQData`
  (default: the full factorial of its factors) and returns each term’s
  share of the feature’s variance (eta²) and the model R².
  [`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md)
  pools the sums of squares over features; on complete features its R²
  equals the Euclidean PERMANOVA R². Use them to check that a
  normalization lowers within-group variance more than overall variance.

- `LFQDataTransformer$subtract_sample_offsets()` applies caller-supplied
  log2 offsets by sample ID and stores the adjusted intensities in a new
  response column.

- The Transforming and calibrating LFQ data vignette shows how to use
  the active response, internal reference proteins and offsets from
  external calibrants.

- [`plot()`](https://rdrr.io/r/graphics/plot.default.html) now defaults
  to observed responses and fitted group means with confidence intervals
  for up to six subjects selected by FDR. Select subjects with `subject`
  and confidence level with `level`; volcano and MA plots remain
  available through `type`. Combined hurdle analyses retain the volcano
  default and expose fitted plots through their intensity and detection
  components.

- [`vcov()`](https://rdrr.io/r/stats/vcov.html) on fitted analyses
  returns coefficient covariances in a subject-keyed table, using
  borrowed uncertainty for LOD refits and moderated per-subject
  covariances for matrix models.

- [`fdr_sig_level()`](https://fgcz.github.io/prolfqua/reference/fdr_sig_level.md)
  converts a target FDR, null-feature proportion and power into a
  per-test threshold for the existing protein and SD-quantile
  sample-size methods.
  [`power_fdr_prior_n()`](https://fgcz.github.io/prolfqua/reference/power_fdr_prior_n.md)
  and `LFQDataStats$power_fdr_pilot()` plan balanced two-group sample
  sizes by averaging power over a pilot variance prior and a specified
  effect distribution. The QC and Sample Size Estimation vignette
  demonstrates both approaches.

- Fitted analyses support [`print()`](https://rdrr.io/r/base/print.html)
  (model overview without computing contrasts),
  [`summary()`](https://rdrr.io/r/base/summary.html) (fit status and
  significance counts per contrast),
  [`coef()`](https://rdrr.io/r/stats/coef.html),
  [`confint()`](https://rdrr.io/r/stats/confint.html) (Wald intervals),
  [`formula()`](https://rdrr.io/r/stats/formula.html),
  [`nobs()`](https://rdrr.io/r/stats/nobs.html),
  [`fitted()`](https://rdrr.io/r/stats/fitted.values.html) and
  [`residuals()`](https://rdrr.io/r/stats/residuals.html) (with sample
  identifiers and imputation flags, on the fitted scale) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) (group means
  with intervals, volcano or MA plot). All registered backends are
  tested against this result contract; the Modelling methods vignette
  shows the methods.

- Fitted analyses retain an independent input snapshot. Matrix models
  retain their response matrix, weights and observed-response mask, and
  LOD-refitted models identify imputed rows for result inspection.

- New method `ropecaV2_nested` (`ContrastsROPECAV2NestedFacade`,
  `ContrastsROPECAV2`): ROPECA with calibrated protein p-values. It
  converts the moderated peptide t-statistics to normal scores and tests
  their median per protein against its exact null distribution, allowing
  for the peptide correlation estimated from the peptide model
  residuals. `ropeca_nested`, unchanged, is conservative for independent
  peptides and too significant for proteins with many correlated
  peptides. Share of p \< 0.05 for unchanged proteins (prolfquabenchmark
  vignette `Benchmark_ropeca`): 0.050 to 0.067 on simulated data and
  0.041 to 0.053 on IonStar, against 0.037 to 0.082 and 0.018 to 0.000
  for `ropeca_nested`. `diff` is the median peptide fold change;
  `statistic`, `std.error` and the 95% interval follow from the p-value.

- New option `prolfqua.verbose`: set `options(prolfqua.verbose = FALSE)`
  to silence prolfqua’s informative messages (columns added, rows
  removed, files written). The messages carry class `prolfqua_message`,
  so applications can route them to their own log. Both options are
  described in
  [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md).

### Behaviour changes

- `LFQDataStats$power_t_test()`, `$power_t_test_quantiles()` and
  `$power_fdr_pilot()` raise a `prolfqua_error_bad_argument` error on
  untransformed data. Before, they warned “…; aborting.” and returned
  `NULL`, which a pipeline could pass on unnoticed.

- All ggplot figures have a new default look in the style of GraphPad
  Prism: white background, black axis lines with outward ticks, bold
  axis titles, bold facet labels on a light grey strip. Volcano, MA,
  score, fitted-value, PCA, density and SD-versus-mean plots keep faint
  gridlines; histograms, bar charts, boxplots and violins have none.
  Violins have a thinner outline (`linewidth = 0.3`). Add any ggplot2
  theme to override, or add the new
  [`theme_prolfqua()`](https://fgcz.github.io/prolfqua/reference/theme_prolfqua.md)
  to your own ggplots to match.

- `setup_analysis()` announces each transformation it applies with a
  `prolfqua_message`: source columns united into one key, non-character
  factor columns converted to character labels, unconfigured columns
  dropped, and rows with NA response added for absent feature and sample
  combinations. Its help lists every step and how to avoid it.

- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  checks before fitting that the fixed-effect design is of full rank
  across samples (aliased factors, empty interaction cells) and stops
  with `prolfqua_error_collinear_design` naming the aliased
  coefficients; such designs used to fail later with unrelated errors.

- Fitting and aggregation reject data with more than one row per sample
  and hierarchy key (`prolfqua_error_duplicate_keys`), also when the
  `LFQData` was created without `setup_analysis()`.

- `LFQData$new()` drops extra classes and attributes
  (e.g. [`I()`](https://rdrr.io/r/base/AsIs.html), units, labels) from
  the response column with a message; transformations and models use the
  plain numeric values.

- Colour-blind safe default colours: abundance heatmaps use
  blue-white-red instead of green-black-red, factor levels in heatmap
  annotations and PCA use Okabe-Ito (viridis beyond 8 levels) instead of
  the ggplot2 hue palette, estimate types in volcano, MA and score plots
  use black, orange and blue instead of black, green and blue, and zero
  lines are grey instead of green.

- Larger default text: `multigroup_volcano()` labels default to
  `size = 3` (was 1); `plot_sample_correlation()` uses the corrplot text
  sizes and passes `...` (e.g. `tl.cex`, `number.cex`) to
  [`corrplot::corrplot.mixed()`](https://rdrr.io/pkg/corrplot/man/corrplot.mixed.html).

- [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  and [`?LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md)
  state how violated assumptions affect estimates: outliers pull
  least-squares fits while `rlm` and `rfit` resist them, and missing low
  intensities shrink fold changes of down-regulated proteins toward
  zero, also with LOD imputation.

- Analysis help and the Modelling methods vignette document internal
  aggregation, detection encoding, retained responses and output scales,
  including which steps have no inverse.

- The package help now defines the API lifecycle, analysis terminology
  and statistical terms. The Under the hood article explains categorical
  formula coding and contrast weights, and the analysis help documents
  measured runtime scaling.

- Invalid analysis, simulation, response, contrast and count inputs now
  fail at the entry point with a classed error. Method keys must match
  exactly (case sensitive). A misspelled limma weights column is an
  error rather than an unweighted fit. Subset scaling rejects mismatched
  transformation states.

- Fewer hard dependencies (Imports: 23 to 12): ‘UpSetR’,
  ‘ComplexHeatmap’, ‘circlize’, ‘plotly’, ‘ggbeeswarm’, ‘progress’,
  ‘logistf’, ‘lme4’ and ‘lmerTest’ moved to Suggests; ‘forcats’ and
  ‘tidyselect’ are no longer needed. Functions that need a suggested
  package ask to install it; without ‘plotly’, ‘ggbeeswarm’ or
  ‘progress’ the density plot is static, box plots show jittered points
  and no progress bar is shown. Progress of aggregation and plot writing
  follows `options(prolfqua.progress)`.

- prolfqua no longer prints internal progress messages such as “setup
  done”, “completing cases”, “contrasts_linfct”, “starting aggregation”,
  the model formula or the number of rows with missing values.

- All errors are raised with
  [`rlang::abort()`](https://rlang.r-lib.org/reference/abort.html) and
  carry class `prolfqua_error`; invalid arguments also carry
  `prolfqua_error_bad_argument`, so callers can catch prolfqua errors by
  class. Missing optional packages (`limpa`, `Rfit`) are reported with
  [`rlang::check_installed()`](https://rlang.r-lib.org/reference/is_installed.html),
  which offers to install them in interactive sessions.

- `lm_impute`, `rfit_impute`, `limma_impute`, `limma_voom_impute`: the
  limit-of-detection refit no longer warns “essentially perfect fit” or
  “non-finite value supplied by optim”, and the `limma` variants no
  longer warn “Partial NA coefficients” for the proteins they then
  refit. Results are unchanged.

- Missing and non-finite values: log transforms turn zero intensities
  into `NA` with a message instead of `-Inf` with a warning. Fitting and
  aggregation stop with classed errors on `Inf`, `-Inf` or `NaN`
  intensities (`prolfqua_error_nonfinite_response`), on `NA` in
  hierarchy, factor or sample columns (`prolfqua_error_missing_key`) and
  on inputs without rows, where before the protein vanished from the
  contrasts behind a warning. `which_missing()` rejects input containing
  `NA`. See
  [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  and the Modelling methods vignette.

- Zero residual variance: a subject with a constant or noiseless
  response (e.g. all intensities equal, or identical within each group)
  keeps its `diff`, but its standard error, statistic, p-value and
  confidence limits are `NA`, with one `prolfqua_zero_variance` warning
  per contrast table. Before, these tests divided floating-point noise
  by noise (an rlm p-value of 1e-17 for a constant protein), and the
  near-zero variances shrank the moderation prior of all other proteins.
  Applies to lm, rlm, rfit, lmer and the limma and DEqMS methods;
  detection models keep their dispersion floor.

- `rlm` on a constant or noiseless subject returns the least-squares
  estimates with robust scale 0 instead of iterating
  [`MASS::rlm()`](https://rdrr.io/pkg/MASS/man/rlm.html), whose scale
  could underflow to zero and turn the estimates `NA` on Linux and
  Windows.

- Failed fits and warnings while fitting or aggregating
  (e.g. non-converging `rlm`, `lmer`, Firth or `medpolish`) are reported
  once per step as one `prolfqua_fit_failed` warning naming subjects and
  reasons, instead of one warning per protein; lmer contrast warnings
  join the single `contrasts_linfct` warning, and limma’s “Partial NA
  coefficients” warning becomes a “singular fits” provenance entry.
  `transform_work_intensity()` returns the rows whose zeros became `NA`
  (`zeros`) and `estimate_intensity()` the per-subject warnings
  (`failures`) instead of signalling them.

- `sim_lfq_data_2factor_config()` no longer warns “Unknown or
  uninitialised column: `nrPeptides`”.

- README: the getting-started example called the removed aggregator
  method `$medpolish()` and the undeclared package `ggpubr`; it now runs
  as shown and ends with
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).
  Installation is from Bioconductor first.

### Bug fixes

- [`adjust_p_values()`](https://fgcz.github.io/prolfqua/reference/adjust_p_values.md),
  `summarize_hierarchy()`, `missingness_per_condition()`,
  `missingness_per_condition_cumsum()`, `HierarchyCountsSample` and the
  `summary` tables of `ContrastsPlotter$barplot_threshold()` return
  ungrouped tibbles. Before, they kept the grouping used inside, so a
  later `mutate()` or `summarise()` on the result ran per group without
  asking for it.

- `LFQData$get_subset()` errors when `x` has none of the subject-id
  columns. Before, it joined on no columns and returned the whole
  dataset.

- A data column named `threshold` or `N` no longer replaces the argument
  of the same name in `remove_small_intensities()`,
  `filter_proteins_by_peptide_count()` and top-N aggregation; the same
  holds for `limit` in `LFQDataPlotter$pairs_smooth()`.

- Plots: `ContrastsPlotter$histogram_diff()` marks each contrast’s own
  median (before: the median over all contrasts, drawn once per row);
  volcano, MA and score plots accept a colour column with more than 4
  levels (before: “Insufficient values in manual scale”) and
  `multigroup_volcano()` accepts significance column names that are not
  syntactic, such as `adj p`; `plot_stat_violin_median()` shows median
  and quartiles as one point range (before: three unlabelled points per
  group); beeswarm points in `plot_hierarchies_boxplot()` are 1 to 4 mm
  (before: the child count in mm).

- `medpolish` and `rlm` aggregation no longer report “Response
  `medpolish`: dropped attributes names” (or `lmrob`): the estimates are
  returned as plain numeric values.

- `rlm` aggregation (`get_Aggregator("rlm")`) removed estimable design
  columns when a sample or peptide column was a factor with an unused
  level, and then silently used per-sample means for that protein. It
  now drops unused levels and removes only aliased columns. Data set up
  with `setup_analysis()` (character columns) is not affected.

- `LFQDataPlotter$write_pdf()` and `$write_boxplots()` no longer append
  `.pdf` to a file name that already ends in `.pdf`.

- `get_complete_model_fit()`, and with it `Model$get_anova()`,
  `Model$get_coefficients()` and the coefficient and ANOVA plots, now
  leaves out fits with fewer coefficients than the full design, for
  example a protein with one group entirely missing. Before, every fit
  counted as complete, so these tables also listed such proteins, whose
  coefficients referred to another reference level. Limit-of-detection
  imputation is unchanged.

- `moderated_p_limma()`: when all variances are equal, one missing
  residual df no longer makes the prior df, and with it every moderated
  p-value, `NA`; the fallback prior df counts only rows with a variance.

- `sim_lfq_data_peptide_config()`, `sim_lfq_data_protein_config()` and
  `sim_lfq_data_2factor_config()` with `with_missing = FALSE` return
  complete data with positive peptide counts; before, intensities chosen
  as missing were kept with a peptide count of 0, which gave them
  fitting weight 0.

- The introductory and Modelling methods vignettes no longer fail when
  `R CMD check --no-build-vignettes` runs their code: the factory figure
  is left out of the extracted R code. The Transforming and calibrating
  LFQ data vignette ends with session information.

- Coefficient tables for LOD-refitted proteins use their borrowed
  covariance and degrees of freedom. Robust and rank-based models expose
  consistent coefficient and p-value columns, restoring their
  coefficient volcano plots. Firth coefficient tables skip failed fits.

- Printing fitted analyses extracts coefficients from only the first few
  subject fits for its preview. Limma summaries correctly count failed
  fits and report singularity as unknown (`NA`) instead of inferring it
  from failed fits.

- ANOVA extractors again accept the supported `LRT`, `Rao` and `Cp`
  tests, with correct p-value column metadata. Direct construction
  validates the same choices as `get_anova_df()`. Analysis, aggregation
  and ANOVA selectors reject multi-value arguments instead of silently
  choosing the first value.

- Condition tests cover all-zero contrasts; covariance-borrowing
  documentation now describes selection of the largest matching donor
  subset, and its unreachable error and rescue-skipping branch have been
  removed.

- The core R6 dependency is now declared explicitly, so subclass-based
  tests pass dependency checks in fresh environments.

- `deqms` / `deqms_voom` (`moderated_p_deqms()`): proteins left out of
  the variance-on-count curve, e.g. with zero residual variance, got the
  prior variance of the first fitted protein instead of the curve’s
  value at their own peptide count, with the warning “‘newdata’ had 1
  row but variables found have N rows”. They now get the curve’s value.
  Proteins without residual degrees of freedom get NA moderated
  statistics without “NaNs produced” warnings; the same holds for the
  unmoderated statistics of `limma`-based methods.

- `ropeca_nested` / `ContrastsROPECA`: the protein p-value counted
  peptides without a p-value (failed or non-estimable peptide fits) in
  the number of peptides, which made those proteins too significant,
  e.g. p = 0.00067 instead of 0.0031 for two tested peptides and one
  untested. `summary_ROPECA_median_p_scaled()` now counts only peptides
  with a p-value in `n_not_na`, as the original ROPECA (PECA) does; `df`
  of `ropeca_nested` changes with it.

## prolfqua 1.9.3

### Behaviour changes

- The Firth backend fits one model per protein: `build_model_logistf()`
  requires aggregated data, one row per protein and sample, and stops on
  peptide-level input. `ModelFirth$models` is the `model_analyse()`
  result (`model_df`, `strategy`) instead of a list of `models1`,
  `models2` and `hkey`, and `ContrastsFirth$get_linfct()` returns that
  one container. `sim_build_models_logistf()` loses its `peptide`
  argument. `firth` results do not change.
- `ContrastsFirth$get_contrasts()` no longer prints the debug messages
  “determine linear functions:” and “get_contrasts -\>
  contrasts_linfct”.

### Removed

- The `firth_nested` method (`ContrastsFirthNestedFacade`,
  `build_model_glm_peptide()`). It fitted one 0/1 row per peptide and
  sample, so its detection p-values became more significant the more
  peptides a protein had: on the IonStar benchmark, the share of
  unchanged human proteins with p \< 0.05 rose from 1.3% (2-3 peptides)
  to 7.7% (more than 20). Use `binomial_firth_nested`, which applies the
  same Firth bias reduction to the detected-peptide counts per protein
  and sample and takes its degrees of freedom from the samples.
  `ContrastsHurdleFacade` accepts `binomial_nested` or
  `binomial_firth_nested` as the detection component.

## prolfqua 1.9.2

### New features

- New `lfqdata_from_wide()`, the inverse of `tidy_to_wide_config()`: one
  or more feature x sample matrices, their row annotation and their
  sample annotation back to an `LFQData`. It replaces the matrix-to-long
  conversions that downstream packages write by hand for AnnData and
  SummarizedExperiment input.
- `LFQDataTransformer$intensity_array()` takes `transformed`;
  `intensity_array(exp, force = TRUE, transformed = FALSE)` marks a
  back-transformation as untransformed, so callers no longer reset
  `is_transformed(FALSE)` afterwards.
- New `LFQData$is_aggregatable()`: whether there is a hierarchy level
  below the modelled one to aggregate from.
- `ContrastsFacadeBase$get_missing()` uses the contrast column named in
  the facade’s `ContrastConfiguration` (`contrast_col`) instead of
  assuming `contrast`, so facades of other packages with their own
  column name (e.g. SAINT’s `Bait`) can inherit it.

### Behaviour changes

- Breaking: a `ContrastsPlotter` histogram spec takes the bin boundaries
  as `breaks`,
  e.g. `list(score = "FDR", breaks = seq(0, 1, by = 0.05))`, passed to
  [`ggplot2::geom_histogram()`](https://ggplot2.tidyverse.org/reference/geom_histogram.html).
  The old `xlim = c(0, 1, 0.05)` was not an axis range but a (from, to,
  by) triple; a spec without numeric `breaks` now stops with
  `prolfqua_error_bad_argument`.
- Requires tidyr \>= 1.3.0: identifier splitting uses
  [`tidyr::separate_wider_delim()`](https://tidyr.tidyverse.org/reference/separate_wider_delim.html)
  instead of the superseded `separate()`. Results are unchanged;
  `separate_hierarchy()`, `get_uniprot_id_from_fasta_header()` and the
  contrast-side parser no longer warn about identifiers with too few or
  too many pieces.
- The model strategies (`strategy_lm()` and the other `Strategy*`
  classes), `Model`, `ModelFirth` and `ContrastsFirth` check their
  arguments when constructed and stop with `prolfqua_error_bad_argument`
  or `prolfqua_error_missing_column`: a strategy needs a formula,
  `Model` a model table with the subject columns and a strategy,
  `ModelFirth` the elements `models1`, `models2` and `hkey`,
  `ContrastsFirth` a `ModelFirth` and named contrasts. Before, a
  malformed argument failed later with an unrelated error.
- `setup_analysis()` reports a missing `isotopeLabel` or `qValue` column
  with a message instead of a warning; both are optional and get the
  defaults `"light"` and `0`. A missing `nr_children` column still
  warns, because the default of 1 changes the fitting weights of
  aggregated data.

### Bug fixes

- `LFQDataToSummarizedExperiment()` stops with an install hint when
  SummarizedExperiment or S4Vectors is missing; before, it returned
  `NULL` silently.
- `Contrasts$get_contrasts()` no longer prints the debug lines
  “determine linear functions:” and “get_contrasts -\>
  contrasts_linfct”.
- `firth` and `firth_nested` work when the protein key is not called
  `protein_Id`: `build_model_logistf()` passed no subject id to
  `ModelFirth`, so the contrasts looked for a `protein_Id` column and
  failed.
- Building a contrast analysis
  ([`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  and the facade classes) stops with `prolfqua_error_bad_argument` when
  a contrast names a group without samples, e.g. `group_A` after all its
  runs were filtered out. The message names the contrast, the empty
  group and the groups with samples; before, the analysis went ahead and
  failed later or returned no estimates for that contrast.
- `LFQDataPlotter$write_pdf()` no longer closes the graphics devices the
  user has open (it called
  [`graphics.off()`](https://rdrr.io/r/grDevices/dev.html) before and
  after writing). `write_pdf()`, `write_boxplots()`,
  `LFQDataAggregator$write_plots()` and `LR_test(path = )` close their
  PDF device when drawing fails, instead of leaving it open so that
  later plots go into it. `write_boxplots()` returns the file path
  invisibly.

## prolfqua 1.9.1

### New features

- `LFQData$remove_contaminants()` returns a copy without contaminant
  proteins, using `config$pattern_contaminants` and the built-in
  prefixes of
  [`is_contaminant()`](https://fgcz.github.io/prolfqua/reference/is_contaminant.md),
  as `remove_decoys()` does for decoys.
- `LFQData$get_Aggregator(method = "limpa")` returns an
  `AggregateLimpa`, which was not reachable through `get_Aggregator()`
  before.
- `tidy_to_wide_config()` takes `row_keys`, the columns that identify a
  row of the wide table; the default is still the hierarchy keys plus
  the isotope label. Keys that do not identify one value per sample are
  an error.
- `ContrastsTable$new()` takes an optional `config`, the
  `ContrastConfiguration` of the stored results.
- `get_contrasts()` takes `all` in every contrast class:
  `ContrastsROPECANestedFacade$get_contrasts(all = TRUE)` appends the
  remaining ROPECA columns to the standard ones; `ContrastsHurdleFacade`
  accepts it and always returns every column.

### Behaviour changes

- Breaking for packages that register their own facades: the `needs`
  value `"same"` is renamed to `"aggregated"`, so
  [`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md)
  reports `"aggregated"` or `"nested"`, and
  [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
  rejects any other value with `prolfqua_error_bad_argument`. Before,
  any string was accepted and every value other than `"nested"` was
  treated as aggregated input.
- `LFQData$filter_proteins_by_peptide_count()` takes optional
  `threshold`, `parent` and `child` arguments; the defaults are
  `config$min_peptides_protein` and the first two hierarchy keys. It now
  counts the second hierarchy level within the first whatever the
  `hierarchy_depth`: peptide-level configurations are filtered (before,
  the call did nothing), and three-level hierarchies modelled at depth 2
  count peptides per protein instead of precursors per peptide. A
  hierarchy with a single level is an error
  (`prolfqua_error_bad_argument`) instead of a warning.
- `nr_features_experiment()` writes its count to `nr_features_exp` by
  default instead of `nr_child_exp`, the column of
  `nr_children_experiment()`, so the two counts can be joined.
- `LFQData$rename_response()` stops with `prolfqua_error_bad_argument`
  when the new name is another existing column; before, it printed a
  message and left the data unchanged. Renaming to the current response
  name does nothing. `rename_response()` and the `is_transformed(value)`
  setter return the `LFQData` invisibly, so they can be chained.

### Documentation

- The functions that count hierarchy entries (`hierarchy_counts()`,
  `summarize_hierarchy()`, `HierarchyCountsSample`, `nr_obs_sample()`,
  `nr_children_experiment()`, `nr_features_experiment()`) link to each
  other as the “hierarchy counting” family, and each states whether it
  counts per sample or per experiment, and observed values only or all
  entries. `nr_obs_sample()` has a title that says what it computes.

## prolfqua 1.9.0

Changes for the Bioconductor review
([BiocContributions](https://github.com/Bioconductor/BiocContributions/issues/171)
[\#171](https://github.com/fgcz/prolfqua/issues/171)).

### New features

- New method `binomial_firth_nested`
  (`ContrastsBinomialFirthNestedFacade`, `strategy_binomial_firth()`):
  the `binomial_nested` detection-count model with Firth’s bias
  reduction in place of the fixed pseudo-count. Like `binomial_nested`,
  it sums peptide detections per protein and sample, so its dispersion
  and degrees of freedom come from the samples; unlike `firth_nested`,
  its p-values therefore do not grow more significant with the number of
  peptides. Log odds ratios stay finite for proteins detected in one
  group only.
- New method `hurdle_nested` (`ContrastsHurdleNestedFacade`): a hurdle
  model from peptide-level input in one call,
  `build_contrast_analysis(method = "hurdle_nested")`. It aggregates to
  protein level with median polish, fits `lm_impute` to the protein
  intensities and `binomial_firth_nested` to the peptide detection, and
  combines them with `ContrastsHurdleFacade`. Being in the registry, it
  is also available to prolfquapp as a model.
- `ContrastsHurdleFacade$new(intensity, detection)` combines a fitted
  intensity facade (`lm`, `lm_impute`, …) with a fitted `firth_nested`,
  `binomial_nested` or `binomial_firth_nested` detection facade, as
  msqrob2’s hurdle model does: `p.value` is Fisher’s combination of the
  two component p-values, and `FDR` its BH adjustment within contrast.
  Proteins only one component estimates keep that component’s p-value;
  fully detected proteins keep their intensity p-value. The component
  p-values, the detection log odds ratio and the combined statistic are
  extra columns. No model is fitted.

### Bug fixes

- `citation("prolfqua")` works again: `inst/CITATION` contained a
  non-ASCII dash that
  [`utils::readCitationFile()`](https://rdrr.io/r/utils/citation.html)
  could not read.

### Documentation

- New introductory vignette
  [`vignette("prolfqua")`](https://fgcz.github.io/prolfqua/articles/prolfqua.md):
  the prolfqua hex logo, links to all tutorials on the package website,
  an introduction centred on
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  with a figure of it as a factory rolling out all modelling methods,
  installation with BiocManager, and a quick start using `lm_impute`.
- The README and the vignette `ModellingMethods` show the factory figure
  too; the README links the eight vignettes in reading order, starting
  with the introduction.
- [`?build_contrast_analysis`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  describes the function as the factory of the modelling methods and
  lists all 20 built-in methods by family, including
  `binomial_firth_nested` and `hurdle_nested`, which were missing.
- The package description names
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  and the modelling methods it offers.
- New vignette
  [`vignette("ModellingMethods")`](https://fgcz.github.io/prolfqua/articles/ModellingMethods.md):
  runs every
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  method on one small simulated dataset, with one summary line per
  method; it renders in a few seconds.
- The package ships eight vignettes, numbered in reading order:
  `prolfqua`, `CreatingConfigurations`, `Comparing2Groups`,
  `ModellingMethods`, `TwoFactorDesigns`, `ContrastsFromFactors`,
  `ModelBasedImputation` and `QualityControlAndSampleSizeEstimation`;
  together they build in about 25 seconds. Three more articles
  (`ComparingMethods`, `SimulateData`, `LowLevelAPI`) are on the website
  only, <https://fgcz.github.io/prolfqua/articles/>; all keep their
  URLs.
- The vignettes and articles use
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  throughout. `Comparing2Groups` and “Simulate Peptide level Data” fit
  their contrasts with `lm_impute` (proteins) and `lm` (peptides) in one
  call instead of building models and contrasts by hand.
- The articles “Limma Backend”, “DEqMS-style Count-Dependent Variance
  Moderation”, “Modelling dataset with two Factors” and “Using limpa
  Directly” are removed: `ModellingMethods` and the articles “Comparing
  modelling methods on one dataset” and “Two-factor designs” cover their
  methods through
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md).
- The imputation article is rewritten and renamed “Filling the gaps:
  model-based imputation for heatmaps and PCA”: why heatmaps and PCA
  need a complete matrix, why proteins missing in a whole group matter
  (below the LOD or switched off), how
  [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  fills the matrix from the `lm_impute` models and the LOD, heatmaps and
  PCA before and after imputation, and the caveats. It moved to
  `articles/ModelBasedImputation.html`; the old
  `TestingMissingInference.html` link redirects there.
- Articles renamed so that file names say what they cover:
  `ContrastFacades` is now `ComparingMethods` (“Comparing modelling
  methods on one dataset”), `ContrastFacade2Factor` is
  `TwoFactorDesigns` (“Two-factor designs”), `Contrasts_from_factors` is
  `ContrastsFromFactors`. `CreatingConfigurations` is titled “Importing
  your data: AnalysisConfiguration”. The old URLs redirect to the new
  ones.
- New article “Under the hood: strategy, model and contrasts”: the `lm`
  method built step by step (`strategy_lm()`,
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md),
  `Contrasts`, `ContrastsModerated`), giving the same result as
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  with model inspection, unmoderated contrasts and
  [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md).
- `Comparing2Groups` describes the simulated data it actually uses (the
  text still referred to MaxQuant Ionstar data) and no longer looks up
  protein IDs that do not exist in it. Both vignettes use BiocStyle.
- The vignettes cite the published article (Wolski et al., J. Proteome
  Res. 2023, 22(4), 1092-1104, <doi:10.1021/acs.jproteome.2c00441>)
  instead of the 2022 bioRxiv preprint. `citation("prolfqua")` lists the
  journal, volume, issue and pages in their own fields, and the README
  BibTeX no longer swaps volume and issue.
- [`?prolfqua`](https://fgcz.github.io/prolfqua/reference/prolfqua-package.md)
  opens a package overview page.
- Typos fixed across the help pages, vignettes and README.

### Behaviour changes

- prolfqua requires R 4.6 or later (was R 4.5.0), matching the
  Bioconductor release it targets.
- `script_copy_helper_vec()` gains an `overwrite` argument (default
  `TRUE`, as before).
- `summary_ROPECA_median_p.scaled()` is renamed to
  `summary_ROPECA_median_p_scaled()` (Bioconductor function names must
  not contain `.`). There is no alias.

### Removed

- Datasets `data_spectronautDIA250_A`, `data_skylinePRMSample_A` and
  `data_skylineSRM_HL_A`; their examples use simulated data now.
  `data_IonstarProtein_subsetNorm` and `data_SAINTe_output` move to
  prolfquasaint, `data_benchmarkExample` and
  `data_test_confusion_matrix_scores` to prolfquabenchmark
  (`prolfqua_data(<name>, package = <package>)`). The unused
  ExperimentHub manifest `inst/extdata/metadata.csv` is gone.
  `inst/script/README.md` documents the four datasets that remain.
- The `lm_missing` method (`ContrastsLMMissingFacade`) and
  `ContrastsMissing` (group-mean substitution with a pooled-variance
  t-test). `MissingHelpers` keeps `get_stats()` and `get_lod()`; its
  imputation and contrast methods and the `weighted` argument are gone.
  All of it lives on in the new package
  [prolfquatakeoutmissing](https://github.com/prolfqua/prolfquatakeoutmissing):
  loading it registers `method = "lm_missing"` again. In prolfqua, use
  `lm_impute`, which refits the proteins plain `lm` cannot estimate with
  LOD-imputed values.

## prolfqua 1.8.0

This release removes about 3,600 lines (20%) of dead or duplicated code
from `R/`. Everything removed had no callers in prolfqua or in the
downstream packages (prolfquapp, prophosqua, prolfquappPTMreaders,
prolfquasaint, prolfquabenchmark, ptm-pipeline).

### Bug fixes

- `filter_proteins_by_peptide_count()` and `nr_B_in_A()` are back,
  internal: the `filtered()` method of the saved `data_ionstar` dataset
  calls the filter, so its removal broke every caller of that dataset,
  prolfquapp’s QC vignette among them.
  `nr_B_in_A(pdata, level_a, level_b)` only counts the children of each
  parent; the filter, `LFQData$filter_proteins_by_peptide_count()` and
  `nr_features_experiment()` count through it instead of each repeating
  the count.
- [`sigma()`](https://rdrr.io/r/stats/sigma.html) for
  [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html) fits took the
  square root twice. The `rlm` method’s contrast `sigma` and all
  moderated statistics derived from it (`std.error`, `statistic`, `df`,
  `p.value`, `FDR`, confidence intervals) change; fold changes do not.
  On simulated data the moderated df drops from about 8,000 to about 25.
- `moderated_p_limma(variance_floor = )` with `robust = FALSE` returned
  NA moderated p-values for rows above the floor, because the scalar
  prior df was padded with NA when the floored rows were set to `Inf`.
  This is the default path of the `binomial_nested` facade
  (`binomial_bound = TRUE`). Rows above the floor now keep the estimated
  prior df.
- [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md):
  when both inputs share a model name, `modelName` is now
  `<name>_prefer` / `<name>_add` instead of NA for every row.
- `setup_analysis()` no longer fails when `sample_name` and `file_name`
  are the same column.

### Behaviour changes

- `options(prolfqua.vectorize)` is removed; contrasts always use the
  per-row path, which was already the default. Setting the option has no
  effect.
- `ContrastsFirth`: proteins whose contrast fails are reported with the
  `contrasts_linfct()` warning listing the dropped protein IDs, instead
  of a message.
- `ContrastsInterface` provides default `get_Plotter()` and `to_wide()`
  methods, so subclasses no longer need to implement them.
- `estimate_intensity()` takes `method = "medpolish"` or `"rlm"` instead
  of a function in `.func`.
- A facade’s `config` field is filled on the first `get_config()` call;
  use `get_config()` rather than reading `$config`.
- `center_to_reference_cfg()` always returns a median-centred copy
  (`summary` and `copy` removed). `scale_with_subset()` gains `colname`
  and loses the unused `get_scales`.
- `plot_stat_violin_median()` checks `stat` with
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html), so the default
  `stat` now works (it used “CV” only when given explicitly).
- `get_p_values_pbeta()` returns NA for an NA `n.obs` instead of
  stopping.
- `script_copy_helper_vec()` reports the source path it actually copies
  from and warns once for a missing file;
  [`find_package_file()`](https://fgcz.github.io/prolfqua/reference/find_package_file.md)
  returns `NULL` invisibly when the file is not found.
- Class vectors of strategies and aggregators include `StrategyBase` and
  `AggregatorBase`.

### Removed

- Exported functions: `contrasts_fisher_exact()`,
  `contrasts_linfct_firth()`, `effective_contaminant_pattern()`,
  `effective_decoy_pattern()`, `filter_difference()`,
  `hierarchy_counts_sample()`, `is_singular_lm()`,
  `lfq_power_t_test_quantiles()`, `linfct_all_possible_contrasts()`,
  `linfct_factors_contrasts()`, `medpolish_estimate()`,
  `medpolish_estimate_df()`, `medpolish_estimate_dfconfig()`,
  `moderated_p_limma_long()`, `names_to_matrix()`, `nr_B_in_A()`,
  `plot_hierarchies_add_quantline()`, `plot_hierarchies_line_df()`,
  `plot_lmer_peptide_predictions()`, `remove_na_rows()`,
  `rlm_estimate()`, `rlm_estimate_dfconfig()`, `scatter_plotly()`,
  `summarize_stats_all()`, `tidy_to_wide()`, and the function forms of
  `filter_proteins_by_peptide_count()` and `remove_small_intensities()`
  (the `LFQData` methods of the same names are unchanged).
  `unregister_facade()` is no longer exported.
- Replacements where one exists: sample sizes via
  `LFQDataStats$power_t_test_quantiles()` or
  `lfq_power_t_test_quantiles_V2()`;
  `summarize_stats(x, factor_key = NULL)` for `summarize_stats_all(x)`;
  the Summariser method `$hierarchy_counts_sample()`.
- Datasets `data_checksummarizerobust` and `data_correlatedPeptideList`.
- R6 methods: `LFQData$filter_difference()`, `$omit_na()`,
  `$contaminant_proportion()`; `LFQDataPlotter$write()`,
  `$write_pltly()`; `Model$write_anova_figures()`,
  `$write_coef_figures()` and the same on `ModelFirth`;
  `ContrastsPlotter$score_plotly()`, `$histogram_estimate()` (use
  `$histogram_diff()`); `AnalysisConfiguration$id_required()`.
- Unused fields and arguments:
  - strategies: `report_columns` (argument and field of all
    `strategy_*()` and `Strategy*` classes), `is_mixed`,
    `$model_fun(get_formula = )` (use `$formula`),
    `strategy_logistf(test = )`
  - models and contrasts: `ModelLimma$design`, `$formula` and the
    matching `$new()` arguments; `Model$anova_df`,
    `ModelFirth$anova_df`; `AnovaExtractor$col_fdr`;
    `Contrasts$protein_annot`; `ContrastsMissing$global`, `$present`,
    `$minsd`
  - plotting: `ContrastsPlotter` `prefix` and `protein_annot` fields and
    `$new(protein_annot = )`; `LFQDataPlotter` `file_paths_pdf`,
    `file_paths_html`
  - other: `AnalysisConfiguration$hierarchy_keys(rev = )`;
    `setup_analysis(cc = , from_factors = )`;
    `plot_hierarchies_line(separate = )`;
    `transform_work_intensity(intensity_new_name = )`;
    `compute_pooled(method = )` and `poolvar(method = )` with the “V2”
    pooled variance; `sim_make_model_lmer(singular = )`; internal facade
    fields `ContrastsLMMissingFacade$missing_contrast`, `$merged`,
    `ContrastsLimpaNestedFacade$.lfqdata_nested`
- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  no longer honours an undocumented `builder` field on facade registry
  entries.

## prolfqua 1.7.1

- `MissingHelpers$get_lod()` no longer returns NA for data without
  groups seen once. It falls back to the partly observed groups with the
  fewest observations, and to the lowest group mean when every group is
  complete or empty. `build_model_impute()` therefore refits a protein
  missing a whole group in nearly complete data, where the NA LOD made
  the refit fail silently and left the protein unfitted.

- New
  [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  fills the missing response cells of an `LFQData` with predictions from
  its per-protein `lm` models (from
  [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  or `build_model_impute()`), leaving observed values unchanged, and
  reports per protein how many cells were observed and imputed and by
  which route (`complete`, `fitted`, `lod_refit` or `none`). Additive
  designs such as `~ group_ + pair` are supported; a model that is not
  lm-based is an error.

## prolfqua 1.7.0

- A mixed-model analysis (`lmer_nested`) no longer aborts partway
  through when a single protein has no estimable contrast. Such a
  protein is now dropped with a warning naming it, like a rank-deficient
  one, instead of failing the whole run with `subscript out of bounds`
  from
  [`lmerTest::contest()`](https://rdrr.io/pkg/lmerTest/man/contest.html).

- A `ContrastConfiguration` built with `pvalue_col = NA_character_` now
  stores `""` instead. HDF5 has no character NA, so a configuration
  serialized into an AnnData artifact came back with `pvalue_col` set to
  the literal string `"NA"` and `has_pvalue()` reported a p-value column
  that no backend had produced. Backends without a p-value, such as
  SAINTexpress, are now read back correctly.

- The peptide count in simulated data is now called `nrPeptides`,
  matching the name every reader in the ecosystem produces. It was the
  only place the column was called `nr_peptides`, which meant code
  written against simulated data did not work on real data – and vice
  versa – and downstream packages carried aliases between the two
  spellings. The `nr_peptides` *option* (minimum peptides per protein)
  is unchanged; only the data column is renamed.

- New `list_to_ContrastConfiguration()` rebuilds a
  `ContrastConfiguration` from the plain list produced by
  `R6_extract_values()`, so a serialized column-role mapping (e.g. from
  `SummarizedExperiment` metadata or an AnnData `uns` entry) can be
  restored with its methods, such as `has_pvalue()`, intact.

- Moderated t/Wald contrast tables now report the posterior contrast
  standard error in `std.error`, while `std.error.unmoderated` and
  `df.unmoderated` preserve the pre-moderation test inputs for
  downstream comparisons. Moderated confidence intervals now use the
  contrast scale rather than the residual-variance scale; this corrects
  intervals that were too wide when the raw contrast scale factor was
  below one and too narrow when it was above one. The separate
  infinite-prior-df fallback is unchanged and remains a distinct
  follow-up decision.

- `main_effect_contrasts()` now emits averaging contrasts with a
  top-level `LHS - RHS`, making its output directly valid for the
  stricter contrast parser.

- Added the `binomial_nested` facade for nested LFQ data. It reuses the
  Firth backend’s completed peptide-detection representation, fits
  protein-by-sample detected/undetected peptide counts with a
  quasibinomial GLM, and reports moderated protein-level log odds-ratio
  contrasts. A symmetric pseudo-count stabilizes separated fits, and
  posterior dispersion is bounded below by one by default
  (`binomial_bound = FALSE` disables the bound).

- **Variance moderation now uses
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html)
  directly.** `moderated_p_limma()` — and therefore every moderated
  Wald-test facade (`lm`, `rlm`, `rfit`, `lm_impute`, `lm_missing`,
  `rfit_impute`, `lmer_nested`) and the DEqMS small-group fallback — now
  calls
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html)
  instead of the vendored `squeezeVarRob()` fork (limma is already a
  dependency). Modern limma estimates the empirical-Bayes prior robustly
  on the fractional / low residual degrees of freedom these estimators
  produce, without the `min_df` workaround prolfqua inherited from
  MSqRob. This slightly changes moderated p-values, FDR and confidence
  bounds; on the IonStar spike-in benchmark AUC is unchanged, FDR
  calibration is maintained, and ≥99.7% of significance calls are
  identical. See the `SqueezeVar_comparison` vignette in
  `prolfquabenchmark`. (`ropeca_nested` is unaffected — it aggregates
  raw peptide-level p-values and never used variance moderation. A
  contrast with fewer than three features now returns unmoderated
  results, matching limma, where the empirical-Bayes prior is
  undefined.)

- **Fixed the scale used to moderate `rlm` contrasts.**
  `StrategyRLM$sigma()` now returns the robust scale
  [`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html) builds its
  standard errors from (`fit$s`) instead of
  [`stats::sigma()`](https://rdrr.io/r/stats/sigma.html) (the
  ordinary-residual scale). Because the two differ,
  `ContrastsModerated`’s `sigma / sqrt(var.post)` rescaling was leaving
  a spurious per-protein factor in moderated `rlm` statistics, p-values,
  FDR and confidence bounds. Only the `rlm` facade’s moderated output is
  affected — `lm` and `rfit` were already coherent, and `rlm`’s
  unmoderated statistics (`diff`, `std.error`) were always correct.

- **Removed the exported `squeezeVarRob()`** and its internal helpers
  (`fitFDist_LG`, `fitFDistRobustly_LG`); the whole vendored
  `squeezeVarRob.R` file is gone. Use
  [`limma::squeezeVar()`](https://rdrr.io/pkg/limma/man/squeezeVar.html)
  instead. DEqMS moderation now calls
  [`limma::trigammaInverse()`](https://rdrr.io/pkg/limma/man/trigammainverse.html)
  (identical to the copy that was removed). This is a breaking change
  only for code that called `prolfqua::squeezeVarRob()` directly — the
  ecosystem does not. Also dropped the now-unused `statmod` from
  `Imports`.

- User-facing errors at prolfqua’s public entry points now carry typed
  condition classes (all inheriting from `prolfqua_error`), so callers
  and tests can catch failures by class instead of matching message
  text. Covered: `setup_analysis()`,
  [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md),
  the `LFQData$set_data()` / `set_config_value()` mutators,
  `LFQData$get_Aggregator()`, the aggregators’ “must aggregate a
  multi-level hierarchy” / “aggregate first” checks,
  `LFQDataTransformer$center_to_reference()`, and
  `ContrastsSimpleImpute$get_contrasts()`. `LFQData$set_data()` and
  `set_config_value()` additionally now reject data that no longer
  contains the columns required by the current configuration, instead of
  accepting invalid state silently.

- Abundance-density plots now carry per-sample Plotly highlight keys,
  allowing interactive reports to fade non-hovered sample curves while
  preserving the existing ggplot output.

- **Breaking — contrast schema.** The `modelName` column of
  `get_contrasts()` output is now the selected facade key (`lm`, `rlm`,
  `rfit`, `lm_impute`, `lm_missing`, `limma`, `limma_impute`,
  `limma_voom`, `limma_voom_impute`, `limpa`, `deqms`, `deqms_voom`,
  `firth`, `lmer_nested`, `ropeca_nested`, `firth_nested`,
  `limpa_nested`) instead of the testing-schema label
  (`WaldTest_moderated`, `*_DEqMS`, `*_imputed`, …). Rescue/imputation
  state moved to a new `estimate_type` column with values `observed`,
  `lod_imputed`, or `missing_fallback`. The redundant `facade` column
  was removed (its role is now played by `modelName`). The
  moderated-Wald-test wording belongs in methods text, not per-row
  labels. Downstream code that filtered on
  `modelName == "WaldTest_moderated"` (or the `_imputed`/`_DEqMS`
  variants) or read the `facade` column must migrate to the facade key
  and `estimate_type`.

- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  and the exported `FACADE_REGISTRY` now derive method dispatch and the
  available-method list from a single seeded registry
  ([`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)),
  removing three hand-maintained copies that could drift. New exported
  base class `ContrastsFacadeBase` holds the shared facade plumbing; the
  19 built-in facades are now thin subclasses.

- `ContrastsPlotter` colours volcano/MA/score plots by `estimate_type`
  when present (and the colour column was left at its default), using
  black for observed estimates, green for LOD-imputed estimates, and
  blue for group-mean fallback estimates.

- Correctness fixes: `AggregateTopN` now validates `func` via
  `match.arg` (an invalid value errors instead of silently meaning
  `mean`); `Model$get_anova()` drops degenerate rows by `is.na(factor)`
  rather than a never-matching `"NULL"` string;
  [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md)
  now honours its `mean_prot` argument;
  `LFQDataTransformer`/`LFQDataSummariser` deep-clone their input like
  the other decorators (no more mutating the caller’s object);
  `ContrastsFirth$get_linfct()` returns the linfct-annotated model
  copies instead of mutating the shared model;
  `contrasts_fisher_exact()` pre-allocates `nrow(x)` results;
  `ContrastsMissing` now actually validates its output schema.

- Fixed the vectorized contrast path
  (`options(prolfqua.vectorize = TRUE)`) to match the default loop path
  on rank-deficient (aliased) model fits: a contrast whose weights fall
  on non-estimable coefficients now returns `NA` instead of a spurious
  fold-change of 0 with a `NaN` p-value. The invalid-row guard now
  counts nonzero weights rather than summing signed weights, so
  contrasts with canceling `+1`/`-1` weights on missing coefficients are
  correctly flagged. The default (non-vectorized) path was never
  affected.

- The vectorized contrast path now assigns stable `contrast_1`,
  `contrast_2`, … labels to unnamed contrasts, matching the documented
  naming behavior instead of leaking an expression into the result row
  names.

- `get_contrast()` now derives `group_1`/`group_2` from the contrast’s
  left/right side expressions, fixing mislabeled per-group columns for
  averaging contrasts such as `(group_A + group_B)/2 - group_Ctrl`
  (previously it used the first two group tokens). Simple `A - B`
  contrasts are unaffected. A contrast that is not a difference
  `LHS - RHS` now errors with a clear message instead of silently
  extracting the first two group tokens. Nested contrasts that reference
  an earlier contrast by name
  (e.g. `Interaction = "AvsB_gv_X - AvsB_gv_Z"`) remain supported in the
  `ContrastsMissing` / `lm_missing` path.

- `setup_analysis()` now stops with an informative error (listing the
  offending keys) when a hierarchy-key/sample combination has more than
  one observation, instead of silently returning a different-schema
  count table that crashed downstream. Pass `debug = TRUE` to recover
  the old behaviour and return the count table for inspection.

- Removed the unused `impute_with_zcomp()`, `estimate_lod_global()`, and
  `function_lod_quantile()` exports (and the `zCompositions`
  dependency). For missing-value imputation use
  `AggregateLimpa$new(lfqdata, impute_only = TRUE)$aggregate()`.

- Hardened `plot_pca()`: errors early on duplicated sample names, an
  all-missing matrix, or too few samples instead of returning `NULL`
  (which broke `pca_plotly()`); joins scores to annotation with an
  explicit `by`; makes `prcomp(center = TRUE, scale. = FALSE)` explicit.

- Hardened abundance heatmaps for sparse significant-feature subsets:
  when row or column distances are non-finite because of missing values,
  `plot_heatmap()` now falls back to the input order instead of
  returning a `ComplexHeatmap` object that fails during drawing.

- Abundance heatmaps now retain every partially observed feature that
  can be meaningfully row z-scored by default, while automatically
  removing constant, single-observation, and all-missing rows.
  Significant-feature reports no longer hide bait-only results or
  require a dataset-specific missing-value threshold, and sparse
  matrices render safely even when clustering distances are unavailable.

- `LFQDataPlotter$heatmap()` now shows only the `top_n` most variable
  features (default 1000), ranked by the prolfqua per-feature statistic
  (CV for untransformed data, sd for transformed, via `LFQDataStats`).
  Row clustering uses
  [`stats::hclust`](https://rdrr.io/r/stats/hclust.html), which errors
  above 65536 features, so peptide-list / entrapment searches with tens
  of thousands of degenerate protein groups no longer crash the QC
  heatmap. Pass `top_n = NULL` (or `Inf`) to keep every feature.

- `StrategyLogistf` now uses Wald confidence intervals instead of
  profiling every coefficient, preventing `firth_nested` analyses from
  stalling for days on proteins with hundreds or thousands of peptides.

## prolfqua 1.6.1

- Added a `check-bioc` Makefile target and a Bioconductor Docker check
  image.
- Updated BiocCheck-related documentation and vignette metadata.
- `ContrastsPlotter$volcano()` and
  [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md)
  no longer cap positive FDR/p-value scores at `1e-4` by default.
- Renamed `LFQData$to_wide()` to `data_wide()` and removed deprecated
  compatibility wrappers.
- Split `nr_obs_experiment()` into `nr_children_experiment()` and
  `nr_features_experiment()`.
- Made `LFQData` data/config internals private and moved callers to
  accessor methods.
- Refactored transformer and aggregation helpers around current
  `LFQData` APIs.
