# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Changelog

Record every change to this package’s code or user-visible behaviour in
`NEWS.md` at the repository root. Add a bullet under the heading for the
current `DESCRIPTION` version, creating a new version heading when a
change opens one. Log the user-visible effect, not the implementation
detail, and match the existing format. Do not log changes that only
touch agent-instruction or repository meta files (`AGENTS.md`,
`CLAUDE.md`, and similar) unless explicitly asked. `make new-version`
bumps the version, commits, and tags but does not write `NEWS.md`, so
add the entry as part of the change itself.

## Model changes: formulas in the vignette

A change that can move a result of the prolfquabenchmark methods
(estimates, standard errors, degrees of freedom, p-values, the LOD and
imputed values) gets a subsection in “Changes by version” of
`vignettes/LMImputeModels.Rmd`, in the same commit: version, the methods
it touches, the formulas before and after, and the anchor
`{#change-x-y-z}`. prolfquabenchmark’s `Score_history` links to it from
its row in `inst/extdata/prolfqua_changes.tsv`.

## API changes: cut clean, no deprecation

prolfqua has no external users; its only callers are the ecosystem
packages. Rename or remove exported functions, arguments and R6 methods
directly: no [`.Deprecated()`](https://rdrr.io/r/base/Deprecated.html) /
`lifecycle` warnings, no aliases, no transition releases. Update the
ecosystem callers (prolfquapp, prolfquappPTMreaders, prophosqua,
prolfquabenchmark, prolfquasaint, prolfquatakeoutmissing) in the same
piece of work, and list the break in `NEWS.md`.

## What is prolfqua

An R package for mass spectrometry-based label-free quantification (LFQ)
proteomics analysis. It provides a complete workflow: QC, normalization,
protein aggregation, statistical modelling, hypothesis testing, and
sample size estimation. Data is always in long (tidy) format. Branch
`main` is the active development branch.

## Build & Test Commands

``` bash
make test            # Run testthat suite (runs document first)
make check-fast      # R CMD check without vignettes (quick validation)
make check           # Full R CMD check (document → build → check)
make document        # Generate roxygen2 docs (NAMESPACE + man/)
make install         # Install package locally
make lint            # Run lintr static analysis
make format          # Format with air
make build-vignettes # Build vignettes into inst/doc
make site            # Build pkgdown site locally
```

Single test file:

``` bash
Rscript -e "testthat::test_file('tests/testthat/test-LFQData.R')"
```

Library setup:

``` bash
Rscript -e ".libPaths()"
```

Use the normal user / system R libraries for this workspace; `renv`
autoload is disabled.

## Code Style

- **Line length:** 120 chars, **indentation:** 2 spaces (`.lintr`)
- `object_name_linter` is disabled — the codebase uses camelCase for R6
  classes and snake_case/mixed for functions
- NAMESPACE is **auto-generated** by roxygen2 — never edit directly; run
  `make document`
- Roxygen is configured with `r6 = TRUE` for R6 class documentation
- **Never use `\dontrun{}` or `\donttest{}` in `@examples`** — all
  examples must run during R CMD check. If an example is too slow,
  optimize it instead of skipping it.

## Architecture

### Core Data Flow

    Long data + AnalysisConfiguration → build_lfqdata(data, config) → LFQData
        ├── transform_lfqdata() → LFQData          (log2, robscale, vsn, normalize)
        ├── get_aggregator()  → LFQDataAggregator   (peptide → protein rollup)
        ├── get_stats()       → LFQDataStats         (CV, variance per group)
        ├── get_plotter()     → LFQDataPlotter       (heatmaps, PCA, boxplots)
        └── get_summariser()  → LFQDataSummariser    (missingness, hierarchy counts)

    LFQData → build_contrast_analysis(lfqdata, modelstr, contrasts, method)
        └── Returns a Facade with uniform API:
            $get_contrasts(), $get_missing(), $get_plotter(), $to_wide()

### Facade Pattern (`ContrastsFacades.R`, `ContrastsChildToParentFacades.R`, `build_contrast_analysis.R`)

[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
is the recommended entry point. Each method dispatches to a Facade class
that wires strategy → model → contrasts → moderation internally.

The authoritative facade list is the `.seed_facade_registry()` table in
`R/ContrastsFacades.R`; query it at runtime with `lookup_facade(name)`.
Facades split by input/output hierarchy shape —
`lookup_facade(name)$needs` returns one of two values:

**`needs = "aggregated"`** — facade emits contrasts at the same
hierarchy level as its input (protein → protein FC, or peptide/precursor
→ peptide/precursor FC; `feature_id == hierarchy_keys`). Lives in
`R/ContrastsFacades.R`: `lm`, `rlm`, `rfit`, `lm_impute`, `rfit_impute`,
`limma`, `limma_impute`, `limma_voom`, `limma_voom_impute`, `deqms`,
`deqms_voom`, `firth`, `limpa`

**`needs = "nested"`** — facade takes child-level input
(peptide/precursor) and emits parent-level (protein) contrasts;
`feature_id` is a strict subset of `hierarchy_keys`. Lives in
`R/ContrastsChildToParentFacades.R`: `lmer_nested`, `ropeca_nested`,
`ropecaV2_nested`, `binomial_nested`, `binomial_firth_nested`,
`hurdle_nested`, `limpa_nested`

There are no same-level `lmer`/`ropeca` facades — mixed-model and ROPECA
analyses are nested-only.

### Weights & `nr_children`

`config$nr_children` names the column tracking child-feature counts
(e.g. peptides per protein). After `get_aggregator()` rollup, each
protein×sample row gets its own count — **`nr_children` is
sample-wise**. For peptide/precursor-level data it is typically 1.

**Two distinct uses:**

1.  **Fitting weights** (sample-wise): Aggregated facades (`lm`,
    `limma`, `lm_impute`, `deqms`) pass `nr_children` as `weights` by
    default to [`lm()`](https://rdrr.io/r/stats/lm.html) or
    [`limma::lmFit()`](https://rdrr.io/pkg/limma/man/lmFit.html). This
    down-weights protein intensities derived from fewer peptides in a
    given sample. Disable with `weights = NULL`.

2.  **DEqMS variance moderation** (experiment-wide):
    `ContrastsDEqMSFacade` additionally aggregates `nr_children` via
    [`max()`](https://rdrr.io/r/base/Extremes.html) per protein across
    all samples for count-dependent variance shrinkage. This is separate
    from the fitting weights.

**Protein-level input must carry `nr_children`.** If the column is
missing,
[`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
adds it set to 1 with a warning — but this defeats the purpose for
aggregated data where the actual peptide count matters.

### Key Design Patterns

**Decorator/Composition**: LFQData factory methods (`get_plotter()`,
`get_summariser()`, etc.) return decorator objects that wrap the
LFQData. Decorators hold a reference in their `lfq` field.

**Naming**: functions, methods, arguments and result columns are
snake_case (broom names such as `estimate`, `std.error`, `p.value`,
`term`; `FDR` kept); only R6 class names are UpperCamelCase. The entity
column is `feature_id`. `modelstr` is always the right-hand side
(`"~ group_"`).

**Strategy pattern for models**: **Strategy R6 classes for models**:
`StrategyLM`, `StrategyRLM`, `StrategyLmer`, `StrategyLogistf` — each
with `model_fun`, `isSingular`, `contrast_fun`, `df_residual`, `sigma`
methods. Wrapper functions `strategy_lm()`, `strategy_rlm()`,
`strategy_lmer()`, `strategy_logistf()` create instances.
`strategy_limma()` returns a plain list (formula, trend, robust,
weights) consumed by `build_model_limma()`.

**Functional LFQData**: data-changing methods
(`remove_small_intensities()`, `filter_proteins_by_peptide_count()`,
`complete_cases()`, `rename_response()`, `with_data()`, `with_config()`)
return a new `LFQData` and leave the original unchanged; there are no
setters. `get_config()` returns a copy, and AnalysisConfiguration is
deep-cloned into every new LFQData.

**Analysis record** (`R/Record.R`, `R/record_accessors.R`): every result
carries an internal `Record`, with one step per call (call, arguments,
parent steps, package versions) and events from the fixed vocabulary
`.RECORD_EVENTS`. A new object continues its input’s record; results
with several inputs merge them. Users read it with `settings(x)` and
`provenance(x)` and write it with `write_record(x, path)` (schema in
`inst/schema/analysis_record.schema.json`). A new result type gets a
`.record_of()` method; tibble results get a `prolfqua_result` subclass
through `.as_prolfqua_result()`.

### R6 Classes (62 R6 generators across R/; the main ones)

| Category | Classes | Files |
|----|----|----|
| Core data | `LFQData`, `AnalysisConfiguration` | LFQData.R, AnalysisConfiguration.R |
| Decorators | `LFQDataTransformer`, `LFQDataAggregator`, `LFQDataStats`, `LFQDataPlotter`, `LFQDataSummariser`, `LFQDataImp` | LFQData\*.R |
| Model interfaces | `ModelInterface`, `Model`, `ModelFirth`, `ModelLimma` | Model\*.R, ContrastsLimma.R |
| Contrast interfaces | `ContrastsInterface`, `Contrasts`, `ContrastsModerated`, `ContrastsLimma`, `ContrastsROPECA`, `ContrastsFirth`, `ContrastsTable` | Contrasts\*.R, ContrastFirth.R |
| Visualization | `ContrastsPlotter` | ContrastsPlotter.R |
| Utilities | `MissingHelpers` | tidyMS_missingness_imputation.R |

### AnalysisConfiguration

Flat R6 class that maps column roles in the data: - **hierarchy**:
ordered measurement levels (protein_Id → peptide_Id → precursor_Id →
fragment_Id). `hierarchy_depth` controls which level is modelled. -
**factors**: explanatory variables (group, treatment). `factor_depth`
controls interaction depth. - **work_intensity**: response column. Uses
a stack (`set_response()` / `pop_response()` / `get_response()`) for
working with multiple intensity columns. - **file_name**: sample
identifier column.

Concrete config factories (e.g. `create_config_Skyline()`,
`create_config_Spectronaut_Peptide()`) were in
`tidyMS_R6_ConcreteConfigurations.R` (now removed —
`create_config_MQ_peptide()` was dead code). Remaining factories are in
downstream packages.

### Key Functions (not in classes)

- `build_contrast_analysis(lfqdata, modelstr, contrasts, method)` — main
  entry point, returns a Facade (in build_contrast_analysis.R)
- `setup_analysis(data, config)` — prepare data for analysis (in
  tidyMS_data_setup.R)
- `build_model(lfqdata, modelstr, method)` — fit per-protein models (in
  tidyMS_build_model.R)
- `build_model_impute(lfqdata, strategy)` — fit with LOD imputation +
  borrowed covariance for missing groups (in tidyMS_build_model.R)
- `build_model_limma(lfqdata, strategy)` — fit limma matrix model (in
  ContrastsLimma.R)
- `StrategyLM`, `StrategyRLM`, `StrategyLmer` R6 classes +
  `strategy_lm/rlm/lmer()` wrappers (tidyMS_R6_Modelling.R);
  `StrategyLogistf` + `strategy_logistf()` (logistf.R)
- `strategy_limma()` — limma matrix model strategy (in ContrastsLimma.R)
- `sim_lfq_data_peptide_config()` — simulate test data (in
  simulate_LFQ_data.R)

### File Naming Convention

- `R/LFQData*.R` — Core data container and its decorator classes
- `R/Model*.R`, `R/Contrasts*.R` — Modelling and hypothesis testing
- `R/AnalysisConfiguration.R` — Configuration (column role mapping +
  serialization)
- `R/tidyMS_data_setup.R` — `setup_analysis`, `complete_cases`,
  `sample_subset`
- `R/tidyMS_summarize_hierarchy.R` — `table_factors`,
  `hierarchy_counts`, etc.
- `R/tidyMS_R6_Modelling.R` — Strategy R6 classes (`StrategyLM`,
  `StrategyRLM`, `StrategyLmer`)
- `R/tidyMS_build_model.R` — `build_model`, `model_analyse`, imputation
  internals
- `R/tidyMS_contrasts.R` — `linfct_*` family, `compute_contrast`,
  `contrasts_linfct`, `pivot_model_contrasts_to_wide`
- `R/tidyMS_moderation.R` — `moderated_p_limma`, `adjust_p_values`,
  ROPECA
- `R/tidyMS_*.R` — Other utility functions (plotting, stats,
  aggregation, missingness)
- `R/utilities.R` — Shared helpers (`make_interaction_column`,
  `.error_handler`)

## Testing

- **When fixing a bug, first add a test that reproduces it**, then fix.
  This ensures regressions are caught.

60 test files in `tests/testthat/`; the main ones: - `test-LFQData.R` —
Core data container and decorators - `test-Model.R` — Model fitting and
coefficient extraction - `test-Contrasts.R` — Contrast computation (Wald
test path) - `test-ContrastsFacades.R` — All facade classes and
[`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md) -
`test-ContrastsLimma.R` — Limma backend (ModelLimma, ContrastsLimma,
merge, 2-factor) - `test-ContrastsModeratedDEqMS.R` — DEqMS moderation
and facade - `test-ContrastsPlotter.R` — Contrast visualization -
`test-ImputeModel.R` — LOD imputation with borrowed covariance -
`test-tidyMS_plotting.R` — Low-level plots -
`test-tidyconfig_functions.R` — Configuration and utilities -
`test-tidyMS_contrasts.R` — `linfct_matrix_contrasts` and
`contrasts_linfct` edge cases

## Cross-Package Context

prolfqua is part of the prolfqua ecosystem (see `../CLAUDE.md`).
Downstream packages depend on its R6 classes and exported API: -
**prolfquapp** — CLI wrapper for core facility workflows -
**prophosqua** — Phosphoproteomics analysis - **prolfquabenchmark** —
Benchmarking vignettes

Renaming R6 methods, changing exported function signatures, or modifying
AnalysisConfiguration fields can silently break these packages.
