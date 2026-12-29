# Package index

## Differential expression analysis

One call fits a model per protein and tests the contrasts; each method
is a facade class.

- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  : Build a contrast analysis using one of several statistical methods
- [`print(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`summary(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`print(`*`<summary.ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`coef(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`vcov(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`confint(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`formula(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`nobs(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`fitted(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`predict(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`residuals(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`plot(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  : Inspect a fitted prolfqua analysis
- [`facade_schema()`](https://fgcz.github.io/prolfqua/reference/facade_schema.md)
  : JSON Schema for a contrast method
- [`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
  : List currently registered contrast facades
- [`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md)
  : Look up a contrast facade by short name
- [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
  : Register a contrast facade class
- [`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md)
  : Base class for contrast analysis facades
- [`FACADE_REGISTRY`](https://fgcz.github.io/prolfqua/reference/FACADE_REGISTRY.md)
  : Registry of available contrast facade classes
- [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md)
  : Merge contrast results coming from two different model.
- [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  : Fill missing responses with predictions from per-feature linear
  models

## Data container

LFQData and the objects returned by its get\_ methods.

- [`LFQData`](https://fgcz.github.io/prolfqua/reference/LFQData.md) :
  LFQData R6 class
- [`lfqdata_to_summarized_experiment()`](https://fgcz.github.io/prolfqua/reference/lfqdata_to_summarized_experiment.md)
  : Convert an LFQData object to a SummarizedExperiment
- [`list_normalization_methods()`](https://fgcz.github.io/prolfqua/reference/list_normalization_methods.md)
  : List the method names accepted by transform_lfqdata()
- [`plot(`*`<LFQData>`*`)`](https://fgcz.github.io/prolfqua/reference/plot.LFQData.md)
  : Plot an LFQData object
- [`transform_lfqdata()`](https://fgcz.github.io/prolfqua/reference/transform_lfqdata.md)
  : Normalize the response of LFQData
- [`transform_response()`](https://fgcz.github.io/prolfqua/reference/transform_response.md)
  : Apply a function to every response value of LFQData
- [`MissingHelpers`](https://fgcz.github.io/prolfqua/reference/MissingHelpers.md)
  : Group statistics and limit of detection

## Configuration

- [`AnalysisConfiguration`](https://fgcz.github.io/prolfqua/reference/AnalysisConfiguration.md)
  : Analysis Configuration
- [`ContrastConfiguration`](https://fgcz.github.io/prolfqua/reference/ContrastConfiguration.md)
  : Contrast Configuration
- [`build_lfqdata()`](https://fgcz.github.io/prolfqua/reference/build_lfqdata.md)
  : Build LFQData from a long table and its configuration
- [`list_to_contrast_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_contrast_configuration.md)
  : Rebuild a ContrastConfiguration from a list
- [`r6_extract_values()`](https://fgcz.github.io/prolfqua/reference/r6_extract_values.md)
  : Extract all value slots in an R6 object
- [`list_to_analysis_configuration()`](https://fgcz.github.io/prolfqua/reference/list_to_analysis_configuration.md)
  : Reconstruct a configuration from minimal YAML

## Contrast definitions

- [`annotation_add_contrasts()`](https://fgcz.github.io/prolfqua/reference/annotation_add_contrasts.md)
  : Add the contrasts of a two-factor design to a sample annotation

## Models, strategies and contrasts

The steps behind the facades, for inspecting or changing one of them.

- [`ContrastsComparison`](https://fgcz.github.io/prolfqua/reference/ContrastsComparison.md)
  : Compare the contrasts of several methods on their feature and
  contrast pairs
- [`ContrastsFacadeBase`](https://fgcz.github.io/prolfqua/reference/ContrastsFacadeBase.md)
  : Base class for contrast analysis facades
- [`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md)
  : Plot contrasts
- [`build_contrast_analysis()`](https://fgcz.github.io/prolfqua/reference/build_contrast_analysis.md)
  : Build a contrast analysis using one of several statistical methods
- [`build_model()`](https://fgcz.github.io/prolfqua/reference/build_model.md)
  : Build protein models from data
- [`contrasts_difference()`](https://fgcz.github.io/prolfqua/reference/contrasts_difference.md)
  : Test the difference between child and parent contrasts
- [`contrasts_table()`](https://fgcz.github.io/prolfqua/reference/contrasts_table.md)
  : Contrast object from a ready-made contrast table
- [`correct_by_parent()`](https://fgcz.github.io/prolfqua/reference/correct_by_parent.md)
  : Correct child abundances by the abundance of their parent
- [`impute_from_model()`](https://fgcz.github.io/prolfqua/reference/impute_from_model.md)
  : Fill missing responses with predictions from per-feature linear
  models
- [`list_facades()`](https://fgcz.github.io/prolfqua/reference/list_facades.md)
  : List currently registered contrast facades
- [`lookup_facade()`](https://fgcz.github.io/prolfqua/reference/lookup_facade.md)
  : Look up a contrast facade by short name
- [`merge_contrasts_results()`](https://fgcz.github.io/prolfqua/reference/merge_contrasts_results.md)
  : Merge contrast results coming from two different model.
- [`nested_model_test()`](https://fgcz.github.io/prolfqua/reference/nested_model_test.md)
  : Test nested models per feature
- [`print(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`summary(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`print(`*`<summary.ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`coef(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`vcov(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`confint(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`formula(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`nobs(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`fitted(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`predict(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`residuals(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  [`plot(`*`<ContrastsFacadeBase>`*`)`](https://fgcz.github.io/prolfqua/reference/prolfqua_analysis_methods.md)
  : Inspect a fitted prolfqua analysis
- [`register_facade()`](https://fgcz.github.io/prolfqua/reference/register_facade.md)
  : Register a contrast facade class
- [`ModelInterface`](https://fgcz.github.io/prolfqua/reference/ModelInterface.md)
  : R6 interface class representing modelling result
- [`ContrastsInterface`](https://fgcz.github.io/prolfqua/reference/ContrastsInterface.md)
  : Base class for all Contrasts classes
- [`adjust_p_values()`](https://fgcz.github.io/prolfqua/reference/adjust_p_values.md)
  : Adjust p-values for multiple testing

## Statistics and sample size

- [`fdr_sig_level()`](https://fgcz.github.io/prolfqua/reference/fdr_sig_level.md)
  : Per-test significance level for FDR-controlled sample-size planning
- [`null_split_check()`](https://fgcz.github.io/prolfqua/reference/null_split_check.md)
  : Null-split calibration check of normalization and model
- [`pooled_variance_explained()`](https://fgcz.github.io/prolfqua/reference/pooled_variance_explained.md)
  : Variance explained by each term, pooled over features
- [`power_fdr_prior_n()`](https://fgcz.github.io/prolfqua/reference/power_fdr_prior_n.md)
  : Plan sample size from a pilot variance prior and a planned effect
  distribution
- [`summarize_variance_explained()`](https://fgcz.github.io/prolfqua/reference/summarize_variance_explained.md)
  : Variance explained by the design, per feature

## Plotting

- [`ContrastsPlotter`](https://fgcz.github.io/prolfqua/reference/ContrastsPlotter.md)
  : Plot contrasts
- [`theme_prolfqua()`](https://fgcz.github.io/prolfqua/reference/theme_prolfqua.md)
  : Prism-style ggplot theme used by all prolfqua plots
- [`upset_interaction_missing_stats()`](https://fgcz.github.io/prolfqua/reference/upset_interaction_missing_stats.md)
  : Prepare data for an UpSet plot of observations per group
- [`volcano_plotly()`](https://fgcz.github.io/prolfqua/reference/volcano_plotly.md)
  : Interactive volcano plots with plotly

## Simulated data

- [`sim_lfq_data()`](https://fgcz.github.io/prolfqua/reference/sim_lfq_data.md)
  : Simulate LFQ data with its configuration

## Analysis record

The settings and provenance every result carries.

- [`settings()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  [`provenance()`](https://fgcz.github.io/prolfqua/reference/settings.md)
  : How an analysis result was produced and what went wrong on the way
- [`write_record()`](https://fgcz.github.io/prolfqua/reference/write_record.md)
  : Write the record of an analysis result as JSON
- [`summary(`*`<LFQData>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`summary(`*`<ModelInterface>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`summary(`*`<ContrastsComparison>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`summary(`*`<ContrastsInterface>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`summary(`*`<prolfqua_result>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`print(`*`<prolfqua_record_summary>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`print(`*`<ModelInterface>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`print(`*`<ContrastsComparison>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  [`print(`*`<ContrastsInterface>`*`)`](https://fgcz.github.io/prolfqua/reference/record_summary.md)
  : Print and summarise an analysis result's record

## Utilities

- [`format_table()`](https://fgcz.github.io/prolfqua/reference/format_table.md)
  : Format a table for reports
- [`is_contaminant()`](https://fgcz.github.io/prolfqua/reference/is_contaminant.md)
  : Detect contaminant identifiers
- [`is_decoy()`](https://fgcz.github.io/prolfqua/reference/is_decoy.md)
  : Detect decoy / reverse-database identifiers
- [`find_package_file()`](https://fgcz.github.io/prolfqua/reference/find_package_file.md)
  : Find a file stored in a package

## Data

- [`PACKAGE_DATA`](https://fgcz.github.io/prolfqua/reference/PACKAGE_DATA.md)
  : Package Data
- [`prolfqua_data()`](https://fgcz.github.io/prolfqua/reference/prolfqua_data.md)
  : Load a dataset from prolfqua
