# build_contrast_analysis -----

#' Build a contrast analysis using one of several statistical methods
#'
#' The factory of prolfqua's modelling: \code{method} selects a facade class
#' from the facade registry, and the facade runs the full pipeline from
#' strategy construction through modelling to contrast computation. Every
#' facade returns its results through the same interface
#' (\code{get_contrasts()}, \code{get_plotter()}, \code{get_missing()},
#' \code{to_wide()}), so the results of different methods have the same
#' columns and can be compared or combined.
#'
#' Methods ending in \code{_nested} take peptide- or precursor-level input and
#' report protein-level contrasts; the others take input at the level they
#' report, usually aggregated proteins. \code{"limpa"} needs input aggregated
#' with \code{\link{AggregateLimpa}}.
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param modelstr one right-hand-side formula string without the response variable
#'   (e.g. \code{"~ group_"}). The response is taken automatically from
#'   \code{lfqdata$get_config()$get_response()}.
#' @param contrasts nonempty named character vector of contrast expressions
#'   (e.g. \code{c("A_vs_B" = "group_A - group_B")})
#' @param method the method and its parameters as one named list: element \code{name} is a registered facade key,
#'   every other element a parameter of that method, e.g. \code{list(name = "limma", weights = NULL)}. One string is
#'   shorthand for \code{list(name = <string>)}. The built-in keys are:
#'   linear models \code{"lm"}, \code{"rlm"}, \code{"rfit"};
#'   limma \code{"limma"}, \code{"limma_voom"}, \code{"deqms"},
#'   \code{"deqms_voom"}, \code{"limpa"}, \code{"limpa_nested"};
#'   limit-of-detection imputation \code{"lm_impute"}, \code{"limma_impute"},
#'   \code{"limma_voom_impute"}, \code{"rfit_impute"};
#'   peptide-level models \code{"lmer_nested"}, \code{"ropeca_nested"},
#'   \code{"ropecaV2_nested"};
#'   detection models \code{"firth"}, \code{"binomial_nested"},
#'   \code{"binomial_firth_nested"};
#'   the hurdle model \code{"hurdle_nested"}, combining intensity and detection.
#'   Downstream packages may add more via \code{\link{register_facade}}.
#'   Method names are case sensitive and must match exactly, as must the factor
#'   and column names in \code{modelstr} and \code{contrasts}. The
#'   authoritative list is \code{names(\link{list_facades}())}; its element \code{params} gives each method's
#'   parameters and defaults. A parameter the method does not take is an error before fitting. The analysis record
#'   (\code{\link{settings}()}) holds the method with every parameter as the method resolved it. Defaults to
#'   \code{"lm"}.
#' @section Method parameters:
#'   \describe{
#'     \item{\code{weights}}{\code{lm}, \code{lm_impute}, \code{limma}, \code{limma_impute}, \code{limma_voom},
#'       \code{limma_voom_impute}, \code{deqms}: column with per-observation weights, default
#'       \code{lfqdata$nr_children_col()}; \code{NULL} for unweighted fits. The fits leave out a value with weight 0
#'       or without weight; the \code{_impute} methods model it as a missing value}
#'     \item{\code{trend}, \code{robust}}{limma and limpa methods: passed to the empirical Bayes moderation,
#'       \code{\link[limma]{eBayes}}; default \code{FALSE}}
#'     \item{\code{span}, \code{plot}}{voom, \code{deqms_voom} and limpa methods: lowess span of the mean-variance
#'       trend (default 0.5; limpa \code{NULL}, chosen automatically) and whether to plot the trend (default
#'       \code{FALSE})}
#'     \item{\code{lod}}{\code{_impute} methods: limit of detection on the response scale; \code{NULL} (default)
#'       estimates it from the data}
#'     \item{\code{df_method}}{\code{_impute} methods: residual degrees of freedom of imputed proteins,
#'       \code{"observed"} (default, \code{max(n_observed - p, 1)}) or \code{"borrowed"} (median of the complete
#'       fits)}
#'     \item{\code{borrow_method}}{\code{lm_impute}: \code{"sigma"} (default) borrows the residual standard deviation
#'       and keeps each protein's inverse cross-product of the design matrix; \code{"vcov"} borrows the element-wise
#'       median covariance matrix}
#'     \item{\code{lod_weight}}{\code{lm_impute}: weight P and value of each missing value.
#'       \code{"rescue"} (default) enters them at the LOD only for proteins whose fit on the observed values fails,
#'       usually because a group has none, with P = 1, in every missing cell of that protein. The refit serves only
#'       the contrasts with such a group; the others come from the fit on the observed values, as in \code{lm}.
#'       \code{"rescue_empty"} refits the same proteins but enters the LOD only in the groups (for interaction terms,
#'       the level combinations) without observations; missing values of observed groups are left out, and a protein
#'       rescued only for too few residual degrees of freedom keeps its observations and the borrowed variance; its
#'       contrasts come from the refit or the fit on the observed values as for \code{"rescue"}.
#'       \code{"detection"} enters them at the LOD for every protein with
#'       missing values, P from a logistic curve of missingness on the value of the protein's fit to its observed
#'       values at the missing cell (in \code{~ group_} the observed mean of the cell's group); a cell in a group
#'       without observations gets P = 1. P counts only missingness that depends on intensity: p0, the missing rate of
#'       the cells in the top quarter of these values, is taken as random loss and P becomes
#'       \code{max(0, (P - p0) / (1 - p0))}. \code{"detection_p0_sample"} takes p0 per sample. \code{"tobit"} adds
#'       the sample to the curve, takes p0 per sample and enters a missing value at the mean of the protein's normal
#'       below the sample's detection threshold instead of the LOD (vignette "lm_impute: the models").
#'       \code{"posterior"} fits a probit curve with a random-loss floor per sample and enters a missing value at its
#'       mean given that it is missing; it counts as one observation in the estimate and by its information in the
#'       standard errors, and P is the probability that it was censored rather than lost at random. Refitted
#'       proteins keep \code{n_observed - p} residual degrees of freedom, the entered values add none. The column
#'       \code{lod_weight_sum} of the results sums P per protein; in the curve modes a missing value counts P typical
#'       observations of its protein}
#'     \item{\code{prefix}}{\code{limpa_nested}: name of the protein level (default \code{"protein"})}
#'     \item{\code{prior_count}}{\code{binomial_nested}: symmetric pseudo-count of detections (default 0.1)}
#'     \item{\code{binomial_bound}}{\code{binomial_nested}, \code{binomial_firth_nested}: bound the posterior
#'       dispersion below by one (default \code{TRUE}). With \code{FALSE} the dispersion prior can collapse towards
#'       zero when many proteins have the same detection pattern; in null simulations of the review of 1.17.1, 6 of 12
#'       runs gave a false discovery}
#'     \item{\code{control}}{\code{rlm}, \code{rfit}, \code{rfit_impute}, \code{lmer_nested}, \code{firth},
#'       \code{binomial_nested}, \code{binomial_firth_nested}: named list of convergence controls merged over the
#'       defaults; see the section Convergence controls}
#'   }
#' @section Convergence controls:
#'   Defaults of \code{control}, chosen so that the stopping rule does not depend on the scale of the data:
#'   \describe{
#'     \item{\code{rlm}}{\code{maxit} (default 20) and \code{acc} (default 1e-4), the iteration limit and the
#'       relative change of the IRLS residuals that stops \code{\link[MASS]{rlm}}; relative, so independent of the
#'       intensity scale, and 1e-4 is far below the precision of log2 intensities}
#'     \item{\code{rfit}, \code{rfit_impute}}{\code{maxit} (default 200) and \code{reltol} (default
#'       \code{.Machine$double.eps^(3/4)}) of the minimisation of Jaeckel's dispersion, Rfit's own defaults;
#'       relative, so independent of the intensity scale}
#'     \item{\code{lmer_nested}}{arguments of \code{\link[lme4]{lmerControl}}, e.g.
#'       \code{list(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))}; default lme4's defaults (nloptwrap,
#'       gradient tolerance 0.002), which suit per-protein models of a few dozen observations}
#'     \item{\code{binomial_nested}}{\code{epsilon} (default 1e-8) and \code{maxit} (default 25) of
#'       \code{\link[stats]{glm.control}}: the relative deviance change that stops IRLS and its iteration limit;
#'       relative, so independent of the number of detections, and glm's own defaults}
#'     \item{\code{binomial_firth_nested}}{\code{maxit} (default 100) and \code{tol} (default 1e-8): iteration limit
#'       of the Firth adjustment and the largest coefficient change (log odds) that stops it; log odds of detection
#'       range over about -10 to 10, so 1e-8 is far below any reported precision}
#'     \item{\code{firth}}{arguments of \code{\link[logistf]{logistf.control}}, e.g. \code{list(maxit = 50)};
#'       default logistf's defaults (25 iterations, convergence criteria 1e-5 on the log likelihood, the score and
#'       the coefficients), suited to log odds of detection}
#'   }
#' @details The formula is translated into a design matrix with R's current
#'   contrast options (normally treatment coding). Configured predictors are
#'   categorical labels; their reference level is the first level of a factor
#'   column, or the first sorted label of a character column. Each contrast
#'   expression combines group-level coefficient weights, rather than referring
#'   directly to design-matrix coefficient names. For
#'   example, \code{"group_A - group_Ctrl"} subtracts the control group mean
#'   from the A group mean, including the reference coefficient as needed.
#'   Interaction cell means are named with a colon and quoted with backticks
#'   inside expressions. See the \emph{Under the hood} article for worked
#'   one-factor and \code{~ A * B} design matrices and linear functions.
#'
#'   Internally, \code{limpa_nested} and \code{hurdle_nested} aggregate child
#'   features to proteins. Detection methods (\code{binomial_nested},
#'   \code{binomial_firth_nested}, \code{firth}, and the detection component
#'   of \code{hurdle_nested}) encode intensities as detected/not detected.
#'   These aggregation and detection steps have no inverse. The analysis keeps
#'   its input in \code{analysis$.lfqdata}; for aggregated input this is already
#'   at the modelled hierarchy. \code{fitted()} and \code{residuals()} expose
#'   the modelled observed responses (inspect each hurdle component separately).
#'   Intensity effects are differences on the modelled scale, hence log2 fold
#'   changes for log2 responses; detection effects are log odds ratios, with
#'   fitted responses reported as probabilities. Transformations performed
#'   before this call retain their input columns in LFQData; this call does not
#'   record a transformation history or infer inverse transformations.
#'
#'   With a fixed design and fixed observations per protein, the per-protein
#'   \code{lm} and \code{lmer_nested} fitting loops grow approximately linearly
#'   with the number of proteins and run sequentially. \code{limma} fits the
#'   expression matrix in one call and has lower per-protein overhead.
#'   Single-run elapsed seconds for 500, 1000 and 2000 proteins were respectively
#'   0.317, 0.429 and 0.911 for \code{lm}; 0.061, 0.057 and 0.059 for
#'   \code{limma}; and 8.18, 15.76 and 31.50 for \code{lmer_nested}
#'   (R 4.6.2, arm64 macOS, 12 samples, three peptides per protein for the
#'   nested model, no missing responses). These timings cover facade
#'   construction, including fitting, but exclude lazy contrast extraction.
#'   They are illustrative timings, not guarantees: sample count, design width,
#'   missingness and mixed-model convergence affect cost. Some mixed fits in
#'   this run emitted convergence warnings. Reproduction code and environment
#'   details are in \code{srr/benchmark-runtime.R} in the source repository.
#' @section ropeca_nested and PECA:
#'   `ropeca_nested` is a derivation of PECA and ROPECA (Suomi and Elo 2017, Scientific Reports 7, 5869; Bioconductor
#'   package PECA, \doi{10.18129/B9.bioc.PECA}). It fits one linear model per peptide, computes the contrast, takes
#'   the median of the signed peptide p-values per protein and corrects it with the beta distribution of the median
#'   of `n` uniform p-values, `n` being the number of peptides with a p-value, at most 10. The protein fold change is
#'   the median peptide fold change. What differs from PECA and ROPECA:
#'   \itemize{
#'     \item no ROTS (reproducibility-optimized test statistic) step: peptide p-values come from ordinary linear
#'       models;
#'     \item any fixed-effect design and contrast, not only two groups;
#'     \item `n` is capped at 10, so proteins with more peptides get larger p-values than in PECA;
#'     \item with an even number of peptides, the median is taken of the signed p-values, not of the t-statistics.
#'   }
#'   The beta law of the median p-value holds for independent peptides, and there the test is conservative. The
#'   peptides of a protein share its sample-to-sample variation, and then the test is anti-conservative: in
#'   prolfquabenchmark's calibration simulation 1.4% of the null proteins reach p < 0.05 with independent peptides, 7.8%
#'   when the shared part is half of the residual variance and 11.7% at 80% (`ropecaV2_nested` 5.4%, 5.6% and 5.1%).
#'   Use `ropecaV2_nested`, which allows for the correlation.
#'
#'   On the IonStar data (`data_ionstar`, dilutions a and e, 767 peptides observed in all 8 samples, 123 proteins),
#'   `ropeca_nested` and `PECA::PECA_df(test = "t", type = "median")` give the same fold changes (largest difference
#'   1e-14) and the same p-values for the 58 proteins with an odd number of peptides up to 10 (largest difference
#'   3e-14). For the 50 proteins with an even number, the median ratio of the p-values is 1.02 (Spearman correlation
#'   0.99); for the 15 proteins with more than 10 peptides, prolfqua's p-values are larger by a median factor of 1.43
#'   (Spearman correlation 0.87), because of the cap. Code: `data-raw/compare_peca.R` in the source repository.
#' @section Prior art:
#' \itemize{
#'   \item Improvements on existing R implementations, applied per protein behind one interface:
#'     \code{lm} (stats), \code{rlm} (MASS), \code{rfit} (Rfit), \code{limma} and \code{limma_voom} (limma),
#'     \code{deqms} (DEqMS), \code{limpa} and \code{limpa_nested} (limpa), \code{lmer_nested} (lme4, lmerTest),
#'     \code{firth} (logistf).
#'   \item Derivation of a published method: \code{ropeca_nested} follows the peptide-median method of PECA and
#'     ROPECA (Suomi and Elo 2017, Bioconductor package PECA) without its ROTS step, on per-peptide linear models
#'     of any design; the section "ropeca_nested and PECA" lists what differs and compares it with PECA.
#'   \item First implementations of new methods: the \code{_impute} methods (\code{lm_impute},
#'     \code{rfit_impute}, \code{limma_impute}, \code{limma_voom_impute}), which refit groups without
#'     observations at the limit of detection with a borrowed variance (Wolski et al. 2023);
#'     \code{ropecaV2_nested}, a median peptide z-score with a correlation-aware null; \code{binomial_nested} and
#'     \code{binomial_firth_nested}, per-protein models of peptide detection.
#'   \item \code{hurdle_nested} combines the intensity and detection tests as msqrob2's
#'     \code{hypothesisTestHurdle} does, on prolfqua's own components.
#' }
#' The Comparing methods article on the package website compares these
#' implementations on one dataset. Comparisons with MSstats, msqrob2 and proDA are in the companion package
#' prolfquabenchmark.
#' @return a facade object of the class registered for \code{method}, see
#'   \code{\link{lookup_facade}}.
#' @export
#' @srrstats {RE4.12} Modelling aggregation and detection encoding, their retained responses and lack of inverses
#'   are documented; preceding user transformations retain their input columns.
#' @family modelling
#' @examplesIf all(vapply(c("lme4", "lmerTest", "logistf"), requireNamespace, logical(1), quietly = TRUE))
#' istar <- sim_lfq_data(n_proteins = 20)
#' lfqdata <- LFQData$new(istar$data, istar$config)
#' lfqdata$rename_response("transformedIntensity")
#' contrasts <- c("A_vs_Ctrl" = "group_A - group_Ctrl")
#'
#' fa_lm    <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "lm")
#' head(fa_lm$get_contrasts())
#'
#' fa_limma <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "limma")
#' head(fa_limma$get_contrasts())
#'
#' fa_deqms <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "deqms")
#' head(fa_deqms$get_contrasts())
#'
#' istar_pep <- sim_lfq_data(level = "peptide")
#' lfqdata_pep <- LFQData$new(istar_pep$data, istar_pep$config)
#'
#' fa_lmer <- build_contrast_analysis(
#'   lfqdata_pep,
#'   "~ group_ + (1 | peptide_Id) + (1 | sampleName)",
#'   contrasts,
#'   method = "lmer_nested"
#' )
#' head(fa_lmer$get_contrasts())
#'
#' fa_ropeca <- build_contrast_analysis(lfqdata_pep, "~ group_", contrasts, method = "ropeca_nested")
#' head(fa_ropeca$get_contrasts())
#'
#' fa_firth <- build_contrast_analysis(lfqdata, "~ group_", contrasts, method = "firth")
#' head(fa_firth$get_contrasts())
#' @srrstats {G1.1} Section "Prior art" classifies every method as improvement on an R implementation,
#'   derivation of a published method, or first implementation of a new method.
#' @srrstats {G1.6} The ComparingMethods article compares implementations from other R packages (limma, DEqMS, limpa,
#'   MASS, Rfit, lme4, logistf) wrapped by prolfqua on one dataset; MSstats, msqrob2 and proDA comparisons are in
#'   prolfquabenchmark.
#' @srrstats {G2.1a} The help pages state the expected type of vector inputs: here `lfqdata` (LFQData), `modelstr`
#'   (one formula string), `contrasts` (named character vector) and `method` (one string or named list); the simulators,
#'   `LFQData$new()`, `null_split_check()`, the sample-size methods and the strategies state "one TRUE/FALSE", "one
#'   positive whole number" or "numeric vector".
#' @srrstats {G2.3b} Builder help explicitly requires case-sensitive method keys and column names.
#' @srrstats {RE1.0} The builder takes a validated RHS formula and strategies retain the full response formula.
#' @srrstats {RE2.1} `method` is the missing-value control (drop per fit, LOD imputation, detection models); NA is a
#'   missing observation, Inf and -Inf raise. Limit: NaN raises with Inf instead of being treated as NA.
#' @srrstats {RE5.0} Builder details report measured scaling for three methods; source benchmark states design and
#'   timing limits.
build_contrast_analysis <- function(
  lfqdata,
  modelstr,
  contrasts,
  method = "lm"
) {
  if (!inherits(lfqdata, "LFQData")) {
    abort_bad_argument("lfqdata", "be an LFQData object")
  }
  method <- .method_spec(method)
  # The facade registry (seeded by .seed_facade_registry(), extensible via
  # register_facade()) is the single source of truth for method -> class.
  name <- .arg_match_prolfqua(method$name, names(as.list(.facade_registry_env, sorted = TRUE)), "method")
  entry <- lookup_facade(name)
  facade_class <- utils::getFromNamespace(entry$class, entry$package)
  params <- method[names(method) != "name"]
  allowed <- names(.facade_params(facade_class))
  unknown <- setdiff(names(params), allowed)
  if (length(unknown) > 0L) {
    abort_bad_argument(
      "method",
      sprintf(
        "name only parameters of method `%s`: %s",
        name,
        if (length(allowed) == 0L) "it takes none" else toString(paste0("`", allowed, "`"))
      ),
      not = toString(paste0("`", unknown, "`"))
    )
  }
  if (isTRUE(entry$needs_log)) {
    .assert_log_scale(lfqdata)
  }
  # Decoys must not enter the fit or the shared variance pool (limma prior /
  # DEqMS variance-count trend), where they would perturb *target* q-values.
  # Opt-in: only when the config declares `pattern_decoys` (NULL leaves existing
  # behaviour untouched). Normalization is expected to have already run on the
  # full data upstream; here we drop decoys so the model sees targets only.
  cfg <- lfqdata$get_config()
  if (!is.null(cfg$pattern_decoys)) {
    # remove_decoys() records and reports the dropped decoys
    lfqdata <- lfqdata$remove_decoys()
  }
  # defaults stay with the facade: it evaluates them against its own input
  rlang::exec(facade_class$new, lfqdata, modelstr, contrasts, !!!params)
}

#' The method argument as a named list: `name` plus the method's parameters
#'
#' One string is shorthand for `list(name = <string>)`; whether the name is registered is checked by the caller.
#' @param method one string or a named list with element `name`
#' @param call the call shown in the error header
#' @noRd
.method_spec <- function(method, call = rlang::caller_env()) {
  if (!is.list(method)) {
    return(list(name = method))
  }
  nms <- names(method)
  if (is.null(nms) || !all(nzchar(nms)) || anyDuplicated(nms) > 0L || !"name" %in% nms) {
    abort_bad_argument(
      "method",
      "be one string or a list with an element `name` and uniquely named parameters",
      call = call
    )
  }
  method
}

#' Parameters of a facade: the formals of its initialize() after lfqdata, modelstr and contrasts
#' @param generator R6 class generator of a facade
#' @return pairlist of parameters with their default expressions
#' @noRd
.facade_params <- function(generator) {
  while (is.null(generator$public_methods$initialize)) {
    generator <- generator$get_inherit()
  }
  .method_params(generator$public_methods$initialize)
}

#' Method parameters of a facade initialize() function
#' @param initialize the function
#' @noRd
.method_params <- function(initialize) {
  params <- formals(initialize)
  params[setdiff(names(params), c("lfqdata", "modelstr", "contrasts"))]
}
