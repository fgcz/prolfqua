#' Normalize the response of LFQData
#'
#' Log2-transforms untransformed intensities and normalizes them. The result is a new [LFQData] whose response is
#' the normalized column; `lfqdata` is not changed.
#'
#' \describe{
#'   \item{`"robscale"`}{log2 (untransformed data only), then each sample is centred at its median and scaled by its
#'     MAD, with the overall mean added back; with `reference`, the medians and MADs come from the reference features}
#'   \item{`"robscale_lowcv"`}{as `"robscale"`, with the medians and MADs from the low-CV features, selected without
#'     group labels as DIA-NN's global normalization selects them: each sample is centred on its median, and of the
#'     features observed in every sample the half with the lowest standard deviation across samples is kept. As the
#'     reference features are observed in every sample, a sample that detects fewer low-intensity features gets no
#'     offset, unlike with `"robscale"`}
#'   \item{`"vsn"`}{variance-stabilizing normalization of the intensity matrix, `vsn::justvsn()`; with fewer than 2
#'     samples log2 only, with a warning. As for the log transforms, a zero intensity means not detected and becomes
#'     `NA`}
#'   \item{`"log2"`}{log2 only, no normalization}
#'   \item{`"none"`}{no normalization; log2 for untransformed data}
#'   \item{`"center_to_reference"`}{subtracts from each sample the median of the `reference` features in that
#'     sample; stops if a sample has no finite reference value}
#'   \item{`"subtract_offsets"`}{subtracts one given log2 offset per sample, e.g. from external calibrants}
#' }
#'
#' `"vsn"` and `"log2"` expect untransformed intensities and warn on transformed ones. `"robscale"`,
#' `"robscale_lowcv"`, `"none"`, `"center_to_reference"` and `"subtract_offsets"` work on log2 data: untransformed
#' data are log2-transformed first, transformed data (for example from [sim_lfq_data()]) are used as they are.
#'
#' @section Centring and contrasts:
#' Centring is an explicit transformation step, never applied by a model. `"robscale"` centres each sample at its
#' median (and scales it by its MAD) and adds the overall mean back, so abundances stay on the original level.
#' `"center_to_reference"` and `"subtract_offsets"` shift each sample by one offset. A per-sample shift moves every
#' feature of that sample by the same amount: a contrast between groups changes by the difference of the mean offsets
#' of the groups, and a shift common to all samples changes the average abundance (`avg_abundance`) but not the contrast
#' estimates, standard errors or p-values.
#' @srrstats {RE2.3} Centring is an explicit step of `transform_lfqdata()` (robust scaling, reference subsets, sample
#'   offsets); its effect on contrasts is documented in the section "Centring and contrasts" and tested in
#'   test-centring.R.
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param method A string from [list_normalization_methods()]. Defaults to `"robscale"`.
#'   Loading prolfquanormalization adds matrix normalization methods. Its raw-scale
#'   methods require untransformed input. Its log2 methods accept raw or logged
#'   intensities. The returned response is on the log2 scale in either case.
#' @param reference [LFQData] subset of `lfqdata` (same transformation state), e.g. from `lfqdata$get_subset()`;
#'   required for `"center_to_reference"`, optional for `"robscale"`
#' @param offsets named numeric vector with one finite log2 offset per sample, named by the sample IDs; required for
#'   `"subtract_offsets"`
#' @return a new [LFQData] with the normalized response
#' @family LFQData
#' @export
#' @examples
#' sim <- sim_lfq_data(level = "peptide", n_proteins = 20)
#' lfqdata <- LFQData$new(sim$data, sim$config)
#' normalized <- transform_lfqdata(lfqdata, "robscale")
#' normalized$response()
#' lowcv <- transform_lfqdata(lfqdata, "robscale_lowcv")
#' reference <- lfqdata$get_subset(head(lfqdata$hierarchy(), 5))
#' centred <- transform_lfqdata(lfqdata, "center_to_reference", reference = reference)
#' samples <- unique(lfqdata$data_long()[[lfqdata$sample_name()]])
#' offsets <- setNames(numeric(length(samples)), samples)
#' offsets[1] <- 1
#' shifted <- transform_lfqdata(lfqdata, "subtract_offsets", offsets = offsets)
transform_lfqdata <- function(lfqdata, method = "robscale", reference = NULL, offsets = NULL) {
  methods <- .normalization_methods()
  method <- .arg_match_prolfqua(method, names(methods), "method")
  if (method == "center_to_reference" && is.null(reference)) {
    abort_bad_argument("reference", "be an LFQData subset for `method = \"center_to_reference\"`")
  }
  if (!is.null(reference) && !method %in% c("robscale", "center_to_reference")) {
    abort_bad_argument("reference", "be NULL unless `method` is \"robscale\" or \"center_to_reference\"")
  }
  if (method == "subtract_offsets" && is.null(offsets)) {
    abort_bad_argument("offsets", "be a named numeric vector for `method = \"subtract_offsets\"`")
  }
  if (!is.null(offsets) && method != "subtract_offsets") {
    abort_bad_argument("offsets", "be NULL unless `method` is \"subtract_offsets\"")
  }
  log2_unless_transformed <- function(x) {
    tr <- LFQDataTransformer$new(x)
    if (!x$is_transformed()) {
      tr$log2()
    }
    tr
  }
  switch(
    method,
    robscale = if (is.null(reference)) {
      log2_unless_transformed(lfqdata)$robscale()$lfq
    } else {
      log2_unless_transformed(lfqdata)$robscale_subset(
        log2_unless_transformed(reference)$lfq,
        colname = "transformedIntensity"
      )$lfq
    },
    robscale_lowcv = log2_unless_transformed(lfqdata)$robscale_lowcv()$lfq,
    vsn = .transform_vsn(lfqdata),
    log2 = LFQDataTransformer$new(lfqdata)$log2()$lfq,
    none = log2_unless_transformed(lfqdata)$lfq,
    center_to_reference = log2_unless_transformed(lfqdata)$center_to_reference(
      log2_unless_transformed(reference)$lfq
    )$lfq,
    subtract_offsets = log2_unless_transformed(lfqdata)$subtract_sample_offsets(offsets)$lfq,
    .normalize_matrix_method(lfqdata, method, methods[[method]])
  )
}

#' vsn normalization of the response matrix, log2 only with fewer than 2 samples
#' @param lfqdata [LFQData]
#' @return LFQData
#' @noRd
.transform_vsn <- function(lfqdata) {
  rlang::check_installed("vsn", reason = "for `transform_lfqdata(method = \"vsn\")`.")
  n_samples <- length(unique(lfqdata$data_long()[[lfqdata$sample_name()]]))
  if (n_samples < 2) {
    warning("vsn requires at least 2 samples; the data are log2-transformed only.")
    return(LFQDataTransformer$new(lfqdata)$log2()$lfq)
  }
  LFQDataTransformer$new(lfqdata)$intensity_matrix(.func = vsn::justvsn)$lfq
}

#' The functions of transform_response(), by the name its argument `fun` takes
#' @noRd
.RESPONSE_FUNCTIONS <- list(
  log2 = log2,
  log = log,
  exp = exp,
  exp2 = function(x) 2^x,
  sqrt = sqrt,
  asinh = asinh
)

#' Apply a function to every response value of LFQData
#'
#' Applies the function named by `fun` elementwise to the response and returns a new [LFQData] whose response is the
#' new column `<fun>_<response>`; `lfqdata` is not changed. Use it for transformations that are not a normalization,
#' e.g. `"log"` and `"exp"` around an aggregation, or `"sqrt"` for counts. For normalization use
#' [transform_lfqdata()].
#'
#' @param lfqdata [LFQData] object with the data and its configuration
#' @param fun name of the function: `"log2"`, `"log"` (natural logarithm), `"exp"`, `"exp2"` (2^x, the inverse of
#'   `"log2"`), `"sqrt"` or `"asinh"`
#' @param transformed whether the result counts as transformed (`lfqdata$is_transformed()`); `FALSE` for a
#'   back-transformation such as `"exp"`
#' @return a new [LFQData] with the transformed response
#' @family LFQData
#' @export
#' @examples
#' sim <- sim_lfq_data(n_proteins = 10)
#' lfqdata <- LFQData$new(sim$data, sim$config)
#' logged <- transform_response(lfqdata, "log")
#' logged$response()
#' back <- transform_response(logged, "exp", transformed = FALSE)
#' stopifnot(isFALSE(back$is_transformed()))
transform_response <- function(lfqdata, fun, transformed = TRUE) {
  fun <- .arg_match_prolfqua(fun, names(.RESPONSE_FUNCTIONS), "fun")
  .assert_flag(transformed)
  LFQDataTransformer$new(lfqdata)$intensity_array(
    .RESPONSE_FUNCTIONS[[fun]],
    force = TRUE,
    transformed = transformed,
    .funcname = fun
  )$lfq
}
