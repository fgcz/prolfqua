# ContrastsModerated -----

#' Limma moderated contrasts
#'
#' Wraps a contrast object such as `Contrasts` and replaces its standard errors and p-values with limma's empirical
#' Bayes moderation: per-feature residual variances are shrunk towards a common prior (`limma::squeezeVar()`), which
#' adds prior degrees of freedom. Fold changes are unchanged.
#' @return An R6 class generator.
#' @examples
#'
#' istar <- sim_lfq_data(n_proteins = 50)
#' protIntensity <- istar$data
#' config <- istar$config
#'
#'
#' lProt <- LFQData$new(protIntensity, config)
#' lProt$rename_response("transformedIntensity")
#' modelFunction <-
#'   strategy_lm("transformedIntensity  ~ group_")
#' mod <- build_model(
#'  lProt,
#'  modelFunction)
#'
#' Contr <- c("dil.b_vs_a" = "group_A - group_Ctrl")
#' contrast <- prolfqua::Contrasts$new(mod,
#'  Contr)
#' contrast <- ContrastsModerated$new(contrast)
#' bb <- contrast$get_contrasts()
#' # LOD-imputed refit for proteins the plain lm cannot estimate
#' imp <- ContrastsLMImputeFacade$new(lProt, "~ group_", Contr)$contrast
#'
#' contrast$get_contrasts() |> dim()
#' (xx <- imp$get_contrasts())   |> dim()
#' merged <- merge_contrasts_results(contrast, imp)
#'
#' merged$more$get_contrasts() |> dim()
#' stopifnot(all(dim(merged$merged$get_contrasts()) == c(50, 16)))
#' stopifnot(all(dim(merged$same$get_contrasts()) == c(49, 16)))
#'
#' cs <- contrast$get_contrast_sides()
#' cslf <- contrast$get_linfct()
#' ctr <- contrast$get_contrasts()
#' ctrwide <- contrast$to_wide()
#' cp <- contrast$get_plotter()
#'
#' print(cp$histogram()$p.value, vp=NULL)
#' print(cp$histogram()$FDR, vp = NULL)
#'
#' cp$volcano()
#' cp$ma_plot()
#'
#'
#'
#' @noRd
ContrastsModerated <- R6::R6Class(
  classname = "ContrastsModerated",
  inherit = ContrastsInterface,
  public = list(
    #' @field Contrast Class implementing the Contrast interface
    Contrast = NULL,
    #' @field model_name name of model
    model_name = character(),
    #' @field feature_id columns with feature_id (proteinID)
    feature_id = character(),
    #' @field p.adjust function to adjust p-values
    p.adjust = NULL,
    #' @field variance_floor optional lower bound for posterior variances
    variance_floor = NULL,
    #' @description
    #' initialize
    #' @param Contrast class implementing the ContrastInterface
    #' @param model_name name of the model
    #' @param p.adjust function to adjust p-values - default BH
    #' @param variance_floor optional positive lower bound for posterior variances
    initialize = function(
      Contrast,
      model_name = paste0(Contrast$model_name, "_moderated"),
      p.adjust = prolfqua::adjust_p_values,
      variance_floor = NULL
    ) {
      if (!inherits(Contrast, "ContrastsInterface")) {
        abort_bad_argument("Contrast", "be a ContrastsInterface object")
      }
      self$Contrast <- Contrast
      self$feature_id <- Contrast$feature_id
      self$model_name <- model_name
      self$p.adjust <- p.adjust
      self$variance_floor <- variance_floor
      self$config <- Contrast$get_config()
    },
    #' @description
    #' get both sides of contrasts
    get_contrast_sides = function() {
      self$Contrast$get_contrast_sides()
    },
    #' @description
    #' get linear functions from contrasts
    #' @param global ignored; kept for compatibility with `Contrasts$get_linfct(global = )`. The linear functions
    #'   come from the wrapped contrast object
    get_linfct = function(global = TRUE) {
      self$Contrast$get_linfct()
    },
    #' @description
    #' applies limma moderation
    #' @param all should all columns be returned (default FALSE)
    get_contrasts = function(all = FALSE) {
      contrast_result <- self$Contrast$get_contrasts(all = FALSE)
      # a borrowed sigma has no degrees of freedom of its own: its posterior is the prior, and it stays out of the
      # prior estimate
      contrast_result$df.moderation <- contrast_result$df
      if ("sigma_borrowed" %in% colnames(contrast_result)) {
        contrast_result$df.moderation[contrast_result$sigma_borrowed] <- 0
      }
      contrast_result <- contrast_result |>
        dplyr::group_by(dplyr::across(dplyr::all_of("contrast"))) |>
        dplyr::group_split() |>
        purrr::map(
          .moderated_p_limma,
          df = "df.moderation",
          estimate = "estimate",
          variance_floor = self$variance_floor
        ) |>
        purrr::list_rbind()
      contrast_result <- .finalize_moderated_columns(contrast_result, self$p.adjust, all)
      contrast_result <- dplyr::ungroup(contrast_result)
      # model_name and estimate_type pass through from the wrapped contrast
      # unchanged; the moderated-Wald-test wording belongs in the methods text,
      # not in the per-row model identity.
      .stop_if_missing_columns(contrast_result, super$column_description()$column_name, "return contrasts")

      contrast_result
    }
  ),
  private = list(
    volcano_scores = "FDR"
  )
)
