#' JSON Schema for a contrast method
#'
#' Describes the named-list form of the `method` argument of
#' [build_contrast_analysis()]. Parameter names and default choices come from
#' the registered facade. Omitting `weights` uses the data's child count column.
#' An explicit JSON null requests an unweighted fit. The fitting method checks
#' the names inside `control` and the availability of data columns.
#'
#' @param name A method name from [list_facades()].
#' @return A list representing a draft-07 JSON Schema. Serialize it with
#'   `jsonlite::toJSON(schema, auto_unbox = TRUE, null = "null")`.
#' @export
#' @examples
#' schema <- facade_schema("lm_impute")
#' schema$properties$lod_weight
facade_schema <- function(name) {
  entry <- lookup_facade(name)
  if (is.null(entry)) {
    abort_bad_argument("name", "be a registered method", not = name)
  }
  generator <- utils::getFromNamespace(entry$class, entry$package)
  params <- .facade_params(generator)
  properties <- Map(.parameter_schema, names(params), params)
  names(properties) <- names(params)
  list(
    `$schema` = "http://json-schema.org/draft-07/schema#",
    type = "object",
    required = list("name"),
    properties = c(list(name = list(type = "string", const = name)), properties),
    additionalProperties = FALSE
  )
}

# Inspect default expressions without evaluating calls in a facade's environment.
.parameter_schema <- function(key, value) {
  if (key == "weights") {
    return(list(type = c("string", "null"), minLength = 1L))
  }
  if (key == "control") {
    return(list(type = "object"))
  }
  if (is.null(value) && key %in% c("lod", "span")) {
    return(list(type = c("number", "null")))
  }
  if (is.call(value) && identical(value[[1L]], as.name("c"))) {
    choices <- as.list(value)[-1L]
    return(list(type = "string", enum = choices, default = choices[[1L]]))
  }
  type <- switch(typeof(value), logical = "boolean", double = "number", integer = "integer", character = "string")
  if (is.null(type)) {
    abort_bad_argument("method", "have a supported parameter default", not = key)
  }
  list(type = type, default = value)
}
