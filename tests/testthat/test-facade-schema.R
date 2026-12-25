test_that("the schema of each built-in method follows its facade arguments", {
  methods <- list_facades()
  for (name in names(FACADE_REGISTRY)) {
    schema <- facade_schema(name)
    expect_setequal(names(schema$properties), c("name", names(methods[[name]]$params)))
    expect_identical(schema$properties$name$const, name)
    expect_false(schema$additionalProperties)
  }
  expect_error(facade_schema("unknown"), "unknown")
})

test_that("JSON schemas allow data-dependent weights, controls and method-specific choices", {
  skip_if_not_installed("jsonvalidate")
  valid <- function(method) {
    schema <- jsonlite::toJSON(facade_schema(method$name), auto_unbox = TRUE, null = "null")
    json <- jsonlite::toJSON(method, auto_unbox = TRUE, null = "null")
    jsonvalidate::json_validate(json, schema, engine = "ajv")
  }
  for (name in names(FACADE_REGISTRY)) {
    expect_true(valid(list(name = name)), label = name)
  }
  expect_true(valid(list(name = "limma", weights = NULL, trend = TRUE)))
  expect_true(valid(list(name = "lm_impute", lod_weight = "tobit", weights = "n")))
  expect_true(valid(list(name = "rlm", control = list(maxit = 50))))
  expect_false(valid(list(name = "rlm", control = "fast")))
  expect_false(valid(list(name = "lm_impute", lod_weight = "other")))
  expect_false(valid(list(name = "limma", trend = "true")))
  expect_false(valid(list(name = "lm", robust = TRUE)))
  expect_false(valid(list(name = "lm", model_name = "not a facade argument")))
})
