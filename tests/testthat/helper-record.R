# Helpers for results that carry a record

# arguments of the last step of a result's record, e.g. the settings of a nested_model_test() result
last_step_args <- function(x) {
  utils::tail(settings(x), 1)$args[[1]]
}

# a tibble result without its record, whose step ids and times differ between runs
drop_record <- function(res) {
  attr(res, "record") <- NULL
  res
}
