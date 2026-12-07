# Max nr_children across samples per hierarchy unit

Deprecated: use `lfqdata$get_summariser()$summarize_hierarchy()`, whose
column `nr_child_exp` holds the same counts.

## Usage

``` r
nr_children_experiment(
  data,
  response,
  hierarchy_keys_depth,
  file_name,
  nr_children_col,
  name_nr_child = "nr_child_exp"
)
```

## Arguments

- data:

  data.frame

- response:

  character - intensity column name

- hierarchy_keys_depth:

  character vector - hierarchy columns at current depth

- file_name:

  character - file name column

- nr_children_col:

  character - nr_children column name

- name_nr_child:

  character - output column name

## Value

a tibble with one row per hierarchy element: `hierarchy_keys_depth` and
`name_nr_child`, the largest per-sample count of observed children.
