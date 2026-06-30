# Classify Error Components for D-Study

Unified function that determines which variance components belong to
relative and absolute error.

## Usage

``` r
classify_error_components(
  components,
  universe_spec,
  error_spec = NULL,
  agg_facets = NULL
)
```

## Arguments

- components:

  Character vector of component names.

- universe_spec:

  Character vector of universe components.

- error_spec:

  Character vector of explicit error components (or NULL for default).

- agg_facets:

  Character vector of aggregation facets (or NULL).

## Value

A list with:

- is_relative_error:

  Logical vector: TRUE for components in relative error

- is_absolute_error:

  Logical vector: TRUE for components in absolute error

- error_spec_used:

  Logical: TRUE if an explicit error_spec was provided
