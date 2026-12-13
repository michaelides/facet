#' Coefficient Helper Functions
#'
#' Parsing and predicate functions used across coefficient calculations.
#' These are internal functions that support the main coefficient computation.
#'
#' @name coefficient-helpers
#' @keywords internal
NULL

#' Parse Facet Names from Component String
#'
#' Extracts facet names from a variance component string.
#' Handles interactions (e.g., "p:r:s"), main effects, and residual.
#'
#' @param component Character string naming the variance component.
#' @return A character vector of facet names.
#'
#' @keywords internal
parse_component_facets <- function(component) {
  if (identical(component, "Residual")) {
    return("Residual")
  }
  strsplit(component, ":")[[1]]
}

#' Parse Specification for Object or Error Components
#'
#' Parses a specification for object of measurement or error components.
#' Accepts:
#' - A single character string: "p"
#' - A character vector: c("p", "p:d")
#' - A formula: obj ~ p + p:d (LHS is ignored for error spec, or can be used for object name)
#' - A one-sided formula: ~ p + p:d (extracts variables from RHS)
#'
#' @param x Specification (character, character vector, or formula).
#' @return A character vector of component names.
#'
#' @keywords internal
parse_specification <- function(x) {
  if (is.null(x) || length(x) == 0) return(character(0))

  if (inherits(x, "formula")) {
    if (length(x) == 2) {
      rhs <- x[[2]]
    } else {
      rhs <- x[[3]]
    }

    components <- character(0)

    if (is.call(rhs)) {
      parse_formula_terms <- function(expr) {
        result <- character(0)
        if (is.call(expr)) {
          if (expr[[1]] == as.symbol("+")) {
            result <- c(result, parse_formula_terms(expr[[2]]))
            result <- c(result, parse_formula_terms(expr[[3]]))
          } else if (expr[[1]] == as.symbol(":")) {
            result <- c(result, deparse(expr))
          } else {
            result <- c(result, parse_formula_terms(expr[[2]]))
          }
        } else if (is.symbol(expr)) {
          result <- c(result, as.character(expr))
        }
        result
      }
      components <- parse_formula_terms(rhs)
    } else if (is.symbol(rhs)) {
      components <- as.character(rhs)
    }

    components <- components[components != "."]
    return(components)
  }

  if (is.character(x)) {
    if (length(x) == 1) {
      return(x)
    } else {
      return(x)
    }
  }

  stop("Specification must be a character string, character vector, or formula",
       call. = FALSE)
}

#' Expand Facets with Nesting Ancestors
#'
#' Recursively adds nesting ancestor facets for every facet in `facets`
#' according to `nested_info` (from `sample_size_info$nested`). Used when
#' computing D-study divisors on non-object facets so that a nested facet
#' (e.g., `Rater` nested in `Task`, where `n$Rater` is raters per task) scales
#' by `n_Rater * n_Task`.
#'
#' @param facets Character vector of facet names.
#' @param nested_info Optional list of nesting relationships (each element a
#'   list with `nested_facet` and `nesting_facet`).
#' @return Character vector of unique facets including all nesting ancestors.
#' @keywords internal
expand_nested_facets <- function(facets, nested_info = NULL) {
  if (length(facets) == 0 || is.null(nested_info) || length(nested_info) == 0) {
    return(facets)
  }

  parent_map <- list()
  for (rel in nested_info) {
    child <- rel$nested_facet
    parent <- rel$nesting_facet
    if (!is.null(child) && !is.null(parent) && nzchar(child) && nzchar(parent) && child != parent) {
      parent_map[[child]] <- unique(c(parent_map[[child]], parent))
    }
  }

  if (length(parent_map) == 0) {
    return(facets)
  }

  expanded <- unique(facets)
  frontier <- expanded
  while (length(frontier) > 0) {
    next_frontier <- character(0)
    for (f in frontier) {
      parents <- parent_map[[f]]
      if (length(parents) > 0) {
        new_parents <- setdiff(parents, expanded)
        if (length(new_parents) > 0) {
          expanded <- c(expanded, new_parents)
          next_frontier <- c(next_frontier, new_parents)
        }
      }
    }
    frontier <- next_frontier
  }

  expanded
}

#' Compute Residual Divisor Excluding the Object of Measurement
#'
#' Calculates the divisor for the residual variance component when scaling
#' for a D-study, excluding the object of measurement from the divisor and
#' expanding nested non-object facets to include their nesting ancestors.
#'
#' @param residual_is Character string specifying residual composition
#'   (e.g., "Person:Rater"). If NULL or empty, all facets in `n` are used
#'   (excluding object).
#' @param n Named list of sample sizes for each facet.
#' @param object_spec Character vector of object component names.
#' @param nested_info Optional list of nesting relationships from
#'   `sample_size_info$nested`.
#' @return Numeric divisor (product of `n` for non-object facets and their
#'   nesting ancestors in the residual).
#'
#' @keywords internal
compute_residual_divisor <- function(residual_is, n, object_spec, nested_info = NULL) {
  if (is.null(n) || length(n) == 0) {
    return(1)
  }

  if (!is.null(residual_is) && residual_is != "") {
    residual_facets <- parse_component_facets(residual_is)
  } else {
    residual_facets <- names(n)
  }

  compute_scale_factor_from_facets(
    residual_facets,
    n = n,
    object_spec = object_spec,
    nested_info = nested_info
  )
}

#' Resolve Covariance Draws for a Dimension Pair
#
#' Covariance draws produced by \code{extract_covariance_draws()} are stored
#' in named lists keyed by strings of the form "<dimA>_<dimB>". The key order
#' follows the dimension vector (not alphabetical), and the "_" delimiter can
#' also occur inside dimension names themselves. This resolver finds the
#' correct entry for the pair (d1, d2) regardless of key ordering or
#' underscores inside dimension names.
#
#' @param cov_list Named list of covariance draw vectors, or NULL.
#' @param d1,d2 Dimension names.
#' @return The matching draw vector, or NULL if not found.
#
#' @keywords internal
resolve_cov_draws <- function(cov_list, d1, d2) {
  if (is.null(cov_list) || length(cov_list) == 0) return(NULL)

  # Fast path: exact match in either ordering
  for (key in c(paste0(d1, "_", d2), paste0(d2, "_", d1))) {
    if (key %in% names(cov_list)) return(cov_list[[key]])
  }

  # Fallback: match known dimension names as full prefix/suffix
  # (handles dimension names that themselves contain "_")
  p1 <- paste0(d1, "_"); s1 <- paste0("_", d1)
  p2 <- paste0(d2, "_"); s2 <- paste0("_", d2)
  for (key in names(cov_list)) {
    ok <- (startsWith(key, p1) && endsWith(key, s2)) ||
          (startsWith(key, p2) && endsWith(key, s1))
    if (ok) return(cov_list[[key]])
  }

  NULL
}
