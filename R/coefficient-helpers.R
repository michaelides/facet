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

#' Compute Residual Divisor Excluding the Object of Measurement
#'
#' Calculates the divisor for the residual variance component when scaling
#' for a D-study, excluding the object of measurement from the divisor.
#' This implements the generalizability-theory rule that the object of
#' measurement is NOT averaged over when rescaling the residual.
#'
#' @param residual_is Character string specifying residual composition
#'   (e.g., "Person:Rater"). If NULL or empty, all facets in `n` are used
#'   (excluding object).
#' @param n Named list of sample sizes for each facet.
#' @param object_spec Character vector of object component names.
#' @return Numeric divisor (product of `n` for non-object facets in the residual).
#'
#' @details
#' The residual is decomposed into its constituent facets (e.g.,
#' `"Person:Rater"` → `c("Person", "Rater")`). The divisor is the product
#' of `n[[f]]` for facets that are NOT the object of measurement. For
#' example, with `residual_is = "Person:Rater"`, `object = "Person"`, and
#' `n = list(Rater = 4)`, the divisor is `4` (Rater only; Person excluded).
#'
#' @keywords internal
compute_residual_divisor <- function(residual_is, n, object_spec) {
  if (is.null(n) || length(n) == 0) {
    return(1)
  }

  if (!is.null(residual_is) && residual_is != "") {
    residual_facets <- parse_component_facets(residual_is)
  } else {
    residual_facets <- names(n)
  }

  non_object_facets <- setdiff(residual_facets, object_spec)

  divisor <- 1
  for (f in non_object_facets) {
    if (f %in% names(n)) {
      divisor <- divisor * n[[f]]
    }
  }

  divisor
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
