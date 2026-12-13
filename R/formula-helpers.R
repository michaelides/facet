#' Formula Helper Functions
#'
#' Utilities for parsing and manipulating formulas in the context of
#' generalizability theory analyses.
#'
#' @name formula-helpers
#' @keywords internal
NULL

#' Detect if Formula is Multivariate
#'
#' Checks whether a formula represents a multivariate model by looking for
#' brms-specific multivariate syntax (mvbind or set_rescor).
#'
#' @param formula A formula or brmsformula object.
#' @return Logical indicating whether the formula is multivariate.
#'
#' @keywords internal
is_multivariate <- function(formula) {
  if (inherits(formula, "mvbrmsformula")) {
    return(TRUE)
  }

  if (inherits(formula, "bform") && !is.null(formula$responses) && length(formula$responses) > 1) {
    return(TRUE)
  }

  if (!is.null(formula$responses) && length(formula$responses) > 1) {
    return(TRUE)
  }

  if (is_long_format_multivariate(formula)$is_long) {
    return(TRUE)
  }

  formula_char <- paste(deparse(formula), collapse = " ")

  patterns <- c(
    "mvbind\\s*\\(",
    "set_rescor\\s*\\(",
    "bf\\s*\\("
  )

  any(sapply(patterns, function(p) any(grepl(p, formula_char))))
}

#' Extract set_rescor Setting from Formula
#'
#' Parses the formula to detect if brms::set_rescor() is specified and returns its value.
#' When the formula says nothing, `default` is returned.
#'
#' @param formula A formula object.
#' @param default Value to return when the formula does not mention
#'   `set_rescor()`. The multivariate aov path passes `TRUE` to match brms,
#'   which sets `rescor` to `TRUE` by default for `mvbind()` models; leaving it
#'   `FALSE` there meant the same formula produced covariance-aware composites
#'   under brms and independence-assuming ones under aov (P1-D).
#' @return Logical indicating whether to estimate residual correlations.
#'
#' @keywords internal
extract_rescor_setting <- function(formula, default = FALSE) {
  # Check if it's a brmsformula with rescor set
  if (inherits(formula, "brmsformula") || inherits(formula, "mvbrmsformula")) {
    # Try to get rescor from the formula object
    if (!is.null(formula$rescor)) {
      return(formula$rescor)
    }
  }

  # Parse from character representation
  # Collapse multiple lines into single string for pattern matching
  formula_char <- paste(deparse(formula), collapse = " ")

  # Look for set_rescor() in the formula
  if (grepl("set_rescor\\s*\\(\\s*TRUE\\s*\\)", formula_char, ignore.case = TRUE)) {
    return(TRUE)
  }

  if (grepl("set_rescor\\s*\\(\\s*FALSE\\s*\\)", formula_char, ignore.case = TRUE)) {
    return(FALSE)
  }

  # Formula is silent on rescor
  default
}

#' Extract Random Effect Correlation Specifications from Formula
#'
#' Parses the formula to detect random effects with correlation structures.
#' In brms, this is specified as (1|cor_name|facet) where cor_name is the
#' name of a correlation matrix.
#'
#' @param formula A formula object.
#' @return Named list where names are facet names and values are correlation matrix names.
#' For example: list(person = "cor_p", item = "cor_i")
#'
#' @keywords internal
extract_random_effect_cor <- function(formula) {
  formulas_to_check <- list()
  if (inherits(formula, "mvbrmsformula")) {
    if (!is.null(formula$forms) && is.list(formula$forms) && length(formula$forms) > 0) {
      formulas_to_check <- lapply(formula$forms, function(f) f$formula)
    }
  } else if (inherits(formula, "brmsformula") || inherits(formula, "bform")) {
    if (!is.null(formula$formula)) {
      formulas_to_check <- list(formula$formula)
    }
  } else {
    formulas_to_check <- list(formula)
  }

  result <- list()

  for (f_item in formulas_to_check) {
    if (is.null(f_item)) next

    # Use reformulas::findbars() when available: it expands (1 || facet) to
    # uncorrelated 1 | facet while preserving brms (1 | cor_id | facet) as a
    # two-pipe bar expression.
    if (requireNamespace("reformulas", quietly = TRUE)) {
      bars <- tryCatch(reformulas::findbars(f_item), error = function(e) NULL)
      if (!is.null(bars) && length(bars) > 0) {
        for (bar in bars) {
          bar_char <- paste(deparse(bar), collapse = " ")
          if (grepl("\\|\\|", bar_char)) next
          parts <- trimws(strsplit(bar_char, "\\|")[[1]])
          if (length(parts) == 3 && nzchar(parts[2]) && nzchar(parts[3])) {
            result[[parts[3]]] <- parts[2]
          }
        }
        next
      }
    }

    formula_char <- paste(deparse(f_item), collapse = " ")
    rhs <- sub(".*~", "", formula_char)
    terms <- strsplit(rhs, "\\+")[[1]]

    for (term in terms) {
      term <- trimws(term)
      if (grepl("\\|\\|", term)) next
      pipe_matches <- gregexpr("\\|", term)[[1]]
      pipe_count <- if (length(pipe_matches) == 1 && pipe_matches[1] == -1L) 0L else length(pipe_matches)

      if (pipe_count == 2L) {
        term_clean <- sub("^\\s*\\(\\s*[^|]+\\|\\s*", "", term)
        term_clean <- sub("\\s*\\)\\s*$", "", term_clean)
        parts <- trimws(strsplit(term_clean, "\\|")[[1]])
        if (length(parts) == 2 && nzchar(parts[1]) && nzchar(parts[2])) {
          result[[parts[2]]] <- parts[1]
        }
      }
    }
  }

  result
}

#' Parse Formula to Extract Facets
#'
#' Extracts information about the response variable, fixed effects, and
#' random effects from a G-study formula.
#'
#' @param formula A formula object.
#' @return A list with components:
#' \item{response}{Character string naming the response variable}
#' \item{fixed}{Character vector of fixed effect terms}
#' \item{random}{Character vector of random effect terms (as parsed)}
#' \item{random_facets}{Character vector of individual facet names from random effects}
#' \item{random_facet_specs}{Character vector of facet specifications as user specified (e.g., "Rater:Task")}
#'
#' @keywords internal
parse_g_formula <- function(formula) {
  if (inherits(formula, "mvbrmsformula")) {
    if (!is.null(formula$forms) && is.list(formula$forms) && length(formula$forms) > 0) {
      first_formula <- formula$forms[[1]]
      formula_terms <- terms(first_formula$formula)
      response <- names(formula$forms)[1]
      formula_for_findbars <- first_formula$formula
    } else {
      stop("Cannot parse multivariate brmsformula: no forms found", call. = FALSE)
    }
  } else if (inherits(formula, "brmsformula") || inherits(formula, "bform")) {
    formula_terms <- terms(formula$formula)
    response <- formula$resp
    if (is.null(response) || !nzchar(response)) {
      response <- all.vars(formula$formula, max.names = 1)[1]
    }
    formula_for_findbars <- formula$formula
  } else {
    formula_terms <- terms(formula)
    response <- all.vars(formula, max.names = 1)[1]
    formula_for_findbars <- formula
  }

  all_vars <- all.vars(formula)

  random_terms <- NULL
  random_facets <- character()
  random_facet_specs <- character()

  if (requireNamespace("reformulas", quietly = TRUE)) {
    random_terms <- reformulas::findbars(formula_for_findbars)

    if (!is.null(random_terms) && length(random_terms) > 0) {
      random_facet_specs <- unlist(lapply(random_terms, function(term) {
        term_char <- deparse(term)
        matches <- regmatches(term_char, regexpr("\\|[^)]+", term_char))
        if (length(matches) > 0) {
          facet_part <- sub("^\\|", "", matches)
          if (grepl("\\|", facet_part)) {
            parts <- strsplit(facet_part, "\\|")[[1]]
            facet_part <- trimws(parts[length(parts)])
          }
          return(trimws(facet_part))
        }
        character()
      }))

      random_facets <- unlist(lapply(random_terms, function(term) {
        term_char <- deparse(term)
        matches <- regmatches(term_char, regexpr("\\|[^)]+", term_char))
        if (length(matches) > 0) {
          facet_part <- sub("^\\|", "", matches)
          if (grepl("\\|", facet_part)) {
            parts <- strsplit(facet_part, "\\|")[[1]]
            facet_part <- trimws(parts[length(parts)])
          }
          facets <- strsplit(facet_part, ":")[[1]]
          facets <- trimws(facets)
          return(facets)
        }
        character()
      }))
    }
  }

  fixed_terms <- attr(formula_terms, "term.labels")
  if (!is.null(random_terms) && length(random_terms) > 0) {
    # findbars() returns the bar expression without surrounding parentheses, and
    # terms() strips them too, so the deparsed random terms match term.labels
    # exactly -- a plain set difference is correct here. (The previous \Q...\E
    # pattern combined with fixed = TRUE never matched anything.)
    random_labels <- vapply(
      random_terms,
      function(x) paste(deparse(x), collapse = " "),
      character(1)
    )
    fixed_terms <- setdiff(fixed_terms, random_labels)
  }

  list(
    response = response,
    fixed = fixed_terms,
    random = if (!is.null(random_terms)) sapply(random_terms, deparse) else character(),
    random_facets = random_facets,
    random_facet_specs = random_facet_specs
  )
}

#' Validate Formula for G-Study
#'
#' Checks that a formula is valid for a G-study analysis. The formula should
#' have a response variable and at least one random effect term.
#'
#' @param formula A formula object.
#' @param estimator Character string indicating the estimator to use ("auto", "lme4", "brms", or "aov").
#' @return TRUE if valid, otherwise raises an error.
#'
#' @keywords internal
validate_formula <- function(formula, estimator = "auto") {
  valid_classes <- c("formula", "brmsformula", "mvbrmsformula", "bform")
  if (!any(sapply(valid_classes, function(cls) inherits(formula, cls)))) {
    stop("formula must be a formula or brmsformula object", call. = FALSE)
  }

  parsed <- parse_g_formula(formula)

  if (length(parsed$response) == 0 || parsed$response == "") {
    stop("Formula must have a response variable on the left-hand side", call. = FALSE)
  }

  if (length(parsed$random) == 0) {
    stop(
      "Formula must contain at least one random effect term.\n",
      "Use syntax like (1 | facet) to specify random effects.",
      call. = FALSE
    )
  }

  is_mv <- is_multivariate(formula)
  if (is_mv && estimator == "lme4") {
    if (is_long_format_multivariate(formula)$is_long) {
      stop(
        "Long-format multivariate formulas require the 'brms' estimator.\n",
        "Use: estimator = 'brms'",
        call. = FALSE
      )
    }
    stop(
      "Multivariate formulas (containing mvbind or set_rescor) require brms or aov estimator.\n",
      "Use: estimator = 'brms' or estimator = 'aov'",
      call. = FALSE
    )
  }

  TRUE
}

#' Detect Facets from a Formula
#'
#' Identifies which variables in the formula are facets (sources of variance)
#' in the generalizability theory sense.
#'
#' @param formula A formula object.
#' @param data A data frame (optional, used for validation).
#' @return A character vector of facet names.
#'
#' @keywords internal
detect_facets <- function(formula, data = NULL) {
  parsed <- parse_g_formula(formula)

  # Get unique facet names from random effects
  facets <- unique(parsed$random_facets)

  # Validate against data if provided
  if (!is.null(data)) {
    missing_facets <- setdiff(facets, names(data))
    if (length(missing_facets) > 0) {
      stop(
        "Facet(s) not found in data: ",
        paste(missing_facets, collapse = ", "),
        call. = FALSE
      )
    }
  }

  facets
}

#' Convert Formula to Estimator-Specific Format
#'
#' Converts a G-study formula to the format required by a specific estimator.
#' For lme4, this removes any brms-specific syntax.
#'
#' @param formula A formula object.
#' @param estimator Character string indicating the target estimator.
#' @return A formula object in the estimator-specific format.
#'
#' @keywords internal
convert_formula <- function(formula, estimator) {
  if (estimator == "lme4") {
    # Check if formula is a brmsformula
    if (inherits(formula, "brmsformula")) {
      # Extract the base formula
      formula <- formula$formula
    }

    # Check for multivariate syntax and warn
    if (is_multivariate(formula)) {
      warning(
        "Multivariate formulas cannot be converted to lme4 format. ",
        "Using brms estimator instead.",
        call. = FALSE
      )
    }
  }

  formula
}

#' Extract Facet Names from Formula or Variance Components
#'
#' Extracts the names of facets from either a formula or variance components tibble.
#'
#' @param formula Model formula (optional).
#' @param vc Variance components tibble (optional).
#' @return Character vector of facet names.
#'
#' @keywords internal
extract_facets <- function(formula = NULL, vc = NULL) {
  facets <- character()

  # Try to extract from formula first
  if (!is.null(formula)) {
    parsed <- parse_g_formula(formula)
    facets <- parsed$random_facets
  }

  # If no facets from formula, try variance components
  if (length(facets) == 0 && !is.null(vc)) {
    if ("facet" %in% names(vc)) {
      facets <- unique(vc$facet)
      facets <- facets[facets != "Residual" & facets != ""]
    } else if ("component" %in% names(vc)) {
      facets <- unique(vc$component)
      facets <- facets[facets != "Residual" & facets != ""]
    }
  }

  unique(facets)
}

#' Extract Facet Specifications Preserving User's Order
#'
#' Extracts facet specifications as the user specified them (e.g., "Rater:Task"
#' vs "Task:Rater"), preserving the original order.
#'
#' @param formula A formula object.
#' @return Character vector of facet specifications in user-specified order.
#'
#' @keywords internal
extract_facet_specs <- function(formula = NULL) {
  if (is.null(formula)) {
    return(character())
  }

  parsed <- parse_g_formula(formula)
  parsed$random_facet_specs
}

#' Extract Response Variable Names from Formula
#'
#' Extracts the names of response (dependent) variables from a formula.
#' Works for both univariate and multivariate (brms mvbind) formulas.
#'
#' @param formula A formula or brmsformula object.
#' @return Character vector of response variable names. For univariate formulas,
#' returns a single name. For multivariate formulas, returns all response names.
#'
#' @keywords internal
extract_response_names <- function(formula) {
  if (inherits(formula, "mvbrmsformula") && !is.null(formula$responses)) {
    return(formula$responses)
  }

  # Collapse: deparse() wraps long calls across multiple elements, which would
  # make the mvbind() regex below fail to match and silently fall back to the
  # placeholder name "response".
  formula_char <- paste(deparse(formula), collapse = " ")

  if (is_multivariate(formula)) {
    resp_names <- character()

    mvbind_match <- regmatches(formula_char, regexpr("mvbind\\s*\\([^)]+\\)", formula_char))
    if (length(mvbind_match) > 0) {
      resp_str <- sub("mvbind\\s*\\(", "", mvbind_match)
      resp_str <- sub("\\)\\s*$", "", resp_str)
      resp_names <- unlist(strsplit(resp_str, "\\s*,\\s*"))
      resp_names <- trimws(resp_names)
    }

    if (length(resp_names) == 0 && inherits(formula, c("brmsformula", "bform"))) {
      if (!is.null(formula$resp) && nzchar(formula$resp)) {
        resp_names <- formula$resp
      } else if (!is.null(formula$formula)) {
        resp_names <- all.vars(formula$formula, max.names = 1)
      }
    }

    if (length(resp_names) == 0) {
      resp_names <- "response"
    }

    return(resp_names)
  } else {
    if (inherits(formula, c("brmsformula", "bform"))) {
      if (!is.null(formula$resp) && nzchar(formula$resp)) {
        return(formula$resp)
      }
      if (!is.null(formula$formula)) {
        all_vars <- all.vars(formula$formula, max.names = 1)
        if (length(all_vars) > 0) {
          return(all_vars[1])
        }
      }
    }

    all_vars <- all.vars(formula)
    if (length(all_vars) > 0) {
      return(all_vars[1])
    }
    return("response")
  }
}

#' Detect Long-Format Multivariate Models
#'
#' Checks if a brms formula represents a long-format multivariate model,
#' characterized by an auxiliary sigma formula and dimension variable in random effects.
#'
#' @param formula A formula or brmsformula object.
#' @return A list with:
#' \itemize{
#' \item is_long: Logical indicating if this is a long-format multivariate model
#' \item dimension_var: Character name of the dimension variable, or NULL
#' }
#'
#' @keywords internal
is_long_format_multivariate <- function(formula) {
  if (!inherits(formula, "brmsformula") && !inherits(formula, "bform")) {
    return(list(is_long = FALSE, dimension_var = NULL))
  }

  has_sigma <- FALSE
  sigma_formula <- NULL
  if (!is.null(formula$pforms) && !is.null(formula$pforms$sigma)) {
    has_sigma <- TRUE
    sigma_formula <- formula$pforms$sigma
  } else if (!is.null(formula$auxiliary) && !is.null(formula$auxiliary$formulas$sigma)) {
    has_sigma <- TRUE
    sigma_formula <- formula$auxiliary$formulas$sigma
  }

  if (!has_sigma) {
    return(list(is_long = FALSE, dimension_var = NULL))
  }

  dimension_vars <- all.vars(sigma_formula)
  dimension_vars <- dimension_vars[dimension_vars != "sigma"]
  if (length(dimension_vars) == 0) {
    return(list(is_long = FALSE, dimension_var = NULL))
  }
  dimension_var <- dimension_vars[1]

  formula_char <- paste(deparse(formula$formula), collapse = " ")
  pattern <- paste0("0\\s*\\+\\s*", dimension_var, "\\s*\\|")
  has_in_random <- grepl(pattern, formula_char)

  if (!has_in_random) {
    return(list(is_long = FALSE, dimension_var = NULL))
  }

  list(is_long = TRUE, dimension_var = dimension_var)
}

#' Parse Residual Facets from Formula
#'
#' Determines which facets make up the residual (lowest-level) variance component
#' based on the formula and data structure. The residual is typically the interaction
#' of all non-nested facets.
#'
#' @param formula A formula object with lme4-style random effects (e.g., `score ~ (1|p) + (1|i:d)`).
#' @param data Optional data frame to detect actual nesting patterns from the data.
#' If NULL, assumes all facets are crossed (most conservative).
#'
#' @return A character string representing the facets that make up the residual,
#' with facets separated by colons (e.g., `"p:i:d"`).
#'
#' @details
#' The function determines the residual composition by:
#' \enumerate{
#' \item Parsing the formula to extract all unique facets from random effects
#' \item If `data` is provided, detecting which facets are nested within others
#' \item Returning the interaction of all non-nested (crossed) facets
#' }
#'
#' ## Nesting Detection
#' When `data` is provided, the function analyzes the actual data structure to
#' determine if facets appearing in interaction terms (like `i:d`) are nested
#' or crossed:
#' \itemize{
#' \item **Nested**: If each level of `i` appears with only one level of `d`,
#' then `i` is nested in `d`. The nested facet is absorbed and the residual
#' excludes the nesting facet (e.g., residual = `"p:i"` instead of `"p:i:d"`).
#' \item **Crossed**: If levels of `i` appear with multiple levels of `d`,
#' the facets are crossed. The residual includes all facets (e.g., `"p:i:d"`).
#' }
#'
#' @examples
#' \dontrun{
#' # Fully crossed design: p, i, d all crossed with each other
#' f1 <- score ~ (1 | p) + (1 | i) + (1 | d)
#' parse_residual_facets(f1) # Returns "p:i:d"
#'
#' # With nested data: i nested in d
#' nested_data <- data.frame(
#'   score = rnorm(100),
#'   p = factor(rep(1:10, 10)),
#'   i = factor(rep(1:5, each = 20)), # i levels repeat within d
#'   d = factor(rep(1:2, each = 50))
#' )
#' f2 <- score ~ (1 | p) + (1 | i:d) + (1 | d)
#' parse_residual_facets(f2, nested_data) # May return "p:i" if i nested in d
#' }
#'
#' @seealso
#' \code{\link{detect_crossing_patterns_from_data}} for the underlying nesting detection
#' \code{\link{parse_g_formula}} for parsing formula structure
#'
#' @keywords internal
parse_residual_facets <- function(formula, data = NULL, nested = NULL) {
  parsed <- parse_g_formula(formula)
  facet_specs <- parsed$random_facet_specs

  if (length(facet_specs) == 0) {
    return("")
  }

  base_facets <- unique(parsed$random_facets)

  if (length(base_facets) == 1) {
    return(base_facets[1])
  }

  if (is.null(data)) {
    return(paste(base_facets, collapse = ":"))
  }

  base_facets <- base_facets[base_facets %in% names(data)]
  if (length(base_facets) == 0) {
    return("")
  }
  if (length(base_facets) == 1) {
    return(base_facets[1])
  }

  nesting_info <- detect_nesting_patterns(data, base_facets)
  if (!is.null(nested) && length(nested) > 0) {
    nesting_info <- override_nesting_detection(nesting_info, nested, base_facets)
  }

  nesting_facets <- unique(vapply(
    nesting_info,
    function(rel) rel$nesting_facet,
    character(1)
  ))
  residual_facets <- base_facets[!base_facets %in% nesting_facets]

  if (length(residual_facets) == 0) {
    return(paste(base_facets, collapse = ":"))
  }

  paste(residual_facets, collapse = ":")
}

validate_interaction_levels <- function(formula, data, estimator = "lme4") {
  if (estimator != "lme4") {
    return(invisible(NULL))
  }

  parsed <- parse_g_formula(formula)
  facet_specs <- parsed$random_facet_specs
  n_obs <- nrow(data)

  problematic_terms <- character()
  problematic_levels <- integer()
  problematic_max_possible <- integer()

  for (spec in facet_specs) {
    if (grepl(":", spec)) {
      facet_names <- trimws(strsplit(spec, ":")[[1]])
      facet_names <- facet_names[facet_names %in% names(data)]

      if (length(facet_names) > 0) {
        n_levels_per_facet <- sapply(facet_names, function(fn) {
          length(unique(data[[fn]]))
        })
        max_possible_levels <- prod(n_levels_per_facet)

        interaction_var <- interaction(data[facet_names], drop = TRUE)
        actual_levels <- length(levels(interaction_var))

        if (actual_levels >= n_obs) {
          problematic_terms <- c(problematic_terms, spec)
          problematic_levels <- c(problematic_levels, actual_levels)
          problematic_max_possible <- c(problematic_max_possible, max_possible_levels)
        }
      }
    }
  }

  if (length(problematic_terms) > 0) {
    term_details <- paste0(
      " - ", problematic_terms, ": ", problematic_levels, " levels (",
      n_obs, " observations)"
    )
    stop(
      "Interaction term(s) have as many or more levels than observations, ",
      "making them confounded with the residual:\n",
      paste(term_details, collapse = "\n"), "\n\n",
      "This occurs when an interaction has a unique combination for each observation, ",
      "meaning the interaction variance cannot be distinguished from residual variance.\n\n",
      "Solutions:\n",
      " 1. Remove the problematic interaction term from your model\n",
      " 2. Use estimator = \"aov\" for ANOVA-based estimation which handles this differently\n",
      " 3. Use estimator = \"brms\" for Bayesian estimation\n\n",
      "Note: In a fully crossed design where all facets are crossed with each other, ",
      "the highest-order interaction is typically confounded with the residual and should not be included.",
      call. = FALSE
    )
  }

  invisible(NULL)
}

#' Check Multivariate Design Balance
#'
#' Detects and reports unbalanced designs in wide-format multivariate models.
#' An unbalanced design occurs when facet levels differ across dimensions
#' after missing value handling.
#'
#' @param formula A formula object (potentially brmsformula or mvbrmsformula).
#' @param data Data frame containing the variables.
#' @param is_long_format Logical indicating if this is a long-format model.
#' @param unbalanced Logical indicating whether unbalanced estimation is enabled.
#' When TRUE, warnings are suppressed and an informational message is provided.
#'
#' @return A list with:
#' \itemize{
#' \item is_balanced: TRUE if no missing values OR missing values with consistent levels
#' \item has_missing: TRUE if any missing values in response variables
#' \item has_different_levels: TRUE if facet levels differ across dimensions
#' \item is_genuine_missing: TRUE if missing values present but levels consistent
#' \item n_original: Original number of observations
#' \item n_complete: Number of complete cases
#' \item n_removed: Number of rows removed
#' \item dimensions: Dimension/response names
#' \item facet_levels_per_dim: Named list of facet levels per dimension
#' \item warning_message: Warning message for unbalanced design (or NULL)
#' \item info_message: Informational message for genuine missing (or NULL)
#' }
#'
#' @keywords internal
check_multivariate_balance <- function(formula, data, is_long_format = FALSE, unbalanced = FALSE) {
  if (is_long_format) {
    return(list(
      is_balanced = TRUE,
      has_missing = FALSE,
      has_different_levels = FALSE,
      is_genuine_missing = FALSE,
      n_original = nrow(data),
      n_complete = nrow(data),
      n_removed = 0,
      dimensions = character(),
      facet_levels_per_dim = list(),
      warning_message = NULL,
      info_message = NULL
    ))
  }

  dimensions <- extract_response_names(formula)

  if (length(dimensions) <= 1) {
    return(list(
      is_balanced = TRUE,
      has_missing = FALSE,
      has_different_levels = FALSE,
      is_genuine_missing = FALSE,
      n_original = nrow(data),
      n_complete = nrow(data),
      n_removed = 0,
      dimensions = dimensions,
      facet_levels_per_dim = list(),
      warning_message = NULL,
      info_message = NULL
    ))
  }

  n_original <- nrow(data)

  missing_per_dim <- sapply(dimensions, function(d) {
    sum(is.na(data[[d]]))
  })
  has_missing <- any(missing_per_dim > 0)

  complete_cases_idx <- complete.cases(data[, dimensions, drop = FALSE])
  n_complete <- sum(complete_cases_idx)
  n_removed <- n_original - n_complete

  parsed <- parse_g_formula(formula)
  facets <- unique(parsed$random_facets)
  facets <- facets[facets %in% names(data)]

  facet_levels_per_dim <- list()
  for (dim in dimensions) {
    dim_data <- data[!is.na(data[[dim]]), , drop = FALSE]
    facet_levels_per_dim[[dim]] <- sapply(facets, function(f) {
      length(unique(dim_data[[f]]))
    }, USE.NAMES = TRUE)
  }

  has_different_levels <- FALSE
  different_facets <- character()

  if (length(facets) > 0 && length(dimensions) > 1) {
    for (f in facets) {
      levels_per_dim <- sapply(dimensions, function(d) {
        facet_levels_per_dim[[d]][f]
      })
      if (length(unique(levels_per_dim)) > 1) {
        has_different_levels <- TRUE
        different_facets <- c(different_facets, f)
      }
    }
  }

  is_genuine_missing <- has_missing && !has_different_levels

  is_balanced <- !has_different_levels

  warning_message <- NULL
  info_message <- NULL

  if (has_different_levels) {
    level_details <- character()
    for (f in different_facets) {
      levels_str <- paste(sapply(dimensions, function(d) {
        paste0(facet_levels_per_dim[[d]][f], " (", d, ")")
      }), collapse = ", ")
      level_details <- c(level_details, paste0(" - ", f, ": ", levels_str))
    }

    if (unbalanced) {
      info_message <- paste0(
        "Unbalanced multivariate estimation enabled.\n\n",
        "Each dimension will be analyzed with its available data using Henderson's Method III.\n",
        "Correlations will be computed using pairwise complete cases.\n\n",
        "Dimensions and observations:\n",
        paste(sapply(dimensions, function(d) {
          paste0(" - ", d, ": ", sum(!is.na(data[[d]])), " observations")
        }), collapse = "\n")
      )
    } else {
      warning_message <- paste0(
        "Unbalanced multivariate design detected.\n\n",
        "The following facets have different numbers of levels across dimensions:\n",
        paste(level_details, collapse = "\n"), "\n\n",
        "Sparse data have been treated as missing values and removed before analysis.\n",
        "To preserve all observations, use long-format specification with bf():\n\n",
        " bf(Score ~ 0 + Dimension + (0+Dimension|Facet) + ..., \n",
        " sigma ~ 0 + Dimension)\n\n",
        "See ?gstudy for long-format multivariate examples."
      )
    }
  } else if (has_missing) {
    info_message <- paste0(
      "Missing values detected in response variables.\n\n",
      " - Original observations: ", n_original, "\n",
      " - Complete cases used: ", n_complete, " (", n_removed, " rows removed)\n\n",
      "Facet levels remain consistent across all dimensions."
    )
  }

  list(
    is_balanced = is_balanced,
    has_missing = has_missing,
    has_different_levels = has_different_levels,
    is_genuine_missing = is_genuine_missing,
    n_original = n_original,
    n_complete = n_complete,
    n_removed = n_removed,
    dimensions = dimensions,
    facet_levels_per_dim = facet_levels_per_dim,
    warning_message = warning_message,
    info_message = info_message
  )
}
