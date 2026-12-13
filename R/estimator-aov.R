#' ANOVA-based Estimation Estimator for G-Studies
#'
#' Functions to fit G-study models using the method of moments (ANOVA-based
#' variance component estimation). This is an internal estimator used by [gstudy()].
#'
#' @name aov-estimator
#' @keywords internal
NULL

#' ANOVA-based Estimation Fit Object
#'
#' An object representing a G-study model fitted using the method of moments.
#'
#' @format A list with class "aovfit" containing:
#' \describe{
#'   \item{formula}{The model formula}
#'   \item{data}{The data frame}
#'   \item{aov_model}{The aov model object}
#'   \item{anova_results}{List of ANOVA results per stratum}
#'   \item{variance_components}{Tibble of estimated variance components}
#'   \item{response}{Name of the response variable}
#'   \item{random_facets}{Character vector of facet names}
#' }
#'
#' @examples
#' \dontrun{
#' data <- data.frame(
#'   score = rnorm(100),
#'   person = factor(rep(1:20, each = 5)),
#'   item = factor(rep(1:5, times = 20))
#' )
#' fit <- fit_aov(score ~ (1 | person) + (1 | item), data)
#' summary(fit)
#' }
#'
#' @name aovfit
#' @rdname aovfit
NULL

#' Fit a Model Using ANOVA-based Estimation
#'
#' Fits a mixed effects model using the method of moments (ANOVA-based)
#' variance component estimation. Works best with balanced designs.
#'
#' Variance components are estimated via Henderson's Method I (the ANOVA
#' method of moments). The system of Expected Mean Square (EMS) equations
#' is built from the design's nesting/crossing structure and solved
#' bottom-up: residual first, then higher-order interactions, then main
#' effects. Each subsequent variance component is computed by substituting
#' the already-estimated lower-order components into its EMS equation.
#' For nested designs such as the `brennan` p x t x (r:t) example this
#' reproduces Brennan (2001, ch. 2) AOM variance components to 4 d.p.
#' (Task = 0.3252, Rater:Task = 0.6475).
#'
#' @param formula A formula for the model (lme4 style), e.g., `y ~ (1 | facet1) + (1 | facet2)`.
#' @param data A data frame containing the variables in the formula.
#' @param unbalanced Logical. If TRUE, enables unbalanced multivariate estimation
#' using Henderson's Method III. Each dimension is analyzed with its available data.
#' Default is FALSE.
#' @param nested Optional named list overriding auto-detected nesting
#'   relationships (e.g., `list(Rater = "Task")` to override the
#'   "Rater is nested in Task" detection for the `brennan` dataset).
#' @param conf_level Numeric confidence level in (0, 1) for correlation intervals (default 0.95).
#' @param ... Additional arguments (currently unused).
#' @return An object of class "aovfit" containing:
#'   \item{formula}{The formula used}
#'   \item{data}{The data}
#'   \item{aov_model}{The aov model object}
#'   \item{anova_results}{The ANOVA results for each random effect}
#'   \item{variance_components}{The estimated variance components as a tibble}
#'   \item{response}{Name of the response variable}
#'   \item{random_facets}{Character vector of random effect facet names}
#'
#' @examples
#' \dontrun{
#' data <- data.frame(
#'   score = rnorm(100),
#'   person = factor(rep(1:20, each = 5)),
#'   item = factor(rep(1:5, times = 20))
#' )
#' fit_aov(score ~ (1 | person) + (1 | item), data)
#' }
#'
#' @export
#' @rdname fit_aov
fit_aov <- function(formula, data, unbalanced = FALSE, nested = NULL, conf_level = 0.95, ...) {
  # Check if formula is multivariate
  if (is_multivariate(formula)) {
    return(fit_aov_multivariate(formula, data,
      unbalanced = unbalanced,
      nested = nested,
      conf_level = conf_level, ...
    ))
  }

  # Parse the formula
  parsed <- parse_g_formula(formula)
  response <- parsed$response
  random_terms <- parsed$random
  random_facets <- parsed$random_facets
  random_facet_specs <- parsed$random_facet_specs

  # Check that we have random effects
  if (length(random_terms) == 0) {
    stop("Method of moments requires at least one random effect term.",
      call. = FALSE
    )
  }

  # Ensure all random facets are treated as categorical factors in aov(),
  # never as 1-df numeric covariates.
  data <- coerce_aov_facets_to_factor(data, random_facets)

  # Adapt the aov Error() strata for nested facets (e.g. Rater nested in Task
  # in the brennan dataset). The "Error() model is singular" warning that aov()
  # raises for these designs is spurious - the variance components are still
  # computed correctly - and is suppressed here.
  adapted <- adapt_aov_formula(formula, data, nested = nested)
  aov_formula <- adapted$aov_formula
  name_mapping <- adapted$name_mapping
  # Use the (possibly rewritten) facet specs from adapt_aov_formula so the
  # EMS solver sees "Rater:Task" (matching aov's ANOVA source names) rather
  # than the user-supplied "Rater" form. The user-visible component name is
  # restored via name_mapping below.
  random_facet_specs <- adapted$random_facet_specs

  aov_model <- tryCatch(
    {
      suppressWarnings(stats::aov(as.formula(aov_formula), data = data))
    },
    error = function(e) {
      stop("Error fitting model with method of moments: ", e$message,
        call. = FALSE
      )
    }
  )

  # Extract variance components from the aovlist object
  anova_results <- extract_anova_from_aovlist(aov_model, random_facets)

  # Compute variance components from ANOVA results, applying the
  # rewrites from adapt_aov_formula() so the user-supplied component
  # names are preserved (e.g. "Rater" instead of "Rater:Task").
  vc <- compute_aov_vc_from_results(
    anova_results, data, response, random_facets, random_facet_specs,
    name_mapping = name_mapping
  )

  # Create the aovfit object
  result <- structure(
    list(
      formula = formula,
      data = data,
      aov_model = aov_model,
      anova_results = anova_results,
      variance_components = vc,
      response = response,
      random_facets = random_facets,
      random_facet_specs = random_facet_specs,
      aov_name_mapping = name_mapping
    ),
    class = "aovfit"
  )

  result
}

#' Coerce Random Facet Columns to Factors for aov()
#'
#' @keywords internal
coerce_aov_facets_to_factor <- function(data, facet_names) {
  facets <- unique(facet_names)
  for (f in facets) {
    if (f %in% names(data) && !is.factor(data[[f]])) {
      data[[f]] <- factor(data[[f]])
    }
  }
  data
}

#' Build aov Formula from lme4-style Formula
#'
#' @keywords internal
build_aov_formula <- function(formula, data = NULL) {
  is_mv <- is_multivariate(formula)
  parsed <- parse_g_formula(formula)
  facets <- parsed$random_facet_specs

  response <- if (is_mv) {
    "RESPONSE_PLACEHOLDER"
  } else {
    parsed$response
  }

  if (length(facets) == 0) {
    return(paste(deparse(formula), collapse = " "))
  }

  # Build aov formula: y ~ facet1 + facet2 + ... + Error(strata)
  # For mixed nested/crossed designs, use additive Error terms
  # The crossing detection is handled in compute_n_effective, not here.
  #
  # Sort the Error() strata canonically (by alphabetized facet-set key) so the
  # resulting aov decomposition is identical regardless of the order in which
  # the user wrote the random-effect terms. This makes the variance-components
  # output invariant to whether the user wrote (1 | Rater) or (1 | Rater:Task)
  # for a nested factor, and to swaps like (1 | A) + (1 | B) vs (1 | B) + (1 | A).
  sort_facet_spec <- function(spec) {
    paste(sort(unlist(strsplit(spec, ":"))), collapse = ":")
  }
  ordered_keys <- vapply(facets, sort_facet_spec, character(1))
  ordered_facets <- facets[order(ordered_keys, facets)]

  if (length(ordered_facets) == 1) {
    aov_formula <- paste(response, "~", ordered_facets[1],
                         "+ Error(", ordered_facets[1], ")")
  } else {
    error_strata <- paste(ordered_facets, collapse = " + ")
    aov_formula <- paste(
      response, "~", paste(ordered_facets, collapse = " + "),
      "+ Error(", error_strata, ")"
    )
  }

  aov_formula
}

#' Adapt aov Formula for the Method-of-Moments Estimator
#'
#' Inspects the formula and data to detect facets that are nested within other
#' facets in the data, and rewrites the aov Error() strata so the canonical
#' G-study specification works without spurious rank-deficiency warnings. This
#' is only used by the aov estimator; lme4 and brms are unaffected.
#'
#' Behaviour:
#' * Parses the formula with [parse_g_formula()] to obtain the user-supplied
#'   random-effect specifications.
#' * Calls [detect_nesting_patterns()] (in R/sample-sizes.R) to find facets
#'   that are nested in other facets in the data. The user may override
#'   auto-detection by passing `nested` (the same argument accepted by
#'   [gstudy()]).
#' * For each detected nested pair (A nested in B):
#'   - If the user wrote the explicit nested form `A:B` in the formula, the
#'     helper leaves the spec alone and records the identity mapping
#'     `A:B -> A:B` so downstream code can label the variance component.
#'   - If the user wrote the un-nested main effect `A` (the canonical
#'     G-study shorthand for the A-within-B effect when labels are already
#'     unique within B), the helper substitutes `A` with `A:B` in the
#'     Error() term and records the mapping `A:B -> A` so the variance
#'     component is labelled with the user-supplied name even though the
#'     Error() decomposition uses the nested form.
#' * Returns the rewritten aov formula string and a name mapping that
#'   [compute_aov_vc_from_results()] applies to the resulting ANOVA table.
#'
#' Any `Error() model is singular` warning from [aov()] is suppressed by
#' the caller; for these designs the warning is spurious — the variance
#' components are still computed correctly, matching lme4 to several
#' decimals.
#'
#' @param formula A formula object.
#' @param data A data frame.
#' @param nested Optional named list overriding auto-detected nesting
#'   (e.g., `list(Rater = "Task")`).
#' @return A list with components:
#'   \item{aov_formula}{The rewritten aov() formula string.}
#'   \item{name_mapping}{Named list mapping the rewritten ANOVA source name
#'     to the user-supplied component name.}
#'   \item{nested_info}{The (possibly user-overridden) nesting relationships.}
#'   \item{random_facet_specs}{The (possibly rewritten) random-effect specs.}
#' @keywords internal
adapt_aov_formula <- function(formula, data, nested = NULL) {
  parsed <- parse_g_formula(formula)
  random_facets <- parsed$random_facets
  random_facet_specs <- parsed$random_facet_specs

  if (length(random_facets) < 2) {
    return(list(
      aov_formula = build_aov_formula(formula, data),
      name_mapping = list(),
      nested_info = list(),
      random_facet_specs = random_facet_specs
    ))
  }

  all_facets <- unique(random_facets)

  nesting_info <- detect_nesting_patterns(data, all_facets)

  if (!is.null(nested) && length(nested) > 0) {
    nesting_info <- override_nesting_detection(nesting_info, nested, all_facets)
  }

  name_mapping <- list()
  rewritten_specs <- random_facet_specs

  for (key in names(nesting_info)) {
    rel <- nesting_info[[key]]
    nested_facet <- rel$nested_facet
    nesting_facet <- rel$nesting_facet

    if (!nested_facet %in% all_facets || !nesting_facet %in% all_facets) {
      next
    }

    nested_spec <- paste(nested_facet, nesting_facet, sep = ":")
    alt_spec <- paste(nesting_facet, nested_facet, sep = ":")

    if (nested_spec %in% rewritten_specs) {
      name_mapping[[nested_spec]] <- nested_spec
      name_mapping[[alt_spec]] <- nested_spec
      next
    }

    if (alt_spec %in% rewritten_specs) {
      name_mapping[[alt_spec]] <- alt_spec
      name_mapping[[nested_spec]] <- alt_spec
      next
    }

    if (nested_facet %in% rewritten_specs) {
      name_mapping[[nested_spec]] <- nested_facet
      name_mapping[[alt_spec]] <- nested_facet
      rewritten_specs <- rewritten_specs[rewritten_specs != nested_facet]
      rewritten_specs <- c(rewritten_specs, nested_spec)
    }
  }

  rewritten_specs <- unique(rewritten_specs)

  needs_rewrite <- !identical(rewritten_specs, random_facet_specs)

  aov_formula <- if (needs_rewrite) {
    response_char <- if (is_multivariate(formula)) {
      "RESPONSE_PLACEHOLDER"
    } else {
      parsed$response
    }

    random_terms <- paste0(
      "(1|", rewritten_specs, ")",
      collapse = " + "
    )

    synthetic <- paste(response_char, "~", random_terms)
    build_aov_formula(stats::as.formula(synthetic), data)
  } else {
    build_aov_formula(formula, data)
  }

  list(
    aov_formula = aov_formula,
    name_mapping = name_mapping,
    nested_info = nesting_info,
    random_facet_specs = rewritten_specs
  )
}

#' Extract ANOVA Results from aovlist Object
#'
#' @keywords internal
extract_anova_from_aovlist <- function(aov_model, random_facets) {
  # aov with Error() returns an aovlist object
  # Each element corresponds to an error stratum

  results <- list()
  aov_summary <- summary(aov_model)

  # The summary is a list of summary.aovlist objects
  # Each contains a list of anova data.frames
  for (i in seq_along(aov_summary)) {
    # Each element is a list containing anova data.frames
    table_list <- aov_summary[[i]]

    # Extract each data.frame from the list
    for (j in seq_along(table_list)) {
      table_df <- table_list[[j]]

      if (is.data.frame(table_df)) {
        for (k in seq_len(nrow(table_df))) {
          results[[length(results) + 1]] <- list(
            source = trimws(rownames(table_df)[k]),
            df = as.numeric(table_df$Df[k]),
            ss = as.numeric(table_df$"Sum Sq"[k]),
            ms = as.numeric(table_df$"Mean Sq"[k]),
            stratum = paste0("stratum_", i)
          )
        }
      }
    }
  }

  results
}

#' Detect Crossing Patterns Between Facets in Data
#'
#' Analyzes the data to determine if pairs of facets are nested, crossed, or partially crossed.
#' - Nested: each level of A appears with exactly 1 level of B
#' - Crossed: each level of A appears with all levels of B
#' - Partial: some levels appear with 1, others with multiple
#'
#' @param data The data frame
#' @param facet_specs Character vector of facet specifications (e.g., c("Person", "Task", "Rater:Task"))
#' @return List containing:
#'   - pairwise: list of crossing patterns for each facet pair
#'   - facets: list with crossing info for each facet
#'   - pair_counts: number of unique observed pairs for each combination
#'
#' @keywords internal
detect_crossing_patterns_from_data <- function(data, facet_specs) {
  # Extract unique base facets
  base_facets <- unique(unlist(lapply(facet_specs, function(x) {
    strsplit(x, ":")[[1]]
  })))
  base_facets <- base_facets[base_facets %in% names(data)]

  result <- list(
    pairwise = list(),
    facets = list(),
    pair_counts = list()
  )

  # For each pair of facets, analyze crossing pattern
  for (i in seq_along(base_facets)) {
    for (j in seq_along(base_facets)) {
      if (i == j) next

      f_i <- base_facets[i]
      f_j <- base_facets[j]

      if (!(f_i %in% names(data) && f_j %in% names(data))) next

      # Get unique levels
      levels_i <- unique(data[[f_i]])
      levels_j <- unique(data[[f_j]])
      n_i <- length(levels_i)
      n_j <- length(levels_j)

      # Count how many levels of j each level of i appears with
      levels_j_per_i <- sapply(levels_i, function(lvl_i) {
        subset_data <- data[data[[f_i]] == lvl_i, ]
        length(unique(subset_data[[f_j]]))
      })

      # Count unique pairs
      pairs <- paste(data[[f_i]], data[[f_j]], sep = ":")
      n_unique_pairs <- length(unique(pairs))

      # Determine pattern
      min_levels <- min(levels_j_per_i)
      max_levels <- max(levels_j_per_i)

      if (min_levels == 1 && max_levels == 1) {
        pattern <- "nested"
      } else if (min_levels == n_j && max_levels == n_j) {
        pattern <- "crossed"
      } else {
        pattern <- "partial"
      }

      # Store pairwise info
      pair_name <- paste(sort(c(f_i, f_j)), collapse = ":")
      result$pairwise[[pair_name]] <- list(
        facet_a = f_i,
        facet_b = f_j,
        pattern = pattern,
        min_levels = min_levels,
        max_levels = max_levels,
        n_a = n_i,
        n_b = n_j,
        n_unique_pairs = n_unique_pairs
      )

      result$pair_counts[[pair_name]] <- n_unique_pairs
    }
  }

  # Store per-facet info
  for (f in base_facets) {
    result$facets[[f]] <- list(
      nested_in = character(),
      crossed_with = character(),
      partial_with = character()
    )
  }

  # Fill in facet-level info from pairwise
  for (pair_name in names(result$pairwise)) {
    info <- result$pairwise[[pair_name]]
    f_a <- info$facet_a
    f_b <- info$facet_b

    if (info$pattern == "nested") {
      result$facets[[f_a]]$nested_in <- c(result$facets[[f_a]]$nested_in, f_b)
    } else if (info$pattern == "crossed") {
      result$facets[[f_a]]$crossed_with <- c(result$facets[[f_a]]$crossed_with, f_b)
    } else {
      result$facets[[f_a]]$partial_with <- c(result$facets[[f_a]]$partial_with, f_b)
    }
  }

  result
}

#' Compute Effective Sample Size for a Variance Component
#'
#' Calculates the effective n for a given effect, accounting for nested vs crossed designs.
#'
#' @keywords internal
compute_n_effective <- function(source, n_total, facet_n, random_facets, crossing_info) {
  effect_facets <- unlist(strsplit(source, ":"))

  # For 3-way or higher interactions, treat as crossed
  if (length(effect_facets) >= 3) {
    n_effective <- n_total
    for (f in effect_facets) {
      if (f %in% names(facet_n)) {
        n_effective <- n_effective / facet_n[f]
      }
    }
    return(n_effective)
  }

  if (length(effect_facets) == 1 && effect_facets[1] %in% names(facet_n)) {
    # Main effect: n = total / (levels of this facet)
    main_facet <- effect_facets[1]
    n_effective <- n_total / facet_n[main_facet]
    return(n_effective)
  } else if (length(effect_facets) == 2) {
    # 2-way interaction: need to determine if nested, crossed, or partial
    f_a <- effect_facets[1]
    f_b <- effect_facets[2]

    # Look up crossing pattern
    pair_name <- paste(sort(c(f_a, f_b)), collapse = ":")

    if (!is.null(crossing_info$pairwise[[pair_name]])) {
      pattern_info <- crossing_info$pairwise[[pair_name]]
      pattern <- pattern_info$pattern
      n_unique_pairs <- pattern_info$n_unique_pairs

      if (pattern == "nested") {
        # For nested: n_eff = n_unique_pairs (number of "container" levels)
        # Actually for nested, the n_eff should be the number of observations
        # at the "between" level, which is n_total / n_unique_pairs
        n_effective <- n_total / n_unique_pairs
        return(n_effective)
      } else if (pattern == "crossed") {
        # For crossed: n_eff = n_total / (n_A * n_B)
        n_effective <- n_total / (facet_n[f_a] * facet_n[f_b])
        return(n_effective)
      } else if (pattern == "partial") {
        # For partially crossed: n_eff = n_total / n_unique_pairs
        n_effective <- n_total / n_unique_pairs
        return(n_effective)
      }
    }

    # Fallback: treat as crossed
    n_effective <- n_total
    for (f in effect_facets) {
      if (f %in% names(facet_n)) {
        n_effective <- n_effective / facet_n[f]
      }
    }
    return(n_effective)
  }

  1
}

#' Compute Variance Components from ANOVA Results
#'
#' @param anova_results List of ANOVA results per stratum.
#' @param data The data frame used to fit the model.
#' @param response Name of the response variable.
#' @param random_facets Character vector of individual facet names from
#'   random effects.
#' @param random_facet_specs Character vector of facet specifications as user
#'   specified (e.g., "Rater:Task").
#' @param name_mapping Optional named list mapping rewritten ANOVA source
#'   names (e.g. "Rater:Task") to user-supplied component names
#'   (e.g. "Rater"), as produced by [adapt_aov_formula()].
#'
#' @details Variance components are estimated via Henderson's Method I
#' (ANOVA method of moments). The system of Expected Mean Square equations
#' is solved bottom-up: residual first, then higher-order interactions, then
#' main effects. Each subsequent variance component is computed by
#' substituting the already-estimated lower-order components into its EMS
#' equation. This reproduces Brennan (2001, ch. 2) AOM for nested designs
#' such as the `brennan` p x t x (r:t) example, giving Task = 0.3252 and
#' Rater:Task = 0.6476 (matching Brennan's published values to 4 d.p.).
#'
#' @keywords internal
compute_aov_vc_from_results <- function(anova_results, data, response,
                                         random_facets,
                                         random_facet_specs = NULL,
                                         name_mapping = NULL) {
  if (length(anova_results) == 0) {
    stop("No ANOVA results to extract variance components from", call. = FALSE)
  }

  results <- list()
  n_total <- nrow(data)

  # If random_facet_specs is NULL, use random_facets
  if (is.null(random_facet_specs)) {
    random_facet_specs <- random_facets
  }

  # Build mapping from ANOVA source names (aov alphabetizes interactions) to
  # user-specified component names. Merge user-overridden name_mapping
  # (from adapt_aov_formula) on top so a user-supplied component name like
  # "Rater" is preserved even when the Error() term was rewritten to
  # "Rater:Task".
  facet_name_mapping <- build_facet_name_mapping(random_facet_specs, anova_results)
  if (!is.null(name_mapping) && length(name_mapping) > 0) {
    for (aov_source in names(name_mapping)) {
      facet_name_mapping[[aov_source]] <- name_mapping[[aov_source]]
    }
  }

  # EMS-based bottom-up solver: builds the coefficient matrix and solves
  # the system while tracking exact linear-combination MS weights for
  # multi-term Satterthwaite degrees of freedom.
  ems_obj <- build_ems_coef_matrix(anova_results, data, random_facet_specs)
  solved <- solve_ems_bottom_up(ems_obj, clip_zero = TRUE, return_weights = TRUE)
  var_values <- solved$values
  ms_weights <- solved$ms_weights

  all_ms_vec <- c(stats::setNames(ems_obj$ms_vec, ems_obj$sources), Residual = ems_obj$residual_ms)
  all_df_vec <- c(stats::setNames(ems_obj$df_vec, ems_obj$sources), Residual = ems_obj$residual_df)

  # Get residual MS, df (within-cell error).
  resid_item <- find_residual_item(anova_results)

  # Build the variance-components tibble by walking the EMS rows in aov order.
  # For each ANOVA source, the "self" component is the user-spec whose facet set
  # equals the source's facet set. Use that component's variance.
  src_to_self_comp <- function(source) {
    s_facets <- sort(unlist(strsplit(source, ":")))
    for (spec in ems_obj$components) {
      fs <- sort(unlist(strsplit(spec, ":")))
      if (identical(fs, s_facets)) return(spec)
    }
    NA_character_
  }

  for (i in seq_along(ems_obj$sources)) {
    src <- ems_obj$sources[i]
    spec <- src_to_self_comp(src)
    if (is.na(spec)) next
    user_source <- if (!is.null(facet_name_mapping[[src]])) {
      facet_name_mapping[[src]]
    } else {
      spec
    }

    ms <- ems_obj$ms_vec[i]
    df <- ems_obj$df_vec[i]
    var_est <- var_values[spec]

    type <- if (grepl(":", spec)) "interaction" else "main"

    # Effective sample size (kept for backwards compatibility / vc reporting):
    # n_effective = (total obs) / n_obs_per_self_cell = number of self cells.
    all_facet_names <- unique(c(random_facets,
                                unlist(strsplit(random_facet_specs, ":"))))
    facet_n <- sapply(all_facet_names, function(f) {
      if (f %in% names(data)) length(unique(data[[f]])) else NA
    })
    crossing_info <- detect_crossing_patterns_from_data(data, random_facet_specs)
    n_effective <- tryCatch(
      compute_n_effective(src, n_total, facet_n, random_facets, crossing_info),
      error = function(e) 1
    )

    # Effective residual MS (sum of all other components substituted into this EMS row)
    coef_row <- ems_obj$coef_matrix[i, , drop = TRUE]
    other_coefs <- coef_row[names(coef_row) != spec]
    other_comps <- var_values[names(other_coefs)]
    resid_ms_eff <- as.numeric(sum(other_coefs * other_comps))
    if (is.na(resid_ms_eff) || resid_ms_eff < 0) resid_ms_eff <- 0

    # Multi-term Satterthwaite approximate df using exact EMS MS linear-combination weights:
    # df_Satt = (var_est)^2 / sum_k ((a_k * MS_k)^2 / df_k)
    w_comp <- ms_weights[spec, ]
    nonzero <- which(
      abs(w_comp) > 1e-12 &
        is.finite(all_ms_vec) &
        is.finite(all_df_vec) &
        all_df_vec > 0
    )
    if (var_est > 0 && length(nonzero) > 0) {
      terms_ms <- w_comp[nonzero] * all_ms_vec[nonzero]
      num <- var_est^2
      denom <- sum((terms_ms^2) / all_df_vec[nonzero])
      approx_df <- if (is.finite(denom) && denom > 0) max(num / denom, 1) else df
    } else {
      approx_df <- df
    }

    results[[length(results) + 1]] <- data.frame(
      component = user_source,
      facet = user_source,
      type = type,
      var = var_est,
      df = df,
      ms = ms,
      resid_ms = resid_ms_eff,
      n_eff = n_effective,
      approx_df = approx_df,
      stringsAsFactors = FALSE
    )
  }

  # Add residual variance
  if (!is.null(resid_item)) {
    results[[length(results) + 1]] <- data.frame(
      component = "Residual",
      facet = "Residual",
      type = "residual",
      var = resid_item$ms,
      df = resid_item$df,
      ms = resid_item$ms,
      resid_ms = resid_item$ms,
      n_eff = 1,
      approx_df = resid_item$df,
      stringsAsFactors = FALSE
    )
  }

  vc_df <- do.call(rbind, results)
  vc_tibble <- tibble::as_tibble(vc_df)

  total_var <- sum(vc_tibble$var, na.rm = TRUE)
  vc_tibble$pct <- (vc_tibble$var / total_var) * 100

  vc_tibble
}

#' Build Mapping from ANOVA Source Names to User-Specified Names
#'
#' @keywords internal
build_facet_name_mapping <- function(random_facet_specs, anova_results) {
  mapping <- list()

  anova_sources <- vapply(anova_results, function(x) x$source, character(1))
  source_keys <- vapply(anova_sources, function(s) {
    paste(sort(trimws(strsplit(s, ":")[[1]])), collapse = ":")
  }, character(1))

  for (spec in random_facet_specs) {
    if (grepl(":", spec)) {
      spec_key <- paste(sort(trimws(strsplit(spec, ":")[[1]])), collapse = ":")
      idx <- which(source_keys == spec_key)
      if (length(idx) > 0) {
        mapping[[anova_sources[idx[1]]]] <- spec
      }
    }
  }

  mapping
}

#' Build Residual MS/DF Mapping for Each Source
#'
#' Builds a mapping from each ANOVA source to the appropriate residual MS and df,
#' using stratum information to select the correct residual when multiple strata
#' contain "Residuals" entries (common in nested and crossed designs with Error() terms).
#'
#' @keywords internal
build_source_resid_map <- function(anova_results) {
  sources <- sapply(anova_results, function(x) x$source)
  strata <- sapply(anova_results, function(x) x$stratum)
  unique_strata <- unique(strata[!is.na(strata)])

  # Get all non-Intercept, non-Residuals sources
  effect_idx <- which(sources != "Intercept" & sources != "Residuals")
  effect_sources <- sources[effect_idx]

  # Collect Residuals entries with their strata
  resid_idx <- which(sources == "Residuals")
  resid_strata <- strata[resid_idx]
  resid_ms_vals <- sapply(resid_idx, function(i) anova_results[[i]]$ms)
  resid_df_vals <- sapply(resid_idx, function(i) anova_results[[i]]$df)

  # Build a list of interaction sources (non-main effects) with their MS and strata
  interaction_sources <- effect_sources[grepl(":", effect_sources)]

  resid_map <- list()
  resid_df_map <- list()

  for (src in effect_sources) {
    src_stratum <- strata[which(sources == src)[1]]
    src_facets <- unlist(strsplit(src, ":"))

    # Step 1: look for a higher-order interaction containing this source
    best_match <- NULL
    best_len <- Inf

    for (other in interaction_sources) {
      if (other == src) next
      other_facets <- unlist(strsplit(other, ":"))
      if (all(src_facets %in% other_facets) && length(other_facets) > length(src_facets)) {
        if (length(other_facets) < best_len) {
          best_match <- other
          best_len <- length(other_facets)
        }
      }
    }

    if (!is.null(best_match)) {
      for (item in anova_results) {
        if (item$source == best_match) {
          resid_map[[src]] <- item$ms
          resid_df_map[[src]] <- item$df
          break
        }
      }
    }

    if (!is.null(resid_map[[src]])) next

    # Step 2: no interaction found; pick Residuals from the appropriate stratum.
    # The correct residual is from a stratum "below" this source's stratum.
    # If only one Residuals exists, use it. If multiple exist, prefer the one
    # from the last (innermost) stratum, which represents the within-cell error.
    if (length(resid_idx) == 0) {
      resid_map[[src]] <- 0
      resid_df_map[[src]] <- 1
    } else if (length(resid_idx) == 1) {
      resid_map[[src]] <- resid_ms_vals[1]
      resid_df_map[[src]] <- resid_df_vals[1]
    } else {
      # Multiple Residuals from different strata (nested/crossed design).
      # Use the last Residuals (innermost stratum = within-cell error).
      resid_map[[src]] <- resid_ms_vals[length(resid_ms_vals)]
      resid_df_map[[src]] <- resid_df_vals[length(resid_df_vals)]
    }
  }

  list(ms = resid_map, df = resid_df_map)
}

#' Compute the EMS Coefficient Matrix for an AOV Model
#'
#' Builds the Expected Mean Square coefficient matrix that maps the user-specified
#' random-effect variance components to the expected value of each observed mean
#' square (MS) in the ANOVA table. The matrix has one row per ANOVA source and one
#' column per random-effect source plus a residual column. Element `(i, j)` gives the
#' coefficient of `sigma2_j` in `E[MS_i]`.
#'
#' Algorithm: for each observed ANOVA source S with facet set `F_S`, the EMS contains
#' every user-spec variance component `sigma2_T` whose facet set `F_T` satisfies
#' \eqn{F_S \subseteq F_T} (a "subset" relation in facet-set terms). The coefficient of
#' `sigma2_T` in `E[MS_S]` equals the number of observations per T cell,
#'   coef = (total_observations) / (number_of_distinct_T_cells_in_data).
#' This rule covers both balanced and unbalanced nested/crossed designs and
#' reproduces Brennan (2001, ch. 2) AOM for the brennan p x t x (r:t) design.
#'
#' The residual variance sigma2_e always contributes with coefficient 1.
#'
#' @param anova_results List of ANOVA result entries (as returned by
#'   [extract_anova_from_aovlist()]).
#' @param data The data frame used to fit the aov model.
#' @param random_facet_specs Character vector of user-supplied facet specs (e.g.
#'   `"Rater:Task"` or `"Person"`).
#'
#' @return A list with:
#'   \item{sources}{Character vector of ANOVA source names (row order).}
#'   \item{components}{Character vector of variance-component names (column order).}
#'   \item{coef_matrix}{Numeric matrix of coefficients.}
#'   \item{ms_vec}{Numeric vector of observed MS values (matching `sources`).}
#'   \item{df_vec}{Numeric vector of df values (matching `sources`).}
#'   \item{residual_ms}{Numeric: within-cell residual MS.}
#'   \item{residual_df}{Numeric: within-cell residual df.}
#'
#' @keywords internal
build_ems_coef_matrix <- function(anova_results, data, random_facet_specs) {
  # User-spec components: parse each spec into a sorted facet vector.
  spec_facets <- list()
  for (spec in random_facet_specs) {
    fs <- sort(unlist(strsplit(spec, ":")))
    spec_facets[[spec]] <- fs
  }
  component_names <- names(spec_facets)

  # ANOVA sources (excluding Intercept and Residuals). Sort each source's facet set
  # for uniform comparison (aov alphabetizes interactions, e.g. "Task:Rater").
  effect_items <- Filter(
    function(x) !x$source %in% c("Intercept", "Residuals"),
    anova_results
  )
  if (length(effect_items) == 0) {
    return(list(
      sources = character(),
      components = component_names,
      coef_matrix = matrix(nrow = 0, ncol = length(component_names) + 1),
      ms_vec = numeric(),
      df_vec = integer(),
      residual_ms = NA_real_,
      residual_df = NA_real_
    ))
  }

  source_names <- vapply(effect_items, function(x) x$source, character(1))
  source_facets <- lapply(source_names, function(s) sort(unlist(strsplit(s, ":"))))

  # Total observations and per-T-cell observation counts.
  n_total <- nrow(data)
  n_cells_per_component <- vapply(component_names, function(spec) {
    fs <- spec_facets[[spec]]
    # Number of distinct (facet1, facet2, ...) combinations observed in the data.
    if (length(fs) == 0 || !all(fs %in% names(data))) {
      return(NA_integer_)
    }
    df_sub <- data[, fs, drop = FALSE]
    nrow(unique(df_sub))
  }, integer(1))
  names(n_cells_per_component) <- component_names

  n_obs_per_cell <- n_total / n_cells_per_component

  # Within-cell residual MS, df (innermost Residuals entry).
  resid_item <- find_residual_item(anova_results)

  # Coefficient matrix: rows = ANOVA sources, cols = (components..., "Residual")
  n_rows <- length(source_names)
  n_cols <- length(component_names) + 1L
  coef_mat <- matrix(0.0, nrow = n_rows, ncol = n_cols)
  colnames(coef_mat) <- c(component_names, "Residual")

  for (i in seq_len(n_rows)) {
    s_facets <- source_facets[[i]]
    # Residual column always has coefficient 1.
    coef_mat[i, "Residual"] <- 1
    for (j in seq_along(component_names)) {
      spec <- component_names[j]
      t_facets <- spec_facets[[spec]]
      # F_S is a subset of F_T as a SET (after sorting).
      if (all(s_facets %in% t_facets)) {
        coef_mat[i, j] <- n_obs_per_cell[spec]
      }
    }
  }

  ms_vec <- vapply(effect_items, function(x) x$ms, numeric(1))
  df_vec <- vapply(effect_items, function(x) x$df, numeric(1))
  residual_ms <- if (!is.null(resid_item)) resid_item$ms else NA_real_
  residual_df <- if (!is.null(resid_item)) resid_item$df else NA_real_

  list(
    sources = source_names,
    components = component_names,
    coef_matrix = coef_mat,
    ms_vec = ms_vec,
    df_vec = df_vec,
    residual_ms = residual_ms,
    residual_df = residual_df
  )
}

#' Solve EMS Equations Bottom-Up for Variance Components
#'
#' Solves the EMS-based system of equations (Henderson's Method I) in bottom-up
#' order, starting from the within-cell residual and proceeding to higher-order
#' interactions and finally main effects. Substitutes already-computed variance
#' components into the equations for higher-order sources so that, e.g.,
#'
#'   sigma2_t = (MS_t - sigma2_e - n_r * sigma2_PT - n_p * sigma2_RT) / (n_p * n_r)
#'
#' is computed correctly for nested designs such as Brennans p x t x (r:t).
#'
#' The solver follows the published EMS identities (each block corresponds to a
#' published Henderson/ANOVA identity); see the AOM derivation in the
#' introduction vignette. Variance components are clipped at zero.
#'
#' @param ems_obj Output of [build_ems_coef_matrix()].
#'
#' @return Named numeric vector of variance components (one entry per component
#'   column, including the residual).
#'
#' @keywords internal
solve_ems_bottom_up <- function(ems_obj, clip_zero = TRUE, return_weights = FALSE) {
  sources <- ems_obj$sources
  components <- ems_obj$components
  coef_mat <- ems_obj$coef_matrix
  ms_vec <- ems_obj$ms_vec
  residual_ms <- ems_obj$residual_ms

  if (length(sources) == 0) {
    empty <- setNames(numeric(0), character(0))
    if (return_weights) {
      return(list(values = empty, ms_weights = matrix(numeric(0), 0, 0)))
    }
    return(empty)
  }

  # Order sources by DECREASING number of facets (lowest-order last), so that
  # higher-order interactions (e.g. Person:Task) are solved before main effects.
  # Among sources with the same number of facets, preserve aov ordering.
  src_n_facets <- vapply(sources, function(s) {
    length(unlist(strsplit(s, ":")))
  }, integer(1))
  solve_order <- order(-src_n_facets, seq_along(sources))

  all_comp_names <- c(components, "Residual")
  all_ms_names <- c(sources, "Residual")

  var_values <- setNames(numeric(length(all_comp_names)), all_comp_names)
  var_values["Residual"] <- if (is.na(residual_ms)) 0 else residual_ms

  ms_weights <- matrix(
    0,
    nrow = length(all_comp_names),
    ncol = length(all_ms_names),
    dimnames = list(all_comp_names, all_ms_names)
  )
  ms_weights["Residual", "Residual"] <- 1

  for (i in solve_order) {
    s_facets <- sort(unlist(strsplit(sources[i], ":")))
    self_j <- which(vapply(components, function(spec) {
      fs <- sort(unlist(strsplit(spec, ":")))
      identical(fs, s_facets)
    }, logical(1)))
    if (length(self_j) == 0) {
      next
    }
    self_comp <- components[self_j]
    self_coef <- coef_mat[i, self_j]
    if (is.na(self_coef) || self_coef == 0) {
      next
    }

    other_sum <- 0
    w_vec <- setNames(numeric(length(all_ms_names)), all_ms_names)
    w_vec[sources[i]] <- 1

    for (j in seq_along(components)) {
      if (j == self_j) next
      coef_j <- coef_mat[i, j]
      if (is.na(coef_j) || coef_j == 0) next
      other_sum <- other_sum + coef_j * var_values[components[j]]
      w_vec <- w_vec - coef_j * ms_weights[components[j], ]
    }
    resid_coef <- coef_mat[i, "Residual"]
    if (!is.na(resid_coef) && resid_coef != 0) {
      other_sum <- other_sum + resid_coef * var_values["Residual"]
      w_vec <- w_vec - resid_coef * ms_weights["Residual", ]
    }

    val <- (ms_vec[i] - other_sum) / self_coef
    var_values[self_comp] <- if (clip_zero) max(0, val) else val
    ms_weights[self_comp, ] <- w_vec / self_coef
  }

  if (return_weights) {
    return(list(values = var_values, ms_weights = ms_weights))
  }
  var_values
}

#' Find Residual MS for a Given Source
#'
#' For nested designs, the residual for a given effect is the next interaction
#' that contains all the factors in the effect plus one more factor.
#'
#' @keywords internal
find_residual_ms <- function(anova_results, source) {
  map <- build_source_resid_map(anova_results)
  if (!is.null(map$ms[[source]])) {
    return(map$ms[[source]])
  }
  0
}

#' Find Residual Item
#'
#' Returns the Residuals entry from the innermost (last) stratum.
#' This is the within-cell error, which is the correct residual variance
#' for G-study estimates.
#'
#' @keywords internal
find_residual_item <- function(anova_results) {
  # In designs with Error() terms, there can be multiple "Residuals" entries
  # from different strata. The last one is from the innermost (within-cell) stratum.
  last_resid <- NULL
  for (i in seq_along(anova_results)) {
    item <- anova_results[[i]]
    if (item$source == "Residuals") {
      last_resid <- item
    }
  }
  last_resid
}

#' Fit Multivariate Model Using ANOVA-based Estimation
#'
#' @param formula A formula for the model
#' @param data A data frame containing the variables
#' @param unbalanced Logical. If TRUE, uses Henderson's Method III for unbalanced designs
#' @param ... Additional arguments
#' @keywords internal
fit_aov_multivariate <- function(formula, data, unbalanced = FALSE, nested = NULL, conf_level = 0.95, ...) {
  if (unbalanced) {
    return(fit_aov_multivariate_unbalanced(formula, data, nested = nested, conf_level = conf_level, ...))
  }

  responses <- extract_response_names(formula)
  if (length(responses) < 2) {
    stop("Could not parse multivariate formula for method of moments",
      call. = FALSE
    )
  }

  # Parse random facets from formula
  parsed <- parse_g_formula(formula)
  random_facets <- parsed$random_facets
  random_facet_specs <- parsed$random_facet_specs

  # Residual correlations across dimensions default to TRUE for multivariate
  # aov fits, matching brms (which sets rescor = TRUE for mvbind models unless
  # told otherwise). With the old FALSE default the correlations were never
  # computed, so composite g/phi silently treated every dimension pair as
  # independent (P1-D). set_rescor(FALSE) still suppresses them.
  rescor_setting <- extract_rescor_setting(formula, default = TRUE)

  # Extract random effect correlation specifications
  # Pattern: (1|cor_name|facet) means correlate random effects for 'facet'
  random_effect_cors <- extract_random_effect_cor(formula)

  # Check that we have random effects
  if (length(random_facets) == 0) {
    stop("Method of moments requires at least one random effect term.",
      call. = FALSE
    )
  }

  # Ensure all random facets are treated as categorical factors in aov().
  data <- coerce_aov_facets_to_factor(data, random_facets)

  # Adapt aov Error() strata for nested facets (see adapt_aov_formula).
  # The mvbind() response placeholder is replaced per response below.
  adapted <- adapt_aov_formula(formula, data, nested = nested)
  aov_formula <- adapted$aov_formula
  name_mapping <- adapted$name_mapping
  random_facet_specs <- adapted$random_facet_specs
  rhs_formula <- sub("^[^~]+~", "", aov_formula)
  rhs_formula <- sub("^\\s+", "", rhs_formula)

  all_vc <- list()
  aov_models <- list()
  ems_by_resp <- list()
  formulas_by_response <- list()

  for (resp in responses) {
    resp_aov_formula <- paste(resp, "~", rhs_formula)

    aov_model <- tryCatch(
      {
        suppressWarnings(stats::aov(as.formula(resp_aov_formula), data = data))
      },
      error = function(e) {
        stop("Error fitting model with method of moments for response ", resp, ": ",
          e$message,
          call. = FALSE
        )
      }
    )

    aov_models[[resp]] <- aov_model
    formulas_by_response[[resp]] <- resp_aov_formula

    anova_results <- extract_anova_from_aovlist(aov_model, random_facets)
    ems_by_resp[[resp]] <- build_ems_coef_matrix(anova_results, data, random_facet_specs)

    vc <- compute_aov_vc_from_results(
      anova_results, data, resp, random_facets, random_facet_specs,
      name_mapping = name_mapping
    )

    vc$dim <- resp
    all_vc[[resp]] <- vc
  }

  combined_vc <- do.call(rbind, all_vc)

  correlations <- NULL
  compute_rescor <- rescor_setting
  compute_re_cors <- length(random_effect_cors) > 0

  if (compute_rescor || compute_re_cors) {
    correlations <- compute_aov_multivariate_correlations(
      data, responses, random_facets, aov_models, formulas_by_response, random_effect_cors,
      compute_rescor = compute_rescor,
      compute_re_cors = compute_re_cors,
      random_facet_specs = random_facet_specs,
      name_mapping = name_mapping,
      rhs_formula = rhs_formula,
      ems_by_resp = ems_by_resp,
      combined_vc = combined_vc,
      conf_level = conf_level
    )
  }

  rescor_used <- rescor_setting

  result <- structure(
    list(
      formula = formula,
      data = data,
      aov_models = aov_models,
      variance_components = combined_vc,
      responses = responses,
      random_facets = random_facets,
      random_facet_specs = random_facet_specs,
      correlations = correlations,
      rescor_used = rescor_used,
      random_effect_cors = random_effect_cors,
      aov_name_mapping = name_mapping,
      is_multivariate = TRUE
    ),
    class = "aovfit"
  )

  result
}

#' Fit Unbalanced Multivariate Model Using ANOVA-based Estimation (Henderson's Method III)
#'
#' Implements Henderson's Method III for variance component estimation in
#' unbalanced multivariate designs. Each dimension is analyzed separately
#' using its available data, and correlations are computed using pairwise
#' complete cases.
#'
#' @param formula A formula for the model
#' @param data A data frame containing the variables
#' @param nested Optional named list overriding auto-detected nesting
#' @param conf_level Confidence level for correlation intervals (default 0.95)
#' @param ... Additional arguments
#' @return A aovfit object with unbalanced estimation
#' @keywords internal
fit_aov_multivariate_unbalanced <- function(formula, data, nested = NULL, conf_level = 0.95, ...) {
  responses <- extract_response_names(formula)
  if (length(responses) < 2) {
    stop("Could not parse multivariate formula for method of moments", call. = FALSE)
  }

  parsed <- parse_g_formula(formula)
  random_facets <- parsed$random_facets
  random_facet_specs <- parsed$random_facet_specs

  rescor_setting <- extract_rescor_setting(formula, default = TRUE)
  random_effect_cors <- extract_random_effect_cor(formula)

  if (length(random_facets) == 0) {
    stop("Method of moments requires at least one random effect term.", call. = FALSE)
  }

  data <- coerce_aov_facets_to_factor(data, random_facets)

  adapted <- adapt_aov_formula(formula, data, nested = nested)
  aov_formula_template <- adapted$aov_formula
  name_mapping <- adapted$name_mapping
  random_facet_specs <- adapted$random_facet_specs
  rhs_formula <- sub("^[^~]+~", "", aov_formula_template)
  rhs_formula <- sub("^\\s+", "", rhs_formula)

  n_per_dim <- list()
  all_vc <- list()
  aov_models <- list()
  data_per_dim <- list()
  formulas_by_response <- list()

  for (resp in responses) {
    dim_data <- droplevels(data[!is.na(data[[resp]]), , drop = FALSE])
    n_per_dim[[resp]] <- nrow(dim_data)
    data_per_dim[[resp]] <- dim_data

    resp_aov_formula <- paste(resp, "~", rhs_formula)

    aov_model <- tryCatch(
      {
        suppressWarnings(stats::aov(as.formula(resp_aov_formula), data = dim_data))
      },
      error = function(e) {
        stop("Error fitting model with method of moments for response ", resp, ": ",
          e$message, call. = FALSE)
      }
    )

    aov_models[[resp]] <- aov_model
    formulas_by_response[[resp]] <- resp_aov_formula

    anova_results <- extract_anova_from_aovlist(aov_model, random_facets)

    vc <- compute_aov_vc_from_results(
      anova_results, dim_data, resp, random_facets, random_facet_specs,
      name_mapping = name_mapping
    )

    vc$dim <- resp
    all_vc[[resp]] <- vc
  }

  combined_vc <- do.call(rbind, all_vc)

  correlations <- NULL
  compute_rescor <- rescor_setting
  compute_re_cors <- length(random_effect_cors) > 0

  if (compute_rescor || compute_re_cors) {
    correlations <- compute_aov_correlations_unbalanced(
      data, responses, random_facets, aov_models, data_per_dim,
      formulas_by_response, random_effect_cors, compute_rescor, compute_re_cors,
      random_facet_specs = random_facet_specs,
      name_mapping = name_mapping,
      rhs_formula = rhs_formula,
      combined_vc = combined_vc,
      conf_level = conf_level
    )
  }

  result <- structure(
    list(
      formula = formula,
      data = data,
      aov_models = aov_models,
      variance_components = combined_vc,
      responses = responses,
      random_facets = random_facets,
      random_facet_specs = random_facet_specs,
      correlations = correlations,
      rescor_used = rescor_setting,
      random_effect_cors = random_effect_cors,
      n_per_dim = n_per_dim,
      aov_name_mapping = name_mapping,
      is_unbalanced = TRUE,
      is_multivariate = TRUE
    ),
    class = "aovfit"
  )

  result
}

#' Fisher-z SE and CI for a Correlation Estimate with df Guards
#'
#' @keywords internal
compute_cor_inference <- function(cor_est, df, conf_level = 0.95) {
  if (is.na(cor_est) || !is.finite(cor_est)) {
    return(list(se = NA_real_, lower = NA_real_, upper = NA_real_))
  }
  r_clamped <- max(-1, min(1, cor_est))
  se_val <- if (!is.na(df) && is.finite(df) && df > 2) {
    sqrt(max(0, 1 - r_clamped^2) / (df - 2))
  } else {
    NA_real_
  }
  lower_val <- NA_real_
  upper_val <- NA_real_
  if (!is.na(df) && is.finite(df) && df > 3 && abs(r_clamped) < 1) {
    z_crit <- stats::qnorm(1 - (1 - conf_level) / 2)
    z_val <- atanh(r_clamped)
    se_z <- 1 / sqrt(df - 3)
    lower_val <- tanh(z_val - z_crit * se_z)
    upper_val <- tanh(z_val + z_crit * se_z)
  }
  list(se = se_val, lower = lower_val, upper = upper_val)
}

#' Exact MoM Covariance Components for a Pair of Responses via Polarization MCP
#'
#' Uses Brennan's (2001, Ch. 9) polarization identity for Mean Cross-Products:
#'   MCP_S(Y_a, Y_b) = (MS_S(Y_a + Y_b) - MS_S(Y_a - Y_b)) / 4
#' and solves the resulting EMS system bottom-up without zero-clipping to obtain
#' exact unbiased Method-of-Moments covariance components for every random effect
#' stratum and the within-cell residual.
#'
#' @keywords internal
compute_pair_polarization_mom <- function(pair_data, resp_i, resp_j, rhs_formula,
                                          random_facets, random_facet_specs,
                                          name_mapping = NULL,
                                          ems_i = NULL, ems_j = NULL) {
  work_data <- droplevels(pair_data)
  work_data[[".facet_y_plus"]] <- work_data[[resp_i]] + work_data[[resp_j]]
  work_data[[".facet_y_minus"]] <- work_data[[resp_i]] - work_data[[resp_j]]

  fit_one <- function(resp_col) {
    tryCatch(
      suppressWarnings(stats::aov(stats::as.formula(paste(resp_col, "~", rhs_formula)), data = work_data)),
      error = function(e) NULL
    )
  }

  fit_plus <- fit_one(".facet_y_plus")
  fit_minus <- fit_one(".facet_y_minus")
  if (is.null(fit_plus) || is.null(fit_minus)) {
    return(NULL)
  }

  anova_plus <- extract_anova_from_aovlist(fit_plus, random_facets)
  anova_minus <- extract_anova_from_aovlist(fit_minus, random_facets)
  if (length(anova_plus) == 0 || length(anova_minus) == 0) {
    return(NULL)
  }

  ems_plus <- build_ems_coef_matrix(anova_plus, work_data, random_facet_specs)
  ems_minus <- build_ems_coef_matrix(anova_minus, work_data, random_facet_specs)

  if (is.null(ems_i)) {
    fit_i <- fit_one(resp_i)
    if (is.null(fit_i)) return(NULL)
    ems_i <- build_ems_coef_matrix(extract_anova_from_aovlist(fit_i, random_facets), work_data, random_facet_specs)
  }
  if (is.null(ems_j)) {
    fit_j <- fit_one(resp_j)
    if (is.null(fit_j)) return(NULL)
    ems_j <- build_ems_coef_matrix(extract_anova_from_aovlist(fit_j, random_facets), work_data, random_facet_specs)
  }

  minus_idx <- match(ems_plus$sources, ems_minus$sources)
  if (any(is.na(minus_idx))) {
    return(NULL)
  }

  mcp_vec <- (ems_plus$ms_vec - ems_minus$ms_vec[minus_idx]) / 4
  mcp_resid <- (ems_plus$residual_ms - ems_minus$residual_ms) / 4

  ems_cov <- ems_plus
  ems_cov$ms_vec <- mcp_vec
  ems_cov$residual_ms <- mcp_resid

  cov_raw <- solve_ems_bottom_up(ems_cov, clip_zero = FALSE)
  var_i_raw <- solve_ems_bottom_up(ems_i, clip_zero = TRUE)
  var_j_raw <- solve_ems_bottom_up(ems_j, clip_zero = TRUE)

  facet_name_mapping <- build_facet_name_mapping(random_facet_specs, anova_plus)
  if (!is.null(name_mapping) && length(name_mapping) > 0) {
    for (aov_source in names(name_mapping)) {
      facet_name_mapping[[aov_source]] <- name_mapping[[aov_source]]
    }
  }

  src_to_self_comp <- function(source) {
    s_facets <- sort(unlist(strsplit(source, ":")))
    for (spec in ems_plus$components) {
      fs <- sort(unlist(strsplit(spec, ":")))
      if (identical(fs, s_facets)) return(spec)
    }
    NA_character_
  }

  cov_by_name <- list()
  var_i_by_name <- list()
  var_j_by_name <- list()
  df_by_name <- list()

  for (k in seq_along(ems_plus$sources)) {
    src <- ems_plus$sources[k]
    spec <- src_to_self_comp(src)
    if (is.na(spec)) next
    user_name <- if (!is.null(facet_name_mapping[[src]])) facet_name_mapping[[src]] else spec
    cov_by_name[[user_name]] <- unname(cov_raw[spec])
    var_i_by_name[[user_name]] <- unname(var_i_raw[spec])
    var_j_by_name[[user_name]] <- unname(var_j_raw[spec])
    df_by_name[[user_name]] <- unname(ems_plus$df_vec[k])
  }

  cov_by_name[["Residual"]] <- unname(cov_raw["Residual"])
  var_i_by_name[["Residual"]] <- unname(var_i_raw["Residual"])
  var_j_by_name[["Residual"]] <- unname(var_j_raw["Residual"])
  df_by_name[["Residual"]] <- unname(ems_plus$residual_df)

  list(
    cov_by_name = cov_by_name,
    var_i_by_name = var_i_by_name,
    var_j_by_name = var_j_by_name,
    df_by_name = df_by_name
  )
}

#' Shared Polarization MoM Correlation & Covariance Assembler
#'
#' @keywords internal
assemble_aov_polarization_correlations <- function(data, responses, random_facets,
                                                   random_facet_specs, rhs_formula,
                                                   random_effect_cors = list(),
                                                   compute_rescor = FALSE,
                                                   compute_re_cors = FALSE,
                                                   name_mapping = NULL,
                                                   ems_by_resp = NULL,
                                                   combined_vc = NULL,
                                                   pairwise = FALSE,
                                                   conf_level = 0.95) {
  if (length(responses) < 2) {
    return(NULL)
  }

  n_resp <- length(responses)
  result <- list(
    residual_cor = NULL,
    residual_cor_matrix = NULL,
    residual_cov = NULL,
    residual_cov_matrix = NULL,
    random_effect_cor = list(),
    random_effect_cor_matrix = list(),
    random_effect_cov = list(),
    random_effect_cov_matrix = list()
  )
  if (pairwise) {
    result$n_pairwise <- list()
  }

  marginal_var <- function(comp, resp) {
    if (!is.null(combined_vc) && all(c("component", "dim", "var") %in% names(combined_vc))) {
      v <- combined_vc$var[combined_vc$component == comp & combined_vc$dim == resp]
      if (length(v) > 0 && is.finite(v[1])) return(max(0, v[1]))
    }
    NA_real_
  }

  data_complete <- NULL
  use_cached_ems <- FALSE
  if (!pairwise) {
    complete_rows <- stats::complete.cases(data[, responses, drop = FALSE])
    data_complete <- data[complete_rows, , drop = FALSE]
    if (nrow(data_complete) < nrow(data)) {
      warning(
        "Cases with missing values in response variables have been removed. ",
        "Computing correlations on ", nrow(data_complete), " complete cases out of ", nrow(data), " original cases.",
        call. = FALSE
      )
    }
    if (nrow(data_complete) < 3) {
      if (compute_rescor) {
        warning("Not enough complete cases to compute residual correlations", call. = FALSE)
      }
      return(result)
    }
    use_cached_ems <- !is.null(ems_by_resp) && nrow(data_complete) == nrow(data)
  }

  pair_results <- list()
  for (i in seq_len(n_resp - 1L)) {
    for (j in seq(i + 1L, n_resp)) {
      resp_i <- responses[i]
      resp_j <- responses[j]
      pair_key <- paste0(resp_i, "||", resp_j)

      if (pairwise) {
        pair_idx <- !is.na(data[[resp_i]]) & !is.na(data[[resp_j]])
        pair_data <- data[pair_idx, , drop = FALSE]
        n_pair <- nrow(pair_data)
        result$n_pairwise[[paste0(resp_i, "_", resp_j)]] <- n_pair
        if (n_pair < 3) {
          warning("Not enough pairwise complete cases for correlation between ",
            resp_i, " and ", resp_j, " (n = ", n_pair, ")", call. = FALSE)
          next
        }
        pr <- compute_pair_polarization_mom(
          pair_data, resp_i, resp_j, rhs_formula,
          random_facets, random_facet_specs,
          name_mapping = name_mapping
        )
        if (!is.null(pr)) {
          pr$n_pairwise <- n_pair
          pair_results[[pair_key]] <- pr
        }
      } else {
        pr <- compute_pair_polarization_mom(
          data_complete, resp_i, resp_j, rhs_formula,
          random_facets, random_facet_specs,
          name_mapping = name_mapping,
          ems_i = if (use_cached_ems) ems_by_resp[[resp_i]] else NULL,
          ems_j = if (use_cached_ems) ems_by_resp[[resp_j]] else NULL
        )
        if (!is.null(pr)) {
          pair_results[[pair_key]] <- pr
        }
      }
    }
  }

  if (compute_rescor) {
    cor_rows <- list()
    cov_rows <- list()
    cor_mat <- matrix(NA_real_, n_resp, n_resp, dimnames = list(responses, responses))
    cov_mat <- matrix(NA_real_, n_resp, n_resp, dimnames = list(responses, responses))
    diag(cor_mat) <- 1
    for (r_name in responses) {
      mv <- marginal_var("Residual", r_name)
      if (!is.na(mv)) cov_mat[r_name, r_name] <- mv
    }

    for (i in seq_len(n_resp - 1L)) {
      for (j in seq(i + 1L, n_resp)) {
        resp_i <- responses[i]
        resp_j <- responses[j]
        pr <- pair_results[[paste0(resp_i, "||", resp_j)]]
        if (is.null(pr)) next

        cov_ij <- pr$cov_by_name[["Residual"]]
        var_i <- pr$var_i_by_name[["Residual"]]
        var_j <- pr$var_j_by_name[["Residual"]]
        df_e <- pr$df_by_name[["Residual"]]

        if (is.na(cov_mat[resp_i, resp_i]) && !is.null(var_i) && is.finite(var_i)) {
          cov_mat[resp_i, resp_i] <- var_i
        }
        if (is.na(cov_mat[resp_j, resp_j]) && !is.null(var_j) && is.finite(var_j)) {
          cov_mat[resp_j, resp_j] <- var_j
        }

        if (is.null(cov_ij) || !is.finite(cov_ij)) next
        sd_prod <- if (!is.null(var_i) && !is.null(var_j) && is.finite(var_i) && is.finite(var_j) && var_i > 0 && var_j > 0) {
          sqrt(var_i * var_j)
        } else {
          NA_real_
        }
        cor_ij <- if (!is.na(sd_prod) && sd_prod > 0) max(-1, min(1, cov_ij / sd_prod)) else NA_real_
        inf <- compute_cor_inference(cor_ij, df_e, conf_level)

        if (!is.na(cor_ij)) {
          cor_row <- data.frame(
            dim1 = resp_i,
            dim2 = resp_j,
            estimate = cor_ij,
            se = inf$se,
            lower = inf$lower,
            upper = inf$upper,
            stringsAsFactors = FALSE
          )
          if (pairwise) cor_row$n_pairwise <- pr$n_pairwise
          cor_rows[[length(cor_rows) + 1L]] <- cor_row
          cor_mat[resp_i, resp_j] <- cor_ij
          cor_mat[resp_j, resp_i] <- cor_ij
        }

        cov_row <- data.frame(
          dim1 = resp_i,
          dim2 = resp_j,
          estimate = cov_ij,
          se = if (!is.na(inf$se) && !is.na(sd_prod)) inf$se * sd_prod else NA_real_,
          lower = if (!is.na(inf$lower) && !is.na(sd_prod)) inf$lower * sd_prod else NA_real_,
          upper = if (!is.na(inf$upper) && !is.na(sd_prod)) inf$upper * sd_prod else NA_real_,
          stringsAsFactors = FALSE
        )
        if (pairwise) cov_row$n_pairwise <- pr$n_pairwise
        cov_rows[[length(cov_rows) + 1L]] <- cov_row
        cov_mat[resp_i, resp_j] <- cov_ij
        cov_mat[resp_j, resp_i] <- cov_ij
      }
    }

    if (length(cor_rows) > 0) {
      result$residual_cor <- do.call(rbind, cor_rows)
      result$residual_cor_matrix <- cor_mat
    }
    if (length(cov_rows) > 0) {
      result$residual_cov <- do.call(rbind, cov_rows)
      result$residual_cov_matrix <- cov_mat
    }
  }

  if (compute_re_cors && length(random_effect_cors) > 0) {
    for (facet in names(random_effect_cors)) {
      cor_rows <- list()
      cov_rows <- list()
      cor_mat <- matrix(NA_real_, n_resp, n_resp, dimnames = list(responses, responses))
      cov_mat <- matrix(NA_real_, n_resp, n_resp, dimnames = list(responses, responses))
      diag(cor_mat) <- 1
      for (r_name in responses) {
        mv <- marginal_var(facet, r_name)
        if (!is.na(mv)) cov_mat[r_name, r_name] <- mv
      }

      for (i in seq_len(n_resp - 1L)) {
        for (j in seq(i + 1L, n_resp)) {
          resp_i <- responses[i]
          resp_j <- responses[j]
          pr <- pair_results[[paste0(resp_i, "||", resp_j)]]
          if (is.null(pr) || !(facet %in% names(pr$cov_by_name))) next

          cov_ij <- pr$cov_by_name[[facet]]
          var_i <- pr$var_i_by_name[[facet]]
          var_j <- pr$var_j_by_name[[facet]]
          df_f <- pr$df_by_name[[facet]]

          if (is.na(cov_mat[resp_i, resp_i]) && !is.null(var_i) && is.finite(var_i)) {
            cov_mat[resp_i, resp_i] <- var_i
          }
          if (is.na(cov_mat[resp_j, resp_j]) && !is.null(var_j) && is.finite(var_j)) {
            cov_mat[resp_j, resp_j] <- var_j
          }

          if (is.null(cov_ij) || !is.finite(cov_ij)) next

          if (is.null(var_i) || is.null(var_j) || !is.finite(var_i) || !is.finite(var_j) || var_i <= 0 || var_j <= 0) {
            cov_out <- 0
            cor_ij <- NA_real_
            sd_prod <- NA_real_
          } else {
            sd_prod <- sqrt(var_i * var_j)
            cor_ij <- max(-1, min(1, cov_ij / sd_prod))
            # Enforce Cauchy-Schwarz |cov| <= sqrt(var_i * var_j) so 2x2 MoM
            # covariance blocks remain PSD and cov == cor * sd_i * sd_j holds.
            cov_out <- cor_ij * sd_prod
          }

          inf <- compute_cor_inference(cor_ij, df_f, conf_level)

          if (!is.na(cor_ij)) {
            cor_row <- data.frame(
              dim1 = resp_i,
              dim2 = resp_j,
              estimate = cor_ij,
              se = inf$se,
              lower = inf$lower,
              upper = inf$upper,
              stringsAsFactors = FALSE
            )
            if (pairwise) cor_row$n_facet <- if (!is.na(df_f)) df_f + 1 else NA_real_
            cor_rows[[length(cor_rows) + 1L]] <- cor_row
            cor_mat[resp_i, resp_j] <- cor_ij
            cor_mat[resp_j, resp_i] <- cor_ij
          }

          cov_row <- data.frame(
            dim1 = resp_i,
            dim2 = resp_j,
            estimate = cov_out,
            se = if (!is.na(inf$se) && !is.na(sd_prod)) inf$se * sd_prod else NA_real_,
            lower = if (!is.na(inf$lower) && !is.na(sd_prod)) inf$lower * sd_prod else NA_real_,
            upper = if (!is.na(inf$upper) && !is.na(sd_prod)) inf$upper * sd_prod else NA_real_,
            stringsAsFactors = FALSE
          )
          cov_rows[[length(cov_rows) + 1L]] <- cov_row
          cov_mat[resp_i, resp_j] <- cov_out
          cov_mat[resp_j, resp_i] <- cov_out
        }
      }

      if (length(cor_rows) > 0) {
        result$random_effect_cor[[facet]] <- do.call(rbind, cor_rows)
        result$random_effect_cor_matrix[[facet]] <- cor_mat
      }
      if (length(cov_rows) > 0) {
        result$random_effect_cov[[facet]] <- do.call(rbind, cov_rows)
        result$random_effect_cov_matrix[[facet]] <- cov_mat
      }
    }
  }

  if (length(result$random_effect_cor) == 0) {
    result$random_effect_cor <- NULL
    result$random_effect_cor_matrix <- NULL
  }
  if (length(result$random_effect_cov) == 0) {
    result$random_effect_cov <- NULL
    result$random_effect_cov_matrix <- NULL
  }

  result
}

#' Compute Correlations for Unbalanced Multivariate Mom Model
#'
#' Computes exact MoM residual and random effect covariances and correlations
#' via polarization Mean Cross-Products on pairwise complete cases.
#'
#' @keywords internal
compute_aov_correlations_unbalanced <- function(data, responses, random_facets,
                                                aov_models, data_per_dim,
                                                aov_formulas = list(),
                                                random_effect_cors = list(),
                                                compute_rescor = FALSE,
                                                compute_re_cors = FALSE,
                                                random_facet_specs = NULL,
                                                name_mapping = NULL,
                                                rhs_formula = NULL,
                                                combined_vc = NULL,
                                                conf_level = 0.95) {
  if (is.null(rhs_formula)) {
    if (length(aov_formulas) > 0) {
      rhs_formula <- trimws(sub("^[^~]+~", "", aov_formulas[[1]]))
    } else {
      specs <- if (!is.null(random_facet_specs)) random_facet_specs else random_facets
      rhs_formula <- paste0(paste(specs, collapse = " + "), " + Error(", paste(specs, collapse = " + "), ")")
    }
  }
  if (is.null(random_facet_specs)) {
    random_facet_specs <- random_facets
  }

  assemble_aov_polarization_correlations(
    data = coerce_aov_facets_to_factor(data, random_facets),
    responses = responses,
    random_facets = random_facets,
    random_facet_specs = random_facet_specs,
    rhs_formula = rhs_formula,
    random_effect_cors = random_effect_cors,
    compute_rescor = compute_rescor,
    compute_re_cors = compute_re_cors,
    name_mapping = name_mapping,
    ems_by_resp = NULL,
    combined_vc = combined_vc,
    pairwise = TRUE,
    conf_level = conf_level
  )
}

#' Compute Correlations for Multivariate Mom Model
#'
#' Computes exact MoM residual and random effect covariances and correlations
#' via polarization Mean Cross-Products on complete cases.
#'
#' @keywords internal
compute_aov_multivariate_correlations <- function(data, responses, random_facets, aov_models, aov_formulas, random_effect_cors = list(),
                                                  compute_rescor = FALSE, compute_re_cors = FALSE,
                                                  random_facet_specs = NULL, name_mapping = NULL,
                                                  rhs_formula = NULL, ems_by_resp = NULL,
                                                  combined_vc = NULL, conf_level = 0.95) {
  if (is.null(rhs_formula)) {
    if (length(aov_formulas) > 0) {
      rhs_formula <- trimws(sub("^[^~]+~", "", aov_formulas[[1]]))
    } else {
      specs <- if (!is.null(random_facet_specs)) random_facet_specs else random_facets
      rhs_formula <- paste0(paste(specs, collapse = " + "), " + Error(", paste(specs, collapse = " + "), ")")
    }
  }
  if (is.null(random_facet_specs)) {
    random_facet_specs <- random_facets
  }

  assemble_aov_polarization_correlations(
    data = coerce_aov_facets_to_factor(data, random_facets),
    responses = responses,
    random_facets = random_facets,
    random_facet_specs = random_facet_specs,
    rhs_formula = rhs_formula,
    random_effect_cors = random_effect_cors,
    compute_rescor = compute_rescor,
    compute_re_cors = compute_re_cors,
    name_mapping = name_mapping,
    ems_by_resp = ems_by_resp,
    combined_vc = combined_vc,
    pairwise = FALSE,
    conf_level = conf_level
  )
}

#' Extract Variance Components from ANOVA-based Estimation Fit
#'
#' Extracts variance components from a MoM fit with confidence intervals
#' using asymptotic approximations.
#'
#' @param model A aovfit object from [fit_aov()].
#' @param conf_level Confidence level for intervals (default 0.95).
#' @param formula The original formula (used to extract response name). Optional.
#' @return A tibble with columns:
#'   \item{component}{Name of the variance component}
#'   \item{facet}{Associated facet name}
#'   \item{type}{Type: "main", "interaction", or "residual"}
#'   \item{var}{Point estimate of variance}
#'   \item{pct}{Percentage of total variance}
#'   \item{lower}{Lower confidence interval bound}
#'   \item{upper}{Upper confidence interval bound}
#'   \item{se}{Standard error of the variance estimate}
#'
#' @examples
#' \dontrun{
#' data <- data.frame(
#'   score = rnorm(100),
#'   person = factor(rep(1:20, each = 5)),
#'   item = factor(rep(1:5, times = 20))
#' )
#' model <- fit_aov(score ~ (1 | person) + (1 | item), data)
#' extract_vc_aov(model)
#' }
#'
#' @export
#' @rdname extract_vc_aov
extract_vc_aov <- function(model, conf_level = 0.95, formula = NULL) {
  if (!inherits(model, "aovfit")) {
    stop("model must be a aovfit object", call. = FALSE)
  }

  vc <- model$variance_components

  alpha <- 1 - conf_level
  z_crit <- qnorm(1 - alpha / 2)

  vc$lower <- NA_real_
  vc$upper <- NA_real_
  vc$se <- NA_real_

  for (i in seq_len(nrow(vc))) {
    var_est <- vc$var[i]

    # Use Satterthwaite approximate df if available, otherwise fall back to df
    approx_df <- if ("approx_df" %in% names(vc)) vc$approx_df[i] else vc$df[i]

    # SE of variance component using Satterthwaite approximation
    # Var(sigma^2) ≈ 2 * sigma^4 / df_approx
    if (!is.na(var_est) && var_est > 0 && !is.na(approx_df) && approx_df > 0) {
      se_var <- sqrt(2 * var_est^2 / approx_df)
    } else {
      se_var <- NA_real_
    }

    vc$se[i] <- se_var

    if (!is.na(se_var) && se_var > 0) {
      vc$lower[i] <- max(0, var_est - z_crit * se_var)
      vc$upper[i] <- var_est + z_crit * se_var
    }
  }

  # The 'facet' column from compute_aov_vc_from_results is not needed
  # and should not be used to set 'dim'. The dim should be the response variable name.
  # Remove facet column if present (it duplicates component information)
  if ("facet" %in% names(vc)) {
    vc$facet <- NULL
  }

  if (!"dim" %in% names(vc)) {
    dim_name <- "response"
    if (!is.null(formula)) {
      dim_name <- extract_response_names(formula)
      if (length(dim_name) == 0) dim_name <- "response"
    }
    vc$dim <- dim_name
  }

  output_cols <- c("component", "dim", "type", "var", "pct", "lower", "upper", "se")
  output_cols <- output_cols[output_cols %in% names(vc)]

  vc_out <- vc[, output_cols, drop = FALSE]

  # Full precision is stored; rounding happens at display time only
  # (summarize_vc() / round_vc_columns()).
  vc_out
}

#' Summary Method for aovfit Objects
#'
#' Prints a summary of a aovfit object including variance components.
#'
#' @param object A aovfit object from [fit_aov()].
#' @param ... Additional arguments passed to other methods.
#' @return Side effect: prints summary to console. Returns the object invisibly.
#'
#' @method summary aovfit
#'
#' @examples
#' \dontrun{
#' data <- data.frame(
#'   score = rnorm(100),
#'   person = factor(rep(1:20, each = 5)),
#'   item = factor(rep(1:5, times = 20))
#' )
#' model <- fit_aov(score ~ (1 | person) + (1 | item), data)
#' summary(model)
#' }
#'
#' @export
summary.aovfit <- function(object, ...) {
  cat("ANOVA-based Estimation Fit\n")
  cat("====================\n\n")
  if (!is.null(object$responses) && length(object$responses) > 1) {
    cat("Responses:", paste(object$responses, collapse = ", "), "\n")
  } else if (!is.null(object$response)) {
    cat("Response:", object$response, "\n")
  }
  cat("Random facets:", paste(object$random_facets, collapse = ", "), "\n")
  cat("\nVariance Components:\n")
  cols <- intersect(c("dim", "component", "var", "pct"), names(object$variance_components))
  print(object$variance_components[, cols, drop = FALSE])
  invisible(object)
}
