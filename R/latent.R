#' Extract Latent Scores from G-Study Objects
#'
#' Creates latent scores (universe score estimates) for the object of measurement
#' based on random effects extracted from a gstudy or mgstudy object. The latent
#' scores are formed on the basis of the universe defined in the gstudy/mgstudy,
#' or a user-specified universe.
#'
#' @param x A gstudy or mgstudy object.
#' @param universe Specification for components that contribute to the universe score.
#' Can be:
#' \itemize{
#'   \item NULL (default): universe includes only the object of measurement
#'   \item A character vector: c("Person", "Person:Rater")
#'   \item A formula: ~ Person + Person:Rater
#' }
#' The object of measurement is always included. Interaction terms in the universe
#' create separate variables for each level combination.
#' @param ... Additional arguments (currently unused).
#'
#' @return A data frame with:
#' \itemize{
#'   \item A column for the object of measurement levels
#'   \item A `latent` column (univariate) or `latent_<dim>` columns (multivariate)
#'   \item Additional columns for interaction combinations if specified in universe
#' }
#'
#' @details
#' ## Universe Specification
#'
#' By default, the latent score is based only on the object of measurement's
#' random effect (e.g., Person). You can expand the universe to include
#' interactions with the object (e.g., Person:Rater).
#'
#' When interaction terms are included in the universe, separate latent score
#' variables are created for each level of the non-object facet. For example,
#' if universe includes "Person:Rater" with raters A, B, C, the output will
#' have columns `latent_Rater_A`, `latent_Rater_B`, `latent_Rater_C` in addition
#' to the base `latent` column. Names include the facet to distinguish interactions
#' whose levels have the same labels. Multivariate names append the dimension,
#' for example `latent_Rater_A_score1`.
#'
#' ## Multivariate Models
#'
#' For mgstudy objects, latent scores are computed separately for each dimension
#' and returned in wide format with separate columns per dimension.
#'
#' @seealso [gstudy()], [facet::ranef()]
#'
#' @export
#'
#' @examples
#' # Basic usage - object of measurement only
#' g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task), data = brennan)
#' latent_scores <- latent(g)
#' head(latent_scores)
#'
#' # With interaction in universe
#' \dontrun{
#' latent_scores <- latent(g, universe = c("Person", "Person:Rater"))
#' }
latent <- function(x, universe = NULL, ...) {
  UseMethod("latent")
}

#' @rdname latent
#' @export
latent.gstudy <- function(x, universe = NULL, ...) {
  object <- x$object
  if (is.null(object)) {
    stop("Cannot determine object of measurement from gstudy object", call. = FALSE)
  }

  universe_spec <- parse_universe_spec(universe, object)

  if (x$estimator == "brms") {
    re <- ranef(x, summary = FALSE)
  } else {
    re <- ranef(x)
  }

  is_multivariate <- inherits(x, "mgstudy")

  if (is_multivariate) {
    build_latent_multivariate(x, re, object, universe_spec)
  } else {
    build_latent_univariate(x, re, object, universe_spec)
  }
}

#' @rdname latent
#' @export
latent.mgstudy <- latent.gstudy

parse_universe_spec <- function(universe, object) {
  if (is.null(universe)) {
    return(object)
  }

  spec <- parse_specification(universe)

  if (!object %in% spec) {
    warning(
      "The universe specification did not include the object of measurement '",
      object, "'. Adding '", object, "' to the universe.",
      call. = FALSE
    )
    spec <- c(object, spec)
  }

  spec
}

build_latent_univariate <- function(x, re, object, universe_spec) {
  re_object <- extract_object_random_effects(re, object, is_multivariate = FALSE, estimator = x$estimator)

  if (is.null(re_object) || length(re_object) == 0) {
    warning("No random effects found for object '", object, "'", call. = FALSE)
    return(data.frame())
  }

  if (is.list(re_object) && !is.data.frame(re_object)) {
    object_levels <- names(re_object)
    latent_scores <- unlist(re_object)
    names(latent_scores) <- NULL
  } else if (is.data.frame(re_object)) {
    object_levels <- rownames(re_object)
    latent_scores <- re_object[, 1]
  } else {
    object_levels <- names(re_object)
    latent_scores <- as.numeric(re_object)
  }

  result <- data.frame(
    object = object_levels,
    latent = latent_scores,
    stringsAsFactors = FALSE
  )
  names(result)[1] <- object

  interaction_specs <- universe_spec[grepl(":", universe_spec)]

  for (spec in interaction_specs) {
    result <- add_interaction_latent(result, re, spec, object, x$data, is_multivariate = FALSE, dimension = NULL, estimator = x$estimator)
  }

  result
}

build_latent_multivariate <- function(x, re, object, universe_spec) {
  dimensions <- x$dimensions

  if (is.null(dimensions) || length(dimensions) == 0) {
    warning("No dimensions found in mgstudy object", call. = FALSE)
    return(data.frame())
  }

  results_by_dim <- list()
  object_levels <- NULL

  dimension_var <- x$dimension_var

  for (dim in dimensions) {
    re_dim <- extract_object_random_effects(
      re, object,
      is_multivariate = TRUE, dimension = dim,
      estimator = x$estimator, dimension_var = dimension_var
    )

    if (is.null(re_dim) || length(re_dim) == 0) {
      warning("No random effects found for object '", object, "' in dimension '", dim, "'", call. = FALSE)
      next
    }

    if (is.list(re_dim) && !is.data.frame(re_dim)) {
      dim_levels <- names(re_dim)
      latent_scores <- stats::setNames(as.numeric(unlist(re_dim)), dim_levels)
    } else if (is.data.frame(re_dim)) {
      dim_levels <- rownames(re_dim)
      latent_scores <- stats::setNames(as.numeric(re_dim[, 1]), dim_levels)
    } else {
      dim_levels <- names(re_dim)
      latent_scores <- stats::setNames(as.numeric(re_dim), dim_levels)
    }

    if (is.null(object_levels)) {
      object_levels <- dim_levels
    } else {
      new_levels <- setdiff(dim_levels, object_levels)
      if (length(new_levels) > 0) {
        object_levels <- c(object_levels, new_levels)
      }
    }

    results_by_dim[[dim]] <- latent_scores
  }

  if (length(results_by_dim) == 0) {
    return(data.frame())
  }

  result <- data.frame(object = object_levels, stringsAsFactors = FALSE)
  names(result)[1] <- object

  for (dim in names(results_by_dim)) {
    col_name <- paste0("latent_", dim)
    scores <- results_by_dim[[dim]]
    result[[col_name]] <- unname(scores[object_levels])
  }

  interaction_specs <- universe_spec[grepl(":", universe_spec)]

  for (spec in interaction_specs) {
    for (dim in dimensions) {
      result <- add_interaction_latent(
        result, re, spec, object, x$data,
        is_multivariate = TRUE, dimension = dim,
        estimator = x$estimator, dimension_var = dimension_var
      )
    }
  }

  result
}

resolve_brms_ranef_param <- function(param_names, dimension, dimension_var = NULL) {
  if (is.null(param_names) || length(param_names) == 0) {
    return(NULL)
  }
  candidates <- c(paste0(dimension, "_Intercept"))
  if (!is.null(dimension_var) && nzchar(dimension_var)) {
    candidates <- c(
      candidates,
      paste0(dimension_var, dimension),
      paste0(dimension_var, gsub(" ", "_", dimension))
    )
  }
  candidates <- unique(c(candidates, dimension, gsub(" ", "_", dimension)))
  matched <- intersect(candidates, param_names)
  if (length(matched) == 0) return(NULL)
  matched[1]
}

extract_object_random_effects <- function(re, object, is_multivariate, dimension = NULL,
                                          estimator = "lme4", dimension_var = NULL) {
  if (estimator == "brms") {
    if (!object %in% names(re)) {
      return(NULL)
    }
    re_array <- re[[object]]

    if (is.null(re_array) || length(dim(re_array)) < 3) {
      return(NULL)
    }

    if (is_multivariate && !is.null(dimension)) {
      param_name <- resolve_brms_ranef_param(dimnames(re_array)[[3]], dimension, dimension_var)
      if (is.null(param_name)) {
        return(NULL)
      }
      param_idx <- which(dimnames(re_array)[[3]] == param_name)
      estimates <- apply(re_array[, , param_idx, drop = FALSE], 2, mean)
      names(estimates) <- dimnames(re_array)[[2]]
      return(estimates)
    } else {
      estimates <- apply(re_array[, , 1, drop = FALSE], 2, mean)
      names(estimates) <- dimnames(re_array)[[2]]
      return(estimates)
    }
  }

  if (is_multivariate && !is.null(dimension)) {
    if (!dimension %in% names(re)) {
      return(NULL)
    }
    re_dim <- re[[dimension]]
    if (!object %in% names(re_dim)) {
      return(NULL)
    }
    return(re_dim[[object]])
  }

  if (!object %in% names(re)) {
    return(NULL)
  }

  re[[object]]
}

add_interaction_latent <- function(result, re, spec, object, data, is_multivariate, dimension,
                                   estimator = "lme4", dimension_var = NULL) {
  parts <- strsplit(spec, ":")[[1]]
  parts <- trimws(parts)

  if (!object %in% parts) {
    warning(
      "Interaction '", spec, "' does not include object '", object, "'. Skipping.",
      call. = FALSE
    )
    return(result)
  }

  other_facet <- parts[parts != object]
  if (length(other_facet) != 1) {
    warning(
      "Interaction '", spec, "' has unexpected structure. Skipping.",
      call. = FALSE
    )
    return(result)
  }
  other_facet <- other_facet[1]

  if (is.null(data) || !other_facet %in% names(data)) {
    warning(
      "Cannot find facet '", other_facet, "' in data. Skipping interaction '",
      spec, "'.",
      call. = FALSE
    )
    return(result)
  }

  other_levels <- unique(data[[other_facet]][!is.na(data[[other_facet]])])
  other_levels <- sort(other_levels)

  re_interaction <- NULL
  matched_spec <- NULL

  lookup_container <- if (estimator != "brms" && is_multivariate && !is.null(dimension)) {
    if (dimension %in% names(re)) re[[dimension]] else NULL
  } else {
    re
  }

  if (!is.null(lookup_container)) {
    spec_candidates <- unique(c(
      spec,
      paste(rev(parts), collapse = ":"),
      paste(parts, collapse = "__"),
      paste(rev(parts), collapse = "__")
    ))
    for (cand in spec_candidates) {
      if (cand %in% names(lookup_container)) {
        re_interaction <- lookup_container[[cand]]
        matched_spec <- cand
        break
      }
    }
  }

  if (is.null(re_interaction)) {
    warning(
      "No random effects found for interaction '", spec, "'. Skipping.",
      call. = FALSE
    )
    return(result)
  }

  # Determine the actual stored factor order from matched_spec so overlapping
  # level labels (e.g. A=1..5, B=1..5 when ranef stores B:A) are never transposed.
  matched_parts <- if (grepl("__", matched_spec, fixed = TRUE)) {
    trimws(strsplit(matched_spec, "__", fixed = TRUE)[[1]])
  } else {
    trimws(strsplit(matched_spec, ":", fixed = TRUE)[[1]])
  }
  obj_first <- length(matched_parts) >= 1 && identical(matched_parts[1], object)

  object_levels <- result[[object]]

  if (estimator == "brms") {
    if (is_multivariate && !is.null(dimension)) {
      param_name <- resolve_brms_ranef_param(dimnames(re_interaction)[[3]], dimension, dimension_var)
      if (is.null(param_name)) {
        warning(
          "No parameter for dimension '", dimension, "' found for interaction '", spec, "'. Skipping.",
          call. = FALSE
        )
        return(result)
      }
      param_idx <- which(dimnames(re_interaction)[[3]] == param_name)
      estimates <- apply(re_interaction[, , param_idx, drop = FALSE], 2, mean)
      names(estimates) <- dimnames(re_interaction)[[2]]
      re_interaction <- estimates
    } else {
      interaction_names <- dimnames(re_interaction)[[2]]
      estimates <- apply(re_interaction[, , 1, drop = FALSE], 2, mean)
      names(estimates) <- interaction_names
      re_interaction <- estimates
    }
  }
  interaction_names <- if (is.data.frame(re_interaction)) {
    rownames(re_interaction)
  } else {
    names(re_interaction)
  }

  for (level in other_levels) {
    level_str <- as.character(level)
    col_name <- if (is_multivariate && !is.null(dimension)) {
      paste0("latent_", other_facet, "_", level_str, "_", dimension)
    } else {
      paste0("latent_", other_facet, "_", level_str)
    }
    if (col_name %in% names(result)) {
      stop("Ambiguous latent column name '", col_name,
        "'. Use distinct facet/level labels.", call. = FALSE)
    }

    latent_values <- numeric(nrow(result))

    for (i in seq_along(object_levels)) {
      obj_level <- as.character(object_levels[i])

      primary_patterns <- if (obj_first) {
        c(
          paste0(obj_level, ":", level_str),
          paste0(obj_level, "_", level_str),
          paste0(obj_level, ".", level_str)
        )
      } else {
        c(
          paste0(level_str, ":", obj_level),
          paste0(level_str, "_", obj_level),
          paste0(level_str, ".", obj_level)
        )
      }
      fallback_patterns <- if (obj_first) {
        c(
          paste0(level_str, ":", obj_level),
          paste0(level_str, "_", obj_level),
          paste0(level_str, ".", obj_level)
        )
      } else {
        c(
          paste0(obj_level, ":", level_str),
          paste0(obj_level, "_", level_str),
          paste0(obj_level, ".", level_str)
        )
      }
      patterns_to_try <- c(primary_patterns, fallback_patterns)

      matched <- FALSE
      for (pattern in patterns_to_try) {
        if (pattern %in% interaction_names) {
          if (is.data.frame(re_interaction)) {
            latent_values[i] <- re_interaction[pattern, 1]
          } else {
            latent_values[i] <- re_interaction[pattern]
          }
          matched <- TRUE
          break
        }
      }

      if (!matched) {
        latent_values[i] <- NA_real_
      }
    }

    result[[col_name]] <- latent_values
  }

  result
}
