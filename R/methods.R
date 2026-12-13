#' S3 Methods for mgt Classes
#'
#' This file defines S3 methods for the gstudy and dstudy classes,
#' including print, summary, plot, and tidy methods.
#'
#' @name mgt-methods
NULL

#' Print Method for gstudy Objects
#'
#' @param x A gstudy object.
#' @param digits Number of digits to display (default 4).
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns x.
#' @export
#' @rdname print.gstudy
# NOTE: print.mgstudy and summary.mgstudy share ~30% of their bodies (sample-size info, VC printing) but the structures differ enough (per-dim loop, cor/cov output) that a clean dedup would touch 4 methods' output. Leave the duplication until the display tests (#27 in audit) are revisited.
print.gstudy <- function(x, digits = 4, scale = c("variance", "sd"), ...) {
  scale <- match.arg(scale)

  cat("Generalizability Study (G Study)\n")
  cat("================================\n\n")

  cat("Estimator:", x$estimator, "\n")
  cat("Formula:", deparse(x$formula), "\n")
  cat("Number of observations:", x$n_obs, "\n")
  cat("Multivariate:", if (x$is_multivariate) "Yes" else "No", "\n\n")

  cat("Object of measurement:", x$object, "\n")
  cat("Facets:", paste(x$facets, collapse = ", "), "\n")

  cat("\n")

  ssi <- x$sample_size_info
  ss_tibble <- x$sample_size_tibble

  if (!is.null(ss_tibble) && nrow(ss_tibble) > 0) {
    cat("Sample Sizes:\n")
    print(ss_tibble, row.names = FALSE)

    # Add nested footnote if exists
    if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
      cat("\nNested details:\n")
      footnote_lines <- format_nested_footnote(ssi$nested)
      for (line in footnote_lines) {
        cat("  ", line, "\n", sep = "")
      }
    }
    cat("\n")
  } else {
    if (!is.null(ssi)) {
      cat("Sample Sizes:\n")

      if (length(ssi$main) > 0) {
        cat(" Main Effects:\n")
        for (i in seq_along(ssi$main)) {
          cat(sprintf("  %s: %.0f\n", names(ssi$main)[i], ssi$main[i]))
        }
      }

      if (length(ssi$interactions) > 0) {
        cat(" Interactions:\n")
        for (i in seq_along(ssi$interactions)) {
          cat(sprintf("  %s: %.0f\n", names(ssi$interactions)[i], ssi$interactions[i]))
        }
      }

      if (!is.null(ssi$residual) && ssi$residual$facets != "" && !is.na(ssi$residual$n)) {
        cat(" Residual:\n")
        cat(sprintf("  %s: %.0f\n", ssi$residual$facets, ssi$residual$n))
      }

      if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
        cat(" Nested Effects:\n")
        nested_lines <- format_nested_info(ssi$nested, indent = 2)
        for (line in nested_lines) {
          cat(line, "\n")
        }
      }
      cat("\n")
    } else if (!is.null(x$facet_n) && length(x$facet_n) > 0) {
      cat("Facet Sample Sizes:\n")
      for (i in seq_along(x$facet_n)) {
        cat(sprintf(" %s: %.0f\n", names(x$facet_n)[i], x$facet_n[i]))
      }
      cat("\n")
    }
  }

  cat("Variance Components:\n")
  vc_summary <- summarize_vc(x$variance_components, digits = digits, scale = scale)
  print_vc_summary(vc_summary, digits = digits, ...)

  invisible(x)
}

print_correlations <- function(correlations, digits = 4, format = c("long", "matrix"),
                               type = c("correlation", "covariance"), model = NULL) {
  format <- match.arg(format)
  type <- match.arg(type)

  if (type == "covariance" && (!is.null(correlations) || !is.null(model))) {
    has_stored_cov <- !is.null(correlations) && (
      (!is.null(correlations$residual_cov) && nrow(correlations$residual_cov) > 0) ||
        (!is.null(correlations$random_effect_cov) && length(correlations$random_effect_cov) > 0)
    )
    if (has_stored_cov) {
      covariances <- correlations
    } else if (!is.null(model) && inherits(model, "brmsfit")) {
      covariances <- extract_covariances_brms(model)
    } else if (!is.null(model) && inherits(model, "aovfit")) {
      covariances <- extract_covariances_aov(model)
    } else {
      warning("Covariance extraction not supported for this model type.", call. = FALSE)
      return(invisible(NULL))
    }

    if (format == "matrix") {
      if (!is.null(covariances$random_effect_cov_matrix) && length(covariances$random_effect_cov_matrix) > 0) {
        for (facet_name in names(covariances$random_effect_cov_matrix)) {
          cat(sprintf("Random Effect Covariances (%s):\n", facet_name))
          cov_mat <- round(covariances$random_effect_cov_matrix[[facet_name]], digits)
          print(cov_mat, quote = FALSE)
          cat("\n")
        }
      }

      if (!is.null(covariances$residual_cov_matrix)) {
        cat("Residual Covariances:\n")
        cov_mat <- round(covariances$residual_cov_matrix, digits)
        print(cov_mat, quote = FALSE)
        cat("\n")
      }
    } else {
      if (!is.null(covariances$random_effect_cov) && length(covariances$random_effect_cov) > 0) {
         for (facet_name in names(covariances$random_effect_cov)) {
           if (!is.null(covariances$random_effect_cov[[facet_name]]) &&
             nrow(covariances$random_effect_cov[[facet_name]]) > 0) {
             cat(sprintf("Random Effect Covariances (%s):\n", facet_name))
             cov_summary <- summarize_cov(covariances$random_effect_cov[[facet_name]], digits)
             print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
             cat("\n")
           }
         }
       }

       if (!is.null(covariances$residual_cov) && nrow(covariances$residual_cov) > 0) {
         cat("Residual Covariances:\n")
         cov_summary <- summarize_cov(covariances$residual_cov, digits)
         print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
        cat("\n")
      }
    }
    return(invisible(NULL))
  }

  if (format == "matrix") {
    if (!is.null(correlations$random_effect_cor_matrix) && length(correlations$random_effect_cor_matrix) > 0) {
      for (facet_name in names(correlations$random_effect_cor_matrix)) {
        cat(sprintf("Correlated Random Effects (%s):\n", facet_name))
        cor_mat <- round(correlations$random_effect_cor_matrix[[facet_name]], digits)
        print(cor_mat, quote = FALSE)
        cat("\n")
      }
    }

    if (!is.null(correlations$residual_cor_matrix)) {
      cat("Residual Correlations:\n")
      cor_mat <- round(correlations$residual_cor_matrix, digits)
      print(cor_mat, quote = FALSE)
      cat("\n")
    }
  } else {
    if (!is.null(correlations$random_effect_cor) && length(correlations$random_effect_cor) > 0) {
      for (facet_name in names(correlations$random_effect_cor)) {
         if (!is.null(correlations$random_effect_cor[[facet_name]]) &&
           nrow(correlations$random_effect_cor[[facet_name]]) > 0) {
           cat(sprintf("Correlated Random Effects (%s):\n", facet_name))
           cor_summary <- summarize_cor(correlations$random_effect_cor[[facet_name]], digits)
           print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
           cat("\n")
         }
       }
     }

     if (!is.null(correlations$residual_cor) && nrow(correlations$residual_cor) > 0) {
       cat("Correlated Residuals:\n")
       cor_summary <- summarize_cor(correlations$residual_cor, digits)
       print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
       cat("\n")
    }
  }
}

#' Print Method for mgstudy Objects
#'
#' @param x An mgstudy object.
#' @param digits Number of digits to display (default 4).
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param cor_format Format for displaying correlations/covariances: "long" (default) or "matrix".
#' @param vc_format Format for displaying variance components: "dimension" (default) or "facet".
#' When "facet", variance components are grouped by facet with inline correlations.
#' @param type Type of association to display: "correlation" (default) or "covariance".
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns x.
#' @export
#' @rdname print.mgstudy
print.mgstudy <- function(x, digits = 4, scale = c("variance", "sd"),
                          cor_format = c("long", "matrix"),
                          vc_format = c("dimension", "facet"),
                          type = c("correlation", "covariance"), ...) {
  scale <- match.arg(scale)
  cor_format <- match.arg(cor_format)
  vc_format <- match.arg(vc_format)
  type <- match.arg(type)

  if (isTRUE(x$long_format_multivariate)) {
    cat("Multivariate Generalizability Study (MG Study)\n")
    cat("(Long-Format - Unbalanced)\n")
    cat("=============================================\n\n")

    cat("Estimator:", x$estimator, "\n")
    cat("Dimension Variable:", x$dimension_var, "\n")
    cat("Number of observations:", x$n_obs, "\n")
    cat("Dimensions:", paste(x$dimensions, collapse = ", "), "\n\n")
  } else if (isTRUE(x$is_unbalanced)) {
    cat("Multivariate Generalizability Study (MG Study)\n")
    cat("(Unbalanced - Different sample sizes per dimension)\n")
    cat("=============================================\n\n")

    cat("Estimator:", x$estimator, "\n")
    cat("Formula:", deparse(x$formula), "\n")
    cat("Number of observations:", x$n_obs, "\n")
    cat("Dimensions:", paste(x$dimensions, collapse = ", "), "\n")
    if (!is.null(x$n_per_dim)) {
      cat("\nPer-dimension totals:\n")
      for (d in names(x$n_per_dim)) {
        cat("  ", d, ":", x$n_per_dim[[d]], "\n")
      }
    }
    cat("\n")
  } else {
    cat("Multivariate Generalizability Study (MG Study)\n")
    cat("=============================================\n\n")

    cat("Estimator:", x$estimator, "\n")
    cat("Formula:", deparse(x$formula), "\n")
    cat("Number of observations:", x$n_obs, "\n")
    cat("Dimensions:", paste(x$dimensions, collapse = ", "), "\n\n")
  }

  cat("Object of measurement:", x$object, "\n")
  cat("Facets:", paste(x$facets, collapse = ", "), "\n")

  ssi <- x$sample_size_info
  ss_tibble <- x$sample_size_tibble

  if (!is.null(ss_tibble) && nrow(ss_tibble) > 0) {
    cat("\nSample Sizes:\n")
    print(ss_tibble, row.names = FALSE)

    if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
      cat("\nNested details:\n")
      footnote_lines <- format_nested_footnote(ssi$nested)
      for (line in footnote_lines) {
        cat(" ", line, "\n", sep = "")
      }
    }
    cat("\n")
  } else {
    if (!is.null(ssi)) {
      cat("\nSample Sizes:\n")

      if (length(ssi$main) > 0) {
        cat(" Main Effects:\n")
        for (i in seq_along(ssi$main)) {
          cat(sprintf(" %s: %.0f\n", names(ssi$main)[i], ssi$main[i]))
        }
      }
      cat("\n")
    } else if (!is.null(x$facet_n) && length(x$facet_n) > 0) {
      cat("Facet Sample Sizes:\n")
      for (i in seq_along(x$facet_n)) {
        cat(sprintf(" %s: %.0f\n", names(x$facet_n)[i], x$facet_n[i]))
      }
      cat("\n")
    }
  }

  if (vc_format == "dimension") {
    cat("Variance Components (by dimension):\n")
    for (dim in x$dimensions) {
      cat(sprintf("\nDimension: %s\n", dim))
      vc_dim <- x$variance_components[x$variance_components$dim == dim, ]
      vc_summary <- summarize_vc(vc_dim, digits = digits, scale = scale)
      print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)
    }

    if (!is.null(x$correlations)) {
      cat("\n")
      print_correlations(x$correlations, digits = digits, format = cor_format,
        type = type, model = x$model)
    }
  } else {
    cat("Variance Components (by facet):\n")
    unique_components <- unique(x$variance_components$component)

    if (type == "covariance") {
      has_stored_cov <- !is.null(x$correlations) && (
        (!is.null(x$correlations$residual_cov) && nrow(x$correlations$residual_cov) > 0) ||
          (!is.null(x$correlations$random_effect_cov) && length(x$correlations$random_effect_cov) > 0)
      )
      if (has_stored_cov) {
        covariances <- x$correlations
      } else if (!is.null(x$model) && isTRUE(x$long_format_multivariate) && inherits(x$model, "brmsfit")) {
        covariances <- extract_covariances_brms_long_format(
          x$model, x$dimension_var, x$data, x$variance_components
        )
      } else if (!is.null(x$model) && inherits(x$model, "brmsfit")) {
        covariances <- extract_covariances_brms(x$model)
      } else if (!is.null(x$model) && inherits(x$model, "aovfit")) {
        covariances <- extract_covariances_aov(x$model)
      } else {
        covariances <- NULL
      }
    } else {
      covariances <- NULL
    }

    for (comp in unique_components) {
      cat(sprintf("\nFacet: %s\n", comp))
      vc_comp <- x$variance_components[x$variance_components$component == comp, ]
      vc_summary <- summarize_vc(vc_comp, digits = digits, scale = scale)
      print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)

      if (type == "covariance" && !is.null(covariances) &&
        !is.null(covariances$random_effect_cov) &&
        !is.null(covariances$random_effect_cov[[comp]])) {
        cat(sprintf("Covariances (%s):\n", comp))
        cov_summary <- summarize_cov(covariances$random_effect_cov[[comp]], digits)
        print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
        cat("\n")
      } else if (!is.null(x$correlations$random_effect_cor) &&
        !is.null(x$correlations$random_effect_cor[[comp]])) {
        cat(sprintf("Correlations (%s):\n", comp))
        cor_summary <- summarize_cor(x$correlations$random_effect_cor[[comp]], digits)
        print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
        cat("\n")
      }
    }

    if (type == "covariance" && !is.null(covariances) &&
      !is.null(covariances$residual_cov) && nrow(covariances$residual_cov) > 0) {
      cat("\nResidual Covariances:\n")
      if (cor_format == "matrix") {
        if (!is.null(covariances$residual_cov_matrix)) {
          cov_mat <- round(covariances$residual_cov_matrix, digits)
          print(cov_mat, quote = FALSE)
        }
      } else {
        cov_summary <- summarize_cov(covariances$residual_cov, digits)
        print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
      }
    } else if (!is.null(x$correlations$residual_cor) &&
      nrow(x$correlations$residual_cor) > 0) {
      cat("\nResidual Correlations:\n")
      if (cor_format == "matrix") {
        if (!is.null(x$correlations$residual_cor_matrix)) {
          cor_mat <- round(x$correlations$residual_cor_matrix, digits)
          print(cor_mat, quote = FALSE)
        }
      } else {
        cor_summary <- summarize_cor(x$correlations$residual_cor, digits)
        print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
      }
    }
  }

  invisible(x)
}

#' Print Method for dstudy Objects
#'
#' @param x A dstudy object.
#' @param digits Number of digits to display (default 4).
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param sem Logical; if TRUE, include standard errors of measurement
#'   (sem_rel and sem_abs) in the output. Default is FALSE.
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns x.
#' @export
#' @rdname print.dstudy
print.dstudy <- function(x, digits = 4, scale = c("variance", "sd"), sem = FALSE, ...) {
  scale <- match.arg(scale)

  cat("Decision Study (D-Study)\n")
  cat("========================\n\n")

  cat("Based on G Study with", x$gstudy$estimator, "estimator\n")
  cat("Object of measurement:", x$object, "\n")

  # Display universe components
  if (!is.null(x$universe) && length(x$universe) > 0) {
    cat("Universe components:", paste(x$universe, collapse = ", "), "\n")
  }

  error_components <- identify_error_components(
    x$variance_components, x$universe, x$error,
    x$residual_composition, aggregation = x$aggregation
  )
  cat("Error components for relative error (sigma2_delta):",
    paste(error_components$relative, collapse = ", "), "\n")
  cat("Error components for absolute error (sigma2_delta_abs):",
    paste(error_components$absolute, collapse = ", "), "\n\n")

  nested_info <- extract_nested_info(x$gstudy)

  if (x$is_sweep) {
    if (!is.null(nested_info) && length(nested_info) > 0) {
      nest_desc <- vapply(nested_info, function(rel) {
        paste0(rel$nested_facet, " per ", rel$nesting_facet)
      }, character(1))
      cat("Nested sample sizes (per nesting unit):", paste(unique(nest_desc), collapse = ", "), "\n\n")
    }
    has_dim <- "dim" %in% names(x$coefficients)
    has_estimate <- "estimate" %in% names(x$coefficients)

    if (has_dim) {
      dims <- unique(x$coefficients$dim)
      dim_coeffs <- x$coefficients[x$coefficients$dim != "Composite", ]
      composite_coeffs <- x$coefficients[x$coefficients$dim == "Composite", ]
      cat("Sample Size Sweep (by dimension):\n\n")
      for (d in setdiff(dims, "Composite")) {
        cat(sprintf("Dimension: %s\n", d))
        cat(paste(rep("-", 40), collapse = ""), "\n")
        coefs <- dim_coeffs[dim_coeffs$dim == d, ]

        if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
          coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs"), drop = FALSE]
        }
        print(coefs, digits = digits, row.names = FALSE, ...)
        cat("\n")
      }
      if (nrow(composite_coeffs) > 0) {
        weights_str <- paste(round(x$weights, digits), collapse = ", ")
        cat(sprintf("Composite (weights: %s)\n", weights_str))
        cat(paste(rep("-", 40), collapse = ""), "\n")
        if (!sem && all(c("sem_rel", "sem_abs") %in% names(composite_coeffs))) {
          composite_coeffs <- composite_coeffs[, !names(composite_coeffs) %in% c("sem_rel", "sem_abs"), drop = FALSE]
        }
        print(composite_coeffs, digits = digits, row.names = FALSE, ...)
        cat("\n")
      }
    } else {
      cat("Sample Size Sweep:\n")
      coefs <- x$coefficients

      if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
        coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs")]
      }
      print(coefs, digits = digits, ...)
    }
  } else {
    # Display per-dimension sample sizes if available
    if (!is.null(x$n_tibble) && nrow(x$n_tibble) > 0) {
      cat("Sample Sizes (per dimension):\n")
      dims <- unique(x$n_tibble$dim)
      for (d in dims) {
        dim_n <- x$n_tibble[x$n_tibble$dim == d, ]
        n_str <- paste(sprintf("%s = %s", dim_n$facet, dim_n$n), collapse = ", ")
        cat(sprintf("  %s: %s\n", d, n_str))
      }
      cat("\n")
    } else {
      cat("Sample Sizes:\n")
      print_dstudy_sample_sizes(x$n, nested_info)
      cat("\n")
    }

    cat("Variance Components:\n")
    vc_summary <- summarize_vc(x$variance_components, digits = digits, scale = scale)
    print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)
    cat("\n")

    cat("Coefficients:\n")
    coefs <- x$coefficients

    if ("dim" %in% names(coefs) && "Composite" %in% coefs$dim) {
      coefs <- coefs[order(coefs$dim == "Composite"), ]
    }
    if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
      coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs")]
    }
    print(coefs, digits = digits, row.names = FALSE, ...)

    invisible(x)
  }
}

print_dstudy_sample_sizes <- function(n, nested_info = NULL) {
  # Map each nested facet to its immediate nesting parent (smallest per-group count)
  parent_of <- list()
  if (!is.null(nested_info) && length(nested_info) > 0) {
    for (rel in nested_info) {
      nf <- rel$nested_facet
      pf <- rel$nesting_facet
      hm <- rel$harmonic_mean_per_group
      if (is.null(nf) || is.null(pf)) next
      if (is.null(parent_of[[nf]]) || (!is.null(hm) && is.finite(hm) && hm < parent_of[[nf]]$hm)) {
        parent_of[[nf]] <- list(parent = pf, hm = if (!is.null(hm)) hm else Inf)
      }
    }
  }

  fmt_n <- function(val) {
    if (is.numeric(val) && is.finite(val) && abs(val - round(val)) < 1e-9) {
      sprintf("%.0f", val)
    } else {
      format(val, digits = 4)
    }
  }

  for (name in names(n)) {
    val <- n[[name]]
    if (!is.null(parent_of[[name]])) {
      parent <- parent_of[[name]]$parent
      if (parent %in% names(n) && is.numeric(val) && is.numeric(n[[parent]])) {
        total_val <- val * n[[parent]]
        cat(sprintf(" %s: %s (per %s; %s total)\n", name, fmt_n(val), parent, fmt_n(total_val)))
      } else {
        cat(sprintf(" %s: %s (per %s)\n", name, fmt_n(val), parent))
      }
    } else {
      cat(sprintf(" %s: %s\n", name, fmt_n(val)))
    }
  }
}

identify_error_components <- function(vc, universe_spec, error_spec,
                                      residual_composition = NULL,
                                      aggregation = NULL) {
  components <- if ("dim" %in% names(vc)) {
    unique(vc$component[vc$dim != "Composite"])
  } else {
    unique(vc$component)
  }

  universe_parsed <- parse_specification(universe_spec)
  error_parsed <- if (!is.null(error_spec)) parse_specification(error_spec) else NULL
  agg_parsed <- if (!is.null(aggregation)) parse_specification(aggregation) else NULL

  cls <- classify_error_components(components, universe_parsed, error_parsed, agg_parsed)
  relative_components <- components[cls$is_relative_error]
  absolute_components <- components[cls$is_absolute_error]

  if (!is.null(residual_composition) && residual_composition != "") {
    relative_components <- vapply(relative_components, function(comp) {
      if (comp == "Residual") paste0(residual_composition, " (Residual)") else comp
    }, character(1), USE.NAMES = FALSE)
    absolute_components <- vapply(absolute_components, function(comp) {
      if (comp == "Residual") paste0(residual_composition, " (Residual)") else comp
    }, character(1), USE.NAMES = FALSE)
  }

  list(
    relative = relative_components,
    absolute = absolute_components
  )
}

is_rel_error_component <- function(component, universe_spec) {
  if (component %in% universe_spec) {
    return(FALSE)
  }

  if (component == "Residual") {
    return(TRUE)
  }

  facets <- parse_component_facets(component)

  any(universe_spec %in% facets)
}

#' Summary Method for gstudy Objects
#'
#' @param object A gstudy object.
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param digits Number of digits to display (default 4).
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns object.
#' @export
#' @rdname summary.gstudy
summary.gstudy <- function(object, scale = c("variance", "sd"), digits = 4, ...) {
  scale <- match.arg(scale)

  cat("=== G Study Summary ===\n\n")

  cat("Design Information:\n")
  cat(" Estimator:", object$estimator, "\n")
  cat(" Formula:", deparse(object$formula), "\n")
  cat(" Observations:", object$n_obs, "\n")
  cat(" Multivariate:", if (object$is_multivariate) "Yes" else "No", "\n\n")

  cat("Facet Information:\n")
  cat(" Object of measurement:", object$object, "\n")
  cat(" Facets:", paste(object$facets, collapse = ", "), "\n")

  ssi <- object$sample_size_info
  ss_tibble <- object$sample_size_tibble

  if (!is.null(ss_tibble) && nrow(ss_tibble) > 0) {
    cat("\nSample Sizes:\n")
    print(ss_tibble, row.names = FALSE)

    # Add nested footnote if exists
    if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
      cat("\nNested details:\n")
      footnote_lines <- format_nested_footnote(ssi$nested)
      for (line in footnote_lines) {
        cat("  ", line, "\n", sep = "")
      }
    }
    cat("\n")
  } else {
    if (!is.null(ssi)) {
      cat("\nSample Sizes:\n")

      if (length(ssi$main) > 0) {
        cat(" Main Effects:\n")
        for (i in seq_along(ssi$main)) {
          cat(sprintf("  %s: %.0f\n", names(ssi$main)[i], ssi$main[i]))
        }
      }

      if (length(ssi$interactions) > 0) {
        cat(" Interactions:\n")
        for (i in seq_along(ssi$interactions)) {
          cat(sprintf("  %s: %.0f\n", names(ssi$interactions)[i], ssi$interactions[i]))
        }
      }

      if (!is.null(ssi$residual) && ssi$residual$facets != "" && !is.na(ssi$residual$n)) {
        cat(" Residual:\n")
        cat(sprintf("  %s: %.0f\n", ssi$residual$facets, ssi$residual$n))
      }

      if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
        cat(" Nested Effects:\n")
        nested_lines <- format_nested_info(ssi$nested, indent = 2)
        for (line in nested_lines) {
          cat(line, "\n")
        }
      }
      cat("\n")
    } else if (!is.null(object$facet_n) && length(object$facet_n) > 0) {
      cat(" Facet Sample Sizes:\n")
      for (i in seq_along(object$facet_n)) {
        cat(sprintf("  %s: %.0f\n", names(object$facet_n)[i], object$facet_n[i]))
      }
      cat("\n")
    }
  }

  cat("Variance Components:\n")
  vc_summary <- summarize_vc(object$variance_components, digits = digits, scale = scale)
  print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)

  cat("\nTotal variance:", sum(object$variance_components$var, na.rm = TRUE), "\n")

  invisible(object)
}

#' Summary Method for mgstudy Objects
#'
#' @param object An mgstudy object.
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param digits Number of digits to display (default 4).
#' @param cor_format Format for displaying correlations/covariances: "long" (default) or "matrix".
#' @param vc_format Format for displaying variance components: "dimension" (default) or "facet".
#' When "facet", variance components are grouped by facet with inline correlations.
#' @param type Type of association to display: "correlation" (default) or "covariance".
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns object.
#' @export
#' @rdname summary.mgstudy
summary.mgstudy <- function(object, scale = c("variance", "sd"), digits = 4,
                            cor_format = c("long", "matrix"),
                            vc_format = c("dimension", "facet"),
                            type = c("correlation", "covariance"), ...) {
  scale <- match.arg(scale)
  cor_format <- match.arg(cor_format)
  vc_format <- match.arg(vc_format)
  type <- match.arg(type)

  if (isTRUE(object$long_format_multivariate)) {
    cat("=== Multivariate G Study Summary ===\n")
    cat("(Long-Format - Unbalanced)\n\n")

    cat("Design Information:\n")
    cat(" Estimator:", object$estimator, "\n")
    cat(" Dimension Variable:", object$dimension_var, "\n")
    cat(" Observations:", object$n_obs, "\n")
    cat(" Dimensions:", paste(object$dimensions, collapse = ", "), "\n\n")
  } else {
    cat("=== Multivariate G Study Summary ===\n\n")

    cat("Design Information:\n")
    cat(" Estimator:", object$estimator, "\n")
    cat(" Formula:", deparse(object$formula), "\n")
    cat(" Observations:", object$n_obs, "\n")
    cat(" Dimensions:", paste(object$dimensions, collapse = ", "), "\n\n")
  }

  cat("Facet Information:\n")
  cat(" Object of measurement:", object$object, "\n")
  cat(" Facets:", paste(object$facets, collapse = ", "), "\n")

  ssi <- object$sample_size_info
  ss_tibble <- object$sample_size_tibble

  if (!is.null(ss_tibble) && nrow(ss_tibble) > 0) {
    cat("\nSample Sizes:\n")
    print(ss_tibble, row.names = FALSE)

    if (!is.null(ssi$nested) && length(ssi$nested) > 0) {
      cat("\nNested details:\n")
      footnote_lines <- format_nested_footnote(ssi$nested)
      for (line in footnote_lines) {
        cat(" ", line, "\n", sep = "")
      }
    }
    cat("\n")
  } else {
    if (!is.null(ssi)) {
      cat("\nSample Sizes:\n")

      if (length(ssi$main) > 0) {
        cat(" Main Effects:\n")
        for (i in seq_along(ssi$main)) {
          cat(sprintf(" %s: %.0f\n", names(ssi$main)[i], ssi$main[i]))
        }
      }
      cat("\n")
    } else if (!is.null(object$facet_n) && length(object$facet_n) > 0) {
      cat(" Facet Sample Sizes:\n")
      for (i in seq_along(object$facet_n)) {
        cat(sprintf(" %s: %.0f\n", names(object$facet_n)[i], object$facet_n[i]))
      }
      cat("\n")
    }
  }

  if (vc_format == "dimension") {
    cat("Variance Components (by dimension):\n")
    for (dim in object$dimensions) {
      cat(sprintf("\nDimension: %s\n", dim))
      vc_dim <- object$variance_components[object$variance_components$dim == dim, ]
      vc_summary <- summarize_vc(vc_dim, digits = digits, scale = scale)
      print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)
    }

    if (!is.null(object$correlations)) {
      cat("\n")
      print_correlations(object$correlations, digits = digits, format = cor_format,
        type = type, model = object$model)
    }
  } else {
    cat("Variance Components (by facet):\n")
    unique_components <- unique(object$variance_components$component)

    if (type == "covariance") {
      has_stored_cov <- !is.null(object$correlations) && (
        (!is.null(object$correlations$residual_cov) && nrow(object$correlations$residual_cov) > 0) ||
          (!is.null(object$correlations$random_effect_cov) && length(object$correlations$random_effect_cov) > 0)
      )
      if (has_stored_cov) {
        covariances <- object$correlations
      } else if (!is.null(object$model) && isTRUE(object$long_format_multivariate) && inherits(object$model, "brmsfit")) {
        covariances <- extract_covariances_brms_long_format(
          object$model, object$dimension_var, object$data, object$variance_components
        )
      } else if (!is.null(object$model) && inherits(object$model, "brmsfit")) {
        covariances <- extract_covariances_brms(object$model)
      } else if (!is.null(object$model) && inherits(object$model, "aovfit")) {
        covariances <- extract_covariances_aov(object$model)
      } else {
        covariances <- NULL
      }
    } else {
      covariances <- NULL
    }

    for (comp in unique_components) {
      cat(sprintf("\nFacet: %s\n", comp))
      vc_comp <- object$variance_components[object$variance_components$component == comp, ]
      vc_summary <- summarize_vc(vc_comp, digits = digits, scale = scale)
      print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)

      if (type == "covariance" && !is.null(covariances) &&
        !is.null(covariances$random_effect_cov) &&
        !is.null(covariances$random_effect_cov[[comp]])) {
        cat(sprintf("Covariances (%s):\n", comp))
        cov_summary <- summarize_cov(covariances$random_effect_cov[[comp]], digits)
        print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
        cat("\n")
      } else if (!is.null(object$correlations$random_effect_cor) &&
        !is.null(object$correlations$random_effect_cor[[comp]])) {
        cat(sprintf("Correlations (%s):\n", comp))
        cor_summary <- summarize_cor(object$correlations$random_effect_cor[[comp]], digits)
        print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
        cat("\n")
      }
    }

    if (type == "covariance" && !is.null(covariances) &&
      !is.null(covariances$residual_cov) && nrow(covariances$residual_cov) > 0) {
      cat("\nResidual Covariances:\n")
      if (cor_format == "matrix") {
        if (!is.null(covariances$residual_cov_matrix)) {
          cov_mat <- round(covariances$residual_cov_matrix, digits)
          print(cov_mat, quote = FALSE)
        }
      } else {
        cov_summary <- summarize_cov(covariances$residual_cov, digits)
        print_vc_summary(cov_summary, digits = digits, row.names = FALSE)
      }
    } else if (!is.null(object$correlations$residual_cor) &&
      nrow(object$correlations$residual_cor) > 0) {
      cat("\nResidual Correlations:\n")
      if (cor_format == "matrix") {
        if (!is.null(object$correlations$residual_cor_matrix)) {
          cor_mat <- round(object$correlations$residual_cor_matrix, digits)
          print(cor_mat, quote = FALSE)
        }
      } else {
        cor_summary <- summarize_cor(object$correlations$residual_cor, digits)
        print_vc_summary(cor_summary, digits = digits, row.names = FALSE)
      }
    }
  }

  invisible(object)
}

#' Summary Method for dstudy Objects
#'
#' @param object A dstudy object.
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @param digits Number of digits to display (default 4).
#' @param sem Logical; if TRUE, include standard errors of measurement
#'   (sem_rel and sem_abs) in the output. Default is FALSE.
#' @param ... Additional arguments (ignored).
#' @return Invisibly returns object.
#' @export
#' @rdname summary.dstudy
summary.dstudy <- function(object, scale = c("variance", "sd"), digits = 4, sem = FALSE, ...) {
  scale <- match.arg(scale)

  cat("=== D-Study Summary ===\n\n")

  cat("Object of measurement:", object$object, "\n")
  cat("Based on G Study:", paste(deparse(object$gstudy$formula), collapse = " "), "\n\n")

  nested_info <- extract_nested_info(object$gstudy)

  if (object$is_sweep) {
    if (!is.null(nested_info) && length(nested_info) > 0) {
      nest_desc <- vapply(nested_info, function(rel) {
        paste0(rel$nested_facet, " per ", rel$nesting_facet)
      }, character(1))
      cat("Nested sample sizes (per nesting unit):", paste(unique(nest_desc), collapse = ", "), "\n\n")
    }
    has_dim <- "dim" %in% names(object$coefficients)
    if (has_dim) {
      dims <- unique(object$coefficients$dim)
      cat("Sample Size Sweep Results (by dimension):\n\n")
      for (d in dims) {
        cat(sprintf("Dimension: %s\n", d))
        cat(paste(rep("-", 40), collapse = ""), "\n")
        coefs <- object$coefficients[object$coefficients$dim == d, , drop = FALSE]
        coefs <- coefs[, names(coefs) != "dim", drop = FALSE]
        if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
          coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs"), drop = FALSE]
        }
        print_vc_summary(round_vc_columns(coefs, digits), digits = digits, row.names = FALSE, ...)

        if ("g" %in% names(coefs) && nrow(coefs) > 0) {
          best_g <- coefs[which.max(coefs$g), , drop = FALSE]
          cat("\nHighest G coefficient for", d, ":\n")
          print_vc_summary(round_vc_columns(best_g, digits), digits = digits, row.names = FALSE)
        }
        cat("\n")
      }
    } else {
      cat("Sample Size Sweep Results:\n")
      coefs <- object$coefficients
      if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
        coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs"), drop = FALSE]
      }
      print_vc_summary(round_vc_columns(coefs, digits), digits = digits, row.names = FALSE, ...)

      # Find optimal configurations
      if ("g" %in% names(coefs) && nrow(coefs) > 0) {
        best_g <- coefs[which.max(coefs$g), , drop = FALSE]
        cat("\nHighest G coefficient:\n")
        print_vc_summary(round_vc_columns(best_g, digits), digits = digits, row.names = FALSE)
      }
    }
  } else {
    if (!is.null(object$n_tibble) && nrow(object$n_tibble) > 0) {
      cat("Sample Sizes (per dimension):\n")
      dims <- unique(object$n_tibble$dim)
      for (d in dims) {
        dim_n <- object$n_tibble[object$n_tibble$dim == d, , drop = FALSE]
        n_str <- paste(sprintf("%s = %s", dim_n$facet, dim_n$n), collapse = ", ")
        cat(sprintf("  %s: %s\n", d, n_str))
      }
      cat("\n")
    } else {
      cat("Sample Sizes:\n")
      print_dstudy_sample_sizes(object$n, nested_info)
      cat("\n")
    }

    cat("Variance Components:\n")
    vc_summary <- summarize_vc(object$variance_components, digits = digits, scale = scale)
    print_vc_summary(vc_summary, digits = digits, row.names = FALSE, ...)
    cat("\n")

    cat("Coefficients:\n")
    coefs <- object$coefficients
    if (!sem && all(c("sem_rel", "sem_abs") %in% names(coefs))) {
      coefs <- coefs[, !names(coefs) %in% c("sem_rel", "sem_abs"), drop = FALSE]
    }
    print_vc_summary(round_vc_columns(coefs, digits), digits = digits, row.names = FALSE, ...)
  }

  invisible(object)
}

#' Plot Method for gstudy Objects
#'
#' @param x A gstudy object.
#' @param type Type of plot: "variance", "proportion", or "forest".
#' @param ... Additional arguments passed to plotting functions.
#' @return A ggplot object (invisibly).
#' @export
#' @rdname plot.gstudy
plot.gstudy <- function(x, type = c("variance", "proportion", "forest"), ...) {
  type <- match.arg(type)

  # Check if ggplot2 is available
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  vc <- x$variance_components

  p <- switch(type,
    "variance" = {
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$var), y = .data$var)) +
        ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Variance Components",
          x = "Component",
          y = "Variance Estimate"
        ) +
        ggplot2::theme_minimal()
    },
    "proportion" = {
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$pct), y = .data$pct)) +
        ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Proportion of Total Variance",
          x = "Component",
          y = "Percentage (%)"
        ) +
        ggplot2::theme_minimal()
    },
    "forest" = {
      # Forest plot with confidence intervals (if available)
      if (!all(c("lower", "upper") %in% names(vc))) {
        warning("Confidence intervals not available. Using 'variance' plot instead.",
          call. = FALSE
        )
        return(plot.gstudy(x, type = "variance", ...))
      }
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$var), y = .data$var)) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0.2) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Variance Components with Confidence Intervals",
          x = "Component",
          y = "Variance Estimate"
        ) +
        ggplot2::theme_minimal()
    }
  )

  print(p)
  invisible(p)
}

#' Plot Method for mgstudy Objects
#'
#' @param x An mgstudy object.
#' @param type Type of plot: "variance", "proportion", or "forest".
#' @param ... Additional arguments passed to plotting functions.
#' @return A ggplot object (invisibly).
#' @export
#' @rdname plot.mgstudy
plot.mgstudy <- function(x, type = c("variance", "proportion", "forest"), ...) {
  type <- match.arg(type)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  vc <- x$variance_components

  p <- switch(type,
    "variance" = {
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$var), y = .data$var)) +
        ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Variance Components by Dimension",
          x = "Component",
          y = "Variance Estimate"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::facet_wrap(~dim, scales = "free_x")
    },
    "proportion" = {
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$pct), y = .data$pct)) +
        ggplot2::geom_bar(stat = "identity", fill = "steelblue") +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Proportion of Total Variance by Dimension",
          x = "Component",
          y = "Percentage (%)"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::facet_wrap(~dim)
    },
    "forest" = {
      if (!all(c("lower", "upper") %in% names(vc))) {
        warning("Confidence intervals not available. Using 'variance' plot instead.",
          call. = FALSE
        )
        return(plot.mgstudy(x, type = "variance", ...))
      }
      ggplot2::ggplot(vc, ggplot2::aes(x = stats::reorder(.data$component, -.data$var), y = .data$var)) +
        ggplot2::geom_point(size = 3) +
        ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), width = 0.2) +
        ggplot2::coord_flip() +
        ggplot2::labs(
          title = "Variance Components with Confidence Intervals by Dimension",
          x = "Component",
          y = "Variance Estimate"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::facet_wrap(~dim, scales = "free_x")
    }
  )

  print(p)
  invisible(p)
}

#' Plot Method for dstudy Objects
#'
#' @param x A dstudy object.
#' @param type Type of plot: "coefficients" or "sweep".
#' @param coefficient Which coefficient to plot: "g", "phi", or "both".
#' @param ... Additional arguments passed to plotting functions.
#' @return A ggplot object (invisibly).
#' @export
#' @rdname plot.dstudy
plot.dstudy <- function(x, type = c("coefficients", "sweep"), coefficient = c("both", "g", "phi"), ...) {
  type <- match.arg(type)
  coefficient <- match.arg(coefficient)

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.", call. = FALSE)
  }

  if (type == "sweep") {
    if (!x$is_sweep) {
      warning(
        "Plot is not defined for individual g and phi coefficients. ",
        "n must be a vector (or list of vectors) to create a sweep plot.",
        call. = FALSE
      )
      return(invisible(NULL))
    }

    coefs <- x$coefficients
    facet_names <- names(x$n)

    if (length(facet_names) == 0) {
      stop("No facet information available for sweep plot.", call. = FALSE)
    }

    sweeping_facets <- if (isTRUE(x$n_per_dim$is_sweep)) {
      facet_names[vapply(facet_names, function(f) {
        any(vapply(x$n_per_dim$n_list, function(dim_n) {
          length(dim_n[[f]]) > 1
        }, logical(1)))
      }, logical(1))]
    } else {
      facet_names[sapply(x$n, length) > 1]
    }

    if (length(sweeping_facets) == 0) {
      warning(
        "No sweeping facets found. n contains only single values.",
        call. = FALSE
      )
      return(invisible(NULL))
    }

    x_var <- sweeping_facets[1]
    group_var <- if (length(sweeping_facets) > 1) sweeping_facets[2] else NULL

    is_multivariate <- x$is_multivariate && "dim" %in% names(coefs)

    if (coefficient == "both") {
      coef_long <- tidyr::pivot_longer(
        coefs,
        cols = c("g", "phi"),
        names_to = "coefficient_type",
        values_to = "value"
      )
      coef_long$coefficient_type <- factor(
        coef_long$coefficient_type,
        levels = c("g", "phi"),
        labels = c("G (Relative)", "Phi (Absolute)")
      )

      if (!is.null(group_var)) {
        p <- ggplot2::ggplot(coef_long, ggplot2::aes(x = .data[[x_var]], y = .data$value, color = .data[[group_var]], group = .data[[group_var]])) +
          ggplot2::geom_line(linewidth = 1) +
          ggplot2::geom_point(size = 2) +
          ggplot2::ylim(0, 1) +
          ggplot2::labs(
            title = "Coefficients Across Sample Sizes",
            x = x_var,
            y = "Coefficient Value",
            color = group_var
          ) +
          ggplot2::theme_minimal()
      } else {
        p <- ggplot2::ggplot(coef_long, ggplot2::aes(x = .data[[x_var]], y = .data$value, color = .data$coefficient_type)) +
          ggplot2::geom_line(linewidth = 1) +
          ggplot2::geom_point(size = 2) +
          ggplot2::ylim(0, 1) +
          ggplot2::labs(
            title = "Coefficients Across Sample Sizes",
            x = x_var,
            y = "Coefficient Value",
            color = "Coefficient"
          ) +
          ggplot2::theme_minimal()
      }

      if (is_multivariate) {
        p <- p + ggplot2::facet_grid(coefficient_type ~ dim)
      } else {
        p <- p + ggplot2::facet_wrap(~coefficient_type)
      }
    } else {
      y_var <- coefficient
      y_label <- if (coefficient == "g") "G Coefficient" else "Phi Coefficient"

      if (!is.null(group_var)) {
        p <- ggplot2::ggplot(coefs, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]], color = .data[[group_var]], group = .data[[group_var]])) +
          ggplot2::geom_line(linewidth = 1) +
          ggplot2::geom_point(size = 2) +
          ggplot2::ylim(0, 1) +
          ggplot2::labs(
            title = paste(y_label, "Across Sample Sizes"),
            x = x_var,
            y = y_label,
            color = group_var
          ) +
          ggplot2::theme_minimal()
      } else {
        p <- ggplot2::ggplot(coefs, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]])) +
          ggplot2::geom_line(linewidth = 1, color = "steelblue") +
          ggplot2::geom_point(size = 2, color = "steelblue") +
          ggplot2::ylim(0, 1) +
          ggplot2::labs(
            title = paste(y_label, "Across Sample Sizes"),
            x = x_var,
            y = y_label
          ) +
          ggplot2::theme_minimal()
      }

      if (is_multivariate) {
        p <- p + ggplot2::facet_wrap(~dim)
      }
    }

    print(p)
    invisible(p)
  } else {
    coefs <- x$coefficients
    if (!"g" %in% names(coefs)) {
      stop("Coefficients not available for plotting.", call. = FALSE)
    }

    if ("estimate" %in% names(coefs) && any(coefs$estimate == "scaled")) {
      coefs <- coefs[coefs$estimate == "scaled", , drop = FALSE]
    }

    cols_to_plot <- if (coefficient == "both") c("g", "phi") else coefficient
    label_map <- c(g = "G (Relative)", phi = "Phi (Absolute)")
    is_mv <- isTRUE(x$is_multivariate) && "dim" %in% names(coefs) && length(unique(coefs$dim)) > 1

    if (is_mv) {
      dim_levels <- c(setdiff(unique(coefs$dim), "Composite"),
                      intersect("Composite", unique(coefs$dim)))
      coef_long <- tidyr::pivot_longer(
        coefs,
        cols = dplyr::all_of(cols_to_plot),
        names_to = "coefficient_type",
        values_to = "value"
      )
      coef_long$dim <- factor(coef_long$dim, levels = dim_levels)
      coef_long$coefficient_type <- factor(
        coef_long$coefficient_type,
        levels = cols_to_plot,
        labels = unname(label_map[cols_to_plot])
      )

      p <- ggplot2::ggplot(
        coef_long,
        ggplot2::aes(x = .data$dim, y = .data$value, fill = .data$coefficient_type)
      ) +
        ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.7), width = 0.65) +
        ggplot2::ylim(0, 1) +
        ggplot2::labs(
          title = "Generalizability and Dependability Coefficients by Dimension",
          x = "Dimension",
          y = "Value",
          fill = "Coefficient"
        ) +
        ggplot2::theme_minimal()
    } else {
      coef_df <- data.frame(
        coefficient = factor(unname(label_map[cols_to_plot]), levels = unname(label_map[cols_to_plot])),
        value = vapply(cols_to_plot, function(col) coefs[[col]][1], numeric(1))
      )
      fill_vals <- c("G (Relative)" = "steelblue", "Phi (Absolute)" = "coral")

      p <- ggplot2::ggplot(coef_df, ggplot2::aes(x = .data$coefficient, y = .data$value)) +
        ggplot2::geom_col(fill = unname(fill_vals[as.character(coef_df$coefficient)])) +
        ggplot2::ylim(0, 1) +
        ggplot2::labs(
          title = "Generalizability and Dependability Coefficients",
          x = "Coefficient Type",
          y = "Value"
        ) +
        ggplot2::theme_minimal()
    }

    print(p)
    invisible(p)
  }
}

#' Tidy Method for gstudy Objects
#'
#' Returns a tidy tibble of variance components with numeric columns
#' rounded to \code{digits} decimal places (default 4).
#'
#' @param x A gstudy object.
#' @param digits Number of decimal places for rounding numeric columns (default 4).
#' @param ... Additional arguments (ignored).
#' @return A tibble.
#' @export
#' @rdname tidy.gstudy
tidy.gstudy <- function(x, digits = 4, ...) {
  round_vc_columns(x$variance_components, digits)
}

#' Tidy Method for dstudy Objects
#'
#' Returns a tidy tibble of D-study coefficients with numeric columns
#' rounded to \code{digits} decimal places (default 4).
#'
#' @param x A dstudy object.
#' @param digits Number of decimal places for rounding numeric columns (default 4).
#' @param ... Additional arguments (ignored).
#' @return A tibble.
#' @export
#' @rdname tidy.dstudy
tidy.dstudy <- function(x, digits = 4, ...) {
  tibble::as_tibble(round_vc_columns(x$coefficients, digits))
}

#' Tidy Method for mgstudy Objects
#'
#' Returns a tidy tibble of variance components for multivariate G-studies
#' with numeric columns rounded to \code{digits} decimal places (default 4).
#'
#' @param x An mgstudy object.
#' @param digits Number of decimal places for rounding numeric columns (default 4).
#' @param ... Additional arguments (ignored).
#' @return A tibble.
#' @export
#' @rdname tidy.gstudy
tidy.mgstudy <- function(x, digits = 4, ...) {
  round_vc_columns(x$variance_components, digits)
}

# Round the numeric columns of a variance components / coefficients tibble
# to a fixed number of decimal places. Non-numeric columns and ID-like
# integer columns (e.g., Bulk_ESS, Tail_ESS) are left untouched.
round_vc_columns <- function(df, digits = 4) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) {
    return(df)
  }
  integer_like <- c("Bulk_ESS", "Tail_ESS")
  for (col in names(df)) {
    if (col %in% integer_like) next
    if (is.numeric(df[[col]])) {
      df[[col]] <- round(df[[col]], digits)
    }
  }
  df
}

# Print a variance components / coefficients summary tibble so that numeric
# columns are displayed with at least `digits` decimal places. Tibble's
# default printing only shows 3 significant figures, which would hide the
# extra precision we just rounded to. We temporarily set `pillar.sigfig`
# to ensure all stored digits are visible. The previous value is restored
# on exit.
print_vc_summary <- function(x, digits = 4, ...) {
  if (is.null(x) || !is.data.frame(x) || nrow(x) == 0) {
    print(x, ...)
    return(invisible(x))
  }
  prev <- getOption("pillar.sigfig")
  on.exit(if (is.null(prev)) options(pillar.sigfig = NULL) else options(pillar.sigfig = prev))
  # digits decimal places requires (digits + 2) sig figs to cover values
  # up to 99. This ensures we don't show 5+ dp when digits = 2.
  options(pillar.sigfig = digits + 2L)
  print(x, ...)
  invisible(x)
}

#' Glance Method for gstudy Objects
#'
#' Returns a one-row summary of model statistics.
#'
#' @param x A gstudy object.
#' @param ... Additional arguments (ignored).
#' @return A one-row tibble.
#' @export
#' @rdname glance.gstudy
glance.gstudy <- function(x, ...) {
  tibble::tibble(
    n_obs = x$n_obs,
    n_facets = length(x$facets),
    estimator = x$estimator,
    is_multivariate = x$is_multivariate,
    object = x$object
  )
}

#' Glance Method for dstudy Objects
#'
#' Returns the unscaled variance component estimates from a D-study as a
#' tibble, together with the G and Phi reliability coefficients. For
#' univariate D-studies the result is a one-row tibble with one column
#' per variance component (named \code{var_unscaled_<component>}) plus
#' scalar \code{g} and \code{phi} columns. For multivariate D-studies the
#' result is a multi-row tibble with one row per variance component and
#' one column per dimension, plus \code{g} and \code{phi} list-columns
#' (each element is a named numeric vector with one value per dimension).
#' Covariances are not included; "Composite" rows from posterior
#' estimation are dropped. Numeric values are rounded to \code{digits}
#' decimal places (default 4).
#'
#' @param x A dstudy object.
#' @param digits Number of decimal places for rounding numeric values (default 4).
#' @param ... Additional arguments (ignored).
#' @return A tibble of unscaled variance component estimates with G and
#'   Phi reliability coefficients.
#' @export
#' @rdname glance.dstudy
glance.dstudy <- function(x, digits = 4, ...) {
  vc <- x$variance_components
  if (is.null(vc) || nrow(vc) == 0) {
    return(tibble::tibble())
  }

  var_col <- if ("var_unscaled" %in% names(vc)) "var_unscaled" else "var"
  if (!var_col %in% names(vc)) {
    return(tibble::tibble())
  }

  has_dim <- "dim" %in% names(vc)
  if (has_dim) {
    vc <- vc[vc$dim != "Composite", , drop = FALSE]
  }
  n_dim <- if (has_dim) length(unique(vc$dim)) else 0L

  coef <- x$coefficients
  if (!is.null(coef) && is.data.frame(coef)) {
    if ("estimate" %in% names(coef) && any(coef$estimate == "scaled")) {
      coef <- coef[coef$estimate == "scaled", , drop = FALSE]
    }
    if ("dim" %in% names(coef)) {
      coef <- coef[coef$dim != "Composite", , drop = FALSE]
    }
  }

  is_sweep <- isTRUE(x$is_sweep)

  if (has_dim && n_dim > 1L) {
    components <- unique(vc$component)
    dims <- unique(vc$dim)
    out <- as.data.frame(
      matrix(NA_real_, nrow = length(components), ncol = length(dims)),
      row.names = NULL
    )
    names(out) <- dims
    out <- cbind(component = components, out)
    for (i in seq_len(nrow(vc))) {
      r <- match(vc$component[i], out$component)
      c <- match(vc$dim[i], names(out))
      out[[c]][r] <- round(vc[[var_col]][i], digits)
    }

    if (is_sweep && !is.null(coef) && nrow(coef) > length(dims)) {
      g_list <- stats::setNames(
        lapply(dims, function(d) {
          if ("g" %in% names(coef)) round(coef$g[as.character(coef$dim) == d], digits) else NA_real_
        }),
        dims
      )
      phi_list <- stats::setNames(
        lapply(dims, function(d) {
          if ("phi" %in% names(coef)) round(coef$phi[as.character(coef$dim) == d], digits) else NA_real_
        }),
        dims
      )
      out$g <- rep(list(g_list), nrow(out))
      out$phi <- rep(list(phi_list), nrow(out))
    } else {
      g_vec <- phi_vec <- stats::setNames(rep(NA_real_, length(dims)), dims)
      if (!is.null(coef) && "g" %in% names(coef) && nrow(coef) > 0) {
        g_vec[as.character(coef$dim)] <- round(coef$g, digits)
      }
      if (!is.null(coef) && "phi" %in% names(coef) && nrow(coef) > 0) {
        phi_vec[as.character(coef$dim)] <- round(coef$phi, digits)
      }
      out$g <- rep(list(g_vec), nrow(out))
      out$phi <- rep(list(phi_vec), nrow(out))
    }
    tibble::as_tibble(out)
  } else {
    var_vals <- as.list(round(vc[[var_col]], digits))
    names(var_vals) <- paste0("var_unscaled_", vc$component)

    if (is_sweep && !is.null(coef) && nrow(coef) > 1L) {
      metric_cols <- c(
        "dim", "estimate", "uni", "sigma2_delta", "sigma2_delta_abs",
        "g", "phi", "phi_cut", "sem_rel", "sem_abs",
        "g_LL", "g_UL", "phi_LL", "phi_UL", "phi_cut_LL", "phi_cut_UL"
      )
      sweep_cols <- setdiff(names(coef), metric_cols)
      out <- list()
      for (sc in sweep_cols) {
        out[[sc]] <- coef[[sc]]
      }
      for (nm in names(var_vals)) {
        out[[nm]] <- rep(var_vals[[nm]], nrow(coef))
      }
      if ("g" %in% names(coef)) {
        out$g <- round(coef$g, digits)
      }
      if ("phi" %in% names(coef)) {
        out$phi <- round(coef$phi, digits)
      }
      tibble::as_tibble(out)
    } else {
      out <- var_vals
      if (!is.null(coef) && "g" %in% names(coef) && nrow(coef) > 0) {
        out$g <- round(coef$g[1], digits)
      }
      if (!is.null(coef) && "phi" %in% names(coef) && nrow(coef) > 0) {
        out$phi <- round(coef$phi[1], digits)
      }
      tibble::as_tibble(out)
    }
  }
}

#' Glance Method for mgstudy Objects
#'
#' Returns a one-row summary of model statistics for multivariate G-studies.
#'
#' @param x An mgstudy object.
#' @param ... Additional arguments (ignored).
#' @return A one-row tibble.
#' @export
#' @rdname glance.gstudy
glance.mgstudy <- function(x, ...) {
  tibble::tibble(
    n_obs = x$n_obs,
    n_facets = length(x$facets),
    n_dimensions = length(x$dimensions),
    dimensions = list(x$dimensions),
    estimator = x$estimator,
    is_multivariate = x$is_multivariate,
    object = x$object
  )
}

#' @importFrom lme4 VarCorr
#' @export
lme4::VarCorr

#' Extract Variance-Covariance Matrices from gstudy Objects
#'
#' Extracts the variance-covariance matrices of random effects from a gstudy object.
#' This is a wrapper that calls the appropriate VarCorr method based on the estimator
#' used to fit the model.
#'
#' @param x A gstudy object.
#' @param sigma Optional residual standard deviation scaling factor (forwarded to
#'   \code{\link[lme4:VarCorr]{lme4::VarCorr}} for lme4 models).
#' @param ... Additional arguments passed to the underlying VarCorr method
#' (e.g., \code{\link[lme4:VarCorr]{lme4::VarCorr}} or
#' \code{\link[brms:VarCorr]{brms::VarCorr}}).
#' @return For lme4 estimator, returns a list of variance-covariance matrices
#' for each random effect term. For brms estimator, returns a list with
#' posterior summaries.
#' @method VarCorr gstudy
#' @export
VarCorr.gstudy <- function(x, sigma = 1, ...) {
  if (!inherits(x, "gstudy") && !inherits(x, "mgstudy")) {
    stop("x must be a gstudy object", call. = FALSE)
  }

  model <- x$model

  if (x$estimator == "lme4") {
    lme4::VarCorr(model, sigma = sigma, ...)
  } else if (x$estimator == "brms") {
    brms::VarCorr(model, ...)
  } else if (x$estimator == "aov") {
    # VarCorr for method of moments estimator
    model <- x$model

    # Extract variance components
    vc <- model$variance_components

    # Check if multivariate
    if (x$is_multivariate) {
      # Multivariate method of moments
      dimensions <- x$dimensions

      result <- list()

      for (dim in dimensions) {
        # Filter VC for this dimension
        vc_dim <- vc[vc$dim == dim, ]

        # Build data frame with Group, Std.Dev., Var.
        groups <- character()
        std_dev <- numeric()
        var_est <- numeric()

        # Add random effects
        random_effects <- vc_dim[vc_dim$component != "Residual", ]
        for (i in seq_len(nrow(random_effects))) {
          groups <- c(groups, random_effects$component[i])
          var_val <- max(0, random_effects$var[i])
          var_est <- c(var_est, var_val)
          std_dev <- c(std_dev, sqrt(var_val))
        }

        # Add residual
        resid_vc <- vc_dim[vc_dim$component == "Residual", ]
        if (nrow(resid_vc) > 0) {
          groups <- c(groups, "Residual")
          resid_var <- max(0, resid_vc$var[1])
          var_est <- c(var_est, resid_var)
          std_dev <- c(std_dev, sqrt(resid_var))
        }

        result[[dim]] <- data.frame(
          Group = groups,
          "Std.Dev." = std_dev,
          "Var." = var_est,
          stringsAsFactors = FALSE,
          check.names = FALSE
        )
      }

      # Add correlation info if available
      if (!is.null(model$correlations)) {
        result$random_effect_cor <- model$correlations$random_effect_cor
        result$residual_cor <- model$correlations$residual_cor
      }

      return(result)
    } else {
      # Univariate method of moments
      # Build data frame with Group, Std.Dev., Var.
      groups <- character()
      std_dev <- numeric()
      var_est <- numeric()

      # Add random effects
      random_effects <- vc[vc$component != "Residual", ]
      for (i in seq_len(nrow(random_effects))) {
        groups <- c(groups, random_effects$component[i])
        var_val <- max(0, random_effects$var[i])
        var_est <- c(var_est, var_val)
        std_dev <- c(std_dev, sqrt(var_val))
      }

      # Add residual variance
      resid_vc <- vc[vc$component == "Residual", ]
      if (nrow(resid_vc) > 0) {
        groups <- c(groups, "Residual")
        resid_var <- max(0, resid_vc$var[1])
        var_est <- c(var_est, resid_var)
        std_dev <- c(std_dev, sqrt(resid_var))
      }

      result <- data.frame(
        Group = groups,
        "Std.Dev." = std_dev,
        "Var." = var_est,
        stringsAsFactors = FALSE,
        check.names = FALSE
      )

      return(result)
    }
  } else {
    stop("Unknown estimator: ", x$estimator, call. = FALSE)
  }
}

#' @method VarCorr mgstudy
#' @export
VarCorr.mgstudy <- VarCorr.gstudy

#' @importFrom lme4 ranef
#' @export
lme4::ranef

#' Compute Empirical BLUPs for ANOVA-based Estimation
#'
#' Computes centered main-effect deviations, interaction deviations (with
#' lower-order marginal means subtracted via inclusion-exclusion), and
#' within-parent deviations for nested facets rewritten by [adapt_aov_formula()],
#' restoring user-supplied component names from `aov_name_mapping`.
#'
#' @keywords internal
compute_aov_eblups <- function(data, y_vec, random_facet_specs, name_mapping = NULL) {
  valid <- !is.na(y_vec)
  if (!any(valid)) {
    return(list())
  }
  data_v <- data[valid, , drop = FALSE]
  y_v <- y_vec[valid]
  grand_mean <- mean(y_v)

  # Precompute marginal cell means for any subset of facets
  subset_means <- function(fvec) {
    if (length(fvec) == 0) {
      return(grand_mean)
    }
    key <- if (length(fvec) == 1) {
      as.character(data_v[[fvec]])
    } else {
      as.character(interaction(data_v[, fvec, drop = FALSE], drop = TRUE, sep = "."))
    }
    agg <- stats::aggregate(y_v, by = list(level = key), FUN = mean)
    stats::setNames(agg$x, as.character(agg$level))
  }

  result <- list()
  for (facet_spec in random_facet_specs) {
    user_name <- if (!is.null(name_mapping) && facet_spec %in% names(name_mapping)) {
      name_mapping[[facet_spec]]
    } else {
      facet_spec
    }

    if (grepl(":", facet_spec)) {
      facet_parts <- trimws(strsplit(facet_spec, ":")[[1]])
      if (!all(facet_parts %in% names(data_v))) next

      # Nested facet rewritten from user single-facet spec (e.g. Rater:Task -> Rater):
      # compute rater mean minus its nesting parent mean, indexed by Rater level.
      if (!grepl(":", user_name) && user_name %in% facet_parts && length(facet_parts) >= 2) {
        parent_facets <- setdiff(facet_parts, user_name)
        child_means <- subset_means(user_name)
        parent_means <- subset_means(parent_facets)

        # Map each child level to its parent level key
        child_keys <- as.character(data_v[[user_name]])
        parent_keys <- if (length(parent_facets) == 1) {
          as.character(data_v[[parent_facets]])
        } else {
          as.character(interaction(data_v[, parent_facets, drop = FALSE], drop = TRUE, sep = "."))
        }
        first_idx <- match(names(child_means), child_keys)
        matched_parents <- parent_keys[first_idx]
        eblup <- stats::setNames(
          as.numeric(child_means) - as.numeric(parent_means[matched_parents]),
          names(child_means)
        )
        result[[user_name]] <- eblup
      } else {
        # Crossed interaction: subtract all lower-order marginal effects via
        # inclusion-exclusion so main effects are not double-counted in the
        # interaction BLUPs: for 2-way a:b, ybar_{ab} - ybar_a - ybar_b + ybar_..
        k <- length(facet_parts)
        cell_df <- unique(data_v[, facet_parts, drop = FALSE])
        for (p in facet_parts) {
          cell_df[[p]] <- as.character(cell_df[[p]])
        }
        cell_keys <- apply(cell_df[, facet_parts, drop = FALSE], 1, paste, collapse = ".")
        full_means <- subset_means(facet_parts)
        # Keep deterministic ordering matching full_means
        ord <- match(names(full_means), cell_keys)
        cell_df <- cell_df[ord, , drop = FALSE]
        eff <- as.numeric(full_means)

        # Inclusion-exclusion over proper subsets S of facet_parts:
        # sign = (-1)^(k - |S|)
        if (k >= 2) {
          for (sz in 0:(k - 1)) {
            sgn <- (-1)^(k - sz)
            if (sz == 0) {
              eff <- eff + sgn * grand_mean
            } else {
              combos <- utils::combn(facet_parts, sz, simplify = FALSE)
              for (sub_facets in combos) {
                sm <- subset_means(sub_facets)
                sub_keys <- if (length(sub_facets) == 1) {
                  cell_df[[sub_facets]]
                } else {
                  apply(cell_df[, sub_facets, drop = FALSE], 1, paste, collapse = ".")
                }
                eff <- eff + sgn * as.numeric(sm[sub_keys])
              }
            }
          }
        }
        result[[user_name]] <- stats::setNames(eff, names(full_means))
      }
    } else {
      if (!facet_spec %in% names(data_v)) next
      fm <- subset_means(facet_spec)
      result[[user_name]] <- stats::setNames(as.numeric(fm) - grand_mean, names(fm))
    }
  }

  result
}

#' Extract Random Effects from gstudy Objects
#'
#' Extracts the random effects (BLUPs/conditional modes) from a gstudy object.
#' This is a wrapper that calls the appropriate ranef method based on the estimator
#' used to fit the model.
#'
#' @param object A gstudy object.
#' @param ... Additional arguments passed to the underlying ranef method
#' (e.g., \code{\link[lme4:ranef.merMod]{lme4::ranef}} or
#' \code{\link[brms:ranef]{brms::ranef}}).
#' @return The random effects from the fitted model. For lme4 estimator, returns
#' a list of matrices. For brms estimator, returns a list of arrays with
#' posterior summaries.
#' @method ranef gstudy
#' @export
ranef.gstudy <- function(object, ...) {
  if (!inherits(object, "gstudy") && !inherits(object, "mgstudy")) {
    stop("object must be a gstudy object", call. = FALSE)
  }

  model <- object$model

  if (object$estimator == "lme4") {
    lme4::ranef(model, ...)
  } else if (object$estimator == "brms") {
    brms::ranef(model, ...)
  } else if (object$estimator == "aov") {
    data <- object$data
    random_facet_specs <- model$random_facet_specs
    name_mapping <- model$aov_name_mapping

    if (object$is_multivariate) {
      responses <- model$responses
      result <- list()
      for (resp in responses) {
        result[[resp]] <- compute_aov_eblups(
          data, data[[resp]], random_facet_specs, name_mapping = name_mapping
        )
      }
      return(result)
    } else {
      response <- model$response
      return(compute_aov_eblups(
        data, data[[response]], random_facet_specs, name_mapping = name_mapping
      ))
    }
  } else {
    stop("Unknown estimator: ", object$estimator, call. = FALSE)
  }
}

#' @method ranef mgstudy
#' @export
ranef.mgstudy <- ranef.gstudy

#' Extract Grand Mean(s) from a G-Study Object
#'
#' Extracts the estimated grand mean (intercept) from a fitted univariate
#' `gstudy` object, or a named list of dimension-specific grand means from a
#' multivariate `mgstudy` object (supporting `lme4`, `brms`, and `aov`
#' estimators, including wide- and long-format multivariate `brms` fits).
#'
#' @param gstudy_obj A `gstudy` or `mgstudy` object from [gstudy()].
#' @return For `gstudy` objects, a numeric scalar giving the grand mean. For
#'   `mgstudy` objects, a named list of numeric grand means (one per dimension).
#' @export
extract_grand_mean <- function(gstudy_obj) {
  UseMethod("extract_grand_mean")
}

#' @rdname extract_grand_mean
#' @export
extract_grand_mean.gstudy <- function(gstudy_obj) {
  model <- gstudy_obj$model
  estimator <- gstudy_obj$estimator

  if (estimator == "lme4") {
    fe <- lme4::fixef(model)
    if ("(Intercept)" %in% names(fe)) {
      return("(Intercept)" = fe["(Intercept)"])
    } else if ("Intercept" %in% names(fe)) {
      return(Intercept = fe["Intercept"])
    }
  } else   if (estimator == "brms") {
    fe <- brms::fixef(model)
    if ("Intercept" %in% rownames(fe)) {
      return(Intercept = fe["Intercept", "Estimate"])
    }
  } else if (estimator == "aov") {
    response <- gstudy_obj$response
    if (is.null(response)) {
      formula <- gstudy_obj$formula
      response <- all.vars(formula)[1]
    }
    if (!is.null(response) && response %in% names(gstudy_obj$data)) {
      return(Intercept = mean(gstudy_obj$data[[response]], na.rm = TRUE))
    }
  }

  stop("Could not extract grand mean from model", call. = FALSE)
}

#' @rdname extract_grand_mean
#' @export
extract_grand_mean.mgstudy <- function(gstudy_obj) {
  model <- gstudy_obj$model
  dimensions <- gstudy_obj$dimensions
  estimator <- gstudy_obj$estimator
  is_long <- isTRUE(gstudy_obj$long_format_multivariate) && !is.null(gstudy_obj$dimension_var)

  mu_y <- list()

  if (estimator == "brms") {
    fe <- tryCatch(brms::fixef(model), error = function(e) NULL)
    if (is_long) {
      dim_var <- gstudy_obj$dimension_var
      resp_col <- extract_response_names(gstudy_obj$formula)[1]
      for (d in dimensions) {
        fe_candidates <- c(
          paste0(dim_var, d),
          paste0(dim_var, gsub(" ", "_", d)),
          d,
          paste0(d, "_Intercept")
        )
        matched <- if (!is.null(fe)) intersect(fe_candidates, rownames(fe)) else character(0)
        if (length(matched) > 0) {
          mu_y[[d]] <- unname(fe[matched[1], "Estimate"])
        } else if (!is.null(gstudy_obj$data) &&
            dim_var %in% names(gstudy_obj$data) &&
            resp_col %in% names(gstudy_obj$data)) {
          idx <- !is.na(gstudy_obj$data[[dim_var]]) & as.character(gstudy_obj$data[[dim_var]]) == d
          mu_y[[d]] <- mean(gstudy_obj$data[[resp_col]][idx], na.rm = TRUE)
        } else {
          mu_y[[d]] <- NA_real_
        }
      }
    } else {
      for (d in dimensions) {
        param_name <- paste0(d, "_Intercept")
        if (!is.null(fe) && param_name %in% rownames(fe)) {
          mu_y[[d]] <- unname(fe[param_name, "Estimate"])
        } else if (!is.null(gstudy_obj$data) && d %in% names(gstudy_obj$data)) {
          mu_y[[d]] <- mean(gstudy_obj$data[[d]], na.rm = TRUE)
        } else {
          mu_y[[d]] <- NA_real_
        }
      }
    }
  } else if (estimator == "aov") {
    for (d in dimensions) {
      mu_y[[d]] <- mean(gstudy_obj$data[[d]], na.rm = TRUE)
    }
  } else {
    stop("Multivariate models require brms or aov estimator", call. = FALSE)
  }

  return(mu_y)
}
