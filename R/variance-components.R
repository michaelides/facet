#' Variance Component Extraction and Manipulation
#'
#' Functions for extracting, summarizing, and manipulating variance components
#' from fitted models in generalizability theory analyses.
#'
#' @name variance-components
#' @keywords internal
NULL

#' Extract Variance Components from a Model
#'
#' Generic function for extracting variance components from different
#' model types.
#'
#' @param model A fitted model object.
#' @param ... Additional arguments passed to methods.
#' @return A tibble with columns: component, variance, percent.
#'
#' @keywords internal
#' @export
extract_vc <- function(model, ...) {
  UseMethod("extract_vc")
}

#' Extract Variance Components from lme4 Model
#'
#' Extracts variance components from an lme4 model using VarCorr.
#' Calculates confidence intervals using confint.merMod.
#'
#' @param model An lmerMod object from lme4::lmer().
#' @param ci_method Method for confidence intervals: "none", "profile", or "boot".
#'   - "none": No confidence intervals (default).
#'   - "profile": Profile likelihood (more accurate, slower).
#'   - "boot": Parametric bootstrap (most accurate, slowest).
#' @param conf_level Confidence level for intervals (default 0.95).
#' @param nsim Number of bootstrap simulations (if ci_method = "boot", default 1000).
#' @param boot.type Bootstrap type: "perc" (percentile), "basic", or "norm" (normal-theory) (default "perc").
#' @param formula The original formula (used to extract response name).
#' @param ... Additional arguments passed to confint.merMod.
#' @return A tibble with columns: component, dim, type, var, pct.
#'   If ci_method != "none", also includes: lower, upper.
#'
#' @keywords internal
extract_vc_lme4 <- function(model, ci_method = "none", conf_level = 0.95,
                            nsim = 1000, boot.type = "perc", formula = NULL, ...) {
  if (!requireNamespace("lme4", quietly = TRUE)) {
    stop("Package 'lme4' is required.", call. = FALSE)
  }

  ci_method <- match.arg(ci_method, c("none", "profile", "boot"))

  vc <- lme4::VarCorr(model)

  component_names <- names(vc)

  dim_name <- "response"
  if (!is.null(formula)) {
    dim_name <- extract_response_names(formula)
    if (length(dim_name) == 0) dim_name <- "response"
  }

  results <- lapply(component_names, function(nm) {
    vc_comp <- vc[[nm]]

    variance <- as.numeric(attr(vc_comp, "stddev"))^2

    type <- if (grepl(":", nm)) "interaction" else "main"

    data.frame(
      component = nm,
      dim = dim_name,
      type = type,
      var = variance,
      stringsAsFactors = FALSE
    )
  })

  residual_var <- attr(vc, "sc")^2
  results[[length(results) + 1]] <- data.frame(
    component = "Residual",
    dim = dim_name,
    type = "residual",
    var = residual_var,
    stringsAsFactors = FALSE
  )

  vc_df <- do.call(rbind, results)
  vc_tibble <- tibble::as_tibble(vc_df)

  total_var <- sum(vc_tibble$var)
  vc_tibble$pct <- (vc_tibble$var / total_var) * 100

  if (ci_method != "none") {
    vc_tibble$lower <- NA_real_
    vc_tibble$upper <- NA_real_

    # Drop lmer-only fitting arguments so e.g. REML = FALSE or control = ...
    # passed via gstudy(...) do not leak into lme4::confint.merMod().
    extra_dots <- list(...)
    lmer_only_args <- setdiff(names(formals(lme4::lmer)), c("formula", "data", "..."))
    if (length(extra_dots) > 0 && length(lmer_only_args) > 0) {
      extra_dots <- extra_dots[!(names(extra_dots) %in% lmer_only_args)]
    }

    tryCatch(
      withCallingHandlers(
        {
          ci_args <- list(
            object = model,
            method = ci_method,
            level = conf_level
          )

          if (ci_method == "boot") {
            ci_args$nsim <- nsim
            ci_args$boot.type <- boot.type
            ci_args$.progress <- "txt"
          }

          if (length(extra_dots) > 0) {
            ci_args <- utils::modifyList(ci_args, extra_dots)
          }

          ci_result <- do.call(lme4::confint.merMod, ci_args)

          ci_rows <- grep("^\\.sig|^\\.sigma", rownames(ci_result))

          if (length(ci_rows) > 0) {
            ci_sd <- ci_result[ci_rows, , drop = FALSE]

            for (i in seq_along(component_names)) {
              if (i <= nrow(ci_sd) - 1) {
                lower_sd <- ci_sd[i, 1]
                upper_sd <- ci_sd[i, 2]

                if (!is.na(lower_sd) && !is.na(upper_sd)) {
                  lower_sd <- max(0, lower_sd)
                  vc_tibble$lower[i] <- lower_sd^2
                  vc_tibble$upper[i] <- upper_sd^2
                }
              }
            }

            residual_row <- nrow(ci_sd)
            if (residual_row > 0) {
              lower_sd <- ci_sd[residual_row, 1]
              upper_sd <- ci_sd[residual_row, 2]

              if (!is.na(lower_sd) && !is.na(upper_sd)) {
                lower_sd <- max(0, lower_sd)
                residual_idx <- nrow(vc_tibble)
                vc_tibble$lower[residual_idx] <- lower_sd^2
                vc_tibble$upper[residual_idx] <- upper_sd^2
              }
            }
          }
        },
        warning = function(w) {
          if (grepl("convergence|singular", w$message, ignore.case = TRUE)) {
            warning(
              "Model may be singular or have convergence issues. ",
              "Confidence intervals may be unreliable.\n",
              "Original warning: ", w$message,
              call. = FALSE
            )
            invokeRestart("muffleWarning")
          }
        }
      ),
      error = function(e) {
        warning(
          "Confidence intervals could not be computed using method '",
          ci_method, "': ", e$message,
          "\nReturning variance components without CIs.",
          call. = FALSE
        )
      }
    )
  }

  # Stored values keep full precision. Rounding is a display concern only and
  # lives in summarize_vc() / round_vc_columns(), which print(), summary(),
  # tidy() and glance() already apply with a user-controllable `digits`.
  # Rounding here used to reach dstudy() and the composite code, which read
  # `var` straight back out: at small measurement scales it zeroed components
  # outright (making phi collapse onto g) and destroyed the scale invariance
  # of g and phi.
  vc_tibble
}

#' Extract Variance Components from brms Model
#'
#' Extracts variance components from a brms model using posterior samples.
#' Computes variance estimates as mean(SD^2) from posterior draws, ensuring
#' proper uncertainty quantification and avoiding Jensen's inequality bias
#' that would occur with mean(SD)^2.
#'
#' @param model A brmsfit object from brms::brm().
#' @param conf_level Credible interval level (default 0.95).
#' @param formula The original formula (used to extract response names).
#' @return A tibble with columns:
#' \itemize{
#' \item component: Name of the variance component
#' \item dim: Response variable name (for multivariate models)
#' \item type: "main", "interaction", or "residual"
#' \item var: Mean of variance draws (mean(SD^2))
#' \item error: Standard error of variance (sd(variance_draws))
#' \item lower: 2.5th percentile of variance draws
#' \item upper: 97.5th percentile of variance draws
#' \item sd: Mean of SD draws (for display purposes)
#' \item Rhat: Convergence diagnostic
#' \item Bulk_ESS: Effective sample size (bulk)
#' \item Tail_ESS: Effective sample size (tail)
#' \item pct: Percentage of total variance
#' }
#'
#' @keywords internal
# NOTE: extract_vc_brms / extract_vc_brms_long_format (wide-vs-long) and extract_covariances_brms / extract_covariances_brms_long_format share ~70% of their bodies; one outer dispatcher with a `format` arg would consolidate ~370 lines. Defer until the long-format path has test coverage. (The old "risks breaking the round-to-4 display tests" caveat is gone: these extractors no longer round stored values at all.)
extract_vc_brms <- function(model, conf_level = 0.95, formula = NULL) {
  model_summary <- suppressWarnings(summary(model))
  random_summary <- model_summary$random
  spec_pars <- model_summary$spec_pars

  vc <- brms::VarCorr(model)

  draws <- posterior::as_draws_matrix(model)

  resp_names <- NULL

  if (!is.null(model$formula) && inherits(model$formula, "mvbrmsformula")) {
    resp_names <- model$formula$responses
  }

  if (is.null(resp_names) && !is.null(model$formula) && !is.null(model$formula$formula)) {
    resp_names <- tryCatch(
      {
        bform <- model$formula$formula
        if (inherits(bform, "list") && length(bform) > 0) {
          names(bform)
        } else {
          NULL
        }
      },
      error = function(e) NULL
    )
  }

  if (is.null(resp_names) && !is.null(formula)) {
    resp_names <- extract_response_names(formula)
  }

  is_mv <- !is.null(resp_names) && length(resp_names) > 1

  if (!is_mv) {
    if (is.null(resp_names) || length(resp_names) == 0) {
      resp_names <- "response"
    }
  }

  normalize_group_name <- function(name) {
    name <- gsub("__", ":", name)
    name
  }

  vc_groups <- names(vc)
  normalized_vc_groups <- vapply(vc_groups, normalize_group_name, character(1))
  names(normalized_vc_groups) <- vc_groups

  expected_facet_specs <- character()
  if (!is.null(formula)) {
    expected_facet_specs <- extract_facet_specs(formula)
  }

  results <- list()

  for (grp in names(vc)) {
    normalized_grp <- normalized_vc_groups[grp]
    type <- if (grp == "residual__") "residual" else if (grepl(":", normalized_grp)) "interaction" else "main"

    if (is_mv) {
      for (resp in resp_names) {
        result <- extract_single_variance_from_draws(
          draws = draws,
          grp = grp,
          resp = resp,
          type = type,
          random_summary = random_summary,
          spec_pars = spec_pars,
          is_mv = TRUE,
          conf_level = conf_level
        )
        if (!is.null(result)) {
          if (grp != "residual__" && grp != normalized_grp) {
            result$component <- normalized_grp
          }
          results[[length(results) + 1]] <- result
        }
      }
    } else {
      result <- extract_single_variance_from_draws(
        draws = draws,
        grp = grp,
        resp = if (length(resp_names) == 1) resp_names[1] else "response",
        type = type,
        random_summary = random_summary,
        spec_pars = spec_pars,
        is_mv = FALSE,
        conf_level = conf_level
      )
      if (!is.null(result)) {
        if (grp != "residual__" && grp != normalized_grp) {
          result$component <- normalized_grp
        }
        results[[length(results) + 1]] <- result
      }
    }
  }

  if (length(expected_facet_specs) > 0) {
    processed_components <- vapply(results, function(r) r$component[1], character(1))

    for (spec in expected_facet_specs) {
      if (!(spec %in% processed_components)) {
        grp_to_try <- spec

        type <- if (grepl(":", spec)) "interaction" else "main"

        if (is_mv) {
          for (resp in resp_names) {
            result <- extract_single_variance_from_draws(
              draws = draws,
              grp = grp_to_try,
              resp = resp,
              type = type,
              random_summary = random_summary,
              spec_pars = spec_pars,
              is_mv = TRUE,
              conf_level = conf_level
            )
            if (!is.null(result)) {
              result$component <- spec
              results[[length(results) + 1]] <- result
            }
          }
        } else {
          result <- extract_single_variance_from_draws(
            draws = draws,
            grp = grp_to_try,
            resp = if (length(resp_names) == 1) resp_names[1] else "response",
            type = type,
            random_summary = random_summary,
            spec_pars = spec_pars,
            is_mv = FALSE,
            conf_level = conf_level
          )
          if (!is.null(result)) {
            result$component <- spec
            results[[length(results) + 1]] <- result
          }
        }
      }
    }
  }

  vc_df <- do.call(rbind, results)
  vc_tibble <- tibble::as_tibble(vc_df)

  if ("dim" %in% names(vc_tibble) && length(unique(vc_tibble$dim)) > 1) {
    vc_tibble <- vc_tibble %>%
      dplyr::group_by(.data$dim) %>%
      dplyr::mutate(pct = (.data$var / sum(.data$var, na.rm = TRUE)) * 100) %>%
      dplyr::ungroup()
  } else {
    total_var <- sum(vc_tibble$var, na.rm = TRUE)
    vc_tibble$pct <- (vc_tibble$var / total_var) * 100
  }

  # Full precision is stored; rounding happens at display time only
  # (summarize_vc() / round_vc_columns()).

  vc_tibble
}

extract_single_variance_from_draws <- function(draws, grp, resp, type,
                                               random_summary, spec_pars, is_mv,
                                               conf_level = 0.95) {
  probs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  if (grp == "residual__") {
    if (is_mv && resp != "response") {
      param_name <- paste0("sigma_", resp)
    } else {
      param_name <- "sigma"
    }
    component <- "Residual"
  } else {
    if (is_mv && resp != "response") {
      param_name <- paste0("sd_", grp, "__", resp, "_Intercept")
    } else {
      param_name <- paste0("sd_", grp, "__Intercept")
    }
    component <- grp
  }

  if (!param_name %in% colnames(draws)) {
    param_candidates <- character()

    if (grp != "residual__") {
      grp_double_underscore <- gsub(":", "__", grp)
      if (is_mv && resp != "response") {
        param_candidates <- c(
          paste0("sd_", grp_double_underscore, "__", resp, "_Intercept"),
          paste0("sd_", grp, "__", resp, "_Intercept")
        )
      } else {
        param_candidates <- c(
          paste0("sd_", grp_double_underscore, "__Intercept"),
          paste0("sd_", grp, "__Intercept")
        )
      }
      param_candidates <- unique(param_candidates)
    } else {
      param_candidates <- if (is_mv && resp != "response") paste0("sigma_", resp) else "sigma"
    }

    found <- FALSE
    for (cand in param_candidates) {
      if (cand %in% colnames(draws)) {
        param_name <- cand
        found <- TRUE
        break
      }
    }

    if (!found) {
      base_name <- if (grp == "residual__") {
        if (is_mv && resp != "response") paste0("sigma_", resp) else "sigma"
      } else {
        paste0("sd_", gsub(":", "__", grp))
      }
      matching_params <- grep(paste0("^", base_name), colnames(draws), value = TRUE)
      if (length(matching_params) > 0) {
        param_name <- matching_params[1]
      } else {
        return(NULL)
      }
    }
  }

  sd_draws <- posterior::extract_variable(draws, param_name)

  var_draws <- sd_draws^2

  estimate <- mean(var_draws)
  lower <- as.numeric(quantile(var_draws, probs[1]))
  upper <- as.numeric(quantile(var_draws, probs[2]))
  se <- sd(var_draws)
  sd_mean <- mean(sd_draws)

  rhat_val <- NA_real_
  bulk_ess_val <- NA_real_
  tail_ess_val <- NA_real_

  if (grp == "residual__") {
    if (!is.null(spec_pars)) {
      sigma_name <- if (is_mv && resp != "response") paste0("sigma_", resp) else "sigma"
      if (sigma_name %in% rownames(spec_pars)) {
        rhat_val <- spec_pars[sigma_name, "Rhat"]
        bulk_ess_val <- spec_pars[sigma_name, "Bulk_ESS"]
        tail_ess_val <- spec_pars[sigma_name, "Tail_ESS"]
      }
    }
    if (is.na(rhat_val) && !is.null(random_summary) && "residual__" %in% names(random_summary)) {
      resid_rand <- random_summary[["residual__"]]
      resp_row <- if (is_mv && resp != "response") resp else "sigma"
      if (resp_row %in% rownames(resid_rand)) {
        rhat_val <- resid_rand[resp_row, "Rhat"]
        bulk_ess_val <- resid_rand[resp_row, "Bulk_ESS"]
        tail_ess_val <- resid_rand[resp_row, "Tail_ESS"]
      }
    }
  } else {
    if (!is.null(random_summary) && grp %in% names(random_summary)) {
      grp_rand <- random_summary[[grp]]
      if (param_name %in% rownames(grp_rand)) {
        rhat_val <- grp_rand[param_name, "Rhat"]
        bulk_ess_val <- grp_rand[param_name, "Bulk_ESS"]
        tail_ess_val <- grp_rand[param_name, "Tail_ESS"]
      } else {
        alt_row <- gsub("^sd_", "sd(", param_name)
        alt_row <- paste0(alt_row, ")")
        if (alt_row %in% rownames(grp_rand)) {
          rhat_val <- grp_rand[alt_row, "Rhat"]
          bulk_ess_val <- grp_rand[alt_row, "Bulk_ESS"]
          tail_ess_val <- grp_rand[alt_row, "Tail_ESS"]
        } else {
          mv_row <- gsub("^sd_[^_]+__", "sd(", param_name)
          mv_row <- paste0(mv_row, ")")
          if (mv_row %in% rownames(grp_rand)) {
            rhat_val <- grp_rand[mv_row, "Rhat"]
            bulk_ess_val <- grp_rand[mv_row, "Bulk_ESS"]
            tail_ess_val <- grp_rand[mv_row, "Tail_ESS"]
          }
        }
      }
    }
  }

  data.frame(
    component = component,
    dim = resp,
    type = type,
    var = estimate,
    error = se,
    lower = lower,
    upper = upper,
    sd = sd_mean,
    Rhat = rhat_val,
    Bulk_ESS = bulk_ess_val,
    Tail_ESS = tail_ess_val,
    stringsAsFactors = FALSE
  )
}

#' @rdname extract_vc
#' @keywords internal
#' @export
extract_vc.merMod <- function(model, ...) {
  extract_vc_lme4(model, ...)
}

#' @rdname extract_vc
#' @keywords internal
#' @export
extract_vc.brmsfit <- function(model, ...) {
  extract_vc_brms(model, ...)
}

#' Summarize Variance Components for dstudy Objects
#'
#' Creates a summary table of variance components for dstudy objects,
#' showing both unscaled and scaled estimates.
#'
#' @param vc A tibble of variance components from a dstudy object.
#' @param digits Number of decimal places for rounding (default 4).
#' @return A formatted tibble.
#'
#' @keywords internal
summarize_vc_dstudy <- function(vc, digits = 4) {
  required_cols <- c("component", "var_unscaled", "pct_unscaled",
    "var_scaled", "pct_scaled")
  missing_cols <- setdiff(required_cols, names(vc))
  if (length(missing_cols) > 0) {
    stop("dstudy variance components tibble is missing columns: ",
      paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  if ("dim" %in% names(vc)) {
    summary_df <- vc[, c("component", "dim", "var_unscaled", "pct_unscaled",
      "var_scaled", "pct_scaled")]
  } else {
    summary_df <- vc[, c("component", "var_unscaled", "pct_unscaled",
      "var_scaled", "pct_scaled")]
  }

  summary_df$var_unscaled <- round(summary_df$var_unscaled, digits)
  summary_df$pct_unscaled <- round(summary_df$pct_unscaled, digits)
  summary_df$var_scaled <- round(summary_df$var_scaled, digits)
  summary_df$pct_scaled <- round(summary_df$pct_scaled, digits)

  summary_df
}

#' Summarize Variance Components
#'
#' Creates a summary table of variance components suitable for reporting.
#'
#' @param vc A tibble of variance components.
#' @param digits Number of decimal places for rounding (default 4).
#' @param scale Scale for displaying results: "variance" (default) or "sd".
#' @return A formatted tibble.
#'
#' @keywords internal
summarize_vc <- function(vc, digits = 4, scale = c("variance", "sd")) {
  # Check if this is a dstudy variance components tibble
  if (all(c("var_unscaled", "var_scaled", "pct_unscaled", "pct_scaled") %in% names(vc))) {
    return(summarize_vc_dstudy(vc, digits = digits))
  }

  scale <- match.arg(scale)

  required_cols <- c("component", "var", "pct")
  missing_cols <- setdiff(required_cols, names(vc))
  if (length(missing_cols) > 0) {
    stop("Variance components tibble is missing columns: ",
      paste(missing_cols, collapse = ", "),
      call. = FALSE)
  }

  summary_df <- vc[, c("component", "var", "pct")]

  if (scale == "sd") {
    if ("sd" %in% names(vc)) {
      summary_df$estimate <- round(vc$sd, digits)
    } else {
      summary_df$estimate <- round(sqrt(vc$var), digits)
    }

    if (all(c("lower", "upper") %in% names(vc))) {
      if ("sd" %in% names(vc)) {
        summary_df$`2.5% CI` <- round(sqrt(vc$lower), digits)
        summary_df$`97.5% CI` <- round(sqrt(vc$upper), digits)
      } else {
        summary_df$`2.5% CI` <- round(sqrt(vc$lower), digits)
        summary_df$`97.5% CI` <- round(sqrt(vc$upper), digits)
      }
    }
  } else {
    summary_df$estimate <- round(vc$var, digits)

    if (all(c("lower", "upper") %in% names(vc))) {
      summary_df$`2.5% CI` <- round(vc$lower, digits)
      summary_df$`97.5% CI` <- round(vc$upper, digits)
    }
  }

  if ("error" %in% names(vc)) {
    summary_df$SE <- round(vc$error, digits)
  }

  if ("Rhat" %in% names(vc)) {
    summary_df$Rhat <- round(vc$Rhat, digits)
  }

  if ("Bulk_ESS" %in% names(vc)) {
    summary_df$Bulk_ESS <- vc$Bulk_ESS
  }

  if ("Tail_ESS" %in% names(vc)) {
    summary_df$Tail_ESS <- vc$Tail_ESS
  }

  summary_df$pct <- round(summary_df$pct, digits)

  col_order <- c("component", "dim", "estimate", "pct")
  ci_cols <- c("2.5% CI", "97.5% CI")
  diag_cols <- c("SE", "Rhat", "Bulk_ESS", "Tail_ESS")

  for (col in ci_cols) {
    if (col %in% names(summary_df)) {
      col_order <- c(col_order, col)
    }
  }
  for (col in diag_cols) {
    if (col %in% names(summary_df)) {
      col_order <- c(col_order, col)
    }
  }

  final_cols <- col_order[col_order %in% names(summary_df)]
  summary_df <- summary_df[, final_cols, drop = FALSE]

  summary_df
}

#' Summarize Correlation Tibble for Display
#'
#' Formats a correlation tibble for printing, similar to summarize_vc.
#'
#' @param cor_tibble A tibble with columns: dim1, dim2, estimate, se, lower, upper, Rhat, Bulk_ESS, Tail_ESS
#' @param digits Number of digits for rounding (default 4).
#' @return A tibble formatted for display.
#'
#' @keywords internal
summarize_cor <- function(cor_tibble, digits = 4) {
  if (is.null(cor_tibble) || nrow(cor_tibble) == 0) {
    return(cor_tibble)
  }

  summary_df <- cor_tibble

  summary_df$estimate <- round(summary_df$estimate, digits)
  summary_df$se <- round(summary_df$se, digits)
  summary_df$`2.5% CI` <- round(summary_df$lower, digits)
  summary_df$`97.5% CI` <- round(summary_df$upper, digits)

  if ("Rhat" %in% names(summary_df)) {
    summary_df$Rhat <- round(summary_df$Rhat, digits)
  }

  col_order <- c("dim1", "dim2", "estimate", "se", "2.5% CI", "97.5% CI", "Rhat", "Bulk_ESS", "Tail_ESS")
  final_cols <- col_order[col_order %in% names(summary_df)]
  summary_df <- summary_df[, final_cols, drop = FALSE]

  summary_df
}

#' Summarize Covariance Tibble for Display
#'
#' Formats a covariance tibble for printing with rounded values.
#'
#' @param cov_tibble A tibble with covariance estimates.
#' @param digits Number of digits to round to (default 4).
#'
#' @return A formatted data frame for printing.
#'
#' @keywords internal
summarize_cov <- function(cov_tibble, digits = 4) {
  if (is.null(cov_tibble) || nrow(cov_tibble) == 0) {
    return(cov_tibble)
  }

  summary_df <- cov_tibble

  summary_df$estimate <- round(summary_df$estimate, digits)
  summary_df$se <- round(summary_df$se, digits)
  summary_df$`2.5% CI` <- round(summary_df$lower, digits)
  summary_df$`97.5% CI` <- round(summary_df$upper, digits)

  if ("Rhat" %in% names(summary_df)) {
    summary_df$Rhat <- round(summary_df$Rhat, digits)
  }

  col_order <- c("dim1", "dim2", "estimate", "se", "2.5% CI", "97.5% CI", "Rhat", "Bulk_ESS", "Tail_ESS")
  final_cols <- col_order[col_order %in% names(summary_df)]
  summary_df <- summary_df[, final_cols, drop = FALSE]

  summary_df
}

#' Reorder Variance Components to Match Formula Order
#'
#' Reorders the variance components tibble to follow the user-specified
#' formula order, with Residual always last. Also renames interaction
#' components to match the user's specification (e.g., "Rater:Task" vs "Task:Rater").
#'
#' @param vc A tibble of variance components
#' @param facet_specs Character vector of facet specifications in user order
#' @return The vc tibble reordered to match facet_specs, with Residual last
#'
#' @keywords internal
reorder_variance_components <- function(vc, facet_specs) {
  if (is.null(vc) || nrow(vc) == 0 || length(facet_specs) == 0) {
    return(vc)
  }

  is_residual <- grepl("^Residual", vc$component)
  residual_rows <- vc[is_residual, , drop = FALSE]
  non_residual <- vc[!is_residual, , drop = FALSE]

  if (nrow(non_residual) == 0) {
    return(rbind(non_residual, residual_rows))
  }

  name_mapping <- list()
  for (spec in facet_specs) {
    if (grepl(":", spec)) {
      parts <- strsplit(spec, ":")[[1]]
      parts <- trimws(parts)
      alt_ordering <- paste(rev(parts), collapse = ":")
      if (alt_ordering %in% unique(non_residual$component) &&
        !(spec %in% unique(non_residual$component))) {
        name_mapping[[alt_ordering]] <- spec
      }
    }
  }

  if (length(name_mapping) > 0) {
    for (old_name in names(name_mapping)) {
      new_name <- name_mapping[[old_name]]
      idx <- non_residual$component == old_name
      if (any(idx)) {
        non_residual$component[idx] <- new_name
      }
    }
  }

  unique_components <- unique(non_residual$component)

  component_order <- character()
  for (spec in facet_specs) {
    if (spec %in% unique_components) {
      component_order <- c(component_order, spec)
      next
    }

    if (grepl(":", spec)) {
      parts <- strsplit(spec, ":")[[1]]
      parts <- trimws(parts)
      alt_ordering <- paste(rev(parts), collapse = ":")
      if (alt_ordering %in% unique_components) {
        component_order <- c(component_order, alt_ordering)
        next
      }
    }
  }

  idx <- match(component_order, unique_components)
  idx <- idx[!is.na(idx)]

  missing <- setdiff(seq_along(unique_components), idx)
  if (length(missing) > 0) {
    idx <- c(idx, missing)
  }

  ordered_non_residual <- non_residual[non_residual$component %in% unique_components[idx], ]
  ordered_non_residual$component <- factor(ordered_non_residual$component, levels = unique_components[idx])
  ordered_non_residual <- ordered_non_residual[order(ordered_non_residual$component), ]
  ordered_non_residual$component <- as.character(ordered_non_residual$component)

  rbind(ordered_non_residual, residual_rows)
}

#' Extract Correlation Matrices from Multivariate brms Models
#'
#' Extracts residual correlations and correlated random effects from
#' multivariate brms models.
#'
#' @param model A brmsfit object from brms::brm().
#' @return A list containing:
#' \item{residual_cor}{Tibble with columns: dim1, dim2, estimate, se, lower, upper, Rhat, Bulk_ESS, Tail_ESS}
#' \item{random_effect_cor}{Named list of tibbles for random effects (same columns as residual_cor)}
#' \item{residual_cor_matrix}{Residual correlation matrix (for backward compatibility)}
#' \item{random_effect_cor_matrix}{Named list of correlation matrices (for backward compatibility)}
#'
#' @keywords internal
extract_correlations_brms <- function(model) {
  vc <- brms::VarCorr(model)
  model_summary <- suppressWarnings(summary(model))
  random_summary <- model_summary$random
  spec_pars <- model_summary$spec_pars
  rescor_pars <- model_summary$rescor_pars

  resp_names <- NULL
  if (!is.null(model$formula) && inherits(model$formula, "mvbrmsformula")) {
    resp_names <- model$formula$responses
  }

  if (is.null(resp_names) && !is.null(model$formula) && !is.null(model$formula$formula)) {
    bform <- model$formula$formula
    if (inherits(bform, "list") && length(bform) > 0) {
      resp_names <- names(bform)
    }
  }

  result <- list(
    residual_cor = NULL,
    random_effect_cor = list(),
    residual_cor_matrix = NULL,
    random_effect_cor_matrix = list()
  )

  if (is.null(resp_names) || length(resp_names) <= 1) {
    return(result)
  }

  cor_array_to_tibble <- function(cor_array, resp_names, grp_name = NULL, random_summary, rescor_pars) {
    n <- length(resp_names)
    rows <- list()

    for (i in 2:n) {
      for (j in 1:(i - 1)) {
        estimate <- cor_array[i, "Estimate", j]
        se <- cor_array[i, "Est.Error", j]
        lower <- cor_array[i, "Q2.5", j]
        upper <- cor_array[i, "Q97.5", j]

        rhat_val <- NA_real_
        bulk_ess_val <- NA_real_
        tail_ess_val <- NA_real_

        if (is.null(grp_name) || grp_name == "residual__") {
          if (!is.null(rescor_pars) && nrow(rescor_pars) > 0) {
            possible_names <- c(
              paste0("rescor(", resp_names[j], ",", resp_names[i], ")"),
              paste0("rescor(", resp_names[i], ",", resp_names[j], ")")
            )
            for (pname in possible_names) {
              if (pname %in% rownames(rescor_pars)) {
                rhat_val <- rescor_pars[pname, "Rhat"]
                bulk_ess_val <- rescor_pars[pname, "Bulk_ESS"]
                tail_ess_val <- rescor_pars[pname, "Tail_ESS"]
                break
              }
            }
          }
        } else {
          if (!is.null(grp_name) && grp_name %in% names(random_summary)) {
            grp_summary <- random_summary[[grp_name]]
            if (!is.null(grp_summary) && nrow(grp_summary) > 0) {
              possible_names <- c(
                paste0("cor(", resp_names[j], "_Intercept,", resp_names[i], "_Intercept)"),
                paste0("cor(", resp_names[i], "_Intercept,", resp_names[j], "_Intercept)")
              )
              for (pname in possible_names) {
                if (pname %in% rownames(grp_summary)) {
                  rhat_val <- grp_summary[pname, "Rhat"]
                  bulk_ess_val <- grp_summary[pname, "Bulk_ESS"]
                  tail_ess_val <- grp_summary[pname, "Tail_ESS"]
                  break
                }
              }
            }
          }
        }

        rows[[length(rows) + 1]] <- data.frame(
          dim1 = resp_names[j],
          dim2 = resp_names[i],
          estimate = estimate,
          se = se,
          lower = lower,
          upper = upper,
          Rhat = rhat_val,
          Bulk_ESS = bulk_ess_val,
          Tail_ESS = tail_ess_val,
          stringsAsFactors = FALSE
        )
      }
    }

    if (length(rows) > 0) {
      do.call(rbind, rows)
    } else {
      data.frame(
        dim1 = character(),
        dim2 = character(),
        estimate = numeric(),
        se = numeric(),
        lower = numeric(),
        upper = numeric(),
        Rhat = numeric(),
        Bulk_ESS = numeric(),
        Tail_ESS = numeric(),
        stringsAsFactors = FALSE
      )
    }
  }

  if ("residual__" %in% names(vc) && "cor" %in% names(vc[["residual__"]])) {
    cor_array <- vc[["residual__"]][["cor"]]
    if (!is.null(cor_array) && length(dim(cor_array)) == 3) {
      n_resp <- length(resp_names)
      result$residual_cor <- cor_array_to_tibble(cor_array, resp_names, "residual__", random_summary, rescor_pars)

      estimate_mat <- cor_array[, "Estimate", ]
      if (n_resp == 2 && all(dim(estimate_mat) == c(2, 2))) {
        estimate_mat <- t(estimate_mat)
      }
      colnames(estimate_mat) <- resp_names
      rownames(estimate_mat) <- resp_names
      result$residual_cor_matrix <- estimate_mat
    }
  }

  for (grp in names(vc)) {
    if (grp == "residual__") next
    if ("cor" %in% names(vc[[grp]])) {
      cor_array <- vc[[grp]][["cor"]]
      if (!is.null(cor_array) && length(dim(cor_array)) == 3) {
        n_resp <- length(resp_names)
        result$random_effect_cor[[grp]] <- cor_array_to_tibble(cor_array, resp_names, grp, random_summary, rescor_pars)

        estimate_mat <- cor_array[, "Estimate", ]
        if (n_resp == 2 && all(dim(estimate_mat) == c(2, 2))) {
          estimate_mat <- t(estimate_mat)
        }
        colnames(estimate_mat) <- resp_names
        rownames(estimate_mat) <- resp_names
        result$random_effect_cor_matrix[[grp]] <- estimate_mat
      }
    }
  }

  if (length(result$random_effect_cor) == 0) {
    result$random_effect_cor <- NULL
  }
  if (length(result$random_effect_cor_matrix) == 0) {
    result$random_effect_cor_matrix <- NULL
  }

  result
}

#' Derive Dimension Covariances from Correlations and Variance Components
#'
#' Converts the `*_cor` entries produced by the method-of-moments (aov) path
#' into the `*_cov` entries that the composite coefficient code consumes, using
#' `cov = r * sd1 * sd2` with the SDs taken from the stored variance
#' components. The brms path reports covariances directly from the posterior;
#' the aov path reported only correlations, so every dimension pair entered the
#' composite as uncorrelated even when a correlation had just been estimated
#' for it (P1-D / R2-P1-4).
#'
#' Uncertainty is propagated by the delta method holding the SDs fixed
#' (`se_cov = sd1 * sd2 * se_r`, bounds scaled the same way). A component whose
#' variance is missing or negative contributes an SD of 0, so its covariance is
#' 0 rather than `NA` — consistent with the truncate-at-zero policy used
#' elsewhere.
#'
#' @param correlations The correlations list from an aov fit (may be `NULL`).
#' @param vc Variance components tibble with `component`, `dim` and `var`.
#' @param dimensions Character vector of dimension (response) names.
#'
#' @return The correlations list with `residual_cov`, `random_effect_cov`,
#'   `residual_cov_matrix` and `random_effect_cov_matrix` added. Returns the
#'   input unchanged when there is nothing to derive.
#'
#' @keywords internal
derive_covariances_from_correlations <- function(correlations, vc, dimensions) {
  if (is.null(correlations) || is.null(vc) || length(dimensions) < 2) {
    return(correlations)
  }

  sd_for <- function(component, dim_name) {
    v <- vc$var[vc$component == component & vc$dim == dim_name]
    if (length(v) == 0 || is.na(v[1]) || v[1] <= 0) {
      return(0)
    }
    sqrt(v[1])
  }

  cor_to_cov <- function(cor_tbl, component) {
    if (is.null(cor_tbl) || nrow(cor_tbl) == 0) {
      return(NULL)
    }
    scale <- vapply(
      seq_len(nrow(cor_tbl)),
      function(i) sd_for(component, cor_tbl$dim1[i]) * sd_for(component, cor_tbl$dim2[i]),
      numeric(1)
    )
    out <- cor_tbl
    out$estimate <- cor_tbl$estimate * scale
    for (col in c("se", "lower", "upper")) {
      out[[col]] <- if (!is.null(cor_tbl[[col]])) cor_tbl[[col]] * scale else NA_real_
    }
    out
  }

  cov_to_matrix <- function(cov_tbl, component) {
    m <- matrix(0, length(dimensions), length(dimensions),
                dimnames = list(dimensions, dimensions))
    for (d in dimensions) {
      m[d, d] <- sd_for(component, d)^2
    }
    if (!is.null(cov_tbl) && nrow(cov_tbl) > 0) {
      for (i in seq_len(nrow(cov_tbl))) {
        d1 <- cov_tbl$dim1[i]
        d2 <- cov_tbl$dim2[i]
        if (d1 %in% dimensions && d2 %in% dimensions) {
          m[d1, d2] <- cov_tbl$estimate[i]
          m[d2, d1] <- cov_tbl$estimate[i]
        }
      }
    }
    m
  }

  if (is.null(correlations$residual_cov)) {
    residual_cov <- cor_to_cov(correlations$residual_cor, "Residual")
    if (!is.null(residual_cov)) {
      correlations$residual_cov <- residual_cov
      correlations$residual_cov_matrix <- cov_to_matrix(residual_cov, "Residual")
    }
  }

  if (is.null(correlations$random_effect_cov) &&
      !is.null(correlations$random_effect_cor) &&
      length(correlations$random_effect_cor) > 0) {
    re_cov <- list()
    re_cov_matrix <- list()
    for (facet in names(correlations$random_effect_cor)) {
      facet_cov <- cor_to_cov(correlations$random_effect_cor[[facet]], facet)
      if (!is.null(facet_cov)) {
        re_cov[[facet]] <- facet_cov
        re_cov_matrix[[facet]] <- cov_to_matrix(facet_cov, facet)
      }
    }
    if (length(re_cov) > 0) {
      correlations$random_effect_cov <- re_cov
      correlations$random_effect_cov_matrix <- re_cov_matrix
    }
  }

  correlations
}

#' Extract Covariances from brms Multivariate Model
#'
#' Extracts residual covariances and random effect covariances from a
#' multivariate brms model by computing them from the full posterior.
#'
#' @param model A brmsfit object from a multivariate model.
#'
#' @return A list with:
#'   \item{residual_cov}{Tibble with residual covariances (dim1, dim2, estimate, se, lower, upper, Rhat, Bulk_ESS, Tail_ESS)}
#'   \item{random_effect_cov}{Named list of tibbles for each facet with correlated random effects}
#'   \item{residual_cov_matrix}{Matrix of residual covariance point estimates}
#'   \item{random_effect_cov_matrix}{Named list of matrices for random effect covariances}
#'
#' @keywords internal
extract_covariances_brms <- function(model, conf_level = 0.95) {
  probs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  draws <- posterior::as_draws_matrix(model)
  model_summary <- suppressWarnings(summary(model))
  random_summary <- model_summary$random
  spec_pars <- model_summary$spec_pars
  rescor_pars <- model_summary$rescor_pars

  resp_names <- NULL
  if (!is.null(model$formula) && inherits(model$formula, "mvbrmsformula")) {
    resp_names <- model$formula$responses
  }

  if (is.null(resp_names) && !is.null(model$formula) && !is.null(model$formula$formula)) {
    bform <- model$formula$formula
    if (inherits(bform, "list") && length(bform) > 0) {
      resp_names <- names(bform)
    }
  }

  result <- list(
    residual_cov = NULL,
    random_effect_cov = list(),
    residual_cov_matrix = NULL,
    random_effect_cov_matrix = list()
  )

  if (is.null(resp_names) || length(resp_names) <= 1) {
    return(result)
  }

  n_resp <- length(resp_names)

  cov_array_to_tibble <- function(cov_draws_list, resp_names, grp_name = NULL, random_summary, rescor_pars) {
    n <- length(resp_names)
    rows <- list()

    for (i in 2:n) {
      for (j in 1:(i - 1)) {
        cov_draws <- cov_draws_list[[paste0(resp_names[j], "_", resp_names[i])]]
        if (is.null(cov_draws)) {
          cov_draws <- cov_draws_list[[paste0(resp_names[i], "_", resp_names[j])]]
        }

        if (is.null(cov_draws) || length(cov_draws) == 0) {
          next
        }

        estimate <- mean(cov_draws, na.rm = TRUE)
        se <- sd(cov_draws, na.rm = TRUE)
        lower <- quantile(cov_draws, probs[1], na.rm = TRUE)
        upper <- quantile(cov_draws, probs[2], na.rm = TRUE)

        rhat_val <- NA_real_
        bulk_ess_val <- NA_real_
        tail_ess_val <- NA_real_

        if (is.null(grp_name) || grp_name == "residual__") {
          if (!is.null(rescor_pars) && nrow(rescor_pars) > 0) {
            possible_names <- c(
              paste0("rescor(", resp_names[j], ",", resp_names[i], ")"),
              paste0("rescor(", resp_names[i], ",", resp_names[j], ")")
            )
            for (pname in possible_names) {
              if (pname %in% rownames(rescor_pars)) {
                rhat_val <- rescor_pars[pname, "Rhat"]
                bulk_ess_val <- rescor_pars[pname, "Bulk_ESS"]
                tail_ess_val <- rescor_pars[pname, "Tail_ESS"]
                break
              }
            }
          }
        } else {
          if (!is.null(grp_name) && grp_name %in% names(random_summary)) {
            grp_summary <- random_summary[[grp_name]]
            if (!is.null(grp_summary) && nrow(grp_summary) > 0) {
              possible_names <- c(
                paste0("cor(", resp_names[j], "_Intercept,", resp_names[i], "_Intercept)"),
                paste0("cor(", resp_names[i], "_Intercept,", resp_names[j], "_Intercept)")
              )
              for (pname in possible_names) {
                if (pname %in% rownames(grp_summary)) {
                  rhat_val <- grp_summary[pname, "Rhat"]
                  bulk_ess_val <- grp_summary[pname, "Bulk_ESS"]
                  tail_ess_val <- grp_summary[pname, "Tail_ESS"]
                  break
                }
              }
            }
          }
        }

        rows[[length(rows) + 1]] <- data.frame(
          dim1 = resp_names[j],
          dim2 = resp_names[i],
          estimate = estimate,
          se = se,
          lower = lower,
          upper = upper,
          Rhat = rhat_val,
          Bulk_ESS = bulk_ess_val,
          Tail_ESS = tail_ess_val,
          stringsAsFactors = FALSE
        )
      }
    }

    if (length(rows) > 0) {
      do.call(rbind, rows)
    } else {
      data.frame(
        dim1 = character(),
        dim2 = character(),
        estimate = numeric(),
        se = numeric(),
        lower = numeric(),
        upper = numeric(),
        Rhat = numeric(),
        Bulk_ESS = numeric(),
        Tail_ESS = numeric(),
        stringsAsFactors = FALSE
      )
    }
  }

  extract_sd_draws <- function(draws, param_base, resp) {
    possible_names <- c(
      paste0(param_base, "_", resp, "_Intercept"),
      paste0(param_base, "__", resp, "_Intercept"),
      paste0(param_base, "_", resp),
      paste0(param_base, "__", resp)
    )
    for (pname in possible_names) {
      if (pname %in% colnames(draws)) {
        return(posterior::extract_variable(draws, pname))
      }
    }
    NULL
  }

  # brms spells random-effect correlation draws
  # `cor_<grp>__<respA>_Intercept__<respB>_Intercept`; the parenthesised form is
  # what VarCorr()/summary() print, not what the draws matrix carries. Checking
  # only the parenthesised spelling left random_effect_cov empty for every
  # (1 | p | facet) model, so composites dropped the universe-score covariance
  # (P1-F). Both spellings and both response orders are accepted here, and the
  # same candidate list gates the extraction below so the two cannot drift.
  cor_param_names <- function(param_base, resp1, resp2) {
    c(
      paste0(param_base, "(", resp1, "_Intercept,", resp2, "_Intercept)"),
      paste0(param_base, "(", resp2, "_Intercept,", resp1, "_Intercept)"),
      paste0(param_base, "__", resp1, "_Intercept__", resp2, "_Intercept"),
      paste0(param_base, "__", resp2, "_Intercept__", resp1, "_Intercept"),
      paste0(param_base, "__", resp1, "__", resp2),
      paste0(param_base, "__", resp2, "__", resp1)
    )
  }

  extract_cor_draws <- function(draws, param_base, resp1, resp2) {
    for (pname in cor_param_names(param_base, resp1, resp2)) {
      if (pname %in% colnames(draws)) {
        return(posterior::extract_variable(draws, pname))
      }
    }
    NULL
  }

  sigma_draws <- list()
  for (resp in resp_names) {
    sigma_candidates <- c(
      paste0("sigma_", resp),
      paste0("sigma_", gsub(" ", "_", resp)),
      paste0("b_sigma_", resp),
      paste0("b_sigma_", gsub(" ", "_", resp))
    )
    for (scand in sigma_candidates) {
      if (scand %in% colnames(draws)) {
        svals <- posterior::extract_variable(draws, scand)
        if (grepl("^b_sigma_", scand)) {
          svals <- exp(svals)
        }
        sigma_draws[[resp]] <- svals
        break
      }
    }
  }

  if ("rescor" %in% colnames(draws) || any(grepl("^rescor[(]", colnames(draws))) || any(grepl("^rescor_", colnames(draws)))) {
    cov_draws_list <- list()
    cov_mat <- matrix(NA, n_resp, n_resp)
    rownames(cov_mat) <- resp_names
    colnames(cov_mat) <- resp_names

    for (i in 2:n_resp) {
      for (j in 1:(i - 1)) {
        cor_draws <- NULL
        possible_names <- c(
          paste0("rescor(", resp_names[j], ",", resp_names[i], ")"),
          paste0("rescor(", resp_names[i], ",", resp_names[j], ")"),
          paste0("rescor__", resp_names[j], "__", resp_names[i]),
          paste0("rescor__", resp_names[i], "__", resp_names[j])
        )
        for (pname in possible_names) {
          if (pname %in% colnames(draws)) {
            cor_draws <- posterior::extract_variable(draws, pname)
            break
          }
        }

        if (!is.null(cor_draws) && length(cor_draws) > 0) {
          sd_i <- sigma_draws[[resp_names[i]]]
          sd_j <- sigma_draws[[resp_names[j]]]
          cov_draws <- cor_draws * sd_i * sd_j
          cov_draws_list[[paste0(resp_names[j], "_", resp_names[i])]] <- cov_draws
          cov_mat[resp_names[j], resp_names[i]] <- mean(cov_draws, na.rm = TRUE)
          cov_mat[resp_names[i], resp_names[j]] <- mean(cov_draws, na.rm = TRUE)
        }
      }
    }

    for (i in seq_len(n_resp)) {
      var_draws <- sigma_draws[[resp_names[i]]]^2
      cov_mat[resp_names[i], resp_names[i]] <- mean(var_draws, na.rm = TRUE)
    }

    if (length(cov_draws_list) > 0) {
      result$residual_cov <- cov_array_to_tibble(cov_draws_list, resp_names, "residual__", random_summary, rescor_pars)
      result$residual_cov_matrix <- cov_mat
    }
  }

  vc <- brms::VarCorr(model)
  for (grp in names(vc)) {
    if (grp == "residual__") next

    grp_draw_keys <- unique(c(gsub(":", "__", grp), grp))
    sd_param_bases <- paste0("sd_", grp_draw_keys)
    cor_param_bases <- paste0("cor_", grp_draw_keys)

    matched_idx <- NA_integer_
    for (k in seq_along(cor_param_bases)) {
      cor_param_base <- cor_param_bases[k]
      found <- FALSE
      for (i in 2:n_resp) {
        for (j in 1:(i - 1)) {
          possible_names <- cor_param_names(cor_param_base, resp_names[j], resp_names[i])
          for (pname in possible_names) {
            if (pname %in% colnames(draws)) {
              found <- TRUE
              break
            }
          }
          if (found) break
        }
        if (found) break
      }
      if (found) {
        matched_idx <- k
        break
      }
    }

    if (is.na(matched_idx)) next
    sd_param_base <- sd_param_bases[matched_idx]
    cor_param_base <- cor_param_bases[matched_idx]

    cov_draws_list <- list()
    cov_mat <- matrix(NA, n_resp, n_resp)
    rownames(cov_mat) <- resp_names
    colnames(cov_mat) <- resp_names

    sd_draws_list <- list()
    for (resp in resp_names) {
      sd_draws_list[[resp]] <- extract_sd_draws(draws, sd_param_base, resp)
    }

    for (i in 2:n_resp) {
      for (j in 1:(i - 1)) {
        cor_draws <- extract_cor_draws(draws, cor_param_base, resp_names[j], resp_names[i])

        if (!is.null(cor_draws) && length(cor_draws) > 0 &&
          !is.null(sd_draws_list[[resp_names[i]]]) &&
          !is.null(sd_draws_list[[resp_names[j]]])) {
          cov_draws <- cor_draws * sd_draws_list[[resp_names[i]]] * sd_draws_list[[resp_names[j]]]
          cov_draws_list[[paste0(resp_names[j], "_", resp_names[i])]] <- cov_draws
          cov_mat[resp_names[j], resp_names[i]] <- mean(cov_draws, na.rm = TRUE)
          cov_mat[resp_names[i], resp_names[j]] <- mean(cov_draws, na.rm = TRUE)
        }
      }
    }

    for (i in seq_len(n_resp)) {
      if (!is.null(sd_draws_list[[resp_names[i]]])) {
        var_draws <- sd_draws_list[[resp_names[i]]]^2
        cov_mat[resp_names[i], resp_names[i]] <- mean(var_draws, na.rm = TRUE)
      }
    }

    if (length(cov_draws_list) > 0) {
      result$random_effect_cov[[grp]] <- cov_array_to_tibble(cov_draws_list, resp_names, grp, random_summary, rescor_pars)
      result$random_effect_cov_matrix[[grp]] <- cov_mat
    }
  }

  if (length(result$random_effect_cov) == 0) {
    result$random_effect_cov <- NULL
  }
  if (length(result$random_effect_cov_matrix) == 0) {
    result$random_effect_cov_matrix <- NULL
  }

  result
}

#' Extract Covariance Draws from brms Model
#'
#' Extracts posterior draws of covariances between dimensions for
#' multivariate models. Used for computing composite variance components.
#'
#' @param model A fitted brms model object
#' @param dimensions Character vector of dimension/response names
#' @param draws Optional pre-extracted posterior draws matrix.
#'
#' @return Named list with:
#' \describe{
#' \item{residual}{List of residual covariance draws (named by dimension pairs)}
#' \item{random_effect}{Named list of covariances per facet}
#' }
#'
#' @keywords internal
extract_covariance_draws <- function(model, dimensions, draws = NULL) {
  if (!inherits(model, "brmsfit")) {
    stop("model must be a brmsfit object", call. = FALSE)
  }

  if (is.null(draws)) draws <- posterior::as_draws_matrix(model)
  dimensions <- as.character(dimensions)
  long_info <- is_long_format_multivariate(model$formula)
  parameter_dimensions <- if (long_info$is_long) {
    paste0(long_info$dimension_var, dimensions)
  } else {
    dimensions
  }
  n_dim <- length(dimensions)

  result <- list(
    residual = list(),
    random_effect = list()
  )

  if (n_dim <= 1) {
    return(result)
  }

  sigma_draws <- list()
  for (idx in seq_along(dimensions)) {
    d <- dimensions[idx]
    pd <- parameter_dimensions[idx]
    param_candidates <- unique(c(
      paste0("sigma_", d),
      paste0("sigma_", gsub(" ", "_", d)),
      paste0("b_sigma_", pd),
      paste0("b_sigma_", gsub(" ", "_", pd)),
      paste0("b_sigma_", d),
      paste0("b_sigma_", gsub(" ", "_", d))
    ))
    for (param_name in param_candidates) {
      if (param_name %in% colnames(draws)) {
        sd_vals <- posterior::extract_variable(draws, param_name)
        if (grepl("^b_sigma_", param_name)) {
          sd_vals <- exp(sd_vals)
        }
        sigma_draws[[d]] <- sd_vals
        break
      }
    }
  }

  for (i in 2:n_dim) {
    for (j in 1:(i - 1)) {
      # brms names residual-correlation DRAWS "rescor__y1__y2"; the
      # "rescor(y1,y2)" spelling only appears as a summary-table row name.
      # Try both (either dimension order) so real draw matrices are matched.
      cor_candidates <- c(
        paste0("rescor__", dimensions[j], "__", dimensions[i]),
        paste0("rescor__", dimensions[i], "__", dimensions[j]),
        paste0("rescor(", dimensions[j], ",", dimensions[i], ")"),
        paste0("rescor(", dimensions[i], ",", dimensions[j], ")")
      )

      cor_draws <- NULL
      for (cand in cor_candidates) {
        if (cand %in% colnames(draws)) {
          cor_draws <- posterior::extract_variable(draws, cand)
          break
        }
      }

      if (!is.null(cor_draws) && !is.null(sigma_draws[[dimensions[i]]]) && !is.null(sigma_draws[[dimensions[j]]])) {
        cov_draws <- sigma_draws[[dimensions[j]]] * sigma_draws[[dimensions[i]]] * cor_draws
        result$residual[[paste0(dimensions[j], "_", dimensions[i])]] <- cov_draws
      }
    }
  }

  # Resolve canonical grouping factors from VarCorr(model) when available so
  # interaction groups (encoded as `sd_person__item__y1_Intercept` in draws)
  # are not truncated at the first `__`. Fall back to right-stripping known
  # dimension suffixes for minimal mocked brmsfit objects without full VarCorr.
  vc_groups <- character(0)
  vc_obj <- tryCatch(brms::VarCorr(model), error = function(e) NULL)
  if (is.list(vc_obj) && length(vc_obj) > 0) {
    raw_vc_names <- setdiff(names(vc_obj), "residual__")
    vc_groups <- unique(gsub(":", "__", raw_vc_names))
  }
  if (length(vc_groups) == 0) {
    sd_params <- grep("^sd_.*__", colnames(draws), value = TRUE)
    if (length(sd_params) > 0) {
      esc <- function(x) gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", x)
      dim_alts <- paste(unique(vapply(c(parameter_dimensions, dimensions), esc, character(1))), collapse = "|")
      suffix_pat <- paste0("__(", dim_alts, ")(_Intercept)?$")
      stripped <- sub("^sd_", "", sub(suffix_pat, "", sd_params, perl = TRUE))
      vc_groups <- unique(stripped[nzchar(stripped)])
    }
  }

  for (grp in vc_groups) {
    clean_grp <- gsub("__", ":", grp)
    result$random_effect[[clean_grp]] <- list()

    for (i in 2:n_dim) {
      for (j in 1:(i - 1)) {
        cor_draws <- NULL

        # Real brms group-level correlation DRAWS are named
        # "cor_<grp>__<d1>_Intercept__<d2>_Intercept"; the "cor_<grp>(...)" and
        # "cor_<grp>[...]" spellings are summary/label forms. Try all, both orders.
        di <- parameter_dimensions[i]
        dj <- parameter_dimensions[j]
        grp_cor_candidates <- c(
          paste0("cor_", grp, "__", dj, "_Intercept__", di, "_Intercept"),
          paste0("cor_", grp, "__", di, "_Intercept__", dj, "_Intercept"),
          paste0("cor_", grp, "__", dj, "__", di),
          paste0("cor_", grp, "__", di, "__", dj),
          paste0("cor_", grp, "(", dj, "_Intercept,", di, "_Intercept)"),
          paste0("cor_", grp, "(", di, "_Intercept,", dj, "_Intercept)"),
          paste0("cor_", grp, "[", dj, ",", di, "]"),
          paste0("cor_", grp, "[", di, ",", dj, "]")
        )

        for (cand in grp_cor_candidates) {
          if (cand %in% colnames(draws)) {
            cor_draws <- posterior::extract_variable(draws, cand)
            break
          }
        }

        if (!is.null(cor_draws)) {
          sd_param1_candidates <- c(
            paste0("sd_", grp, "__", di, "_Intercept"),
            paste0("sd_", grp, "__", di)
          )
          sd_param2_candidates <- c(
            paste0("sd_", grp, "__", dj, "_Intercept"),
            paste0("sd_", grp, "__", dj)
          )

          sd_draws1 <- NULL
          sd_draws2 <- NULL

          for (sd_param in sd_param1_candidates) {
            if (sd_param %in% colnames(draws)) {
              sd_draws1 <- posterior::extract_variable(draws, sd_param)
              break
            }
          }
          for (sd_param in sd_param2_candidates) {
            if (sd_param %in% colnames(draws)) {
              sd_draws2 <- posterior::extract_variable(draws, sd_param)
              break
            }
          }

          if (!is.null(sd_draws1) && !is.null(sd_draws2)) {
            cov_draws <- sd_draws2 * sd_draws1 * cor_draws
            result$random_effect[[clean_grp]][[paste0(dimensions[j], "_", dimensions[i])]] <- cov_draws
          }
        }
      }
    }

    if (length(result$random_effect[[clean_grp]]) == 0) {
      result$random_effect[[clean_grp]] <- NULL
    }
  }

  if (length(result$random_effect) == 0 || all(sapply(result$random_effect, is.null))) {
    result$random_effect <- NULL
  }

  result
}

#' Extract Covariances from aov Multivariate Model
#'
#' Extracts residual covariances and random effect covariances from a
#' multivariate aov model.
#'
#' @param model A aovfit object from a multivariate model.
#'
#' @return A list with:
#'   \item{residual_cov}{Tibble with residual covariances (dim1, dim2, estimate, se, lower, upper)}
#'   \item{random_effect_cov}{Named list of tibbles for each facet with correlated random effects}
#'   \item{residual_cov_matrix}{Matrix of residual covariance point estimates}
#'   \item{random_effect_cov_matrix}{Named list of matrices for random effect covariances}
#'
#' @keywords internal
extract_covariances_aov <- function(model) {
  if (!inherits(model, "aovfit")) {
    stop("model must be a aovfit object", call. = FALSE)
  }

  if (!isTRUE(model$is_multivariate) || length(model$responses) <= 1) {
    return(list(
      residual_cov = NULL,
      random_effect_cov = list(),
      residual_cov_matrix = NULL,
      random_effect_cov_matrix = list()
    ))
  }

  responses <- model$responses
  n_resp <- length(responses)

  result <- list(
    residual_cov = NULL,
    random_effect_cov = list(),
    residual_cov_matrix = NULL,
    random_effect_cov_matrix = list()
  )

  vc <- model$variance_components
  correlations <- model$correlations

  if (is.null(correlations)) {
    return(result)
  }

  residual_sd <- numeric(n_resp)
  names(residual_sd) <- responses
  for (i in seq_along(responses)) {
    resp <- responses[i]
    resid_vc <- vc[vc$dim == resp & vc$component == "Residual", ]
    if (nrow(resid_vc) > 0) {
      residual_sd[i] <- sqrt(max(0, resid_vc$var[1]))
    }
  }

  if (!is.null(correlations$residual_cov) && nrow(correlations$residual_cov) > 0) {
    result$residual_cov <- correlations$residual_cov
    result$residual_cov_matrix <- correlations$residual_cov_matrix
  } else if (!is.null(correlations$residual_cor) && nrow(correlations$residual_cor) > 0) {
    cov_list <- list()
    cov_mat <- matrix(NA, n_resp, n_resp)
    rownames(cov_mat) <- responses
    colnames(cov_mat) <- responses

    for (i in seq_len(nrow(correlations$residual_cor))) {
      cor_row <- correlations$residual_cor[i, ]
      dim1 <- cor_row$dim1
      dim2 <- cor_row$dim2
      cor_est <- cor_row$estimate

      sd1 <- residual_sd[dim1]
      sd2 <- residual_sd[dim2]

      cov_est <- cor_est * sd1 * sd2

      se_cov <- NA_real_
      if ("se" %in% names(cor_row) && !is.na(cor_row$se)) {
        se_cov <- cor_row$se * sd1 * sd2
      }

      lower_cov <- NA_real_
      upper_cov <- NA_real_
      if ("lower" %in% names(cor_row) && !is.na(cor_row$lower)) {
        lower_cov <- cor_row$lower * sd1 * sd2
      }
      if ("upper" %in% names(cor_row) && !is.na(cor_row$upper)) {
        upper_cov <- cor_row$upper * sd1 * sd2
      }

      cov_list[[length(cov_list) + 1]] <- data.frame(
        dim1 = dim1,
        dim2 = dim2,
        estimate = cov_est,
        se = se_cov,
        lower = lower_cov,
        upper = upper_cov,
        stringsAsFactors = FALSE
      )

      cov_mat[dim1, dim2] <- cov_est
      cov_mat[dim2, dim1] <- cov_est
    }

    for (i in seq_len(n_resp)) {
      cov_mat[responses[i], responses[i]] <- residual_sd[i]^2
    }

    if (length(cov_list) > 0) {
      result$residual_cov <- do.call(rbind, cov_list)
      result$residual_cov_matrix <- cov_mat
    }
  }

  if (!is.null(correlations$random_effect_cov) && length(correlations$random_effect_cov) > 0) {
    result$random_effect_cov <- correlations$random_effect_cov
    result$random_effect_cov_matrix <- correlations$random_effect_cov_matrix
  } else if (!is.null(correlations$random_effect_cor) && length(correlations$random_effect_cor) > 0) {
    for (facet in names(correlations$random_effect_cor)) {
      cor_tibble <- correlations$random_effect_cor[[facet]]
      if (is.null(cor_tibble) || nrow(cor_tibble) == 0) next

      facet_sd <- numeric(n_resp)
      names(facet_sd) <- responses
      for (i in seq_along(responses)) {
        resp <- responses[i]
        facet_vc <- vc[vc$dim == resp & vc$component == facet, ]
        if (nrow(facet_vc) > 0) {
          facet_sd[i] <- sqrt(max(0, facet_vc$var[1]))
        }
      }

      cov_list <- list()
      cov_mat <- matrix(NA, n_resp, n_resp)
      rownames(cov_mat) <- responses
      colnames(cov_mat) <- responses

      for (i in seq_len(nrow(cor_tibble))) {
        cor_row <- cor_tibble[i, ]
        dim1 <- cor_row$dim1
        dim2 <- cor_row$dim2
        cor_est <- cor_row$estimate

        sd1 <- facet_sd[dim1]
        sd2 <- facet_sd[dim2]

        cov_est <- cor_est * sd1 * sd2

        se_cov <- NA_real_
        if ("se" %in% names(cor_row) && !is.na(cor_row$se)) {
          se_cov <- cor_row$se * sd1 * sd2
        }

        lower_cov <- NA_real_
        upper_cov <- NA_real_
        if ("lower" %in% names(cor_row) && !is.na(cor_row$lower)) {
          lower_cov <- cor_row$lower * sd1 * sd2
        }
        if ("upper" %in% names(cor_row) && !is.na(cor_row$upper)) {
          upper_cov <- cor_row$upper * sd1 * sd2
        }

        cov_list[[length(cov_list) + 1]] <- data.frame(
          dim1 = dim1,
          dim2 = dim2,
          estimate = cov_est,
          se = se_cov,
          lower = lower_cov,
          upper = upper_cov,
          stringsAsFactors = FALSE
        )

        cov_mat[dim1, dim2] <- cov_est
        cov_mat[dim2, dim1] <- cov_est
      }

      for (i in seq_len(n_resp)) {
        cov_mat[responses[i], responses[i]] <- facet_sd[i]^2
      }

      if (length(cov_list) > 0) {
        result$random_effect_cov[[facet]] <- do.call(rbind, cov_list)
        result$random_effect_cov_matrix[[facet]] <- cov_mat
      }
    }
  }

  if (length(result$random_effect_cov) == 0) {
    result$random_effect_cov <- NULL
  }
  if (length(result$random_effect_cov_matrix) == 0) {
    result$random_effect_cov_matrix <- NULL
  }

  result
}


#' Extract Variance Components from brms Long-Format Model
#'
#' Extracts variance components for long-format multivariate models
#' where dimensions are defined by a dimension variable.
#'
#' @param model A brmsfit object.
#' @param conf_level Credible interval level (default 0.95).
#' @param formula The original formula.
#' @param dimension_var Name of the dimension variable.
#' @param data The original data.
#'
#' @return A tibble with variance components per dimension.
#'
#' @keywords internal
extract_vc_brms_long_format <- function(model, conf_level = 0.95, formula = NULL, dimension_var = NULL, data = NULL) {
  if (is.null(dimension_var) || is.null(data)) {
    stop("dimension_var and data must be provided for long-format multivariate models.", call. = FALSE)
  }

  draws <- posterior::as_draws_matrix(model)
  draws_array <- tryCatch(posterior::as_draws_array(model), error = function(e) NULL)
  model_summary <- tryCatch(suppressWarnings(summary(model)), error = function(e) NULL)
  random_summary <- if (!is.null(model_summary)) model_summary$random else NULL
  spec_pars <- if (!is.null(model_summary)) model_summary$spec_pars else NULL
  fixed_summary <- if (!is.null(model_summary)) model_summary$fixed else NULL

  # Get dimension levels from data
  dimension_levels <- unique(data[[dimension_var]][!is.na(data[[dimension_var]])])
  dimension_levels <- sort(as.character(dimension_levels))

  if (length(dimension_levels) == 0) {
    stop("No dimension levels found in data for variable: ", dimension_var, call. = FALSE)
  }

  # Detect if sigma uses log link
  is_log_link <- detect_sigma_log_link(model)

  # Get facet names from VarCorr
  vc <- brms::VarCorr(model)
  facet_names <- names(vc)
  facet_names <- facet_names[facet_names != "residual__"]

  normalize_group_name <- function(name) {
    gsub("__", ":", name)
  }

  # Build dimension suffix mapping for parameter names
  param_names <- colnames(draws)
  dim_suffixes <- character(length(dimension_levels))
  names(dim_suffixes) <- dimension_levels

  for (dim in dimension_levels) {
    possible_suffixes <- c(
      paste0(dimension_var, dim),
      paste0(dimension_var, gsub(" ", "_", dim)),
      dim,
      gsub(" ", "_", dim)
    )
    for (suffix in possible_suffixes) {
      sigma_pattern <- paste0("^(sigma|b_sigma)_", gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", suffix), "$")
      if (any(grepl(sigma_pattern, param_names))) {
        dim_suffixes[dim] <- suffix
        break
      }
    }
    if (is.na(dim_suffixes[dim]) || dim_suffixes[dim] == "") {
      dim_suffixes[dim] <- paste0(dimension_var, dim)
    }
  }

  results <- list()

  for (dim in dimension_levels) {
    dim_suffix <- dim_suffixes[dim]

    for (facet in facet_names) {
      normalized_facet <- normalize_group_name(facet)
      type <- if (grepl(":", normalized_facet)) "interaction" else "main"

      result <- extract_single_variance_from_draws_long_format(
        draws = draws,
        grp = facet,
        resp = dim_suffix,
        type = type,
        random_summary = random_summary,
        spec_pars = spec_pars,
        fixed_summary = fixed_summary,
        draws_array = draws_array,
        is_mv = TRUE,
        is_log_link = FALSE,
        conf_level = conf_level
      )

      if (!is.null(result)) {
        result$component <- normalized_facet
        result$dim <- dim
        results[[length(results) + 1]] <- result
      }
    }

    result <- extract_single_variance_from_draws_long_format(
      draws = draws,
      grp = "residual__",
      resp = dim_suffix,
      type = "residual",
      random_summary = random_summary,
      spec_pars = spec_pars,
      fixed_summary = fixed_summary,
      draws_array = draws_array,
      is_mv = TRUE,
      is_log_link = is_log_link,
      conf_level = conf_level
    )

    if (!is.null(result)) {
      result$dim <- dim
      results[[length(results) + 1]] <- result
    }
  }

  if (length(results) == 0) {
    stop("No variance components could be extracted from the model. ",
      "This may be due to mismatched parameter naming in the brms model. ",
      "Please check that your model has the expected random effects structure.",
      call. = FALSE)
  }

  vc_df <- do.call(rbind, results)
  vc_tibble <- tibble::as_tibble(vc_df)

  if (nrow(vc_tibble) == 0 || !"dim" %in% names(vc_tibble)) {
    stop("No variance components could be extracted from the model. ",
      "This may be due to mismatched parameter naming in the brms model. ",
      "Please check that your model has the expected random effects structure.",
      call. = FALSE)
  }

  vc_tibble <- vc_tibble %>%
    dplyr::group_by(dim) %>%
    dplyr::mutate(pct = (var / sum(var, na.rm = TRUE)) * 100) %>%
    dplyr::ungroup()

  vc_tibble
}

#' Detect if Sigma Uses Log Link in brms Model
#'
#' Checks whether the sigma parameters in a brms model use a log link
#' (indicated by 'b_sigma_' prefix in parameter names).
#'
#' @param model A brmsfit object.
#' @return Logical; TRUE if sigma uses log link, FALSE otherwise.
#'
#' @keywords internal
detect_sigma_log_link <- function(model) {
  draws <- posterior::as_draws_matrix(model)
  param_names <- colnames(draws)

  has_b_sigma <- any(grepl("^b_sigma_", param_names))
  has_sigma <- any(grepl("^sigma_", param_names))

  has_b_sigma && !has_sigma
}

#' Extract Single Variance Component from Long-Format brms Model
#'
#' Helper function to extract a single variance component from posterior draws
#' for long-format multivariate models, including Rhat, Bulk_ESS, and Tail_ESS
#' from brms summary tables or directly from posterior draws arrays.
#'
#' @keywords internal
extract_single_variance_from_draws_long_format <- function(draws, grp, resp, type,
                                                           random_summary, spec_pars, is_mv,
                                                           is_log_link = FALSE,
                                                           conf_level = 0.95,
                                                           fixed_summary = NULL,
                                                           draws_array = NULL) {
  probs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  if (grp == "residual__") {
    param_candidates <- c(
      paste0("sigma_", resp),
      paste0("b_sigma_", resp)
    )
    component <- "Residual"
  } else {
    grp_draw <- gsub(":", "__", grp)
    param_candidates <- unique(c(
      paste0("sd_", grp_draw, "__", resp),
      paste0("sd_", grp_draw, "__", resp, "_Intercept"),
      paste0("sd_", grp, "__", resp),
      paste0("sd_", grp, "__", resp, "_Intercept")
    ))
    component <- gsub("__", ":", grp)
  }

  found <- FALSE
  param_name <- NULL
  for (cand in param_candidates) {
    if (cand %in% colnames(draws)) {
      param_name <- cand
      found <- TRUE
      break
    }
  }

  if (!found) {
    base_name <- if (grp == "residual__") {
      paste0("sigma_", resp)
    } else {
      paste0("sd_", gsub(":", "__", grp), "__", resp)
    }
    matching_params <- grep(paste0("^", base_name), colnames(draws), value = TRUE)
    if (length(matching_params) > 0) {
      param_name <- matching_params[1]
      found <- TRUE
    } else {
      return(NULL)
    }
  }

  draws_values <- posterior::extract_variable(draws, param_name)

  if (grp == "residual__" && grepl("^b_sigma_", param_name)) {
    sd_draws <- exp(draws_values)
  } else {
    sd_draws <- draws_values
  }

  var_draws <- sd_draws^2

  estimate <- mean(var_draws)
  lower <- as.numeric(quantile(var_draws, probs[1]))
  upper <- as.numeric(quantile(var_draws, probs[2]))
  se <- sd(var_draws)
  sd_mean <- mean(sd_draws)

  rhat_val <- NA_real_
  bulk_ess_val <- NA_real_
  tail_ess_val <- NA_real_

  extract_diag_row <- function(tbl, candidates) {
    if (is.null(tbl) || is.null(rownames(tbl))) return(NULL)
    matched <- intersect(candidates, rownames(tbl))
    if (length(matched) == 0) return(NULL)
    row <- tbl[matched[1], , drop = FALSE]
    list(
      rhat = if ("Rhat" %in% colnames(row)) as.numeric(row[1, "Rhat"]) else NA_real_,
      bulk = if ("Bulk_ESS" %in% colnames(row)) as.numeric(row[1, "Bulk_ESS"]) else NA_real_,
      tail = if ("Tail_ESS" %in% colnames(row)) as.numeric(row[1, "Tail_ESS"]) else NA_real_
    )
  }

  diag_hit <- NULL
  if (grp == "residual__") {
    sigma_cands <- unique(c(
      paste0("sigma_", resp),
      paste0("b_sigma_", resp),
      param_name
    ))
    diag_hit <- extract_diag_row(spec_pars, sigma_cands)
    if (is.null(diag_hit)) {
      diag_hit <- extract_diag_row(fixed_summary, sigma_cands)
    }
  } else {
    grp_keys <- unique(c(grp, gsub("__", ":", grp), gsub(":", "__", grp)))
    for (gk in grp_keys) {
      if (!is.null(random_summary) && gk %in% names(random_summary)) {
        sd_cands <- unique(c(
          paste0("sd(", resp, ")"),
          paste0("sd(", resp, "_Intercept)"),
          param_name
        ))
        diag_hit <- extract_diag_row(random_summary[[gk]], sd_cands)
        if (!is.null(diag_hit)) break
      }
    }
  }

  if (!is.null(diag_hit)) {
    rhat_val <- diag_hit$rhat
    bulk_ess_val <- diag_hit$bulk
    tail_ess_val <- diag_hit$tail
  }

  # Fallback: compute diagnostics directly from posterior draws array when
  # summary tables are absent or use different row-name conventions.
  if ((is.na(rhat_val) || is.na(bulk_ess_val) || is.na(tail_ess_val)) &&
      !is.null(draws_array) && param_name %in% posterior::variables(draws_array)) {
    param_mat <- tryCatch(
      posterior::extract_variable_matrix(draws_array, param_name),
      error = function(e) NULL
    )
    if (!is.null(param_mat)) {
      if (is.na(rhat_val)) {
        rhat_val <- tryCatch(as.numeric(posterior::rhat(param_mat)), error = function(e) NA_real_)
      }
      if (is.na(bulk_ess_val)) {
        bulk_ess_val <- tryCatch(as.numeric(posterior::ess_bulk(param_mat)), error = function(e) NA_real_)
      }
      if (is.na(tail_ess_val)) {
        tail_ess_val <- tryCatch(as.numeric(posterior::ess_tail(param_mat)), error = function(e) NA_real_)
      }
    }
  }

  data.frame(
    component = component,
    dim = resp,
    type = type,
    var = estimate,
    error = se,
    lower = lower,
    upper = upper,
    sd = sd_mean,
    Rhat = rhat_val,
    Bulk_ESS = bulk_ess_val,
    Tail_ESS = tail_ess_val,
    stringsAsFactors = FALSE
  )
}

#' Extract Covariances and Correlations from brms Long-Format Multivariate Model
#'
#' Extracts residual and random-effect covariances and correlations from a
#' long-format multivariate brms model using canonical VarCorr grouping factors
#' (supporting underscores in facet names and interaction grouping factors).
#'
#' @keywords internal
extract_covariances_brms_long_format <- function(model, dimension_var, data, vc = NULL,
                                                 conf_level = 0.95) {
  probs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  draws <- tryCatch(
    posterior::as_draws_matrix(model),
    error = function(e) NULL
  )

  empty_result <- list(
    residual_cov = NULL,
    residual_cov_matrix = NULL,
    residual_cor = NULL,
    residual_cor_matrix = NULL,
    random_effect_cov = list(),
    random_effect_cov_matrix = list(),
    random_effect_cor = list(),
    random_effect_cor_matrix = list()
  )

  if (is.null(draws)) {
    return(empty_result)
  }

  dimension_levels <- unique(data[[dimension_var]][!is.na(data[[dimension_var]])])
  dimension_levels <- sort(as.character(dimension_levels))
  n_dim <- length(dimension_levels)

  result <- empty_result
  if (n_dim < 2) {
    return(result)
  }

  param_names <- colnames(draws)
  esc_re <- function(x) gsub("([.|()\\^{}+$*?\\[\\]\\\\])", "\\\\\\1", x)

  # Map each dimension level to its Stan parameter suffix (e.g. "SubtestA" or "A")
  dim_suffixes <- character(n_dim)
  names(dim_suffixes) <- dimension_levels
  for (dim in dimension_levels) {
    possible_suffixes <- c(
      paste0(dimension_var, dim),
      paste0(dimension_var, gsub(" ", "_", dim)),
      dim,
      gsub(" ", "_", dim)
    )
    for (suffix in possible_suffixes) {
      sigma_pat <- paste0("^(sigma|b_sigma)_", esc_re(suffix), "$")
      sd_pat <- paste0("^sd_.*__", esc_re(suffix), "(_Intercept)?$")
      if (any(grepl(sigma_pat, param_names)) || any(grepl(sd_pat, param_names))) {
        dim_suffixes[dim] <- suffix
        break
      }
    }
    if (is.na(dim_suffixes[dim]) || dim_suffixes[dim] == "") {
      dim_suffixes[dim] <- paste0(dimension_var, dim)
    }
  }

  # Extract sigma (residual SD) draws per dimension
  sigma_draws_list <- list()
  for (dim in dimension_levels) {
    s <- dim_suffixes[dim]
    possible_names <- unique(c(
      paste0("sigma_", s),
      paste0("b_sigma_", s),
      paste0("sigma_", dim),
      paste0("b_sigma_", dim),
      paste0("sigma_", gsub(" ", "_", s))
    ))
    for (pname in possible_names) {
      if (pname %in% param_names) {
        sd_vals <- posterior::extract_variable(draws, pname)
        if (grepl("^b_sigma_", pname)) {
          sd_vals <- exp(sd_vals)
        }
        sigma_draws_list[[dim]] <- sd_vals
        break
      }
    }
  }

  # Residual correlations & covariances (supporting both rescor(a,b) and rescor__a__b)
  res_cor_rows <- list()
  res_cov_rows <- list()
  res_cor_mat <- matrix(NA_real_, n_dim, n_dim, dimnames = list(dimension_levels, dimension_levels))
  res_cov_mat <- matrix(NA_real_, n_dim, n_dim, dimnames = list(dimension_levels, dimension_levels))
  diag(res_cor_mat) <- 1
  for (d in dimension_levels) {
    if (!is.null(sigma_draws_list[[d]])) {
      res_cov_mat[d, d] <- mean(sigma_draws_list[[d]]^2, na.rm = TRUE)
    }
  }

  for (i in 2:n_dim) {
    for (j in 1:(i - 1)) {
      d1 <- dimension_levels[j]
      d2 <- dimension_levels[i]
      s1 <- dim_suffixes[d1]
      s2 <- dim_suffixes[d2]
      rescor_cands <- unique(c(
        paste0("rescor__", s1, "__", s2),
        paste0("rescor__", s2, "__", s1),
        paste0("rescor__", d1, "__", d2),
        paste0("rescor__", d2, "__", d1),
        paste0("rescor(", s1, ",", s2, ")"),
        paste0("rescor(", s2, ",", s1, ")"),
        paste0("rescor(", d1, ",", d2, ")"),
        paste0("rescor(", d2, ",", d1, ")")
      ))
      cor_draws <- NULL
      for (cand in rescor_cands) {
        if (cand %in% param_names) {
          cor_draws <- posterior::extract_variable(draws, cand)
          break
        }
      }
      if (!is.null(cor_draws)) {
        res_cor_est <- mean(cor_draws, na.rm = TRUE)
        res_cor_rows[[length(res_cor_rows) + 1L]] <- tibble::tibble(
          dim1 = d1, dim2 = d2,
          estimate = res_cor_est,
          se = stats::sd(cor_draws, na.rm = TRUE),
          lower = as.numeric(stats::quantile(cor_draws, probs[1], na.rm = TRUE)),
          upper = as.numeric(stats::quantile(cor_draws, probs[2], na.rm = TRUE))
        )
        res_cor_mat[d1, d2] <- res_cor_est
        res_cor_mat[d2, d1] <- res_cor_est

        if (!is.null(sigma_draws_list[[d1]]) && !is.null(sigma_draws_list[[d2]])) {
          cov_draws <- cor_draws * sigma_draws_list[[d1]] * sigma_draws_list[[d2]]
          res_cov_est <- mean(cov_draws, na.rm = TRUE)
          res_cov_rows[[length(res_cov_rows) + 1L]] <- tibble::tibble(
            dim1 = d1, dim2 = d2,
            estimate = res_cov_est,
            se = stats::sd(cov_draws, na.rm = TRUE),
            lower = as.numeric(stats::quantile(cov_draws, probs[1], na.rm = TRUE)),
            upper = as.numeric(stats::quantile(cov_draws, probs[2], na.rm = TRUE))
          )
          res_cov_mat[d1, d2] <- res_cov_est
          res_cov_mat[d2, d1] <- res_cov_est
        }
      }
    }
  }

  if (length(res_cor_rows) > 0) {
    result$residual_cor <- dplyr::bind_rows(res_cor_rows)
    result$residual_cor_matrix <- res_cor_mat
  }
  if (length(res_cov_rows) > 0) {
    result$residual_cov <- dplyr::bind_rows(res_cov_rows)
    result$residual_cov_matrix <- res_cov_mat
  }

  # Resolve canonical grouping factors from VarCorr, then vc, then right-stripped sd_ names
  raw_groups <- character(0)
  vc_obj <- tryCatch(brms::VarCorr(model), error = function(e) NULL)
  if (is.list(vc_obj) && length(vc_obj) > 0) {
    raw_groups <- setdiff(names(vc_obj), "residual__")
  }
  if (length(raw_groups) == 0 && !is.null(vc) && "component" %in% names(vc)) {
    raw_groups <- setdiff(unique(vc$component), "Residual")
  }
  if (length(raw_groups) == 0) {
    sd_params <- grep("^sd_.*__", param_names, value = TRUE)
    if (length(sd_params) > 0) {
      dim_alts <- paste(unique(vapply(c(unname(dim_suffixes), dimension_levels), esc_re, character(1))), collapse = "|")
      suffix_pat <- paste0("__(", dim_alts, ")(_Intercept)?$")
      raw_groups <- unique(sub("^sd_", "", sub(suffix_pat, "", sd_params, perl = TRUE)))
      raw_groups <- raw_groups[nzchar(raw_groups)]
    }
  }

  for (raw_grp in raw_groups) {
    clean_grp <- gsub("__", ":", raw_grp)
    grp_draw_keys <- unique(c(gsub(":", "__", raw_grp), raw_grp, clean_grp))

    # Extract SD draws per dimension for this grouping factor
    sd_for_grp <- list()
    for (d in dimension_levels) {
      s <- dim_suffixes[d]
      sd_cands <- unique(unlist(lapply(grp_draw_keys, function(gk) {
        c(
          paste0("sd_", gk, "__", s),
          paste0("sd_", gk, "__", s, "_Intercept"),
          paste0("sd_", gk, "__", d),
          paste0("sd_", gk, "__", d, "_Intercept")
        )
      })))
      for (cand in sd_cands) {
        if (cand %in% param_names) {
          sd_for_grp[[d]] <- posterior::extract_variable(draws, cand)
          break
        }
      }
    }

    cor_rows <- list()
    cov_rows <- list()
    cor_mat <- matrix(NA_real_, n_dim, n_dim, dimnames = list(dimension_levels, dimension_levels))
    cov_mat <- matrix(0, n_dim, n_dim, dimnames = list(dimension_levels, dimension_levels))
    diag(cor_mat) <- 1
    for (d in dimension_levels) {
      if (!is.null(sd_for_grp[[d]])) {
        cov_mat[d, d] <- mean(sd_for_grp[[d]]^2, na.rm = TRUE)
      }
    }

    for (i in 2:n_dim) {
      for (j in 1:(i - 1)) {
        d1 <- dimension_levels[j]
        d2 <- dimension_levels[i]
        s1 <- dim_suffixes[d1]
        s2 <- dim_suffixes[d2]

        cor_cands <- unique(unlist(lapply(grp_draw_keys, function(gk) {
          c(
            paste0("cor_", gk, "__", s1, "__", s2),
            paste0("cor_", gk, "__", s2, "__", s1),
            paste0("cor_", gk, "__", s1, "_Intercept__", s2, "_Intercept"),
            paste0("cor_", gk, "__", s2, "_Intercept__", s1, "_Intercept"),
            paste0("cor_", gk, "__", d1, "__", d2),
            paste0("cor_", gk, "__", d2, "__", d1),
            paste0("cor_", gk, "(", s1, ",", s2, ")"),
            paste0("cor_", gk, "(", s2, ",", s1, ")"),
            paste0("cor_", gk, "[", s1, ",", s2, "]"),
            paste0("cor_", gk, "[", s2, ",", s1, "]"),
            paste0("cor_", gk, "[", d1, ",", d2, "]"),
            paste0("cor_", gk, "[", d2, ",", d1, "]")
          )
        })))

        cor_draws <- NULL
        for (cand in cor_cands) {
          if (cand %in% param_names) {
            cor_draws <- posterior::extract_variable(draws, cand)
            break
          }
        }

        if (!is.null(cor_draws)) {
          cor_est <- mean(cor_draws, na.rm = TRUE)
          cor_rows[[length(cor_rows) + 1L]] <- tibble::tibble(
            dim1 = d1, dim2 = d2,
            estimate = cor_est,
            se = stats::sd(cor_draws, na.rm = TRUE),
            lower = as.numeric(stats::quantile(cor_draws, probs[1], na.rm = TRUE)),
            upper = as.numeric(stats::quantile(cor_draws, probs[2], na.rm = TRUE))
          )
          cor_mat[d1, d2] <- cor_est
          cor_mat[d2, d1] <- cor_est

          if (!is.null(sd_for_grp[[d1]]) && !is.null(sd_for_grp[[d2]])) {
            cov_draws <- cor_draws * sd_for_grp[[d1]] * sd_for_grp[[d2]]
            cov_est <- mean(cov_draws, na.rm = TRUE)
            cov_rows[[length(cov_rows) + 1L]] <- tibble::tibble(
              dim1 = d1, dim2 = d2,
              estimate = cov_est,
              se = stats::sd(cov_draws, na.rm = TRUE),
              lower = as.numeric(stats::quantile(cov_draws, probs[1], na.rm = TRUE)),
              upper = as.numeric(stats::quantile(cov_draws, probs[2], na.rm = TRUE))
            )
            cov_mat[d1, d2] <- cov_est
            cov_mat[d2, d1] <- cov_est
          }
        }
      }
    }

    if (length(cor_rows) > 0) {
      result$random_effect_cor[[clean_grp]] <- dplyr::bind_rows(cor_rows)
      result$random_effect_cor_matrix[[clean_grp]] <- cor_mat
    }
    if (length(cov_rows) > 0) {
      result$random_effect_cov[[clean_grp]] <- dplyr::bind_rows(cov_rows)
      result$random_effect_cov_matrix[[clean_grp]] <- cov_mat
    }
  }

  result
}
