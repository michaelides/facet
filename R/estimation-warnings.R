#' Estimation Issue Detection Functions
#'
#' Functions to detect estimation issues from different estimators (lme4, aov, brms)
#' and issue appropriate warnings in dstudy.
#'
#' @name estimation-warnings
#' @keywords internal
NULL

#' Detect lme4 Estimation Issues
#'
#' Checks for convergence issues and singularity in lme4 models.
#'
#' @param model An lmerMod object from lme4::lmer().
#' @return A list with components:
#'   \item{convergence}{Logical indicating if convergence issues were detected}
#'   \item{singularity}{Logical indicating if the model is singular}
#'
#' @keywords internal
detect_lme4_issues <- function(model) {
  issues <- list()

  # Check convergence - lme4 stores convergence info in optinfo
  if (!is.null(model@optinfo$conv$lme4)) {
    conv_code <- model@optinfo$conv$lme4$code
    if (!is.null(conv_code) && conv_code != 0) {
      issues$convergence <- TRUE
      # Store the convergence message if available
      if (!is.null(model@optinfo$conv$lme4$messages)) {
        issues$convergence_messages <- model@optinfo$conv$lme4$messages
      }
    }
  }

  # Check singularity
  if (requireNamespace("lme4", quietly = TRUE)) {
    if (lme4::isSingular(model)) {
      issues$singularity <- TRUE
    }
  }

  issues
}

#' Detect ANOVA-based Estimation Estimation Issues
#'
#' Checks for truncated variance estimates (when MS < residual MS, indicating
#' negative variance estimates that were truncated to zero).
#'
#' @param model A aovfit object from fit_aov().
#' @return A list with components:
#'   \item{truncated_variance}{Logical indicating if variance was truncated}
#'   \item{truncated_components}{Character vector of components with truncated variance}
#'
#' @keywords internal
detect_aov_issues <- function(model) {
  issues <- list()

  # Get variance components from the model
  vc <- model$variance_components

  if (!is.null(vc) && "ms" %in% names(vc) && "resid_ms" %in% names(vc)) {
    # Find components where MS < residual MS (excluding Residual itself)
    truncated <- vc$ms < vc$resid_ms & vc$component != "Residual"
    truncated[is.na(truncated)] <- FALSE

    if (any(truncated)) {
      issues$truncated_variance <- TRUE
      issues$truncated_components <- vc$component[truncated]
    }
  }

  issues
}

#' Detect brms Estimation Issues
#'
#' Checks for low ESS, high R-hat, divergent transitions, treedepth saturation,
#' and low E-BFMI in brms models. ESS threshold is 100 per chain.
#'
#' @param model A brmsfit object from brms::brm().
#' @param vc Optional variance components tibble (to avoid re-extraction).
#' @return A list of detected diagnostic issues.
#'
#' @keywords internal
detect_brms_issues <- function(model, vc = NULL) {
  issues <- list()

  # Get number of chains (works for both rstan and cmdstanr backends)
  n_chains <- tryCatch(
    {
      nc <- brms::nchains(model)
      if (is.numeric(nc) && length(nc) == 1 && is.finite(nc) && nc >= 1) as.integer(nc) else NA_integer_
    },
    error = function(e) NA_integer_
  )
  if (is.na(n_chains)) {
    if (!is.null(model$fit) && methods::is(model$fit, "stanfit") && !is.null(model$fit@sim)) {
      n_chains <- model$fit@sim$chains
    } else {
      n_chains <- 4L
    }
  }
  ess_threshold <- 100 * n_chains

  # Extract variance components if not provided
  if (is.null(vc)) {
    vc <- extract_vc_brms(model)
  }

  # Check Rhat > 1.05
  if ("Rhat" %in% names(vc)) {
    high_rhat_idx <- !is.na(vc$Rhat) & vc$Rhat > 1.05
    if (any(high_rhat_idx)) {
      issues$high_rhat <- TRUE
      issues$high_rhat_components <- unique(vc$component[high_rhat_idx])
    }
  }

  # Check low Bulk ESS
  if ("Bulk_ESS" %in% names(vc)) {
    low_bulk_ess_idx <- !is.na(vc$Bulk_ESS) & vc$Bulk_ESS < ess_threshold
    if (any(low_bulk_ess_idx)) {
      issues$low_bulk_ess <- TRUE
      issues$low_bulk_ess_components <- unique(vc$component[low_bulk_ess_idx])
    }
  }

  # Check low Tail ESS
  if ("Tail_ESS" %in% names(vc)) {
    low_tail_ess_idx <- !is.na(vc$Tail_ESS) & vc$Tail_ESS < ess_threshold
    if (any(low_tail_ess_idx)) {
      issues$low_tail_ess <- TRUE
      issues$low_tail_ess_components <- unique(vc$component[low_tail_ess_idx])
    }
  }

  # Check live HMC diagnostics via brms::nuts_params() (divergences, treedepth, E-BFMI)
  np <- tryCatch(brms::nuts_params(model), error = function(e) NULL)
  if (is.data.frame(np) && all(c("Parameter", "Value") %in% names(np))) {
    # 1. Divergent transitions
    div_rows <- np[np$Parameter == "divergent__", , drop = FALSE]
    if (nrow(div_rows) > 0) {
      div_count <- sum(div_rows$Value > 0, na.rm = TRUE)
      if (is.finite(div_count) && div_count > 0) {
        issues$divergent_transitions <- TRUE
        issues$divergent_count <- as.integer(div_count)
      }
    }

    # 2. Maximum treedepth saturation
    td_rows <- np[np$Parameter == "treedepth__", , drop = FALSE]
    if (nrow(td_rows) > 0) {
      max_td <- tryCatch(
        {
          mt <- NULL
          if (!is.null(model$fit) && methods::is(model$fit, "stanfit") &&
              length(model$fit@stan_args) > 0 &&
              !is.null(model$fit@stan_args[[1]]$control$max_treedepth)) {
            mt <- model$fit@stan_args[[1]]$control$max_treedepth
          } else if (!is.null(model$algorithm) && !is.null(attr(np, "max_treedepth"))) {
            mt <- attr(np, "max_treedepth")
          }
          if (is.numeric(mt) && length(mt) == 1 && is.finite(mt)) as.integer(mt) else 10L
        },
        error = function(e) 10L
      )
      td_count <- sum(td_rows$Value >= max_td, na.rm = TRUE)
      if (is.finite(td_count) && td_count > 0) {
        issues$treedepth_exceeded <- TRUE
        issues$treedepth_count <- as.integer(td_count)
        issues$max_treedepth <- max_td
      }
    }

    # 3. Low E-BFMI (< 0.2 per Stan HMC diagnostic guideline)
    energy_rows <- np[np$Parameter == "energy__", , drop = FALSE]
    if (nrow(energy_rows) > 0 && "Chain" %in% names(energy_rows)) {
      chains <- unique(energy_rows$Chain)
      ebfmi_vals <- vapply(chains, function(ch) {
        e_vals <- energy_rows$Value[energy_rows$Chain == ch]
        e_vals <- e_vals[is.finite(e_vals)]
        if (length(e_vals) < 3) return(NA_real_)
        denom <- sum((e_vals - mean(e_vals))^2)
        if (!is.finite(denom) || denom <= 0) return(NA_real_)
        sum(diff(e_vals)^2) / denom
      }, numeric(1))
      low_idx <- which(is.finite(ebfmi_vals) & ebfmi_vals < 0.2)
      if (length(low_idx) > 0) {
        issues$low_ebfmi <- TRUE
        issues$low_ebfmi_chains <- chains[low_idx]
        issues$min_ebfmi <- min(ebfmi_vals[low_idx])
      }
    }
  }

  issues
}

#' Check and Warn About Estimation Issues
#'
#' Called by dstudy() to check for estimation issues in the gstudy object
#' and issue appropriate warnings.
#'
#' @param gstudy_obj A gstudy or mgstudy object.
#'
#' @keywords internal
check_estimation_issues <- function(gstudy_obj) {
  # Handle old gstudy objects without estimation_issues field
  issues <- gstudy_obj$estimation_issues
  if (is.null(issues) || length(issues) == 0) {
    return(invisible(NULL))
  }

  estimator <- gstudy_obj$estimator

  if (estimator == "lme4") {
    # Check convergence
    if (!is.null(issues$convergence) && isTRUE(issues$convergence)) {
      warning(
        "Model convergence issue detected in gstudy. ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

    # Check singularity
    if (!is.null(issues$singularity) && isTRUE(issues$singularity)) {
      warning(
        "Model is singular (some variance components are zero). ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

  } else if (estimator == "aov") {
    # Check truncated variance
    if (!is.null(issues$truncated_variance) && isTRUE(issues$truncated_variance)) {
      components_str <- paste(issues$truncated_components, collapse = ", ")
      warning(
        "Negative variance estimates truncated to zero for: ", components_str, ". ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

  } else if (estimator == "brms") {
    # Get threshold for ESS warnings
    n_chains <- tryCatch(
      {
        nc <- brms::nchains(gstudy_obj$model)
        if (is.numeric(nc) && length(nc) == 1 && is.finite(nc) && nc >= 1) as.integer(nc) else NA_integer_
      },
      error = function(e) NA_integer_
    )
    if (is.na(n_chains)) {
      if (!is.null(gstudy_obj$model$fit) && methods::is(gstudy_obj$model$fit, "stanfit") &&
          !is.null(gstudy_obj$model$fit@sim)) {
        n_chains <- gstudy_obj$model$fit@sim$chains
      } else {
        n_chains <- 4L
      }
    }
    ess_threshold <- 100 * n_chains

    # Check divergent transitions
    if (!is.null(issues$divergent_transitions) && isTRUE(issues$divergent_transitions)) {
      warning(
        issues$divergent_count, " divergent transition(s) detected during sampling. ",
        "Consider increasing adapt_delta (e.g., control = list(adapt_delta = 0.95)) ",
        "or reparameterizing the model. ",
        "The g and phi coefficients may be biased.",
        call. = FALSE
      )
    }

    # Check high R-hat
    if (!is.null(issues$high_rhat) && isTRUE(issues$high_rhat)) {
      components_str <- paste(issues$high_rhat_components, collapse = ", ")
      warning(
        "R-hat > 1.05 detected for: ", components_str, ". ",
        "This indicates non-convergence. ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

    # Check low Bulk ESS
    if (!is.null(issues$low_bulk_ess) && isTRUE(issues$low_bulk_ess)) {
      components_str <- paste(issues$low_bulk_ess_components, collapse = ", ")
      warning(
        "Low bulk effective sample size (ESS < ", ess_threshold, ") detected for: ",
        components_str, ". ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

    # Check low Tail ESS
    if (!is.null(issues$low_tail_ess) && isTRUE(issues$low_tail_ess)) {
      components_str <- paste(issues$low_tail_ess_components, collapse = ", ")
      warning(
        "Low tail effective sample size (ESS < ", ess_threshold, ") detected for: ",
        components_str, ". ",
        "The g and phi coefficients cannot be trusted.",
        call. = FALSE
      )
    }

    # Check treedepth exceeded
    if (!is.null(issues$treedepth_exceeded) && isTRUE(issues$treedepth_exceeded)) {
      warning(
        "Maximum treedepth exceeded during sampling for ", issues$treedepth_count,
        " iterations. Consider increasing max_treedepth (e.g., control = list(max_treedepth = 15)) ",
        "or reparameterizing. ",
        "The g and phi coefficients may be unreliable.",
        call. = FALSE
      )
    }

    # Check low E-BFMI
    if (!is.null(issues$low_ebfmi) && isTRUE(issues$low_ebfmi)) {
      warning(
        "Low E-BFMI (< 0.2; min = ", round(issues$min_ebfmi, 3), ") detected in chain(s): ",
        paste(issues$low_ebfmi_chains, collapse = ", "), ". ",
        "Consider reparameterizing the model or using more informative priors. ",
        "The g and phi coefficients may be unreliable.",
        call. = FALSE
      )
    }
  }

  invisible(NULL)
}
