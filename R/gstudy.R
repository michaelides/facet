#' Conduct a Generalizability (G) Study
#'
#' Estimate variance components for a generalizability theory analysis using
#' mixed effects models. Supports frequentist (lme4), Bayesian (brms), and
#' method of moments (aov) estimators.
#'
#' @param formula A formula specifying the G-study model. The left-hand side
#'   should be the outcome variable, and the right-hand side should specify
#'   the variance components using lme4-style syntax (e.g., `y ~ (1|person) + (1|item)`).
#'   For multivariate models, use brms syntax: `brms::mvbind(y1, y2) ~ (1|person)`.
#' @param data A data frame containing the variables in the formula.
#' @param estimator Character string specifying the estimator to use. One of
#'   "auto" (default, chooses based on formula type), "lme4", "brms", or "aov".
#'   "aov" uses the method of moments (ANOVA-based) for variance component estimation.
#' @param facets Character vector of facet names (optional, auto-detected from formula if NULL).
#' @param nested Optional named list specifying nesting relationships.
#' Names are nested facets and values are nesting facets.
#' For example, `list(task = "rater")` means task is nested within rater.
#' If NULL (default), nesting is auto-detected from the data structure and
#' stored in `sample_size_info$nested`. In subsequent [dstudy()] calls, sample
#' sizes `n` for nested facets are interpreted as levels per nesting unit
#' (Brennan's \eqn{n'}), and omitted `n` defaults to `harmonic_mean_per_group`.
#' For the aov estimator, this is used by [adapt_aov_formula()] to rewrite
#' the aov Error() decomposition so designs with nested facets (e.g. the
#' brennan dataset, where Rater is nested within Task) fit without spurious
#' "Error() model is singular" warnings from [stats::aov()]. The lme4 and
#' brms estimators do not require this adaptation.
#' @param ci_method Character string specifying the method for confidence intervals
#' for the lme4 estimator. One of "none" (default, no CIs), "profile" (more accurate,
#' slower), or "boot" (bootstrap, most accurate, slowest).
#' Only applicable for lme4 estimator; brms and aov provide CIs automatically.
#' @param conf_level Numeric confidence/credible interval level in (0, 1) (default 0.95).
#'   Passed to `lme4` profile/bootstrap intervals, `aov` Satterthwaite intervals,
#'   and `brms` posterior credible intervals.
#' @param nsim Integer: number of bootstrap simulations (only for ci_method = "boot").
#'   Default is 1000.
#' @param boot.type Character: bootstrap type, "perc" (percentile), "basic",
#' or "norm" (normal-theory) (only for ci_method = "boot"). Default is "perc".
#' @param prior A brmsprior object or list of priors created by [brms::set_prior()]
#' or related functions. Only applicable when using brms estimator.
#' Use [brms::default_prior()] to see available parameters for priors.
#' @family model fitting
#' @param unbalanced Logical indicating whether to enable unbalanced multivariate
#' estimation. Default is FALSE. When TRUE:
#' \itemize{
#' \item For \strong{aov estimator}: Each dimension is analyzed with its available
#' data using Henderson's Method III for variance component estimation.
#' Correlations are computed using pairwise complete cases.
#' \item For \strong{brms estimator}: Not implemented. Use long-format specification
#' with \code{brms::bf(Score ~ 0 + Dimension + (0+Dimension|Facet), sigma ~ 0 + Dimension)}
#' for sparse multivariate data.
#' \item For \strong{lme4 estimator}: Not applicable (lme4 does not support
#' multivariate models).
#' }
#' @param ... Additional arguments passed to the estimator fitting function
#' (e.g., `lmer()` or `brm()`) and to `confint.merMod` for confidence intervals.
#'
#' @return An object of class "gstudy" containing:
#' \item{model}{The fitted model object from the estimator}
#' \item{variance_components}{A tibble of estimated variance components}
#' \item{facets}{Character vector of facet names}
#' \item{facet_n}{Named numeric vector of sample sizes for each main effect facet}
#' \item{sample_size_info}{Comprehensive sample size information including main effects, interactions, residual, and nested effects}
#' \item{estimator}{The estimator used for fitting}
#' \item{is_multivariate}{Logical indicating if the model is multivariate}
#' \item{is_unbalanced}{Logical indicating if the multivariate model was fit
#'   with \code{unbalanced = TRUE}. Only set for multivariate models. When
#'   TRUE, the per-dimension totals are stored in \code{n_per_dim} and
#'   \code{dstudy()} will accept a per-dimension \code{n} tibble.}
#' \item{n_per_dim}{Named list of per-dimension observation counts (only
#'   populated for multivariate models fit with \code{unbalanced = TRUE}).}
#' \item{sample_size_info_per_dim}{Named list of per-dimension sample size
#'   information (only populated for multivariate models fit with
#'   \code{unbalanced = TRUE}). Each element is itself a list keyed by
#'   facet/component, mirroring the structure of \code{sample_size_info}.}
#' \item{formula}{The formula used}
#' \item{data}{The original data}
#' \item{n_obs}{Number of observations}
#'
#' @seealso [dstudy()] for conducting D-studies
#'
#' @export
#'
#' @examples
#' # Basic univariate G-study with lme4 (default).
#' # The brennan data is Person x Task x (Rater:Task) with one observation
#' # per Person x Rater:Task cell, so the canonical "all possible variance
#' # components" formula has the three main effects plus the only estimable
#' # interaction (Person:Task); the Person x Rater:Task interaction is
#' # confounded with the residual.
#' g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#' data = brennan
#' )
#'
#' # G-study with profile confidence intervals
#' \dontrun{
#' g_prof <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan,
#'   ci_method = "profile"
#' )
#' }
#'
#' # Method of moments G-study (ANOVA-based)
#' g_mom <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#' data = brennan,
#' estimator = "aov"
#' )
#'
#' \donttest{
#' # Bayesian G-study with brms
#' g_bayes <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan,
#'   estimator = "brms",
#'   iter = 2000, cores = 4, refresh = 1000
#' )
#'
#' # Bayesian G-study with custom priors
#' my_prior <- brms::set_prior("normal(0, 1)", class = "sd", group = "Person")
#' g_bayes_prior <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan,
#'   prior = my_prior,
#'   estimator = "brms",
#'   iter = 2000, cores = 4, refresh = 1000
#' )
#'
#' # Multivariate G-study (automatically uses brms)
#' # Simulate complete wide-format multivariate data (two correlated dimensions)
#' mv_sim <- simulate_gtheory_data(
#'   facets = list(Person = 15, Rater = 4),
#'   vc = list(Person = 1.2, Rater = 0.3),
#'   sd_residual = 0.8,
#'   multivariate = TRUE,
#'   n_dims = 2,
#'   dim_names = c("Dim1", "Dim2"),
#'   re_cor = list(Person = matrix(c(1, 0.6, 0.6, 1), 2, 2)),
#'   seed = 42
#' )
#' g_multi <- gstudy(brms::mvbind(Dim1, Dim2) ~ (1 | p | Person) + (1 | Rater),
#'   data = mv_sim,
#'   iter = 2000, cores = 4, refresh = 1000
#' )
#' }
gstudy <- function(formula, data, estimator = c("auto", "lme4", "brms", "aov"),
                   facets = NULL, nested = NULL, unbalanced = FALSE,
                   ci_method = c("none", "profile", "boot"),
                   conf_level = 0.95,
                   nsim = 1000, boot.type = c("perc", "basic", "norm"),
                   prior = NULL, ...) {
  # 1. Match estimator argument
  estimator <- match.arg(estimator)
  if (!is.numeric(conf_level) || length(conf_level) != 1 || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single numeric value between 0 and 1", call. = FALSE)
  }

  # 2. Match ci_method argument
  ci_method <- match.arg(ci_method)

  # 2.5 Match boot.type argument
  boot.type <- match.arg(boot.type)

  # 3. Validate inputs
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame", call. = FALSE)
  }

  # 4. Validate formula
  validate_formula(formula, estimator)

  # 5. Detect if multivariate
  is_mv <- is_multivariate(formula)

  # 5.5. Detect if long-format multivariate
  long_format_info <- is_long_format_multivariate(formula)

  # If long-format detected, set is_mv to TRUE
  if (long_format_info$is_long) {
    is_mv <- TRUE
  }

  # 5.6. Check multivariate balance for wide-format models
  if (is_mv && !long_format_info$is_long) {
    balance_info <- check_multivariate_balance(formula, data, FALSE, unbalanced = unbalanced)

    # Only show warning if NOT in unbalanced mode (user explicitly opted in)
    if (!unbalanced && !is.null(balance_info$warning_message)) {
      warning(balance_info$warning_message, call. = FALSE)
    }

    if (!is.null(balance_info$info_message)) {
      message(balance_info$info_message)
    }
  }

  # 6. Select estimator
  selected_estimator <- select_estimator(formula, estimator)

  # 6.1. Validate unbalanced parameter for selected estimator
  if (unbalanced) {
    if (selected_estimator == "lme4") {
      if (is_mv) {
        stop(
          "Multivariate models are not supported by lme4 estimator. ",
          "Use estimator = 'brms' or estimator = 'aov'.",
          call. = FALSE
        )
      } else {
        warning(
          "The 'unbalanced' parameter is only applicable to multivariate models. ",
          "It will be ignored for this univariate model.",
          call. = FALSE
        )
      }
    } else if (selected_estimator == "brms") {
      warning(
        "unbalanced = TRUE is not implemented for brms estimator. ",
        "For sparse/unbalanced multivariate data, use long-format specification:\n",
        "  bf(Score ~ 0 + Dimension + (0+Dimension|Facet), sigma ~ 0 + Dimension)\n",
        "See ?gstudy for long-format multivariate examples.",
        call. = FALSE
      )
    } else if (selected_estimator == "aov" && !is_mv) {
      warning(
        "The 'unbalanced' parameter is only applicable to multivariate models. ",
        "It will be ignored for this univariate model.",
        call. = FALSE
      )
    }
  }

  # 6.5. Validate interaction levels for lme4 estimator
  validate_interaction_levels(formula, data, selected_estimator)

  # 7. Warn if ci_method specified for brms estimator
  if (ci_method != "none" && selected_estimator == "brms") {
    warning(
      "ci_method is only applicable for lme4 estimator. ",
      "brms provides CIs automatically from posterior samples.",
      call. = FALSE
    )
  }

  # 7b. Warn if ci_method specified for aov estimator (has its own CIs)
  if (ci_method != "none" && selected_estimator == "aov") {
    warning(
      "ci_method is only applicable for lme4 estimator. ",
      "Method of moments provides CIs automatically using asymptotic approximations.",
      call. = FALSE
    )
  }

  # 7d. Validate prior is only used with brms estimator
  if (!is.null(prior) && selected_estimator != "brms") {
    stop(
      "prior is only supported with brms estimator. ",
      "Use estimator = 'brms' to use custom priors.",
      call. = FALSE
    )
  }

  # 8. Fit model
  # Isolate lmer-only vs confint.merMod-only arguments when estimator == "lme4"
  # so e.g. REML = FALSE does not leak into confint.merMod() and quiet = TRUE
  # does not leak into lme4::lmer().
  model <- if (selected_estimator == "lme4") {
    dots <- list(...)
    confint_only_args <- c(
      "parm", "zeta", "FUN", "quiet", "oldNames", "signames",
      "parallel", "ncpus", "cl", "use.u", ".progress"
    )
    lmer_dots <- dots[!(names(dots) %in% confint_only_args)]
    do.call(fit_lme4, c(list(formula = formula, data = data), lmer_dots))
  } else if (selected_estimator == "aov") {
    fit_aov(formula, data, unbalanced = unbalanced, nested = nested, conf_level = conf_level, ...)
  } else {
    fit_brms(formula, data, prior = prior, ...)
  }

  # 8.5. Handle long-format multivariate extraction
  if (long_format_info$is_long && selected_estimator == "brms") {
    dimension_var <- long_format_info$dimension_var
    dimensions <- sort(unique(as.character(data[[dimension_var]][!is.na(data[[dimension_var]])])))

    # Calculate sample sizes per dimension (honoring user nested overrides)
    sample_size_info_per_dim <- calculate_sample_size_info_per_dimension(
      formula, data, dimension_var, nested = nested
    )
    sample_size_tibble <- calculate_sample_size_tibble_per_dim(sample_size_info_per_dim)

    # Extract variance components with long-format handling
    vc <- extract_vc_brms_long_format(
      model,
      conf_level = conf_level,
      formula = formula,
      dimension_var = dimension_var,
      data = data
    )

    # Extract facet specifications FIRST (preserves formula order)
    facet_specs <- extract_facet_specs(formula)

    # Determine base facets (honoring user facets arg and excluding interactions)
    if (is.null(facets)) {
      facets <- extract_facets(formula, vc)
    }

    # Compute facet sample sizes (main effects only), matching the regular path
    facet_n <- sapply(facets, function(f) {
      if (f %in% names(data)) {
        length(unique(data[[f]][!is.na(data[[f]])]))
      } else {
        NA_integer_
      }
    })

    # Determine object of measurement from formula order (first random effect)
    object <- if (length(facet_specs) > 0) facet_specs[1] else if (length(facets) > 0) facets[1] else NULL

    # Extract covariances and correlations for long-format multivariate models
    covariances <- extract_covariances_brms_long_format(
      model, dimension_var, data, vc, conf_level = conf_level
    )
    correlations <- covariances

    # Detect estimation issues
    estimation_issues <- detect_brms_issues(model, vc)

    # Create mgstudy object
    result <- list(
      model = model,
      variance_components = vc,
      facets = facets,
      facet_specs = facet_specs,
      facet_n = facet_n,
      sample_size_info = calculate_sample_size_info(formula, data, nested = nested),
      sample_size_info_per_dim = sample_size_info_per_dim,
      sample_size_tibble = sample_size_tibble,
      estimator = selected_estimator,
      is_multivariate = TRUE,
      long_format_multivariate = TRUE,
      dimension_var = dimension_var,
      dimensions = dimensions,
      correlations = correlations,
      formula = formula,
      data = data,
      n_obs = nrow(data),
      object = object,
      estimation_issues = estimation_issues
    )
    class(result) <- "mgstudy"
    return(result)
  }

  # 9. Extract variance components
  vc <- extract_variance_components(
    model,
    selected_estimator,
    ci_method = ci_method,
    conf_level = conf_level,
    nsim = nsim,
    boot.type = boot.type,
    formula = formula,
    ...
  )

  # 9.5. Extract facet specifications preserving user's original order
  facet_specs <- extract_facet_specs(formula)

  # 9.6. Reorder variance components to match formula specification
  # This ensures consistent ordering across different estimators
  if (length(facet_specs) > 0) {
    vc <- reorder_variance_components(vc, facet_specs)
  }

  # 10. Parse facets if not provided
  if (is.null(facets)) {
    facets <- extract_facets(formula, vc)
  }

  # 10.6. Calculate sample sizes for each facet (main effects only)
  facet_n <- sapply(facets, function(f) {
    if (f %in% names(data)) {
      length(unique(data[[f]]))
    } else {
      NA
    }
  }, USE.NAMES = TRUE)

  # 10.7. Calculate comprehensive sample size information
  sample_size_info <- calculate_sample_size_info(formula, data, nested)

  # 10.8. Convert to tibble format for display
  sample_size_tibble <- calculate_single_sample_size_tibble(sample_size_info)

  # 11. Determine object of measurement (always first facet)
  object <- if (length(facets) > 0) facets[1] else NULL

  # 12. Extract dimension names
  dimensions <- unique(vc$dim)

  # 13. Extract correlations and covariances for multivariate models
  # Covariances are needed for composite coefficient calculation
  # Correlations are needed for display in summary()
  # Also propagate per-dimension sample-size metadata from aov fits so that
  # unbalanced designs can be honored by downstream D-study paths.
  correlations <- NULL
  is_unbalanced <- FALSE
  n_per_dim <- NULL
  sample_size_info_per_dim_mom <- NULL
  if (is_mv) {
    if (selected_estimator == "brms") {
      cov_result <- extract_covariances_brms(model)
      cor_result <- extract_correlations_brms(model)

      correlations <- list(
        residual_cov = cov_result$residual_cov,
        residual_cov_matrix = cov_result$residual_cov_matrix,
        random_effect_cov = cov_result$random_effect_cov,
        random_effect_cov_matrix = cov_result$random_effect_cov_matrix,
        residual_cor = cor_result$residual_cor,
        residual_cor_matrix = cor_result$residual_cor_matrix,
        random_effect_cor = cor_result$random_effect_cor,
        random_effect_cor_matrix = cor_result$random_effect_cor_matrix
      )
    } else if (selected_estimator == "aov") {
      if (!is.null(model$correlations)) {
        # The aov path reports correlations only. Derive the matching
        # covariances from the stored variance components so the composite
        # code (which reads residual_cov / random_effect_cov) sees the
        # dimension dependence instead of silently assuming independence.
        correlations <- derive_covariances_from_correlations(
          model$correlations, vc, dimensions
        )
      }
      if (isTRUE(model$is_unbalanced)) {
        is_unbalanced <- TRUE
        n_per_dim <- model$n_per_dim
        sample_size_info_per_dim_mom <- build_sample_size_info_per_dim_from_aov(model)
      }
    }
  }

  # 13.5. Detect and store estimation issues
  estimation_issues <- NULL
  if (selected_estimator == "lme4") {
    estimation_issues <- detect_lme4_issues(model)
  } else if (selected_estimator == "aov") {
    estimation_issues <- detect_aov_issues(model)
  } else if (selected_estimator == "brms") {
    estimation_issues <- detect_brms_issues(model, vc)
  }

  # 14. Create gstudy or mgstudy object
  result <- list(
    model = model,
    variance_components = vc,
    facets = facets,
    facet_specs = facet_specs,
    facet_n = facet_n,
    sample_size_info = sample_size_info,
    sample_size_tibble = sample_size_tibble,
    sample_size_info_per_dim = sample_size_info_per_dim_mom,
    object = object,
    estimator = selected_estimator,
    is_multivariate = is_mv,
    is_unbalanced = is_unbalanced,
    n_per_dim = n_per_dim,
    formula = formula,
    data = data,
    n_obs = nrow(data),
    dimensions = dimensions,
    correlations = correlations,
    estimation_issues = estimation_issues
  )

  # Assign class based on whether multivariate
  if (is_mv) {
    class(result) <- "mgstudy"
  } else {
    class(result) <- "gstudy"
  }

  result
}
