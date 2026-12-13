#' Conduct a Decision (D) Study
#'
#' Compute generalizability and dependability coefficients based on the
#' results of a G-study. Allows for exploring different measurement designs
#' by modifying the number of levels for each facet.
#'
#' @param gstudy_obj An object of class "gstudy" from [gstudy()].
#' @param n A named list specifying the number of levels for each facet
#' in the D-study design (e.g., `list(items = 10, raters = 3)`).
#' For nested facets (e.g., `Rater` nested within `Task`), `n` specifies the
#' **number of levels per nesting unit** (Brennan's \eqn{n'_r}), not the total
#' number of unique labels across nesting units. For example, in `brennan`
#' (\eqn{p \times t \times (r:t)}), `n = list(Task = 3, Rater = 4)` denotes 3
#' tasks with 4 raters per task (12 raters total), so components involving
#' `Rater` (`Rater` / `Rater:Task` and `Residual`) are divided by
#' \eqn{n'_t \times n'_r = 12}. When `n` is omitted, nested facets default to
#' their per-nesting-unit harmonic mean from the G-study
#' (`harmonic_mean_per_group`, equal to the per-group count in balanced designs).
#' Can also be a list of vectors to explore multiple sample sizes.
#' For multivariate G-studies fit with \code{unbalanced = TRUE}, this may
#' instead be a tibble with columns \code{dim}, \code{facet}, and \code{n},
#' giving a different sample size per (dimension, facet). Supplying multiple
#' rows for the same (dimension, facet) triggers a sweep, in which case the
#' sweep is performed independently within each dimension. These independent
#' sweeps return dimension-specific coefficients without composite rows, because
#' there is no shared design pairing across dimensions. Use a common list sweep
#' or a single per-dimension design when composite coefficients are needed.
#' @param universe Specification for components that contribute to the universe score.
#' The object of measurement (first component from the G-study formula) is always
#' included in the universe. Can be:
#' - NULL (default): universe includes only the object of measurement
#' - A character string: "person:item" (object is automatically added)
#' - A character vector: c("person", "person:item") (object should be included)
#' - A formula: ~ person + person:item
#' Non-object components in the universe are estimated from unscaled (G-study)
#' variance components. For example, if the object is "p" and universe includes
#' "p:o", the universe score variance is computed as: var(p) + var(p:o).
#' @param error Specification for error components. Can be:
#' - NULL (default): all components not in universe (and not in aggregation)
#' - A character string: "person:item"
#' - A character vector: c("person:item", "person:rater")
#' - A formula: ~ person:item + person:rater
#' Note: If a component is specified in both `universe` and `error`, an error is raised.
#' Note: If a component is specified in both `aggregation` and `error`, a warning
#' is issued and the component is removed from error (interaction terms are preserved).
#' @param aggregation Character vector of facets to aggregate over.
#' Components containing these facets will be divided by the sample size.
#' For example, `aggregation = "item"` divides item and person:item by n_item.
#' When aggregation is specified, the main effects of aggregation facets are
#' automatically excluded from error variance (but interaction terms are kept).
#' Default is NULL (no aggregation).
#' @param residual_is Character string specifying which facets make up the residual.
#' For example, "person:item:rater" means the residual represents the
#' three-way interaction. Required when aggregation is specified and you want
#' the residual to be rescaled. Default is NULL (residual is not rescaled).
#' @param estimation Character string specifying how to calculate coefficients:
#' - "simple": uses point estimates from variance components (for lme4/aov estimators)
#' - "posterior": uses full posterior distributions (for brms estimator)
#' For brms estimator, posterior estimation is always used to ensure consistency
#' between variance component estimates and coefficient calculations. This avoids
#' Jensen's inequality bias that would occur if variance estimates were computed
#' as mean(SD)^2 rather than mean(SD^2).
#' When estimation = "posterior" is requested with non-brms estimator,
#' a warning is issued and the gstudy model is refit with estimator = "brms".
#' @param cut_score Optional numeric cutoff score(s) for criterion-referenced
#' decisions (\eqn{\Phi(\lambda)}). For univariate models, supply a single
#' numeric value. For multivariate models, supply either a single value applied
#' to all dimensions or a named numeric vector with dimension names and an
#' optional `"Composite"` entry (e.g., `c(A = 50, B = 60, Composite = 55)`).
#' When no explicit `"Composite"` cut score is supplied and all weights are
#' nonnegative, the composite cut score is derived on the composite's metric as
#' \eqn{\lambda_C = \sum_v w_v \lambda_v} (with a message if a scalar
#' `cut_score` is scaled by \eqn{\sum w_v \neq 1}). If any weight is negative
#' (e.g., a difference score) and no explicit `"Composite"` cut score is given,
#' composite `phi_cut` returns `NA` with a warning. Default is NULL.
#' @param ci Character vector specifying which coefficients to compute credible intervals for.
#' Options: "g", "phi", "phi-cut". Can specify multiple: `ci = c("g", "phi")`.
#' Credible intervals are only available when using the brms estimator.
#' Default is NULL (no credible intervals computed).
#' @param probs Numeric vector of length 2 specifying the quantiles for credible interval
#' calculation. Default is `c(0.025, 0.975)` for a 95% credible interval.
#' Works like the `quantile()` function. Only used when `ci` is specified.
#' @param weights Numeric vector of weights for computing composite coefficients.
#' Length must match the number of dimensions in the multivariate design.
#' Default is `NULL`, which uses equal mean-score weights `rep(1 / k, k)`
#' (matching mGENOVA's effective mean-score composite convention so the
#' composite shares the original item/subscale metric). User-supplied `weights`
#' are **not** force-normalized, preserving sum-score (`c(1, 1)`), scaled-score,
#' and difference-score (`c(1, -1)`) composites. Only applicable for
#' multivariate G-studies (`mgstudy` objects).
#' @param ... Additional arguments (currently unused).
#' @family decision studies
#'
#' @return An object of class "dstudy" containing:
#' \item{gstudy}{The original G-study object}
#' \item{variance_components}{A tibble of variance components for the D-study with columns:
#' \itemize{
#' \item component: Name of variance component
#' \item var_unscaled: Unscaled variance estimate (from G-study)
#' \item pct_unscaled: Percentage of total unscaled variance
#' \item var_scaled: Scaled variance (divided by D-study sample sizes)
#' \item pct_scaled: Percentage of total scaled variance
#' \item dim: Dimension/response variable (for multivariate models)
#' }
#' For multivariate models with posterior estimation, variance_components includes
#' additional rows with dim = "Composite" showing the weighted composite variance
#' for each component type, computed with full posterior propagation.}
#' \item{coefficients}{A tibble with G and D coefficients. For multivariate designs,
#' the coefficients tibble includes an additional row with dim = "Composite" showing
#' the weighted composite G and Phi coefficients.}
#' \item{n}{The number of levels for each facet}
#' \item{object}{The object of measurement (first component from G-study)}
#' \item{universe}{The universe components specification}
#' \item{error}{The error specification (if provided)}
#' \item{aggregation}{The aggregation specification (if provided)}
#' \item{residual_is}{The residual specification (if provided)}
#' \item{residual_composition}{The facets that make up the residual (from parse_residual_facets)}
#' \item{estimation}{The estimation method used ("simple" or "posterior")}
#' \item{posterior}{List of posterior distributions (only when estimation = "posterior")}
#' \item{composite_posterior}{Posterior draws of composite variance components for
#' downstream analysis (only for multivariate models with posterior estimation)}
#' \item{cut_score}{The cutoff score used for phi-cut calculation (if provided)}
#' \item{mu_y}{The grand mean(s) used for phi-cut calculation (if cut_score provided)}
#' \item{ci}{The credible interval specification (if provided)}
#' \item{probs}{The probability levels used for credible interval calculation (if ci provided)}
#'
#' @seealso [gstudy()] for conducting G-studies
#'
#' @export
#' @importFrom magrittr %>%
#' @importFrom dplyr select any_of
#'
#' @details
#' ## Universe, Error, and Aggregation
#'
#' By default, the *universe score* variance contains only the object of measurement
#' (e.g., `Person`), and all remaining components contribute to *error* variance.
#'
#' - Use `universe` to include additional components in the universe score
#' (e.g., a facet that is fixed in your applied setting).
#' - Use `error` to restrict which components count as error
#' (e.g., when some facets are considered fixed and not a source of
#' measurement error for your inference).
#' - Use `aggregation` when the measurement procedure involves averaging over
#' a facet (e.g., averaging across multiple raters), so that the variance
#' components for that facet are divided by their respective sample sizes
#' before computing coefficients.
#'
#' ## Composite Coefficients for Multivariate Designs
#'
#' For multivariate G-studies (mgstudy objects), composite coefficients provide
#' an overall reliability estimate for a weighted sum of dimension scores.
#' The composite score is:
#'
#' `Y_composite = sum(w_d * Y_d)`
#'
#' The variance of this composite for any variance component is computed as:
#'
#' `sigma^2_composite = w' * Sigma * w`
#'
#' Where:
#' - `w` is the vector of weights (one per dimension)
#' - `Sigma` is the variance-covariance matrix for that component
#'
#' Expanded, this equals:
#'
#' `sigma^2_composite = sum(w_d^2 * sigma^2_d) + 2 * sum(w_d * w_d' * sigma_dd')`
#'
#' The covariances (off-diagonal elements) contribute when dimensions are correlated.
#' This means composite reliability often exceeds the average of dimension-specific
#' reliabilities, as the composite "borrows strength" from correlations.
#'
#' The `weights` parameter controls the contribution of each dimension:
#' - Default: `NULL` uses equal mean-score weights `rep(1 / k, k)` so the
#'   composite stays on the same score metric as individual dimensions.
#' - Custom: Provide a numeric vector with length matching the number of
#'   dimensions; user-supplied weights are preserved without force-normalization
#'   to support sum scores (`c(1, 1)`), custom scalings, and difference scores
#'   (`c(1, -1)`).
#'
#' For posterior estimation with brms estimator, composite coefficients are computed
#' for each posterior draw, properly propagating uncertainty to the final estimates.
#'
#' @examples
#' # First conduct a G-study using the brennan dataset
#' # (Person crossed with Task; Rater nested in Task).
#' # Canonical "all possible variance components" formula:
#' g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#' data = brennan)
#'
#' # D-study with specific sample sizes
#' d <- dstudy(g, n = list(Task = 3, Rater = 4))
#' print(d)
#'
#' # D-study exploring multiple sample sizes (sweep)
#' d_sweep <- dstudy(g, n = list(Task = c(3, 5, 10), Rater = c(2, 4, 8)))
#' print(d_sweep)
#'
#' # D-study with aggregation (averaging over Raters)
#' d_agg <- dstudy(g, n = list(Task = 3, Rater = 4),
#'   aggregation = "Rater",
#'   residual_is = "Person:Task:Rater"
#' )
#'
#' \donttest{
#' # D-study with posterior estimation (requires brms estimator)
#' g_brms <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) +
#'   (1 | Person:Task),
#'   data = brennan, estimator = "brms",
#'   iter = 2000, cores = 4, refresh = 1000)
#' d_post <- dstudy(g_brms, n = list(Task = 3, Rater = 4))
#'
#' # D-study with credible intervals (requires brms estimator)
#' d_ci <- dstudy(g_brms, n = list(Task = 3, Rater = 4), ci = c("g", "phi"))
#' print(d_ci)
#'
#' # Custom probability levels (90% credible interval)
#' d_ci_90 <- dstudy(g_brms, n = list(Task = 3, Rater = 4),
#'   ci = "g", probs = c(0.05, 0.95))
#' }
dstudy <- function(gstudy_obj, n = list(), universe = NULL,
  error = NULL, aggregation = NULL, residual_is = NULL,
  estimation = NULL, cut_score = NULL, ci = NULL,
  probs = c(0.025, 0.975), weights = NULL, ...) {
  # 1. Validate inputs and setup
  setup <- validate_dstudy_inputs(gstudy_obj, weights)
  is_multivariate <- setup$is_multivariate
  dimensions <- setup$dimensions
  weights <- setup$weights
  composite_post <- NULL

  # 2. Resolve estimation method
  est <- resolve_estimation_method(gstudy_obj, estimation)
  gstudy_obj <- est$gstudy_obj
  estimation <- est$estimation

  # 3. Validate cut_score and ci parameters
  csc <- validate_cut_score_ci(gstudy_obj, cut_score, ci, probs, weights = weights)
  mu_y <- csc$mu_y
  ci <- csc$ci
  probs <- csc$probs
  cut_score_raw <- cut_score
  cut_score <- csc$cut_score_resolved

  # 4. Parse specifications
  specs <- parse_dstudy_specifications(gstudy_obj, universe, error, aggregation)

  # 5. Resolve sample sizes
  ns <- resolve_dstudy_sample_sizes(gstudy_obj, n, is_multivariate)

  # 6. Process residual and error overlap
  res <- process_residual_and_error(gstudy_obj, error, aggregation, residual_is)

  # Unpack results from helpers
  vc <- specs$vc
  object <- specs$object
  universe_spec <- specs$universe_spec
  error <- res$error
  residual_composition <- res$residual_composition
  residual_is_effective <- res$residual_is_effective
  n <- ns$n
  n_provided <- ns$n_provided
  n_per_dim <- ns$n_per_dim
  n_tibble <- ns$n_tibble
  is_sweep <- ns$is_sweep
  per_dim_sweep <- is_sweep && !is.null(n_per_dim) && isTRUE(n_per_dim$is_sweep)
  if (per_dim_sweep) {
    message("Per-dimension sweeps are independent; composite coefficients are not calculated.")
  }

  if (estimation == "posterior") {
    # Use posterior-based calculation
    if (is_sweep) {
      n_grid <- if (per_dim_sweep) n_per_dim$grid else expand.grid(n, stringsAsFactors = FALSE)

      # Only calculate both unscaled and scaled estimates when n was not provided by user
      if (!n_provided) {
        # Calculate unscaled estimates using posterior
        posterior_results_unscaled <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = TRUE,
          n_grid = n_grid,
          n_provided = n_provided,
          use_scaled = FALSE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        unscaled_coefs <- posterior_results_unscaled$coefficients
        unscaled_coefs$estimate <- "unscaled"

        # Calculate scaled estimates using posterior
        posterior_results_scaled <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = TRUE,
          n_grid = n_grid,
          n_provided = n_provided,
          use_scaled = TRUE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        scaled_coefs <- posterior_results_scaled$coefficients
        scaled_coefs$estimate <- "scaled"

        # Combine - need to align columns
        coef_cols <- intersect(names(unscaled_coefs), names(scaled_coefs))
        n_cols <- setdiff(names(unscaled_coefs), coef_cols)
        n_cols <- n_cols[!n_cols %in% c("estimate")]

        coefficients <- rbind(
          unscaled_coefs[, c(n_cols, "estimate", setdiff(coef_cols, c(n_cols, "estimate")))],
          scaled_coefs[, c(n_cols, "estimate", setdiff(coef_cols, c(n_cols, "estimate")))]
        )
        coefficients <- tibble::as_tibble(coefficients)
        # Reorder columns to put dim first (if present), then estimate
        if ("dim" %in% names(coefficients)) {
          coefficients <- coefficients[, c("dim", "estimate", setdiff(names(coefficients), c("dim", "estimate")))]
        } else {
          coefficients <- coefficients[, c("estimate", setdiff(names(coefficients), "estimate"))]
        }

        posterior <- posterior_results_scaled$posterior
      } else {
        # When n is provided, only return scaled estimates (no estimate column)
        posterior_results <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = TRUE,
          n_grid = n_grid,
          n_provided = n_provided,
          use_scaled = TRUE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        coefficients <- posterior_results$coefficients
        posterior <- posterior_results$posterior
      }
    } else {
      # Single sample size
      # Only calculate both unscaled and scaled estimates when n was not provided by user
      if (!n_provided) {
        # Calculate unscaled estimates using posterior
        posterior_results_unscaled <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = FALSE,
          n_provided = n_provided,
          use_scaled = FALSE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        unscaled_coefs <- posterior_results_unscaled$coefficients
        unscaled_coefs$estimate <- "unscaled"

        # Calculate scaled estimates using posterior
        posterior_results_scaled <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = FALSE,
          n_provided = n_provided,
          use_scaled = TRUE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        scaled_coefs <- posterior_results_scaled$coefficients
        scaled_coefs$estimate <- "scaled"

        has_dim <- "dim" %in% names(unscaled_coefs)
        # Dynamically include all coefficient columns (including CI columns like g_LL, g_UL, etc.)
        n_cols_pattern <- "^n_"
        coef_cols <- c("estimate", "dim", "uni", "sigma2_delta", "sigma2_delta_abs",
          "g", "phi", "phi_cut", "sem_rel", "sem_abs")
        # Add any CI columns that might be present
        ci_cols <- grep("_LL|_UL$", names(unscaled_coefs), value = TRUE)
        coef_cols <- c(coef_cols, ci_cols)
        coef_cols <- intersect(coef_cols, names(unscaled_coefs))

        coefficients <- tibble::as_tibble(rbind(
          unscaled_coefs[, coef_cols, drop = FALSE],
          scaled_coefs[, coef_cols, drop = FALSE]
        ))

        posterior <- posterior_results_scaled$posterior
      } else {
        # When n is provided, only return scaled estimates (no estimate column)
        posterior_results <- calculate_coefficients_posterior(
          gstudy_obj = gstudy_obj,
          n = n,
          object = object,
          universe = universe_spec,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          is_sweep = FALSE,
          n_provided = n_provided,
          use_scaled = TRUE,
          cut_score = cut_score,
          mu_y = mu_y,
          ci = ci,
          probs = probs,
          weights = weights,
          n_per_dim = n_per_dim
        )
        coefficients <- posterior_results$coefficients
        posterior <- posterior_results$posterior
      }
    }

    # Initialize composite variables for all paths
    composite_vc <- NULL
    composite_post <- NULL
    var_results <- NULL
    if (is_sweep && is_multivariate) {
      sweep_results <- if (n_provided) posterior_results else posterior_results_scaled
      composite_post <- sweep_results$composite_posterior
    }

    # Extract composite variance components from posterior_results
    # This is populated by calculate_coefficients_posterior() for multivariate models
    if (estimation == "posterior" && !is_sweep && is_multivariate && length(dimensions) > 1) {
      if (!n_provided && exists("posterior_results_scaled") && !is.null(posterior_results_scaled)) {
        composite_vc <- posterior_results_scaled$composite_vc
        composite_post <- posterior_results_scaled$composite_posterior
        var_results <- posterior_results_scaled$var_results
      } else if (n_provided && exists("posterior_results") && !is.null(posterior_results)) {
        composite_vc <- posterior_results$composite_vc
        composite_post <- posterior_results$composite_posterior
        var_results <- posterior_results$var_results
      }
    }

    # For posterior estimation, composite coefficients are already computed
    # inside calculate_coefficients_posterior() and included in coefficients

    # For posterior, calculate variance components with both scaled and unscaled
    # Remove diagnostic columns from brms estimator
    # But only if NOT in sweep mode (sweep mode uses base variance components)
    nested_info <- extract_nested_info(gstudy_obj)
    dstudy_facet_n <- unlist(extract_sample_sizes(gstudy_obj))
    if (!is_sweep) {
      d_vc <- apply_per_dim(
        vc, n, n_per_dim, n_tibble, calculate_dstudy_variance,
        object = object, aggregation = aggregation, n_provided = TRUE,
        residual_is = residual_is_effective, facet_n = dstudy_facet_n,
        nested_info = nested_info
      )
    } else {
      # For sweep mode, use base variance components (sweep handles scaling separately)
      d_vc <- vc
    }

    # Append composite variance components for multivariate posterior estimation
    if (!is_sweep && is_multivariate && length(dimensions) > 1 && !is.null(composite_vc)) {
      d_vc <- dplyr::bind_rows(d_vc, composite_vc)
    }
  } else if (is_sweep) {
    # Initialize var_results for sweep path
    var_results <- NULL
    nested_info <- extract_nested_info(gstudy_obj)
    dstudy_facet_n <- unlist(extract_sample_sizes(gstudy_obj))

    # A per-dimension grid carries its dimension identity alongside sample sizes.
    n_grid <- if (per_dim_sweep) n_per_dim$grid else expand.grid(n, stringsAsFactors = FALSE)

    # Calculate coefficients for each combination
    results <- lapply(seq_len(nrow(n_grid)), function(i) {
      n_columns <- if (per_dim_sweep) setdiff(names(n_grid), "dim") else names(n_grid)
      n_current <- as.list(n_grid[i, n_columns, drop = FALSE])
      n_current <- lapply(n_current, function(x) as.numeric(x))
      vc_current <- if (per_dim_sweep) {
        vc[vc$dim == n_grid$dim[i], , drop = FALSE]
      } else {
        vc
      }
      nested_current <- if (per_dim_sweep) extract_nested_info(gstudy_obj, dim = n_grid$dim[i]) else nested_info

      if (!n_provided) {
        # When n not provided: use divided variance for scaled estimates
        # Scaled: divide variance components by sample sizes of non-object facets
        vc_scaled <- calculate_divided_variance(vc_current, n_current, object, residual_is_effective, nested_info = nested_current)
        scaled_coefs <- calculate_divided_coefficients(vc_scaled, object, error,
          aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

        # Unscaled: use original variance components directly
        unscaled_coefs <- calculate_coefficients(vc_current, n_current, object, error,
          aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

        # Add estimate type and combine
        unscaled_coefs$estimate <- "unscaled"
        scaled_coefs$estimate <- "scaled"

        combined <- rbind(unscaled_coefs, scaled_coefs)

        # Reorder columns to put estimate first (after n columns if sweep)
        combined <- combined[, c("estimate", setdiff(names(combined), "estimate"))]

        # Combine with sample sizes
        cbind(data.frame(n_current, stringsAsFactors = FALSE, check.names = FALSE), combined)
      } else {
        # When n is provided: use standard D-study variance calculation
        d_vc <- calculate_dstudy_variance(vc_current, n_current, object, aggregation, n_provided, residual_is_effective, facet_n = dstudy_facet_n, nested_info = nested_current)

        # Calculate coefficients (scaled only, no estimate column)
        scaled_coefs <- calculate_coefficients(d_vc, n_current, object, error,
          aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

        cbind(data.frame(n_current, stringsAsFactors = FALSE, check.names = FALSE), scaled_coefs)
      }
    })

    coefficients <- do.call(rbind, results)
    coefficients <- tibble::as_tibble(coefficients)

    # Independent per-dimension sweeps have no shared design for a composite.
    if (is_multivariate && length(dimensions) > 1 && !per_dim_sweep) {
      composite_results <- lapply(seq_len(nrow(n_grid)), function(i) {
        n_current <- as.list(n_grid[i, , drop = FALSE])
        n_current <- lapply(n_current, function(x) as.numeric(x))

        # Get variance components for this iteration
        if (!n_provided) {
          d_vc_iter <- calculate_dstudy_variance(vc, n_current, object, aggregation, FALSE, residual_is_effective, facet_n = dstudy_facet_n, nested_info = nested_info)
        } else {
          d_vc_iter <- calculate_dstudy_variance(vc, n_current, object, aggregation, n_provided, residual_is_effective, facet_n = dstudy_facet_n, nested_info = nested_info)
        }

        composite_coefs <- calculate_composite_coefficients(
          vc = d_vc_iter,
          n = n_current,
          weights = weights,
          object = object,
          error = error,
          aggregation = aggregation,
          residual_is = residual_is_effective,
          universe = universe_spec,
          correlations = gstudy_obj$correlations,
          cut_score = cut_score,
          mu_y = mu_y,
          gstudy_data = gstudy_obj$data,
          dimension_var = gstudy_obj$dimension_var
        )

        composite_summary <- composite_coefs$summary
        if ("estimate" %in% names(coefficients)) {
          est_type <- coefficients$estimate[1]
          composite_summary$estimate <- est_type
        }

        cbind(data.frame(n_current, stringsAsFactors = FALSE, check.names = FALSE), composite_summary)
      })

      composite_combined <- do.call(rbind, composite_results)
      coefficients <- dplyr::bind_rows(coefficients, composite_combined)
    }

    # For sweeping, variance_components is the base (unscaled) version (sweep handles scaling separately)
    # Remove diagnostic columns if present (brms, aov estimators)
    d_vc <- vc %>%
      select(-dplyr::any_of(c("error", "se", "lower", "upper", "sd", "Rhat", "Bulk_ESS", "Tail_ESS")))
  } else {
    # Initialize var_results for non-posterior estimation
    var_results <- NULL
    nested_info <- extract_nested_info(gstudy_obj)
    dstudy_facet_n <- unlist(extract_sample_sizes(gstudy_obj))

    # 11. Non-sweep path: calculate coefficients
    if (!n_provided) {
      # When n not provided: use divided variance for scaled estimates
      # Scaled: divide variance components by sample sizes of non-object facets
      vc_scaled <- apply_per_dim(
        vc = vc, n = n, n_per_dim = n_per_dim, n_tibble = n_tibble,
        fn = calculate_divided_variance,
        object = object, residual_is = residual_is_effective,
        nested_info = nested_info
      )
      scaled_coefs <- calculate_divided_coefficients(vc_scaled, object, error,
        aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

      # Unscaled: use original variance components directly
      # Pass n = NULL so that universe components are NOT scaled
      unscaled_coefs <- calculate_coefficients(vc, n = NULL, object, error,
        aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

      # Combine into long format
      unscaled_coefs$estimate <- "unscaled"
      scaled_coefs$estimate <- "scaled"

      has_dim <- "dim" %in% names(scaled_coefs)
      if (has_dim) {
        coef_cols <- c("dim", "estimate", "uni", "sigma2_delta", "sigma2_delta_abs",
          "g", "phi", "phi_cut", "sem_rel", "sem_abs")
      } else {
        coef_cols <- c("estimate", "uni", "sigma2_delta", "sigma2_delta_abs",
          "g", "phi", "phi_cut", "sem_rel", "sem_abs")
      }
      coef_cols <- intersect(coef_cols, names(scaled_coefs))

      coefficients <- tibble::as_tibble(rbind(
        unscaled_coefs[, coef_cols, drop = FALSE],
        scaled_coefs[, coef_cols, drop = FALSE]
      ))

      # For non-sweep with n not provided, still calculate both scaled and unscaled
      d_vc <- apply_per_dim(
        vc = vc, n = n, n_per_dim = n_per_dim, n_tibble = n_tibble,
        fn = calculate_dstudy_variance,
        object = object, aggregation = aggregation, n_provided = TRUE,
        residual_is = residual_is_effective, facet_n = dstudy_facet_n,
        nested_info = nested_info
      )

      # Calculate composite coefficients for multivariate designs
      if (is_multivariate && length(dimensions) > 1) {
        # Unscaled composite
        comp_unscaled <- maybe_append_composite(
          coefficients = coefficients, vc = vc, n = NULL, weights = weights,
          object = object, error = error, aggregation = aggregation,
          residual_is_effective = residual_is_effective, universe_spec = universe_spec,
          gstudy_obj = gstudy_obj, cut_score = cut_score, mu_y = mu_y,
          estimate_label = "unscaled"
        )
        # Scaled composite
        comp_scaled <- maybe_append_composite(
          coefficients = comp_unscaled$coefficients, vc = d_vc, n = n, weights = weights,
          object = object, error = error, aggregation = aggregation,
          residual_is_effective = residual_is_effective, universe_spec = universe_spec,
          gstudy_obj = gstudy_obj, cut_score = cut_score, mu_y = mu_y,
          estimate_label = "scaled"
        )
        coefficients <- comp_scaled$coefficients
        var_results <- comp_scaled$var_results
        comp_vc <- build_composite_vc_from_point(d_vc, dimensions, weights, gstudy_obj$correlations)
        if (!is.null(comp_vc)) {
          d_vc <- dplyr::bind_rows(d_vc, comp_vc)
        }
      }
    } else {
      # When n IS provided: use standard D-study variance calculation
      d_vc <- apply_per_dim(
        vc = vc, n = n, n_per_dim = n_per_dim, n_tibble = n_tibble,
        fn = calculate_dstudy_variance,
        object = object, aggregation = aggregation, n_provided = n_provided,
        residual_is = residual_is_effective, facet_n = dstudy_facet_n,
        nested_info = nested_info
      )

      # Calculate coefficients (scaled only, no estimate column)
      coefficients <- calculate_coefficients(d_vc, n, object, error, aggregation, residual_is_effective, universe_spec, cut_score, mu_y)

      # Calculate composite coefficients for multivariate designs
      comp_result <- maybe_append_composite(
        coefficients = coefficients, vc = d_vc, n = n, weights = weights,
        object = object, error = error, aggregation = aggregation,
        residual_is_effective = residual_is_effective, universe_spec = universe_spec,
        gstudy_obj = gstudy_obj, cut_score = cut_score, mu_y = mu_y
      )
      coefficients <- comp_result$coefficients
      var_results <- comp_result$var_results
      if (is_multivariate && length(dimensions) > 1) {
        comp_vc <- build_composite_vc_from_point(d_vc, dimensions, weights, gstudy_obj$correlations)
        if (!is.null(comp_vc)) {
          d_vc <- dplyr::bind_rows(d_vc, comp_vc)
        }
      }
    }
  }

  # 13. Create dstudy object
  build_dstudy_result(
    gstudy_obj = gstudy_obj, d_vc = d_vc, coefficients = coefficients,
    n = n, n_tibble = n_tibble, n_per_dim = n_per_dim,
    object = object, universe_spec = universe_spec, error = error,
    aggregation = aggregation, residual_is = residual_is,
    residual_composition = residual_composition, is_sweep = is_sweep,
    estimation = estimation, posterior = if (estimation == "posterior") posterior else NULL,
    composite_post = composite_post, var_results = var_results,
    is_multivariate = is_multivariate, cut_score = cut_score_raw, mu_y = mu_y,
    ci = ci, probs = probs, weights = weights
  )
}

apply_nested_default_n <- function(n_list, nested_info) {
  if (is.null(nested_info) || length(nested_info) == 0 || length(n_list) == 0) {
    return(n_list)
  }

  # For each nested facet, pick its immediate nesting parent (smallest
  # harmonic_mean_per_group when transitive pairs such as item_in_subtest and
  # item_in_domain both appear in nested_info).
  by_nested <- list()
  for (info in nested_info) {
    nf <- info$nested_facet
    if (is.null(nf) || !nf %in% names(n_list)) next
    hm <- info$harmonic_mean_per_group
    if (is.null(hm) || !is.finite(hm) || hm <= 0) next
    if (is.null(by_nested[[nf]]) || hm < by_nested[[nf]]$harmonic_mean_per_group) {
      by_nested[[nf]] <- info
    }
  }

  for (nf in names(by_nested)) {
    n_list[[nf]] <- by_nested[[nf]]$harmonic_mean_per_group
  }

  n_list
}

extract_nested_info <- function(gstudy_obj, dim = NULL) {
  if (is.null(gstudy_obj)) {
    return(NULL)
  }
  if (!is.null(dim) && !is.null(gstudy_obj$sample_size_info_per_dim) &&
      !is.null(gstudy_obj$sample_size_info_per_dim[[dim]])) {
    dim_nested <- gstudy_obj$sample_size_info_per_dim[[dim]]$nested
    if (!is.null(dim_nested) && length(dim_nested) > 0) {
      return(dim_nested)
    }
  }
  if (!is.null(gstudy_obj$sample_size_info)) {
    return(gstudy_obj$sample_size_info$nested)
  }
  NULL
}

extract_sample_sizes <- function(gstudy_obj) {
  facet_n <- gstudy_obj$facet_n

  if (is.null(facet_n) || length(facet_n) == 0) {
    data <- gstudy_obj$data
    facets <- gstudy_obj$facets

    if (is.null(data) || is.null(facets)) {
      return(list())
    }

    n_list <- list()
    for (facet in facets) {
      if (facet %in% names(data)) {
        n_list[[facet]] <- length(unique(data[[facet]][!is.na(data[[facet]])]))
      }
    }
  } else {
    n_list <- as.list(facet_n)
  }

  nested_info <- extract_nested_info(gstudy_obj)
  apply_nested_default_n(n_list, nested_info)
}

extract_sample_sizes_per_dim <- function(gstudy_obj) {
  if (!inherits(gstudy_obj, "mgstudy")) {
    return(NULL)
  }

  sample_size_info_per_dim <- gstudy_obj$sample_size_info_per_dim
  if (is.null(sample_size_info_per_dim)) {
    return(NULL)
  }

  full_tibble <- calculate_sample_size_tibble_per_dim(sample_size_info_per_dim)
  if (is.null(full_tibble) || nrow(full_tibble) == 0) {
    return(full_tibble)
  }

  if (!"effect" %in% names(full_tibble)) {
    return(full_tibble)
  }

  main_rows <- full_tibble[full_tibble$type == "main", , drop = FALSE]
  if (nrow(main_rows) == 0) {
    return(main_rows)
  }

  main_rows$facet <- main_rows$effect

  # Replace total unique counts with per-nesting-unit harmonic means for nested
  # facets within each dimension so per-dim defaults match extract_sample_sizes().
  for (d in unique(main_rows$dim)) {
    ssi <- sample_size_info_per_dim[[d]]
    if (is.null(ssi) || is.null(ssi$nested) || length(ssi$nested) == 0) next
    idx <- which(main_rows$dim == d)
    dim_n <- stats::setNames(as.list(main_rows$n[idx]), main_rows$facet[idx])
    dim_n <- apply_nested_default_n(dim_n, ssi$nested)
    main_rows$n[idx] <- vapply(main_rows$facet[idx], function(f) dim_n[[f]], numeric(1))
  }

  main_rows[, c("dim", "facet", "n"), drop = FALSE]
}
