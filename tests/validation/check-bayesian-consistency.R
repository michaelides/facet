# Recheck cached REAL posterior fits against independent G-theory equations.
# Run sample-bayesian-consistency.R first; no sampling is mocked in the fits.
# The fit-return seam below only reuses a completed brms fit to refresh facet's
# extraction/setup code after edits, rather than recompiling/resampling it.
args <- commandArgs(trailingOnly = TRUE)
cache <- if (length(args)) args[1] else "docs-ai/validation/bayesian-consistency"
pkgload::load_all(".", quiet = TRUE)
source("tests/testthat/helper-gtheory-reference.R")
fixtures <- readRDS(file.path(cache, "fixtures.rds"))
checks <- list(); diagnostics <- list(); comparisons <- list()
check <- function(label, actual, expected, tolerance = 1e-9) {
  difference <- if (length(actual) != length(expected) || any(!is.finite(actual)) ||
    any(!is.finite(expected))) Inf else max(abs(actual - expected), 0)
  checks[[length(checks) + 1L]] <<- data.frame(check = label, error = difference,
    pass = difference <= tolerance)
}
refresh_gstudy <- function(fixture, model) {
  testthat::local_mocked_bindings(fit_brms = function(...) model, .package = "facet")
  gstudy(fixture$formula, data = fixture$data, estimator = "brms")
}

for (name in names(fixtures)) {
  cat("CHECK", name, "\n"); flush.console()
  saved <- readRDS(file.path(cache, paste0(name, "-gstudy.rds")))
  g <- refresh_gstudy(fixtures[[name]], saved$model)
  matrix <- as.matrix(posterior::as_draws_matrix(g$model))
  summary <- posterior::summarise_draws(posterior::as_draws_array(g$model))
  # Include level effects and log posterior, not just variance hyperparameters.
  hyper <- summary
  nuts <- brms::nuts_params(g$model)
  energy <- nuts[nuts$Parameter == "energy__", ]
  bfmi <- vapply(split(energy$Value, energy$Chain), function(e) mean(diff(e)^2) / var(e), numeric(1))
  diagnostics[[name]] <- data.frame(model = name, chains = 4,
    posterior_draws = nrow(matrix), divergences = sum(nuts$Value[nuts$Parameter == "divergent__"]),
    max_depth = max(nuts$Value[nuts$Parameter == "treedepth__"]),
    max_rhat = max(hyper$rhat, na.rm = TRUE), min_bulk_ess = min(hyper$ess_bulk, na.rm = TRUE),
    min_tail_ess = min(hyper$ess_tail, na.rm = TRUE), min_bfmi = min(bfmi))

  components <- unique(g$variance_components$component)
  dimensions <- if (g$is_multivariate) as.character(g$dimensions) else "response"
  raw <- stats::setNames(lapply(dimensions, function(d) {
    tag <- if (isTRUE(g$long_format_multivariate)) paste0(g$dimension_var, d) else d
    stats::setNames(lapply(components, function(comp) {
      parameter <- if (comp == "Residual") {
        if (isTRUE(g$long_format_multivariate)) paste0("b_sigma_", tag) else if (g$is_multivariate) paste0("sigma_", d) else "sigma"
      } else if (g$is_multivariate) {
        paste0("sd_", comp, "__", tag, if (isTRUE(g$long_format_multivariate)) "" else "_Intercept")
      } else paste0("sd_", comp, "__Intercept")
      stopifnot(parameter %in% colnames(matrix))
      value <- matrix[, parameter]
      if (comp == "Residual" && isTRUE(g$long_format_multivariate)) value <- exp(value)
      value^2
    }), components)
  }), dimensions)
  extracted <- facet:::extract_variance_draws(g, posterior::as_draws_matrix(g$model))
  for (d in dimensions) for (comp in components) {
    actual <- if (g$is_multivariate) extracted[[d]][[comp]] else extracted[[comp]]
    check(paste(name, d, comp, "raw posterior extraction"), actual, raw[[d]][[comp]])
  }
  n <- if (name == "nested") list(Task = 5, Rater = 2) else if (name == "crossed") list(item = 5, rater = 3) else list(item = 6)
  object <- g$object
  residual <- facet:::parse_residual_facets(g$formula, g$data)
  aggregation <- if (name == "nested") "Task" else "item"
  extra <- components[grepl(":", components)][1]
  cases <- list(base = list(), aggregated = list(aggregation = aggregation))
  if (!is.na(extra)) cases$universe <- list(universe = c(object, extra))
  error <- setdiff(components, c(object, aggregation))
  cases$restricted <- list(error = error)

  for (case in names(cases)) {
    spec <- cases[[case]]
    d_study <- suppressWarnings(do.call(dstudy, c(list(gstudy_obj = g, n = n, ci = c("g", "phi")), spec)))
    posterior <- if (g$is_multivariate) d_study$posterior else list(response = d_study$posterior)
    for (d in dimensions) {
      oracle <- t(vapply(seq_len(nrow(matrix)), function(i) {
        do.call(gref_metrics, c(list(variances = vapply(raw[[d]], `[`, numeric(1), i),
          n = n, object = object, residual = residual, facet_n = g$facet_n), spec))
      }, numeric(8)))
      for (metric in c("uni", "sigma2_delta", "sigma2_delta_abs", "g", "phi", "sem_rel", "sem_abs")) {
        check(paste(name, case, d, metric, "posterior draws"), posterior[[d]][[metric]], oracle[, metric])
        row <- d_study$coefficients
        if (g$is_multivariate) row <- row[row$dim == d, ]
        check(paste(name, case, d, metric, "posterior mean"), row[[metric]], mean(oracle[, metric]))
      }
      for (metric in c("g", "phi")) {
        row <- d_study$coefficients
        if (g$is_multivariate) row <- row[row$dim == d, ]
        check(paste(name, case, d, metric, "interval"),
          c(row[[paste0(metric, "_LL")]], row[[paste0(metric, "_UL")]]), quantile(oracle[, metric], c(.025, .975)))
      }
      # Point-estimate calculation evaluated on the SAME posterior variance
      # means must obey the same equations. Its nonlinear summary need not
      # equal the posterior mean of the coefficient (Jensen's inequality).
      means <- vapply(raw[[d]], mean, numeric(1))
      vc <- tibble::tibble(component = components, var = unname(means))
      scaled <- facet:::calculate_dstudy_variance(vc, n, object, spec$aggregation, TRUE, residual, g$facet_n)
      point <- facet:::calculate_coefficients(scaled, n, object, spec$error,
        spec$aggregation, residual, spec$universe)
      expected_point <- do.call(gref_metrics, c(list(variances = means, n = n,
        object = object, residual = residual, facet_n = g$facet_n), spec))
      check(paste(name, case, d, "point equations"),
        unlist(point[c("uni", "sigma2_delta", "sigma2_delta_abs", "g", "phi", "sem_rel", "sem_abs")]), expected_point[1:7])
    }
  }

  if (g$is_multivariate) {
    covariances <- stats::setNames(lapply(components, function(comp) {
      if (comp == "Residual" && isTRUE(g$long_format_multivariate)) return(rep(0, nrow(matrix)))
      tags <- if (isTRUE(g$long_format_multivariate)) paste0(g$dimension_var, dimensions) else paste0(dimensions, "_Intercept")
      parameter <- if (comp == "Residual") paste0("rescor__", dimensions[1], "__", dimensions[2]) else
        paste0("cor_", comp, "__", tags[1], "__", tags[2])
      stopifnot(parameter %in% colnames(matrix))
      matrix[, parameter] * sqrt(raw[[dimensions[1]]][[comp]] * raw[[dimensions[2]]][[comp]])
    }), components)
    extracted_cov <- facet:::extract_covariance_draws(g$model, dimensions)
    for (comp in components) {
      cov_list <- if (comp == "Residual") extracted_cov$residual else extracted_cov$random_effect[[comp]]
      actual <- facet:::resolve_cov_draws(cov_list, dimensions[1], dimensions[2])
      if (is.null(actual)) actual <- rep(0, nrow(matrix))
      check(paste(name, comp, "covariance extraction"), actual, covariances[[comp]])
    }
    weights <- stats::setNames(c(0.7, 0.3), dimensions)
    for (case in c("base", "aggregated", "per_dim", "defaults_scaled", "defaults_unscaled")) {
      default <- startsWith(case, "defaults_")
      per_dim <- case == "per_dim"
      ns <- if (per_dim) stats::setNames(list(list(item = 4), list(item = 9)), dimensions) else
        stats::setNames(rep(list(n), length(dimensions)), dimensions)
      n_arg <- n
      if (per_dim) n_arg <- tibble::tibble(dim = dimensions, facet = "item", n = c(4, 9))
      if (default) {
        n_arg <- list()
        ns <- stats::setNames(rep(list(facet:::extract_sample_sizes(g)), length(dimensions)), dimensions)
        per_sizes <- facet:::extract_sample_sizes_per_dim(g)
        if (!is.null(per_sizes)) for (d in dimensions) {
          rows <- per_sizes[per_sizes$dim == d, ]
          for (j in seq_len(nrow(rows))) ns[[d]][[rows$facet[j]]] <- rows$n[j]
        }
      }
      agg <- if (case %in% c("aggregated", "per_dim")) "item" else NULL
      decision <- suppressMessages(suppressWarnings(dstudy(g, n = n_arg,
        weights = weights, aggregation = agg, ci = c("g", "phi"))))
      scaled <- case != "defaults_unscaled"
      reference <- t(vapply(seq_len(nrow(matrix)), function(i) {
        matrices <- stats::setNames(lapply(components, function(comp) {
          base::matrix(c(raw[[dimensions[1]]][[comp]][i], covariances[[comp]][i],
            covariances[[comp]][i], raw[[dimensions[2]]][[comp]][i]), 2,
            dimnames = list(dimensions, dimensions))
        }), components)
        gref_composite(matrices, weights, ns, object = object, universe = object,
          residual = residual, aggregation = agg, facet_n = g$facet_n, scaled = scaled)
      }, numeric(7)))
      row <- decision$coefficients[decision$coefficients$dim == "Composite", ]
      if (default) row <- row[row$estimate == if (scaled) "scaled" else "unscaled", ]
      check(paste(name, case, "composite means"), unlist(row[colnames(reference)]), colMeans(reference))
      if (scaled) for (metric in colnames(reference)) {
        check(paste(name, case, metric, "composite draws"), decision$composite_posterior[[metric]], reference[, metric])
      }
      if (scaled) {
        retuned <- suppressWarnings(prmse(decision, weights = weights))
        for (d in dimensions) {
          expected <- decision$coefficients[decision$coefficients$dim == d, ]
          if ("estimate" %in% names(expected)) expected <- expected[expected$estimate == "scaled", ]
          selected <- retuned$dim == d
          check(paste(name, case, d, "weighted G agreement"), retuned$prmse_s_rel[selected], expected$g)
          check(paste(name, case, d, "weighted Phi agreement"), retuned$prmse_s_abs[selected], expected$phi)
        }
        check(paste(name, case, "weighted composite G agreement"),
          retuned$prmse_s_rel[retuned$dim == "Composite"], mean(reference[, "g"]))
        check(paste(name, case, "weighted composite Phi agreement"),
          retuned$prmse_s_abs[retuned$dim == "Composite"], mean(reference[, "phi"]))
      }
      for (metric in c("g", "phi")) {
        check(paste(name, case, metric, "composite interval"),
          c(row[[paste0(metric, "_LL")]], row[[paste0(metric, "_UL")]]), quantile(reference[, metric], c(.025, .975)))
      }
      if (case == "defaults_scaled") {
        gs <- gt_draws(g)
        ds <- gt_draws(decision, what = "coefficients")
        for (d in dimensions) check(paste(name, d, "G-study and D-study coefficient draws"), gs[[d]]$g, ds[[d]]$g)
      }
    }
    common <- suppressWarnings(dstudy(g, n = list(item = c(3, 6)), weights = weights))
    common_draws <- gt_draws(common)
    check(paste(name, "shared sweep composite rows"), sum(common$coefficients$dim == "Composite"), 2)
    for (count in c(3, 6)) {
      single <- suppressWarnings(dstudy(g, n = list(item = count), weights = weights))
      single_draws <- gt_draws(single)
      for (metric in c("g", "phi")) {
        selected <- common_draws$composite$n_item == count
        check(paste(name, count, metric, "shared sweep composite draws"),
          common_draws$composite[[metric]][selected], single_draws$composite[[metric]])
      }
    }
    sweep_n <- tibble::tibble(dim = c(dimensions[1], dimensions[1], dimensions[2]),
      facet = "item", n = c(2, 4, 7))
    swept <- suppressMessages(suppressWarnings(dstudy(g, n = sweep_n, ci = "g")))
    swept_draws <- gt_draws(swept, what = "coefficients")
    for (i in seq_len(nrow(sweep_n))) {
      d <- sweep_n$dim[i]
      expected <- raw[[d]][[object]] / (raw[[d]][[object]] + raw[[d]]$Residual / sweep_n$n[i])
      row <- swept$coefficients[swept$coefficients$dim == d & swept$coefficients$item == sweep_n$n[i], ]
      check(paste(name, d, sweep_n$n[i], "independent sweep mean"), row$g, mean(expected))
      extracted_rows <- swept_draws[[d]][swept_draws[[d]]$n_item == sweep_n$n[i], ]
      check(paste(name, d, sweep_n$n[i], "independent sweep draws"), extracted_rows$g, expected)
    }
  }

  if (!g$is_multivariate) {
    for (estimator in c("lme4", "aov")) {
      frequentist <- suppressWarnings(gstudy(fixtures[[name]]$formula, fixtures[[name]]$data, estimator = estimator))
      decision <- suppressWarnings(dstudy(frequentist, n = n))
      vc <- frequentist$variance_components
      values <- stats::setNames(vc$var, vc$component)
      ref <- gref_metrics(values, n, object, residual = residual, facet_n = frequentist$facet_n)
      check(paste(name, estimator, "estimated VCs to coefficients"),
        unlist(decision$coefficients[c("uni", "sigma2_delta", "sigma2_delta_abs", "g", "phi", "sem_rel", "sem_abs")]), ref[1:7])
      comparisons[[paste(name, estimator)]] <- data.frame(model = name, estimator = estimator,
        g = decision$coefficients$g, phi = decision$coefficients$phi)
    }
    bayes <- dstudy(g, n = n)
    g_draws <- gt_draws(g, n = n)
    d_draws <- gt_draws(bayes, what = "coefficients")
    for (metric in c("g", "phi")) check(paste(name, metric, "G-study/D-study draw agreement"),
      g_draws[[metric]], d_draws[[metric]])
    comparisons[[paste(name, "brms")]] <- data.frame(model = name, estimator = "brms",
      g = bayes$coefficients$g, phi = bayes$coefficients$phi)
  }
  saveRDS(g, file.path(cache, paste0(name, "-current-gstudy.rds")))
}

checks <- do.call(rbind, checks)
diagnostics <- do.call(rbind, diagnostics)
comparisons <- do.call(rbind, comparisons)
write.csv(checks, file.path(cache, "equation-checks.csv"), row.names = FALSE)
write.csv(diagnostics, file.path(cache, "sampling-diagnostics.csv"), row.names = FALSE)
write.csv(comparisons, file.path(cache, "estimator-comparisons.csv"), row.names = FALSE)
print(diagnostics, row.names = FALSE)
print(comparisons, row.names = FALSE)
cat("Equation checks:", nrow(checks), "passed:", sum(checks$pass), "failed:", sum(!checks$pass), "\n")
print(checks[!checks$pass, ], row.names = FALSE)
stopifnot(all(checks$pass), all(diagnostics$divergences == 0), all(diagnostics$max_depth < 12),
  all(diagnostics$max_rhat < 1.01), all(diagnostics$min_bulk_ess > 400),
  all(diagnostics$min_tail_ess > 400), all(diagnostics$min_bfmi > 0.3))
