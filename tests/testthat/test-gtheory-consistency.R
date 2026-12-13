consistency_vc_draws <- function() {
  list(person = c(2, 3, 0.6, 8), item = c(0.3, 0.8, 0.1, 0.4),
    rater = c(0.2, 0.1, 0.6, 0.3), `person:item` = c(0.4, 0.1, 0.9, 0.6),
    `person:rater` = c(0.3, 0.7, 0.2, 0.5), `item:rater` = c(0.15, 0.4, 0.2, 0.1),
    Residual = c(1.2, 0.4, 3, 1.8))
}

consistency_designs <- function() {
  list(
    crossed = list(n = list(item = 5, rater = 3)),
    aggregated = list(n = list(item = 5, rater = 3), aggregation = "item"),
    additional_aggregation = list(n = list(item = 5), aggregation = "rater"),
    universe_interaction = list(n = list(item = 5, rater = 3),
      universe = c("person", "person:item")),
    restricted_error = list(n = list(item = 5, rater = 3),
      error = c("item", "person:rater", "Residual"))
  )
}

test_that("frequentist and posterior coefficients obey the same independent G-theory equations", {
  draws <- consistency_vc_draws()
  facet_n <- c(person = 30, item = 8, rater = 4)
  for (design in consistency_designs()) {
    universe <- if (is.null(design$universe)) "person" else design$universe
    reference <- t(vapply(seq_len(4), function(i) {
      do.call(gref_metrics, c(list(variances = vapply(draws, `[`, numeric(1), i)), design))
    }, numeric(8)))
    posterior <- facet:::calculate_single_posterior(draws, design$n, "person", universe,
      design$error, design$aggregation, "person:item:rater", list(facet_n = facet_n),
      n_provided = TRUE, ci = c("g", "phi", "phi-cut"), cut_score = 0, mu_y = 0.5)
    for (metric in colnames(reference)) {
      expect_equal(posterior$distributions[[metric]], unname(reference[, metric]), tolerance = 1e-12)
      expect_equal(posterior$summary[[metric]], mean(reference[, metric]), tolerance = 1e-12)
    }
    for (metric in c("g", "phi", "phi_cut")) {
      expect_equal(posterior$summary[[paste0(metric, "_LL")]],
        unname(quantile(reference[, metric], 0.025)), tolerance = 1e-12)
    }
    for (i in seq_len(4)) {
      values <- vapply(draws, `[`, numeric(1), i)
      vc <- tibble::tibble(component = names(values), var = unname(values))
      scaled <- facet:::calculate_dstudy_variance(vc, design$n, "person", design$aggregation,
        TRUE, "person:item:rater", facet_n)
      point <- facet:::calculate_coefficients(scaled, design$n, "person", design$error,
        design$aggregation, "person:item:rater", universe, 0, 0.5)
      expect_equal(unlist(point[colnames(reference)], use.names = FALSE),
        unname(reference[i, ]), tolerance = 1e-12)
    }
  }
})

test_that("default scaled universe interactions retain their G-study variances", {
  values <- vapply(consistency_vc_draws(), `[`, numeric(1), 1)
  vc <- tibble::tibble(component = names(values), var = unname(values))
  n <- list(item = 8, rater = 4)
  universe <- c("person", "person:item")
  divided <- facet:::calculate_divided_variance(vc, n, "person", "person:item:rater")
  result <- facet:::calculate_divided_coefficients(divided, "person", universe = universe)
  reference <- gref_metrics(values, n, universe = universe)
  expect_equal(result$uni, unname(reference["uni"]))
  expect_equal(result$g, unname(reference["g"]))
})

make_consistency_composite <- function() {
  a <- vapply(consistency_vc_draws(), `[`, numeric(1), 1)
  b <- a * c(0.8, 1.2, 0.5, 1.5, 0.7, 0.9, 1.4)
  components <- names(a)
  matrices <- stats::setNames(lapply(components, function(comp) {
    cov <- 0.25 * sqrt(a[comp] * b[comp])
    matrix(c(a[comp], cov, cov, b[comp]), 2,
      dimnames = list(c("A", "B"), c("A", "B")))
  }), components)
  vc <- dplyr::bind_rows(lapply(c("A", "B"), function(d) {
    tibble::tibble(dim = d, component = components,
      var = vapply(matrices, function(m) m[d, d], numeric(1)))
  }))
  covariances <- lapply(matrices, function(m) tibble::tibble(
    dim1 = "A", dim2 = "B", estimate = m[1, 2]))
  correlations <- list(residual_cov = covariances$Residual,
    random_effect_cov = covariances[setdiff(components, "Residual")])
  list(matrices = matrices, vc = vc, correlations = correlations,
    draws = list(A = lapply(a, function(x) rep(x, 4)), B = lapply(b, function(x) rep(x, 4))),
    cov_draws = list(residual = list(A_B = rep(matrices$Residual[1, 2], 4)),
      random_effect = lapply(matrices[setdiff(components, "Residual")], function(m) {
        list(A_B = rep(m[1, 2], 4))
      })), weights = c(A = 0.7, B = 0.3))
}

test_that("point and draw composites share aggregation and error classification", {
  fixture <- make_consistency_composite()
  for (design in consistency_designs()) {
    universe <- if (is.null(design$universe)) "person" else design$universe
    reference <- gref_composite(fixture$matrices, fixture$weights,
      list(A = design$n, B = design$n), universe = universe,
      aggregation = design$aggregation, error = design$error)
    scaled <- facet:::calculate_dstudy_variance(fixture$vc, design$n, "person", design$aggregation,
      TRUE, "person:item:rater", c(person = 30, item = 8, rater = 4))
    point <- facet:::calculate_composite_coefficients(scaled, design$n, fixture$weights, "person",
      design$error, design$aggregation, "person:item:rater", universe, fixture$correlations)
    expect_equal(unlist(point$summary[names(reference)], use.names = FALSE),
      unname(reference), tolerance = 1e-12)
    factors <- as.list(gref_divisors(names(fixture$matrices), design$n, "person",
      "person:item:rater", design$aggregation, c(person = 30, item = 8, rater = 4)))
    posterior <- facet:::calculate_composite_coefficients_from_draws(
      fixture$draws, fixture$cov_draws, fixture$weights, factors, "person", universe,
      design$error, design$aggregation, "person:item:rater")
    for (metric in names(reference)) {
      expect_equal(posterior$distributions[[metric]], rep(unname(reference[metric]), 4), tolerance = 1e-12)
    }
  }
})

test_that("posterior composite covariance scales with dimension-specific divisors", {
  fixture <- make_consistency_composite()
  ns <- list(A = list(item = 5, rater = 3), B = list(item = 7, rater = 2))
  factors <- stats::setNames(lapply(names(fixture$matrices), function(comp) {
    stats::setNames(vapply(ns, function(n) gref_divisors(comp, n, "person", "person:item:rater"), numeric(1)), names(ns))
  }), names(fixture$matrices))
  posterior <- facet:::calculate_composite_coefficients_from_draws(fixture$draws,
    fixture$cov_draws, fixture$weights, factors, "person", "person", NULL, NULL, "person:item:rater")
  reference <- gref_composite(fixture$matrices, fixture$weights, ns)
  expect_equal(unlist(posterior$summary[names(reference)], use.names = FALSE), unname(reference), tolerance = 1e-12)
})

test_that("public posterior D-studies preserve composites, aggregation, and per-dimension sizes", {
  fixture <- make_consistency_composite()
  data <- expand.grid(person = factor(seq_len(30)), item = factor(seq_len(8)), rater = factor(seq_len(4)))
  data$A <- data$B <- 0
  g <- structure(list(
    estimator = "brms", model = posterior::as_draws_matrix(matrix(0, 4, 1)),
    variance_components = fixture$vc, object = "person", facets = c("person", "item", "rater"),
    facet_n = c(person = 30, item = 8, rater = 4), dimensions = c("A", "B"),
    is_multivariate = TRUE, estimation_issues = list(), data = data,
    formula = brms::mvbind(A, B) ~ (1 | person) + (1 | item) + (1 | rater) +
      (1 | person:item) + (1 | person:rater) + (1 | item:rater)
  ), class = "mgstudy")
  testthat::local_mocked_bindings(
    extract_variance_draws = function(...) fixture$draws,
    extract_covariance_draws = function(...) fixture$cov_draws,
    .package = "facet")
  universe <- c("person", "person:item")
  ns <- list(A = list(item = 5, rater = 3), B = list(item = 7, rater = 2))
  n_tb <- tibble::tibble(dim = rep(c("A", "B"), each = 2), facet = rep(c("item", "rater"), 2),
    n = c(5, 3, 7, 2))
  result <- suppressWarnings(dstudy(g, n = n_tb, universe = universe,
    aggregation = "item", weights = fixture$weights))
  reference <- gref_composite(fixture$matrices, fixture$weights, ns,
    universe = universe, aggregation = "item")
  actual <- result$coefficients[result$coefficients$dim == "Composite", names(reference)]
  expect_equal(unlist(actual, use.names = FALSE), unname(reference), tolerance = 1e-12)
  for (dimension in c("A", "B")) {
    coefficients <- result$coefficients[result$coefficients$dim == dimension, ]
    expect_equal(as.numeric(result$var$prmse_s_rel[dimension]), coefficients$g)
    expect_equal(as.numeric(result$var$prmse_s_abs[dimension]), coefficients$phi)
  }
  sweep <- suppressWarnings(dstudy(g, n = list(item = c(5, 7), rater = 3), weights = fixture$weights))
  expect_equal(sum(sweep$coefficients$dim == "Composite"), 2L)
  sweep_draws <- gt_draws(sweep)
  expect_named(sweep_draws, c("A", "B", "composite"))
  for (count in c(5, 7)) {
    ref <- gref_composite(fixture$matrices, fixture$weights,
      list(A = list(item = count, rater = 3), B = list(item = count, rater = 3)))
    row <- sweep$coefficients[sweep$coefficients$dim == "Composite" & sweep$coefficients$item == count, ]
    expect_equal(row$g, unname(ref["g"]))
    if ("composite" %in% names(sweep_draws)) {
      expect_equal(sweep_draws$composite$g[sweep_draws$composite$n_item == count], rep(unname(ref["g"]), 4))
    }
  }
  defaults <- suppressMessages(suppressWarnings(dstudy(g, universe = universe, weights = fixture$weights)))
  for (estimate in c("scaled", "unscaled")) {
    composite <- defaults$coefficients[defaults$coefficients$dim == "Composite" &
      defaults$coefficients$estimate == estimate, ]
    expect_equal(nrow(composite), 1L)
    ref <- gref_composite(fixture$matrices, fixture$weights,
      list(A = list(item = 8, rater = 4), B = list(item = 8, rater = 4)),
      universe = universe, scaled = estimate == "scaled")
    expect_equal(unlist(composite[names(ref)], use.names = FALSE), unname(ref), tolerance = 1e-12)
  }
})

test_that("interaction variance extraction uses real draws instead of a point-estimate fallback", {
  draws <- posterior::as_draws_matrix(matrix(c(0.5, 1, 2, 3), ncol = 1,
    dimnames = list(NULL, "sd_person:item__Intercept")))
  vc <- tibble::tibble(component = "person:item", var = 99)
  expect_equal(facet:::extract_sd_draws_univariate(draws, "person:item", vc), c(0.5, 1, 2, 3))
})

test_that("long-format posterior covariance extraction retains dimension labels and prefixes", {
  draws <- posterior::as_draws_matrix(cbind(
    sd_person__dimensionA = c(1, 2, 3), sd_person__dimensionB = c(2, 3, 4),
    cor_person__dimensionA__dimensionB = c(0.5, 0.3, 0.2)))
  model <- structure(list(formula = brms::bf(score ~ 0 + dimension +
    (0 + dimension | person), sigma ~ 0 + dimension)), class = "brmsfit")
  extracted <- facet:::extract_covariance_draws(model, factor(c("A", "B")), draws = draws)
  expect_equal(extracted$random_effect$person$A_B, c(1, 1.8, 2.4))
})

test_that("G-study draw coefficients honor n without changing when variance columns are filtered", {
  draws <- consistency_vc_draws()
  n <- list(item = 5, rater = 3)
  object <- list(object = "person", facet_n = c(person = 30, item = 8, rater = 4))
  full <- facet:::build_gstudy_draws_univariate(object, draws, n, 4, NULL)
  filtered <- facet:::build_gstudy_draws_univariate(object, draws, n, 4, "person")
  reference <- vapply(seq_len(4), function(i) {
    gref_metrics(vapply(draws, `[`, numeric(1), i), n)["g"]
  }, numeric(1))
  expect_equal(full$g, unname(reference))
  expect_equal(filtered$g, full$g)
  expect_equal(filtered$phi, full$phi)
  expect_false("Residual" %in% names(filtered))
})

test_that("Bayesian summaries are posterior means of coefficients, not coefficients of means", {
  draws <- consistency_vc_draws()
  n <- list(item = 5, rater = 3)
  result <- facet:::calculate_single_posterior(draws, n, "person", "person", NULL, NULL,
    "person:item:rater", list(), n_provided = TRUE)
  plug_in <- gref_metrics(vapply(draws, mean, numeric(1)), n)
  expect_equal(result$summary$g, mean(result$distributions$g))
  expect_gt(abs(result$summary$g - plug_in["g"]), 0.01)
})
