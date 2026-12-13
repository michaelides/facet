# Deterministic regressions for the two high-priority code-review findings.

make_optimizer_regression_dstudy <- function() {
  vc <- tibble::tibble(
    dim = rep(c("A", "B"), each = 3),
    component = rep(c("person", "item", "Residual"), 2),
    var = c(4, 0.1, 1, 1, 0.1, 2),
    se = 0
  )
  correlations <- list(
    random_effect_cor = list(person = tibble::tibble(
      dim1 = "A", dim2 = "B", estimate = 0.3, se = 0
    ))
  )
  g <- list(
    dimensions = c("A", "B"), estimator = "aov",
    model = structure(list(variance_components = vc, correlations = correlations),
      class = "aovfit")
  )
  structure(list(
    gstudy = g, universe = "person", object = "person",
    n = list(item = 4), residual_is = "person:item",
    is_multivariate = TRUE, is_sweep = FALSE
  ), class = "dstudy")
}

test_that("subscale objectives accept unnamed and reordered named weights", {
  d <- make_optimizer_regression_dstudy()
  reference <- facet:::compute_var_for_weights(c(A = 0.3, B = 0.7), d)

  expect_equal(facet:::compute_var_for_weights(c(0.3, 0.7), d), reference)
  expect_equal(facet:::compute_var_for_weights(c(B = 0.7, A = 0.3), d), reference)
  expect_named(reference, c("A", "B"))
  expect_true(all(is.finite(reference)))
})

test_that("subscale optimization improves a deterministic unequal-weight objective", {
  d <- make_optimizer_regression_dstudy()
  initial <- facet:::compute_var_for_weights(c(A = 0.5, B = 0.5), d)
  result <- suppressWarnings(prmse(d, optimize = "subscale"))

  for (dimension in c("A", "B")) {
    optimized <- result$per_subscale[[dimension]]
    expect_named(optimized$weights, c("A", "B"))
    expect_equal(sum(optimized$weights), 1)
    expect_gt(unname(optimized$target_var), unname(initial[dimension]) + 0.01)
    expect_equal(optimized$all_var,
      facet:::compute_var_for_weights(optimized$weights, d))
  }
  expect_gt(result$minimax$min_var, min(initial) + 0.01)
})

test_that("subscale optimization does not disguise objective errors as equal weights", {
  testthat::local_mocked_bindings(
    optim = function(...) stop("objective regression sentinel"),
    .package = "facet"
  )
  expect_error(
    suppressWarnings(prmse(make_optimizer_regression_dstudy(), optimize = "subscale")),
    "objective regression sentinel"
  )
})

make_sweep_regression_gstudy <- function() {
  dat <- simulate_gtheory_data(
    facets = list(person = 16, item = 4, rater = 3),
    vc = list(person = 2, item = 0.5, rater = 0.2),
    multivariate = TRUE, seed = 45
  )
  gstudy(brms::mvbind(y1, y2) ~ (1 | person) + (1 | item) + (1 | rater),
    data = dat, estimator = "aov")
}

sweep_regression_sizes <- function() {
  tibble::tibble(
    dim = c("y1", "y1", "y1", "y1", "y2", "y2", "y2"),
    facet = c("item", "item", "rater", "rater", "item", "item", "rater"),
    n = c(2, 3, 1, 2, 7, 9, 3)
  )
}

test_that("per-dimension sweep grids retain dimension-specific candidates", {
  expanded <- facet:::expand_n_per_dim(sweep_regression_sizes())
  expect_true(expanded$is_sweep)
  expect_true("dim" %in% names(expanded$grid))
  expect_equal(nrow(expanded$grid), 6L)
  if (!"dim" %in% names(expanded$grid)) return(invisible(NULL))

  expect_setequal(expanded$grid$item[expanded$grid$dim == "y1"], c(2, 3))
  expect_setequal(expanded$grid$item[expanded$grid$dim == "y2"], c(7, 9))
  expect_setequal(expanded$grid$rater[expanded$grid$dim == "y1"], c(1, 2))
  expect_equal(expanded$grid$rater[expanded$grid$dim == "y2"], c(3, 3))
})

test_that("per-dimension D-study sweeps match independent single-design calculations", {
  g <- make_sweep_regression_gstudy()
  sizes <- sweep_regression_sizes()
  result <- suppressMessages(suppressWarnings(dstudy(g, n = sizes)))

  expect_true(result$is_sweep)
  expect_equal(nrow(result$coefficients), 6L)
  expect_setequal(unique(result$coefficients$dim), c("y1", "y2"))
  expect_setequal(result$coefficients$item[result$coefficients$dim == "y1"], c(2, 3))
  expect_setequal(result$coefficients$item[result$coefficients$dim == "y2"], c(7, 9))

  expected_grid <- rbind(
    data.frame(dim = "y1", expand.grid(item = c(2, 3), rater = c(1, 2))),
    data.frame(dim = "y2", item = c(7, 9), rater = 3)
  )
  for (i in seq_len(nrow(expected_grid))) {
    row <- expected_grid[i, ]
    single_sizes <- tibble::tibble(
      dim = c("y1", "y1", "y2", "y2"),
      facet = rep(c("item", "rater"), 2),
      n = c(if (row$dim == "y1") c(row$item, row$rater) else c(2, 1),
        if (row$dim == "y2") c(row$item, row$rater) else c(7, 3))
    )
    single <- suppressWarnings(dstudy(g, n = single_sizes))
    expected <- single$coefficients[single$coefficients$dim == row$dim, ]
    actual <- result$coefficients[
      result$coefficients$dim == row$dim &
        result$coefficients$item == row$item & result$coefficients$rater == row$rater, ]
    expect_equal(nrow(actual), 1L)
    for (metric in c("uni", "sigma2_delta", "sigma2_delta_abs", "g", "phi")) {
      expect_equal(actual[[metric]], expected[[metric]], tolerance = 1e-12)
    }
  }
})

test_that("per-dimension sweeps retain fixed dimensions and missing-facet defaults", {
  g <- make_sweep_regression_gstudy()
  sizes <- tibble::tibble(
    dim = c("y1", "y1", "y2"), facet = "item", n = c(2, 3, 7)
  )
  result <- suppressMessages(suppressWarnings(dstudy(g, n = sizes)))
  expect_equal(nrow(result$coefficients), 3L)
  expect_equal(result$coefficients$item[result$coefficients$dim == "y2"], 7)
  expect_equal(result$coefficients$rater, rep(3, 3))
  expect_error(prmse(result), "independent per-dimension sweeps")
  expect_error(prmse(result, optimize = "subscale"), "independent per-dimension sweeps")
  grDevices::pdf(file = tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  plotted <- suppressMessages(plot(result, type = "sweep", coefficient = "g"))
  expect_s3_class(plotted, "ggplot")

  # A single per-dimension design must remain a non-sweep and keep its composite.
  fixed <- suppressWarnings(dstudy(g, n = sizes[c(1, 3), ]))
  expect_false(fixed$is_sweep)
  expect_true("Composite" %in% fixed$coefficients$dim)

  # Common-list sweeps still evaluate shared designs and include composites.
  common <- suppressWarnings(dstudy(g, n = list(item = c(2, 3), rater = 3)))
  expect_equal(sum(common$coefficients$dim == "Composite"), 2L)
})

test_that("posterior per-dimension sweeps use each grid row and preserve draw access", {
  g <- make_sweep_regression_gstudy()
  g$estimator <- "brms"
  g$estimation_issues <- list()
  g$model <- posterior::as_draws_matrix(matrix(0, nrow = 8, ncol = 1))
  draws <- list(
    y1 = list(person = rep(2, 8), item = rep(0.5, 8), rater = rep(0.2, 8),
      Residual = rep(1, 8)),
    y2 = list(person = rep(3, 8), item = rep(0.4, 8), rater = rep(0.1, 8),
      Residual = rep(2, 8))
  )
  # Exercise the real posterior scaling/calculation without compiling Stan.
  testthat::local_mocked_bindings(
    extract_variance_draws = function(...) draws,
    extract_covariance_draws = function(...) list(residual = list(), random_effect = list()),
    .package = "facet"
  )
  sizes <- tibble::tibble(
    dim = c("y1", "y1", "y2", "y2", "y2"),
    facet = "item", n = c(2, 3, 7, 9, 11)
  )
  result <- suppressMessages(suppressWarnings(dstudy(g, n = sizes, ci = "g")))
  expect_equal(nrow(result$coefficients), 5L)
  for (d in c("y1", "y2")) {
    rows <- result$coefficients[result$coefficients$dim == d, ]
    expected_n <- sizes$n[sizes$dim == d]
    expect_equal(rows$item, expected_n)
    expected_error <- draws[[d]]$Residual[1] / (expected_n * 3)
    expect_equal(rows$sigma2_delta, expected_error)
    expect_equal(rows$g, draws[[d]]$person[1] / (draws[[d]]$person[1] + expected_error))
    expect_equal(rows$g_LL, rows$g)
    expect_equal(rows$g_UL, rows$g)
  }
  extracted <- gt_draws(result, what = "coefficients")
  expect_named(extracted, c("y1", "y2"))
  for (d in c("y1", "y2")) {
    expect_equal(nrow(extracted[[d]]), 8L * sum(sizes$dim == d))
    expect_equal(unique(extracted[[d]]$n_item), sizes$n[sizes$dim == d])
    expect_equal(unique(extracted[[d]]$n_rater), 3)
    expect_equal(vapply(split(extracted[[d]]$g, extracted[[d]]$sweep_index), mean, numeric(1)),
      stats::setNames(result$coefficients$g[result$coefficients$dim == d],
        seq_len(sum(sizes$dim == d))))
  }
  expect_named(gt_draws(result, what = "coefficients", dims = "y2"), "y2")
  expect_equal(gt_draws(result, coefficients = "g")$y1$g, extracted$y1$g)
})
