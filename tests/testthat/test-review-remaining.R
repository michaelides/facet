# Regression coverage for the six remaining findings from the code review.

remaining_aov_fixture <- function() {
  correlation <- matrix(c(1, 0.35, 0.35, 1), 2)
  dat <- simulate_gtheory_data(
    facets = list(person = 32, item = 6), vc = list(person = 2, item = 0.4),
    multivariate = TRUE, re_cor = list(person = correlation, item = correlation),
    residual_cor = correlation, seed = 4601
  )
  g <- gstudy(mvbind(y1, y2) ~ (1 | p | person) + (1 | i | item) +
    set_rescor(TRUE), dat, estimator = "aov")
  list(g = g, d = suppressWarnings(dstudy(g, n = list(item = 4))))
}

test_that("composite eigen optimization respects nonnegative weights and reports attained reliability", {
  tau <- matrix(c(1, -0.8, -0.8, 1), 2)
  total <- tau + diag(c(0.2, 1))
  ratio <- function(w) as.numeric(t(w) %*% tau %*% w / (t(w) %*% total %*% w))
  result <- facet:::solve_generalized_eigenvalue(tau, total, c("A", "B"))
  expect_true(all(result$weights >= 0))
  expect_equal(sum(result$weights), 1)
  expect_equal(result$eigenvalue, ratio(result$weights), tolerance = 1e-12)
  expect_equal(result$weights, c(A = 1, B = 0), tolerance = 1e-9)
  expect_gte(ratio(result$weights), ratio(c(1, 0)) - 1e-12)

  tau3 <- matrix(c(2, -0.8, 0.2, -0.8, 1.2, -0.1, 0.2, -0.1, 0.8), 3)
  total3 <- tau3 + diag(c(0.3, 0.9, 0.6))
  ratio3 <- function(w) as.numeric(t(w) %*% tau3 %*% w / (t(w) %*% total3 %*% w))
  solved3 <- facet:::solve_generalized_eigenvalue(tau3, total3, c("A", "B", "C"))
  grid <- expand.grid(A = seq(0, 1, 0.05), B = seq(0, 1, 0.05))
  grid <- grid[rowSums(grid) <= 1, ]
  grid$C <- 1 - rowSums(grid)
  grid_best <- max(apply(grid, 1, ratio3))
  expect_gte(ratio3(solved3$weights), grid_best - 1e-10)
  expect_equal(solved3$eigenvalue, ratio3(solved3$weights), tolerance = 1e-12)
  rescaled <- facet:::solve_generalized_eigenvalue(1000 * tau3, 1000 * total3, c("A", "B", "C"))
  expect_equal(rescaled$weights, solved3$weights, tolerance = 1e-10)
  expect_equal(rescaled$eigenvalue, solved3$eigenvalue, tolerance = 1e-12)
  large_tau <- diag(11)
  large_tau[1:2, 1:2] <- tau
  large_total <- large_tau + diag(c(0.2, 1, rep(9, 9)))
  expect_error(facet:::solve_generalized_eigenvalue(large_tau, large_total, letters[1:11]), "10 dimensions")
})

test_that("ANOVA weight calculations use exact nonnegative point estimates without consuming RNG", {
  fixture <- remaining_aov_fixture()
  # Large SEs must not turn frequentist point calculations into random draws.
  fixture$g$model$variance_components$se <- 100
  fixture$d$gstudy <- fixture$g
  set.seed(123)
  before <- .Random.seed
  draws <- facet:::generate_aov_variance_and_covariance_draws(fixture$g, n_draws = 8)
  expect_identical(.Random.seed, before)
  for (dimension in fixture$g$dimensions) {
    vc <- fixture$g$model$variance_components
    for (component in unique(vc$component)) {
      expected <- vc$var[vc$dim == dimension & vc$component == component]
      expect_equal(draws$vc_draws[[dimension]][[component]], rep(expected, 8))
      expect_true(all(draws$vc_draws[[dimension]][[component]] >= 0))
    }
  }
  residual <- fixture$g$model$variance_components
  v1 <- residual$var[residual$dim == "y1" & residual$component == "Residual"]
  v2 <- residual$var[residual$dim == "y2" & residual$component == "Residual"]
  expected_cov <- fixture$g$model$correlations$residual_cor$estimate * sqrt(v1 * v2)
  expect_equal(draws$cov_draws$residual$y1_y2, rep(expected_cov, 8))
  expect_true(all(abs(draws$cov_draws$residual$y1_y2) <= sqrt(v1 * v2)))
  first <- facet:::compute_var_for_weights(c(y1 = 0.3, y2 = 0.7), fixture$d)
  second <- facet:::compute_var_for_weights(c(y1 = 0.3, y2 = 0.7), fixture$d)
  expect_identical(first, second)
  expect_identical(.Random.seed, before)
  optimized1 <- suppressWarnings(prmse(fixture$d, optimize = "subscale"))
  optimized2 <- suppressWarnings(prmse(fixture$d, optimize = "subscale"))
  expect_identical(optimized1$comparison, optimized2$comparison)
  expect_identical(.Random.seed, before)
  retuned <- suppressWarnings(prmse(fixture$d, weights = fixture$d$weights))
  for (dimension in fixture$g$dimensions) {
    row <- fixture$d$coefficients[fixture$d$coefficients$dim == dimension, ]
    expect_equal(unname(retuned$prmse_s_rel[retuned$dim == dimension]), row$g, tolerance = 1e-12)
    expect_equal(unname(retuned$prmse_s_abs[retuned$dim == dimension]), row$phi, tolerance = 1e-12)
  }
})

test_that("weighted point recalculation retains aggregation and per-dimension design sizes", {
  fixture <- remaining_aov_fixture()
  sizes <- tibble::tibble(dim = c("y1", "y2"), facet = "item", n = c(3, 5))
  d <- suppressWarnings(dstudy(fixture$g, n = sizes, aggregation = "item"))
  recalculated <- suppressWarnings(prmse(d, weights = d$weights))
  matrices <- facet:::extract_variance_matrices(d)
  for (i in 1:2) {
    dimension <- fixture$g$dimensions[i]
    row <- d$coefficients[d$coefficients$dim == dimension, ]
    expect_equal(unname(recalculated$prmse_s_rel[recalculated$dim == dimension]), row$g)
    expect_equal(unname(recalculated$prmse_s_abs[recalculated$dim == dimension]), row$phi)
    expect_equal(unname(matrices$Sigma_delta[i, i]), row$sigma2_delta)
    expect_equal(unname(matrices$Sigma_delta_abs[i, i]), row$sigma2_delta_abs)
  }
  optimized <- suppressWarnings(prmse(d, optimize = "composite"))
  expect_equal(optimized$eigenvalue, optimized$composite_reliability, tolerance = 1e-12)
  expect_equal(unname(optimized$metrics$prmse_s_rel[optimized$metrics$dim == "Composite"]),
    optimized$composite_reliability, tolerance = 1e-12)
})

test_that("ANOVA point calculations do not advertise artificial posterior intervals", {
  fixture <- remaining_aov_fixture()
  messages <- character()
  result <- withCallingHandlers(prmse(fixture$d, weights = c(0.3, 0.7), ci = "prmse"),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_true(any(grepl("intervals.*brms", messages, ignore.case = TRUE)))
  expect_false(any(grepl("_LL$|_UL$", names(result))))
})

test_that("random-effect intervals use each level's diagonal conditional variance without a unit cap", {
  set.seed(4602)
  counts <- rep(3:9, length.out = 30)
  dat <- data.frame(person = factor(rep(seq_len(30), counts)))
  dat$y <- rnorm(30, sd = 15)[dat$person] + rnorm(nrow(dat), sd = 20)
  fit <- lme4::lmer(y ~ (1 | person), dat)
  rr <- lme4::ranef(fit, condVar = TRUE)$person
  expected <- sqrt(attr(rr, "postVar")[1, 1, ])
  actual <- facet:::prepare_ranef_lme4(fit)
  implied <- (actual$upper - actual$lower) / (2 * qnorm(0.975))
  expect_gt(min(expected), 1)
  expect_gt(length(unique(round(expected, 6))), 1)
  expect_equal(implied, expected, tolerance = 1e-12)

  dat$x <- rnorm(nrow(dat))
  dat$y <- dat$y + rnorm(30, sd = 5)[dat$person] * dat$x
  slopes <- lme4::lmer(y ~ x + (1 + x | person), dat)
  rr <- lme4::ranef(slopes, condVar = TRUE)$person
  actual <- facet:::prepare_ranef_lme4(slopes)
  for (j in seq_len(ncol(rr))) {
    rows <- actual[actual$parameter == names(rr)[j], ]
    expect_equal((rows$upper - rows$lower) / (2 * qnorm(0.975)),
      sqrt(attr(rr, "postVar")[j, j, ]), tolerance = 1e-12)
  }
  separate <- lme4::lmer(y ~ x + (1 | person) + (0 + x | person), dat)
  rr <- lme4::ranef(separate, condVar = TRUE)$person
  actual <- facet:::prepare_ranef_lme4(separate)
  for (j in seq_len(ncol(rr))) {
    rows <- actual[actual$parameter == names(rr)[j], ]
    expect_equal((rows$upper - rows$lower) / (2 * qnorm(0.975)),
      sqrt(attr(rr, "postVar")[[j]][1, 1, ]), tolerance = 1e-12)
  }
})

test_that("latent interaction columns include their facet and cannot overwrite another interaction", {
  dat <- simulate_gtheory_data(facets = list(person = 20, item = 3, rater = 3),
    vc = list(person = 2, item = 0.2, rater = 0.2, "person:item" = 1, "person:rater" = 1),
    seed = 4603)
  g <- gstudy(y ~ (1 | person) + (1 | item) + (1 | rater) +
    (1 | person:item) + (1 | person:rater), dat)
  both <- latent(g, universe = c("person", "person:item", "person:rater"))
  expect_true(all(paste0("latent_item_", 1:3) %in% names(both)))
  expect_true(all(paste0("latent_rater_", 1:3) %in% names(both)))
  expect_equal(ncol(both), 8L)
  for (facet in c("item", "rater")) {
    single <- latent(g, universe = c("person", paste0("person:", facet)))
    columns <- paste0("latent_", facet, "_", 1:3)
    if (all(columns %in% names(both))) expect_equal(both[columns], single[columns])
  }
})

test_that("Bayesian multivariate latent interaction names retain dimension and level identities", {
  levels <- c("1:1", "2:1", "1:2", "2:2")
  random <- array(seq_len(32), c(4, 4, 2),
    dimnames = list(NULL, levels, c("A_Intercept", "B_Intercept")))
  result <- data.frame(person = c("1", "2"), latent_A = 0, latent_B = 0)
  data <- expand.grid(person = c("1", "2"), rater = c("1", "2"))
  for (dimension in c("A", "B")) {
    result <- facet:::add_interaction_latent(result, list("person:rater" = random),
      "person:rater", "person", data, TRUE, dimension, estimator = "brms")
  }
  expect_true(all(c("latent_rater_1_A", "latent_rater_2_A", "latent_rater_1_B", "latent_rater_2_B") %in% names(result)))
  expect_false(anyNA(result))
})

test_that("nested effects include every ancestor and interaction unit", {
  nested <- list(person = "site", item = "person")
  design <- facet:::generate_design_structure(list(site = 3, person = 2, item = 4, rater = 2), nested)
  index <- facet:::facet_effect_index(design, "item", nested)
  expect_equal(index$n, 24L)
  units <- interaction(design[c("site", "person", "item")], drop = TRUE)
  expect_true(all(vapply(split(index$index, units), function(x) length(unique(x)) == 1, logical(1))))
  expect_equal(length(unique(index$index)), 24L)
  interaction_index <- facet:::facet_effect_index(design, c("person", "rater"), nested)
  expect_equal(interaction_index$n, 12L)
  expect_error(facet:::facet_effect_index(design, "item", list(item = "person", person = "item")), "cycl", ignore.case = TRUE)
})

test_that("multi-level nested effects are independent in all simulated data formats", {
  arguments <- list(facets = list(site = 3, person = 2, item = 4),
    nested = list(person = "site", item = "person"), vc = list(item = 1),
    sd_residual = 0, seed = 4604)
  uni <- do.call(simulate_gtheory_data, arguments)
  expect_equal(length(unique(uni$y)), 24L)
  for (format in c("wide", "long")) {
    dat <- do.call(simulate_gtheory_data, c(arguments, list(multivariate = TRUE, format = format)))
    values <- if (format == "wide") dat$y1 else dat$score[dat$dimension == "dim1"]
    expect_equal(length(unique(values)), 24L)
  }
  arguments$facets$rater <- 2
  arguments$vc <- list("person:rater" = 1)
  for (format in c("univariate", "wide", "long")) {
    extra <- if (format == "univariate") list() else list(multivariate = TRUE, format = format)
    dat <- do.call(simulate_gtheory_data, c(arguments, extra))
    values <- if (format == "univariate") dat$y else if (format == "wide") dat$y1 else dat$score[dat$dimension == "dim1"]
    expect_equal(length(unique(values)), 12L)
  }
})

test_that("formula simulation extracts atomic grouping facets instead of interaction columns", {
  formula <- y ~ (1 | person) + (1 | item) + (1 | person:item)
  result <- simulate_gtheory_data(formula = formula,
    vc = list(person = 1, item = 0.3, "person:item" = 0.7), seed = 4605)
  expect_named(result, c("person", "item", "y"))
  expect_equal(nrow(result), 100L)
  expect_equal(length(unique(result$person)), 10L)
  expect_equal(length(unique(result$item)), 10L)
  expect_equal(facet:::extract_facets_from_formula(y ~ (1 | p | person) + (1 | item)),
    list(person = 10, item = 10))
})

test_that("slash formulas preserve nesting and explicit nesting overrides", {
  nested <- simulate_gtheory_data(formula = y ~ (1 | person/item),
    vc = list(item = 1), sd_residual = 0, seed = 4606)
  expect_named(nested, c("person", "item", "y"))
  expect_equal(nrow(nested), 100L)
  expect_equal(length(unique(nested$y)), 100L)
  crossed <- simulate_gtheory_data(formula = y ~ (1 | person/item), nested = list(),
    vc = list(item = 1), sd_residual = 0, seed = 4606)
  expect_equal(length(unique(crossed$y)), 10L)
  deeper <- simulate_gtheory_data(formula = y ~ (1 | site/person/item),
    vc = list(item = 1), sd_residual = 0, seed = 4607)
  expect_equal(nrow(deeper), 1000L)
  expect_equal(length(unique(deeper$y)), 1000L)
})
