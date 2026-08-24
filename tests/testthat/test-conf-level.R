# Regression tests for BUG-3 (todo_bugs_fixing.md):
# conf_level was accepted but ignored — lme4 CIs always used confint.merMod's
# default 95% level and brms credible intervals were hardcoded at 2.5%/97.5%.
# These tests assert interval widths respond monotonically to conf_level.

test_that("extract_vc.merMod honors conf_level (BUG-3)", {
  skip_if_not_installed("lme4")

  set.seed(42)
  n_person <- 20
  n_item <- 5
  dat <- expand.grid(item = factor(seq_len(n_item)), person = factor(seq_len(n_person)))
  dat$y <- 10 +
    rnorm(n_person, sd = 2)[dat$person] +
    rnorm(n_item, sd = 1)[dat$item] +
    rnorm(nrow(dat), sd = 0.5)

  fit <- lme4::lmer(y ~ 1 + (1 | person) + (1 | item), data = dat, REML = TRUE)

  v90 <- facet::extract_vc(fit, ci_method = "profile", conf_level = 0.90)
  v95 <- facet::extract_vc(fit, ci_method = "profile", conf_level = 0.95)
  v99 <- facet::extract_vc(fit, ci_method = "profile", conf_level = 0.99)

  # Use the residual row (always present, non-degenerate by construction)
  pick <- function(vc) {
    i <- which(vc$type == "residual")
    c(lower = vc$lower[i], upper = vc$upper[i])
  }

  w90 <- diff(pick(v90)); w95 <- diff(pick(v95)); w99 <- diff(pick(v99))
  expect_true(w99 > w95)
  expect_true(w95 > w90)

  # Bounds move outward monotonically with confidence level
  expect_true(pick(v99)["lower"] <= pick(v95)["lower"])
  expect_true(pick(v95)["lower"] <= pick(v90)["lower"])
  expect_true(pick(v90)["upper"] <= pick(v95)["upper"])
  expect_true(pick(v95)["upper"] <= pick(v99)["upper"])

  # Default must remain 95%: identical to explicit conf_level = 0.95
  vdef <- facet::extract_vc(fit, ci_method = "profile")
  expect_identical(pick(vdef), pick(v95))
})

test_that("extract_vc.brmsfit honors conf_level (BUG-3)", {
  skip_if_not_installed("brms")
  skip_on_cran()

  set.seed(43)
  n_person <- 15
  n_item <- 6
  dat <- expand.grid(item = factor(seq_len(n_item)), person = factor(seq_len(n_person)))
  dat$y <- 10 +
    rnorm(n_person, sd = 2)[dat$person] +
    rnorm(n_item, sd = 1)[dat$item] +
    rnorm(nrow(dat), sd = 0.5)

  fit <- brms::brm(
    y ~ 1 + (1 | person) + (1 | item),
    data = dat,
    chains = 1,
    iter = 400,
    refresh = 0,
    silent = 2
  )

  v90 <- facet::extract_vc(fit, conf_level = 0.90)
  v99 <- facet::extract_vc(fit, conf_level = 0.99)

  pick <- function(vc) {
    i <- which(vc$type == "residual")
    c(lower = vc$lower[i], upper = vc$upper[i])
  }

  w90 <- diff(pick(v90)); w99 <- diff(pick(v99))
  expect_true(w99 > w90)
  expect_true(pick(v99)["lower"] < pick(v90)["lower"])
  expect_true(pick(v90)["upper"] < pick(v99)["upper"])
})

test_that("internal draw helpers use conf_level quantiles (BUG-3)", {
  draws <- stats::rnorm(5000, mean = log(2), sd = 0.01)  # sigma draws; var ~ 4
  dm <- posterior::draws_matrix(sigma = draws)

  r99 <- facet:::extract_single_variance_from_draws(
    draws = dm,
    grp = "residual__",
    resp = "response",
    type = "residual",
    random_summary = NULL,
    spec_pars = NULL,
    is_mv = FALSE,
    conf_level = 0.99
  )
  r80 <- facet:::extract_single_variance_from_draws(
    draws = dm,
    grp = "residual__",
    resp = "response",
    type = "residual",
    random_summary = NULL,
    spec_pars = NULL,
    is_mv = FALSE,
    conf_level = 0.80
  )

  expect_true((r99$upper - r99$lower) > (r80$upper - r80$lower))
  expect_equal(r99$estimate, r80$estimate)
})
