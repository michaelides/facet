# Regression tests for BUG-1 / BUG-2 (todo_bugs_fixing.md):
# Covariance draws are keyed by strings "<dimA>_<dimB>" whose order follows
# the dimensions vector (extract_covariance_draws), while some consumers used
# alphabetical pmin/pmax keys and strsplit("_") lookups. resolve_cov_draws()
# resolves the pair regardless of key ordering or "_" inside dimension names.

test_that("resolve_cov_draws finds pairs in either key order", {
  cov_list <- list(Reading_Math = 1:4)

  expect_equal(facet:::resolve_cov_draws(cov_list, "Reading", "Math"), 1:4)
  expect_equal(facet:::resolve_cov_draws(cov_list, "Math", "Reading"), 1:4)
})

test_that("resolve_cov_draws handles underscores inside dimension names", {
  cov_list <- list(self_est_ability = 5:8)

  expect_equal(facet:::resolve_cov_draws(cov_list, "self_est", "ability"), 5:8)
  expect_equal(facet:::resolve_cov_draws(cov_list, "ability", "self_est"), 5:8)
})

test_that("resolve_cov_draws returns NULL for absent pairs and empty input", {
  cov_list <- list(A_B = 1:3)

  expect_null(facet:::resolve_cov_draws(cov_list, "A", "C"))
  expect_null(facet:::resolve_cov_draws(NULL, "A", "B"))
  expect_null(facet:::resolve_cov_draws(list(), "A", "B"))
})

test_that("composite variance includes covariance when dimensions are not alphabetical (BUG-1)", {
  # Producer emits keys in vector order: paste0(dimensions[j], "_", dimensions[i])
  # With dimensions = c("Reading", "Math"), the key is "Reading_Math".
  # Consumers previously looked up "Math_Reading" and silently dropped the term.
  n_draws <- 5L
  vc_draws <- list(
    Reading = list(Person = rep(16, n_draws), Residual = rep(4, n_draws)),
    Math    = list(Person = rep(25, n_draws), Residual = rep(9, n_draws))
  )
  cov_draws <- list(
    residual = list(Reading_Math = rep(3, n_draws)),
    random_effect = list(Person = list(Reading_Math = rep(6, n_draws)))
  )

  comp <- facet:::calculate_composite_variance_draws(
    vc_draws, cov_draws,
    weights = c(Reading = 1, Math = 1)
  )

  # Person: 16 + 25 + 2*6 = 53 ; Residual: 4 + 9 + 2*3 = 19
  expect_equal(comp$Person, rep(53, n_draws))
  expect_equal(comp$Residual, rep(19, n_draws))
})

test_that("composite variance includes covariance when key order is reversed (BUG-1)", {
  n_draws <- 3L
  vc_draws <- list(
    B = list(Person = rep(10, n_draws)),
    A = list(Person = rep(20, n_draws))
  )
  # Producer with dimensions c("B","A") emits key "A_B"? No:
  # j < i in vector positions -> paste0(dimensions[1], "_", dimensions[2]) = "B_A"
  cov_draws <- list(
    random_effect = list(Person = list(B_A = rep(5, n_draws)))
  )

  comp <- facet:::calculate_composite_variance_draws(
    vc_draws, cov_draws,
    weights = c(B = 1, A = 1)
  )

  # 10 + 20 + 2*5 = 40
  expect_equal(comp$Person, rep(40, n_draws))
})

test_that("composite variance handles underscored dimension names (BUG-2)", {
  n_draws <- 4L
  vc_draws <- list(
    self_est = list(Person = rep(9, n_draws), Residual = rep(1, n_draws)),
    ability  = list(Person = rep(16, n_draws), Residual = rep(4, n_draws))
  )
  cov_draws <- list(
    residual = list(self_est_ability = rep(2, n_draws)),
    random_effect = list(Person = list(self_est_ability = rep(3, n_draws)))
  )

  comp <- facet:::calculate_composite_variance_draws(
    vc_draws, cov_draws,
    weights = c(self_est = 1, ability = 1)
  )

  # Person: 9 + 16 + 2*3 = 31 ; Residual: 1 + 4 + 2*2 = 9
  expect_equal(comp$Person, rep(31, n_draws))
  expect_equal(comp$Residual, rep(9, n_draws))
})

test_that("composite variance without matching covariances falls back to variances only", {
  n_draws <- 3L
  vc_draws <- list(
    A = list(Person = rep(10, n_draws)),
    B = list(Person = rep(20, n_draws))
  )
  cov_draws <- list(
    residual = list(),
    random_effect = list(Person = list(C_D = rep(99, n_draws)))  # unrelated pair
  )

  comp <- facet:::calculate_composite_variance_draws(
    vc_draws, cov_draws,
    weights = c(A = 1, B = 1)
  )

  expect_equal(comp$Person, rep(30, n_draws))
})

# =============================================================================
# P1-D (R2-P1-4): the aov path reported correlations but never covariances, so
# composite g/phi treated every dimension pair as independent. Two halves:
# covariances must be derived from the stored components, and multivariate aov
# fits must estimate residual correlations by default (parity with brms, which
# sets rescor = TRUE for mvbind models).
# =============================================================================

build_p1d_fixture <- function() {
  set.seed(1)
  np <- 40
  pe <- rnorm(np, 0, 2)
  e <- rnorm(np * 4, 0, 1)
  d <- data.frame(
    person = factor(rep(seq_len(np), each = 4)),
    item = factor(rep(1:4, np))
  )
  d$A <- pe[as.integer(d$person)] + e + rnorm(np * 4, 0, 0.5)
  d$B <- 0.6 * pe[as.integer(d$person)] + 0.8 * e + rnorm(np * 4, 0, 0.5)
  d
}

# Composite g and phi computed directly from the stored components and
# correlations, with covariances scaled by the same D-study divisor as the
# variances they accompany.
reference_composite <- function(g, n_item, w = c(A = 0.5, B = 0.5)) {
  vc <- g$variance_components
  gv <- function(dm, comp) vc$var[vc$dim == dm & vc$component == comp][1]
  pair <- function(comp, r) r * sqrt(gv("A", comp) * gv("B", comp))

  r_res <- g$correlations$residual_cor$estimate
  r_per <- if (!is.null(g$correlations$random_effect_cor$person)) {
    g$correlations$random_effect_cor$person$estimate
  } else {
    0
  }
  if (length(r_res) == 0) r_res <- 0

  S_person <- matrix(c(gv("A", "person"), pair("person", r_per),
                       pair("person", r_per), gv("B", "person")), 2)
  S_res <- matrix(c(gv("A", "Residual"), pair("Residual", r_res),
                    pair("Residual", r_res), gv("B", "Residual")), 2) / n_item
  S_item <- matrix(c(gv("A", "item"), 0, 0, gv("B", "item")), 2) / n_item

  wv <- as.numeric(w)
  tau <- as.numeric(t(wv) %*% S_person %*% wv)
  rel <- as.numeric(t(wv) %*% S_res %*% wv)
  abs_err <- rel + as.numeric(t(wv) %*% S_item %*% wv)
  list(g = tau / (tau + rel), phi = tau / (tau + abs_err))
}

test_that("aov multivariate fits derive dimension covariances from correlations (P1-D)", {
  d <- build_p1d_fixture()
  g <- suppressWarnings(gstudy(
    mvbind(A, B) ~ (1 | p | person) + (1 | item) + set_rescor(TRUE),
    data = d, estimator = "aov"
  ))

  expect_false(is.null(g$correlations$residual_cov))
  expect_false(is.null(g$correlations$random_effect_cov$person))
  expect_false(is.null(g$correlations$residual_cov_matrix))
  expect_false(is.null(g$correlations$random_effect_cov_matrix$person))

  vc <- g$variance_components
  gv <- function(dm, comp) vc$var[vc$dim == dm & vc$component == comp][1]

  # cov = r * sd1 * sd2, taken from the stored (full-precision) components
  expect_equal(
    g$correlations$residual_cov$estimate[1],
    g$correlations$residual_cor$estimate[1] *
      sqrt(gv("A", "Residual") * gv("B", "Residual")),
    tolerance = 1e-10
  )
  expect_equal(
    g$correlations$random_effect_cov$person$estimate[1],
    g$correlations$random_effect_cor$person$estimate[1] *
      sqrt(gv("A", "person") * gv("B", "person")),
    tolerance = 1e-10
  )

  # Delta-method uncertainty is carried through, and print() needs these columns
  expect_true(all(c("se", "lower", "upper") %in% names(g$correlations$residual_cov)))
  expect_true(all(is.finite(g$correlations$residual_cov$se)))

  m <- g$correlations$residual_cov_matrix
  expect_true(isSymmetric(m))
  expect_equal(diag(m), c(A = gv("A", "Residual"), B = gv("B", "Residual")),
               tolerance = 1e-10)

  expect_silent(invisible(capture.output(print(g))))
})

test_that("composite coefficients use the dimension covariances (P1-D)", {
  d <- build_p1d_fixture()
  g <- suppressWarnings(gstudy(
    mvbind(A, B) ~ (1 | p | person) + (1 | item) + set_rescor(TRUE),
    data = d, estimator = "aov"
  ))
  ds <- suppressWarnings(dstudy(g, n = list(person = 40, item = 4),
                                weights = c(A = 1, B = 1)))

  ref <- reference_composite(g, n_item = 4)
  comp <- ds$coefficients[ds$coefficients$dim == "Composite", ]

  expect_equal(comp$g[1], ref$g, tolerance = 1e-6)
  expect_equal(comp$phi[1], ref$phi, tolerance = 1e-6)

  # Both correlations here are positive and the universe-score covariance
  # dominates, so the composite must sit above the independence value.
  expect_gt(comp$g[1], 0.89)
})

test_that("multivariate aov estimates residual correlations by default (P1-D)", {
  d <- build_p1d_fixture()

  # No set_rescor() in the formula: brms would default rescor = TRUE, and the
  # aov path now matches instead of silently assuming independence.
  g <- suppressWarnings(gstudy(mvbind(A, B) ~ (1 | person) + (1 | item),
                               data = d, estimator = "aov"))
  expect_false(is.null(g$correlations))
  expect_false(is.null(g$correlations$residual_cov))
  expect_gt(abs(g$correlations$residual_cor$estimate[1]), 0.3)

  ds <- suppressWarnings(dstudy(g, n = list(person = 40, item = 4),
                                weights = c(A = 1, B = 1)))
  comp <- ds$coefficients[ds$coefficients$dim == "Composite", ]
  expect_equal(comp$g[1], reference_composite(g, n_item = 4)$g, tolerance = 1e-6)

  # Random-effect covariances stay opt-in via (1 | p | facet), as in brms
  expect_null(g$correlations$random_effect_cov)
})

test_that("set_rescor(FALSE) suppresses covariances and warns once (P1-D)", {
  d <- build_p1d_fixture()
  g <- suppressWarnings(gstudy(
    mvbind(A, B) ~ (1 | person) + (1 | item) + set_rescor(FALSE),
    data = d, estimator = "aov"
  ))
  expect_true(is.null(g$correlations) || is.null(g$correlations$residual_cov))

  # The warning fires at most once per session; clear the latch first
  old_opt <- options(facet.warned_composite_independence = NULL)
  on.exit(options(old_opt), add = TRUE)
  expect_warning(
    dstudy(g, n = list(person = 40, item = 4), weights = c(A = 1, B = 1)),
    "treat the dimensions as independent"
  )
})

test_that("covariances are scaled by the same D-study divisor as the variances (P1-D)", {
  # The diagonal of a D-study component matrix is already divided by n; the
  # covariance comes from the unscaled G-study correlations and must be divided
  # to match, otherwise composite error variance is inflated by that divisor.
  vc <- tibble::tibble(
    component = rep("Residual", 2),
    dim = c("A", "B"),
    var = c(1, 4) / 4,
    var_unscaled = c(1, 4),
    var_scaled = c(1, 4) / 4
  )
  correlations <- list(residual_cov = tibble::tibble(
    dim1 = "A", dim2 = "B", estimate = 2, se = NA_real_,
    lower = NA_real_, upper = NA_real_
  ))

  m <- facet:::build_component_covariance_matrix(vc, "Residual", c("A", "B"), correlations)
  expect_equal(diag(m), c(A = 0.25, B = 1))
  expect_equal(unname(m[1, 2]), 0.5)   # 2 / 4, not 2
})

# =============================================================================
# P1-E (R2-P1-5): an explicit error= spec assigned the same component set to
# both relative and absolute error, making g identical to phi.
# =============================================================================

test_that("explicit error= keeps relative and absolute error distinct (P1-E)", {
  cls <- facet:::classify_error_components(
    components = c("person", "item", "Residual"),
    universe_spec = "person",
    error_spec = c("item", "Residual")
  )

  # 'item' is a main effect that does not interact with the object of
  # measurement: absolute error only.
  expect_equal(cls$is_relative_error, c(FALSE, FALSE, TRUE))
  expect_equal(cls$is_absolute_error, c(FALSE, TRUE, TRUE))
  expect_true(cls$error_spec_used)
})

test_that("explicit error= gives the same g as the default spec (P1-E)", {
  set.seed(4)
  np <- 30
  ni <- 5
  pe <- rnorm(np, 0, 2)
  ie <- rnorm(ni, 0, 1)
  d <- expand.grid(person = factor(seq_len(np)), item = factor(seq_len(ni)))
  d$y <- pe[as.integer(d$person)] + ie[as.integer(d$item)] + rnorm(nrow(d), 0, 1)

  g <- gstudy(y ~ (1 | person) + (1 | item), data = d, estimator = "aov")
  default_spec <- dstudy(g, n = list(item = ni))$coefficients
  explicit <- dstudy(g, n = list(item = ni), error = c("item", "Residual"))$coefficients

  # Naming the same components explicitly must not change the coefficients
  expect_equal(explicit$g, default_spec$g, tolerance = 1e-10)
  expect_equal(explicit$phi, default_spec$phi, tolerance = 1e-10)
  expect_gt(explicit$g, explicit$phi)
})
