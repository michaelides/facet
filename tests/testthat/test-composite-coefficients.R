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
