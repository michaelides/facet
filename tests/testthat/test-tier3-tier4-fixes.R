# Fast regression tests for Tier 3 & Tier 4 fixes (no Stan/brms compilation)

test_that("extract_grand_mean works for univariate and multivariate gstudy objects", {
  skip_if_not_installed("lme4")
  data(brennan)

  g_lme <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
                  data = brennan, estimator = "lme4")
  g_aov <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
                  data = brennan, estimator = "aov")

  expect_equal(as.numeric(extract_grand_mean(g_lme)), mean(brennan$Score), tolerance = 1e-4)
  expect_equal(as.numeric(extract_grand_mean(g_aov)), mean(brennan$Score), tolerance = 1e-10)

  set.seed(11)
  df_mv <- expand.grid(person = factor(1:15), item = factor(1:4))
  df_mv$y1 <- 10 + rnorm(nrow(df_mv))
  df_mv$y2 <- 20 + rnorm(nrow(df_mv))
  g_mv <- gstudy(mvbind(y1, y2) ~ (1 | person) + (1 | item), data = df_mv, estimator = "aov")
  gm_mv <- extract_grand_mean(g_mv)
  expect_named(gm_mv, c("y1", "y2"))
  expect_equal(gm_mv$y1, mean(df_mv$y1), tolerance = 1e-10)
  expect_equal(gm_mv$y2, mean(df_mv$y2), tolerance = 1e-10)
})

test_that("plot_ranef facets multi-facet which, sorts within panels, and handles mgstudy", {
  skip_if_not_installed("lme4")
  skip_if_not_installed("ggplot2")

  # Shared numeric level labels ("1", "2", "3") across both facets
  set.seed(77)
  df <- expand.grid(A = factor(1:4), B = factor(1:4), rep = 1:3)
  eff_A <- c(-3, 2, -1, 4)
  eff_B <- c(5, -4, 3, -2)
  df$y <- eff_A[df$A] + eff_B[df$B] + rnorm(nrow(df), 0, 0.2)
  g <- suppressWarnings(gstudy(y ~ (1 | A) + (1 | B), data = df, estimator = "lme4"))

  # Multi-facet `which` must still facet by panel instead of overlaying
  p_both <- plot_ranef(g, which = c("A", "B"), sort = TRUE)
  expect_s3_class(p_both, "ggplot")
  expect_true("FacetWrap" %in% class(p_both$facet))

  # Within each panel, factor level ordering must increase monotonically with estimate
  pd <- p_both$data
  for (f in c("A", "B")) {
    sub_pd <- pd[pd$facet == f, ]
    sub_pd <- sub_pd[order(as.integer(sub_pd$level_key)), ]
    expect_true(all(diff(sub_pd$estimate) >= -1e-12))
  }

  # Single-facet `which` produces a single panel with subtitle and no FacetWrap
  p_one <- plot_ranef(g, which = "A")
  expect_s3_class(p_one, "ggplot")
  expect_false("FacetWrap" %in% class(p_one$facet))
  expect_match(p_one$labels$subtitle, "Facet: A")

  # plot_ranef.mgstudy dispatches cleanly (aov returns invisible NULL with message)
  df_mv <- expand.grid(person = factor(1:10), item = factor(1:4))
  df_mv$y1 <- rnorm(nrow(df_mv))
  df_mv$y2 <- rnorm(nrow(df_mv))
  g_mv_aov <- gstudy(mvbind(y1, y2) ~ (1 | person) + (1 | item), data = df_mv, estimator = "aov")
  expect_message(res_aov <- plot_ranef(g_mv_aov), "method of moments")
  expect_null(res_aov)

  # plot_ranef.mgstudy works on mocked multivariate brmsfit
  re_arr <- array(
    rnorm(50 * 4 * 2),
    dim = c(50, 4, 2),
    dimnames = list(NULL, paste0("p", 1:4), c("y1_Intercept", "y2_Intercept"))
  )
  fake_mg <- structure(list(
    estimator = "brms",
    model = structure(list(), class = "brmsfit")
  ), class = "mgstudy")
  p_mg <- testthat::with_mocked_bindings(
    plot_ranef(fake_mg),
    ranef = function(object, summary = FALSE, ...) list(person = re_arr),
    .package = "brms"
  )
  expect_s3_class(p_mg, "ggplot")
  expect_true("FacetWrap" %in% class(p_mg$facet))
  expect_equal(length(unique(p_mg$data$panel)), 2L)
})

test_that("glance.dstudy handles omitted n, Composite rows, and sweeps cleanly", {
  skip_if_not_installed("lme4")
  data(brennan)
  g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
              data = brennan, estimator = "lme4")

  # Univariate omitted-n (has unscaled + scaled rows) returns 1-row scaled glance
  d_def <- suppressMessages(dstudy(g))
  gl_def <- glance(d_def)
  expect_s3_class(gl_def, "tbl_df")
  expect_equal(nrow(gl_def), 1L)
  scaled_g <- round(d_def$coefficients$g[d_def$coefficients$estimate == "scaled"], 4)
  expect_equal(gl_def$g, scaled_g, tolerance = 1e-12)

  # Univariate sweep returns one row per sweep configuration without crashing
  d_sw <- dstudy(g, n = list(Task = c(2, 3, 4), Rater = 4))
  gl_sw <- glance(d_sw)
  expect_s3_class(gl_sw, "tbl_df")
  expect_equal(nrow(gl_sw), 3L)
  expect_true(all(c("Task", "g", "phi", "var_unscaled_Person") %in% names(gl_sw)))
  expect_equal(gl_sw$g, round(d_sw$coefficients$g, 4), tolerance = 1e-12)

  # Multivariate single-design excludes Composite from g/phi list-columns
  set.seed(22)
  df_mv <- expand.grid(person = factor(1:15), item = factor(1:5))
  pe <- rnorm(15, 0, 2)
  df_mv$A <- pe[df_mv$person] + rnorm(nrow(df_mv))
  df_mv$B <- 0.7 * pe[df_mv$person] + rnorm(nrow(df_mv))
  g_mv <- suppressWarnings(gstudy(mvbind(A, B) ~ (1 | p | person) + (1 | item),
                                  data = df_mv, estimator = "aov"))
  d_mv <- suppressWarnings(dstudy(g_mv, n = list(item = 5)))
  gl_mv <- glance(d_mv)
  expect_false("Composite" %in% names(gl_mv$g[[1]]))
  expect_equal(names(gl_mv$g[[1]]), c("A", "B"))
  expect_equal(names(gl_mv$phi[[1]]), c("A", "B"))

  # Multivariate sweep stores per-dimension vectors without overwriting
  d_mv_sw <- suppressWarnings(dstudy(g_mv, n = list(item = c(2, 5, 10))))
  gl_mv_sw <- glance(d_mv_sw)
  expect_equal(names(gl_mv_sw$g[[1]]), c("A", "B"))
  expect_length(gl_mv_sw$g[[1]]$A, 3L)
  expect_length(gl_mv_sw$phi[[1]]$B, 3L)
})

test_that("plot.dstudy handles non-sweep multivariate designs, omitted n, and coefficient filter", {
  skip_if_not_installed("ggplot2")
  set.seed(33)
  df_mv <- expand.grid(person = factor(1:15), item = factor(1:5))
  pe <- rnorm(15, 0, 2)
  df_mv$A <- pe[df_mv$person] + rnorm(nrow(df_mv))
  df_mv$B <- 0.7 * pe[df_mv$person] + rnorm(nrow(df_mv))
  g_mv <- suppressWarnings(gstudy(mvbind(A, B) ~ (1 | p | person) + (1 | item),
                                  data = df_mv, estimator = "aov"))
  d_mv <- suppressWarnings(dstudy(g_mv, n = list(item = 5)))

  p_both <- plot(d_mv, type = "coefficients", coefficient = "both")
  expect_s3_class(p_both, "ggplot")
  expect_true(all(c("A", "B", "Composite") %in% as.character(p_both$data$dim)))
  expect_equal(nrow(p_both$data), 6L)

  p_g <- plot(d_mv, type = "coefficients", coefficient = "g")
  expect_equal(nrow(p_g$data), 3L)
  expect_equal(unique(as.character(p_g$data$coefficient_type)), "G (Relative)")

  # Univariate omitted-n plots scaled values and respects coefficient = "phi"
  data(brennan)
  g_uni <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
                  data = brennan, estimator = "lme4")
  d_uni_def <- suppressMessages(dstudy(g_uni))
  p_phi <- plot(d_uni_def, type = "coefficients", coefficient = "phi")
  expect_equal(nrow(p_phi$data), 1L)
  expect_equal(p_phi$data$value,
               d_uni_def$coefficients$phi[d_uni_def$coefficients$estimate == "scaled"],
               tolerance = 1e-10)
})

test_that("summary.dstudy shows n_tibble and applies digits; summary.aovfit handles multivariate", {
  set.seed(44)
  df_mv <- expand.grid(person = factor(1:15), item = factor(1:5))
  pe <- rnorm(15, 0, 2)
  df_mv$A <- pe[df_mv$person] + rnorm(nrow(df_mv))
  df_mv$B <- 0.6 * pe[df_mv$person] + rnorm(nrow(df_mv))
  g_mv <- suppressWarnings(gstudy(mvbind(A, B) ~ (1 | p | person) + (1 | item),
                                  data = df_mv, estimator = "aov"))

  # summary.aovfit multivariate includes Responses and dim column
  out_aov <- paste(capture.output(summary(g_mv$model)), collapse = "\n")
  expect_match(out_aov, "Responses: A, B")
  expect_match(out_aov, "\\bdim\\b")

  # summary.dstudy displays n_tibble and respects digits = 2
  n_tbl <- tibble::tibble(dim = c("A", "B"), facet = c("item", "item"), n = c(4, 8))
  d_mv <- suppressWarnings(dstudy(g_mv, n = n_tbl))
  out_sum <- paste(capture.output(summary(d_mv, digits = 2)), collapse = "\n")
  expect_match(out_sum, "Sample Sizes \\(per dimension\\):")
  expect_match(out_sum, "A: item = 4")
  expect_match(out_sum, "B: item = 8")
  expect_false(grepl("\\d+\\.\\d{4}", out_sum))
})
