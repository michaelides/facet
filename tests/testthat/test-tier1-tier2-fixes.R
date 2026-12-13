# Regression tests for Tier 1 and Tier 2 correctness, estimator, and API fixes

# =============================================================================
# Tier 1.1: Nested-facet D-study scaling (ancestor closure + per-group n)
# =============================================================================

test_that("brennan nested scaling matches Brennan (2001) across formulas and estimators", {
  skip_if_not_installed("lme4")
  data(brennan)

  g_lme4_short <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task), data = brennan)
  g_lme4_nest  <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater:Task) + (1 | Person:Task), data = brennan)
  g_aov_short  <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task), data = brennan, estimator = "aov")

  d_lme4_short <- dstudy(g_lme4_short, n = list(Task = 3, Rater = 4))
  d_lme4_nest  <- dstudy(g_lme4_nest,  n = list(Task = 3, Rater = 4))
  d_lme4_auto  <- suppressMessages(dstudy(g_lme4_short))
  d_aov_short  <- dstudy(g_aov_short,  n = list(Task = 3, Rater = 4))

  # Short (1 | Rater) and explicit (1 | Rater:Task) produce identical D-study results
  expect_equal(d_lme4_short$coefficients$g, d_lme4_nest$coefficients$g, tolerance = 1e-10)
  expect_equal(d_lme4_short$coefficients$phi, d_lme4_nest$coefficients$phi, tolerance = 1e-10)
  expect_equal(d_lme4_short$coefficients$g, 0.5514, tolerance = 5e-4)
  expect_equal(d_lme4_short$coefficients$phi, 0.4636, tolerance = 5e-4)
  expect_equal(d_aov_short$coefficients$g, 0.5514, tolerance = 5e-4)
  expect_equal(d_aov_short$coefficients$phi, 0.4637, tolerance = 5e-4)

  # Auto-extracted default n uses per-nesting-unit harmonic mean (Rater = 4, not 12)
  expect_equal(d_lme4_auto$n$Rater, 4)
  scaled_auto <- d_lme4_auto$coefficients[d_lme4_auto$coefficients$estimate == "scaled", ]
  expect_equal(scaled_auto$g, d_lme4_short$coefficients$g, tolerance = 1e-10)
  expect_equal(scaled_auto$phi, d_lme4_short$coefficients$phi, tolerance = 1e-10)
})

test_that("expand_nested_facets handles 3-level nesting and does not expand nested objects", {
  nested_3 <- list(
    item_in_subtest = list(nested_facet = "item", nesting_facet = "subtest", harmonic_mean_per_group = 5),
    subtest_in_domain = list(nested_facet = "subtest", nesting_facet = "domain", harmonic_mean_per_group = 3),
    item_in_domain = list(nested_facet = "item", nesting_facet = "domain", harmonic_mean_per_group = 15)
  )
  expect_setequal(facet:::expand_nested_facets("item", nested_3), c("item", "subtest", "domain"))

  # Immediate parent harmonic mean is chosen for default n (5 items per subtest, not 15 per domain)
  n_def <- facet:::apply_nested_default_n(list(person = 20, domain = 2, subtest = 6, item = 30), nested_3)
  expect_equal(n_def$domain, 2)
  expect_equal(n_def$subtest, 3)
  expect_equal(n_def$item, 5)

  # Nested object (person nested in school) does NOT pull school into person:item divisor
  nested_obj <- list(person_in_school = list(nested_facet = "person", nesting_facet = "school"))
  sf <- facet:::compute_scale_factor_from_facets(
    c("person", "item"),
    n = list(school = 5, item = 10),
    object_spec = "person",
    nested_info = nested_obj
  )
  expect_equal(sf, 10)
})

test_that("parse_residual_facets handles NA values, 1-level facets, and nested override", {
  df <- data.frame(
    y = rnorm(24),
    p = factor(rep(1:4, each = 6)),
    i = factor(rep(1:6, 4)),
    const = factor(rep(1, 24))
  )
  df$i[1] <- NA
  f <- y ~ (1 | p) + (1 | i) + (1 | const)
  res <- facet:::parse_residual_facets(f, df)
  # 1-level facet 'const' must not be falsely flagged as a nesting parent
  expect_equal(res, "p:i:const")

  # User nested override is respected
  res_override <- facet:::parse_residual_facets(y ~ (1 | p) + (1 | i), df, nested = list(i = "p"))
  expect_equal(res_override, "i")
})

test_that("override_nesting_detection preserves 3-level chains and removes exact reverse", {
  detected <- list(
    subtest_in_domain = list(nested_facet = "subtest", nesting_facet = "domain"),
    subtest_in_item = list(nested_facet = "subtest", nesting_facet = "item")
  )
  out <- facet:::override_nesting_detection(detected, list(item = "subtest"), c("item", "subtest", "domain"))
  expect_true("item_in_subtest" %in% names(out))
  expect_true("subtest_in_domain" %in% names(out))
  expect_false("subtest_in_item" %in% names(out))
})

# =============================================================================
# Tier 1.2 & 1.3 & Tier 2: aov factor coercion, polarization MoM, bf(mvbind),
# nested forwarding, Satterthwaite df, conf_level
# =============================================================================

test_that("aov coerces numeric/integer facets to factor and matches factor aov and lme4", {
  skip_if_not_installed("lme4")
  set.seed(101)
  df_int <- expand.grid(person = 1:15, item = 1:6)
  df_int$score <- rnorm(15)[df_int$person] * 2 + rnorm(6)[df_int$item] + rnorm(nrow(df_int), 0, 0.8)
  df_fac <- transform(df_int, person = factor(person), item = factor(item))

  g_int <- gstudy(score ~ (1 | person) + (1 | item), df_int, estimator = "aov")
  g_fac <- gstudy(score ~ (1 | person) + (1 | item), df_fac, estimator = "aov")
  g_reml <- gstudy(score ~ (1 | person) + (1 | item), df_fac, estimator = "lme4")

  expect_equal(g_int$variance_components$var, g_fac$variance_components$var, tolerance = 1e-12)
  expect_equal(g_int$variance_components$var, g_reml$variance_components$var, tolerance = 1e-5)
})

test_that("multivariate aov recovers unbiased polarization MoM covariances and supports bf(mvbind())", {
  set.seed(202)
  np <- 80
  ni <- 5
  u1 <- rnorm(np, 0, 1.0)
  u2 <- 0.9 * u1 + sqrt(1 - 0.9^2) * rnorm(np, 0, 1.0)
  v1 <- rnorm(ni, 0, 0.5)
  v2 <- rnorm(ni, 0, 0.5)
  e1 <- rnorm(np * ni, 0, sqrt(2))
  e2 <- 0.6 * e1 + sqrt(1 - 0.6^2) * rnorm(np * ni, 0, sqrt(2))

  df <- data.frame(person = rep(1:np, each = ni), item = rep(1:ni, times = np))
  df$y1 <- u1[df$person] + v1[df$item] + e1
  df$y2 <- u2[df$person] + v2[df$item] + e2

  # Works with bf(mvbind(...)) + set_rescor(TRUE) and integer facets
  f_bf <- brms::bf(brms::mvbind(y1, y2) ~ (1 | p | person) + (1 | item)) + brms::set_rescor(TRUE)
  g_mv <- gstudy(f_bf, df, estimator = "aov")

  expect_s3_class(g_mv, "mgstudy")
  # Verify polarization MCP exact formula directly against manual (MS_+ - MS_-) / 4
  df_f <- transform(df, person = factor(person), item = factor(item))
  fit_p <- suppressWarnings(aov(I(y1 + y2) ~ person + item + Error(person + item), df_f))
  fit_m <- suppressWarnings(aov(I(y1 - y2) ~ person + item + Error(person + item), df_f))
  s_p <- summary(fit_p)
  s_m <- summary(fit_m)
  mcp_person <- (s_p[["Error: person"]][[1]]["person", "Mean Sq"] - s_m[["Error: person"]][[1]]["person", "Mean Sq"]) / 4
  mcp_within <- (s_p[["Error: Within"]][[1]]["Residuals", "Mean Sq"] - s_m[["Error: Within"]][[1]]["Residuals", "Mean Sq"]) / 4
  expected_person_cov <- (mcp_person - mcp_within) / ni

  expect_equal(g_mv$correlations$residual_cov$estimate, mcp_within, tolerance = 1e-10)
  expect_equal(g_mv$correlations$random_effect_cov$person$estimate, expected_person_cov, tolerance = 1e-10)
  # Disattenuated random-effect correlation is near true 0.90 (not attenuated ~0.3)
  expect_gt(g_mv$correlations$random_effect_cor$person$estimate, 0.75)

  # extract_covariances_aov preserves exact stored MoM covariances
  cov_ext <- facet:::extract_covariances_aov(g_mv$model)
  expect_equal(cov_ext$random_effect_cov$person$estimate, expected_person_cov, tolerance = 1e-10)
  expect_equal(cov_ext$residual_cov$estimate, mcp_within, tolerance = 1e-10)
})

test_that("extract_random_effect_cor handles mvbrmsformula and ignores double-bar (1 || facet)", {
  f <- brms::bf(brms::mvbind(y1, y2) ~ (1 | p | person) + (1 || item)) + brms::set_rescor(TRUE)
  cors <- facet:::extract_random_effect_cor(f)
  expect_equal(cors, list(person = "p"))
})

test_that("aov honors conf_level and multi-term Satterthwaite approx_df", {
  data(brennan)
  g95 <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
                brennan, estimator = "aov", conf_level = 0.95)
  g80 <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
                brennan, estimator = "aov", conf_level = 0.80)

  w95 <- g95$variance_components$upper[1] - g95$variance_components$lower[1]
  w80 <- g80$variance_components$upper[1] - g80$variance_components$lower[1]
  expect_lt(w80, w95)

  # Task in brennan involves 4 mean squares (df_Task = 2); Satterthwaite df <= df_Task
  task_df <- g95$model$variance_components$approx_df[g95$model$variance_components$component == "Task"]
  expect_lte(task_df, 2.0)
})

test_that("build_facet_name_mapping supports 3-way interactions", {
  anova_res <- list(list(source = "a:b:c", df = 8, ms = 1))
  m <- facet:::build_facet_name_mapping(c("c:a:b"), anova_res)
  expect_equal(m[["a:b:c"]], "c:a:b")
})

# =============================================================================
# Tier 1.4 & 1.5: Multivariate per-dim pct & lme4 CI warning retention
# =============================================================================

test_that("calculate_dstudy_variance computes pct_unscaled and pct_scaled per dimension", {
  vc <- tibble::tibble(
    component = rep(c("person", "item", "Residual"), 2),
    dim = rep(c("A", "B"), each = 3),
    type = rep(c("main", "main", "residual"), 2),
    var = c(4, 2, 4, 1, 3, 6)
  )
  d_vc <- facet:::calculate_dstudy_variance(vc, list(item = 5), object = "person", n_provided = TRUE, residual_is = "person:item")
  sums_unscaled <- tapply(d_vc$pct_unscaled, d_vc$dim, sum)
  sums_scaled <- tapply(d_vc$pct_scaled, d_vc$dim, sum)
  expect_equal(as.numeric(sums_unscaled), c(100, 100), tolerance = 1e-10)
  expect_equal(as.numeric(sums_scaled), c(100, 100), tolerance = 1e-10)
})

test_that("extract_vc_lme4 keeps CIs under confint warnings and isolates lmer/confint dots", {
  skip_if_not_installed("lme4")
  data(brennan)
  g <- suppressWarnings(gstudy(
    Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task),
    data = brennan,
    REML = FALSE,
    ci_method = "profile",
    quiet = TRUE
  ))
  expect_true(all(!is.na(g$variance_components$lower)))
  expect_true(all(!is.na(g$variance_components$upper)))
})

# =============================================================================
# Tier 1.6: latent() non-transposition, brms separators, long-format lookup
# =============================================================================

test_that("latent() does not transpose overlapping labels when ranef stores B:A", {
  skip_if_not_installed("lme4")
  set.seed(303)
  df <- expand.grid(A = factor(1:4), B = factor(1:4), rep = 1:3)
  df$y <- rnorm(nrow(df), 0, 0.3) + ifelse(df$A == "1" & df$B == "2", 20, 0)
  g <- suppressMessages(gstudy(y ~ (1 | A) + (1 | B) + (1 | B:A), data = df))
  lat <- latent(g, universe = c("A", "A:B"))
  expect_gt(lat$latent_B_2[lat$A == "1"], 10)
  expect_lt(abs(lat$latent_B_1[lat$A == "2"]), 3)
})

test_that("latent() resolves brms underscore interaction keys and long-format parameters", {
  # Mock brms ranef structure with underscore interaction keys and long-format dim_var prefix
  arr_p <- array(c(1.0, 2.0, 10.0, 20.0), dim = c(1, 2, 2),
                 dimnames = list(NULL, c("1", "2"), c("SubtestA", "SubtestB")))
  arr_i <- array(c(0.1, 0.2, 0.3, 0.4, 1.1, 1.2, 1.3, 1.4), dim = c(1, 4, 2),
                 dimnames = list(NULL, c("1_1", "1_2", "2_1", "2_2"), c("SubtestA", "SubtestB")))
  re_mock <- list(Person = arr_p, `Task:Person` = arr_i)
  df <- expand.grid(Person = factor(1:2), Task = factor(1:2), Subtest = c("A", "B"))
  x_mock <- structure(list(
    object = "Person",
    dimensions = c("A", "B"),
    dimension_var = "Subtest",
    estimator = "brms",
    data = df
  ), class = "mgstudy")

  lat <- facet:::build_latent_multivariate(x_mock, re_mock, "Person", c("Person", "Person:Task"))
  expect_equal(lat$latent_A, c(1.0, 2.0))
  expect_equal(lat$latent_B, c(10.0, 20.0))
  # Stored order is Task:Person ("1_2" means Task=1, Person=2 -> value 0.2 for A)
  expect_equal(lat$latent_Task_1_A[lat$Person == "2"], 0.2)
  expect_equal(lat$latent_Task_2_A[lat$Person == "1"], 0.3)
})

# =============================================================================
# Tier 1.7: Default rep(1/k, k) weights & scale-consistent multivariate cut_score
# =============================================================================

test_that("default weights are rep(1/k, k), user weights stay unnormalized, and cut_score scales cleanly", {
  set.seed(404)
  df <- expand.grid(person = factor(1:35), item = factor(1:6))
  u1 <- rnorm(35, 0, 2)
  u2 <- 0.7 * u1 + rnorm(35, 0, 1.5)
  v1 <- rnorm(6, 0, 0.6)
  v2 <- rnorm(6, 0, 0.6)
  df$A <- 50 + u1[df$person] + v1[df$item] + rnorm(nrow(df), 0, 1)
  df$B <- 50 + u2[df$person] + v2[df$item] + rnorm(nrow(df), 0, 1)

  g <- gstudy(mvbind(A, B) ~ (1 | p | person) + (1 | item), df, estimator = "aov")

  # Default weights = c(0.5, 0.5)
  d_def <- dstudy(g, n = list(item = 6), cut_score = 50)
  expect_equal(d_def$weights, c(A = 0.5, B = 0.5))
  # Composite rows are present in non-posterior d_vc too
  expect_true("Composite" %in% d_def$variance_components$dim)

  # Unnormalized user weights c(1, 1): scalar cut_score scales with message to 100
  expect_message(
    d_sum <- dstudy(g, n = list(item = 6), weights = c(A = 1, B = 1), cut_score = 50),
    "Scaling scalar cut_score"
  )
  expect_equal(d_sum$weights, c(A = 1, B = 1))
  comp_def <- d_def$coefficients[d_def$coefficients$dim == "Composite", ]
  comp_sum <- d_sum$coefficients[d_sum$coefficients$dim == "Composite", ]
  expect_equal(comp_sum$uni, 4 * comp_def$uni, tolerance = 1e-10)
  expect_equal(comp_sum$phi_cut, comp_def$phi_cut, tolerance = 1e-10)

  # Named vector with explicit Composite
  d_named <- dstudy(g, n = list(item = 6), weights = c(A = 1, B = 1),
                    cut_score = c(A = 50, B = 50, Composite = 100))
  expect_equal(
    d_named$coefficients$phi_cut[d_named$coefficients$dim == "Composite"],
    comp_def$phi_cut,
    tolerance = 1e-10
  )

  # Negative weights without explicit Composite cut_score warn and return NA
  expect_warning(
    d_diff <- dstudy(g, n = list(item = 6), weights = c(A = 1, B = -1), cut_score = 50),
    "negative values"
  )
  expect_true(is.na(d_diff$coefficients$phi_cut[d_diff$coefficients$dim == "Composite"]))

  # Omitted n still populates d$var for aov multivariate D-study
  d_omitted <- suppressMessages(dstudy(g))
  expect_false(is.null(d_omitted$var))
  expect_true("Composite" %in% d_omitted$variance_components$dim)
})

# =============================================================================
# Tier 1.8: Long-format multivariate detection, diagnostics, and grand means
# =============================================================================

test_that("long-format bf(..., sigma ~ 0 + Dim) is detected and routed to brms", {
  f <- brms::bf(Score ~ 0 + Subtest + (0 + Subtest | person_id) + (0 + Subtest | person_id:task_id),
                sigma ~ 0 + Subtest)
  expect_true(facet:::is_multivariate(f))
  expect_equal(facet:::select_estimator(f, "auto"), "brms")
  expect_error(facet:::select_estimator(f, "lme4"), "Long-format")
  expect_error(facet:::select_estimator(f, "aov"), "Long-format")
})

test_that("long-format single variance draws compute Rhat/ESS and extract_grand_mean works", {
  set.seed(505)
  arr <- posterior::as_draws_array(list(
    chain1 = cbind(
      sd_person_id__SubtestA = abs(rnorm(40, 1, 0.1)),
      b_sigma_SubtestA = rnorm(40, 0, 0.05)
    ),
    chain2 = cbind(
      sd_person_id__SubtestA = abs(rnorm(40, 1, 0.1)),
      b_sigma_SubtestA = rnorm(40, 0, 0.05)
    )
  ))
  dm <- posterior::as_draws_matrix(arr)

  r_re <- facet:::extract_single_variance_from_draws_long_format(
    dm, "person_id", "SubtestA", "main", NULL, NULL, TRUE, FALSE, 0.95, NULL, arr
  )
  r_sig <- facet:::extract_single_variance_from_draws_long_format(
    dm, "residual__", "SubtestA", "residual", NULL, NULL, TRUE, TRUE, 0.95, NULL, arr
  )
  expect_true(is.finite(r_re$Rhat) && is.finite(r_re$Bulk_ESS) && is.finite(r_re$Tail_ESS))
  expect_true(is.finite(r_sig$Rhat) && is.finite(r_sig$Bulk_ESS) && is.finite(r_sig$Tail_ESS))

  f <- brms::bf(Score ~ 0 + Subtest + (0 + Subtest | person_id), sigma ~ 0 + Subtest)
  df <- data.frame(Score = c(10, 14, 20, 26), Subtest = c("A", "A", "B", "B"), person_id = factor(c(1, 2, 1, 2)))
  mg <- structure(list(
    model = structure(list(), class = "brmsfit"),
    estimator = "brms",
    dimensions = c("A", "B"),
    long_format_multivariate = TRUE,
    dimension_var = "Subtest",
    formula = f,
    data = df
  ), class = "mgstudy")
  gm <- extract_grand_mean(mg)
  expect_equal(gm$A, 12)
  expect_equal(gm$B, 23)
})

# =============================================================================
# Tier 2: VarCorr/ranef non-masking, aov ranef, HMC diagnostics, prmse/viable
# =============================================================================

test_that("VarCorr and ranef re-export lme4/brms generics without masking and fix aov interactions", {
  skip_if_not_installed("lme4")
  expect_identical(facet::VarCorr, lme4::VarCorr)
  expect_identical(facet::ranef, lme4::ranef)

  data(brennan)
  g_lme4 <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task), brennan)
  g_aov <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task), brennan, estimator = "aov")

  expect_true("Person" %in% names(VarCorr(g_lme4$model)))
  expect_true("Person" %in% names(ranef(g_lme4$model)))

  re_aov <- ranef(g_aov)
  expect_true("Rater" %in% names(re_aov))
  # Person:Task interaction has Person and Task main effects subtracted (zero mean)
  expect_lt(abs(mean(re_aov[["Person:Task"]])), 1e-10)
})

test_that("identify_error_components delegates to classify_error_components with aggregation", {
  skip_if_not_installed("lme4")
  data(brennan)
  g <- gstudy(Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task), brennan)
  d <- dstudy(g, n = list(Task = 3, Rater = 4), aggregation = "Task")
  ec <- facet:::identify_error_components(
    d$variance_components, d$universe, d$error, d$residual_composition, aggregation = d$aggregation
  )
  expect_false("Task" %in% ec$absolute)
  expect_true("Person:Task" %in% ec$relative)
})

test_that("check_estimation_issues warns on divergences, low E-BFMI, and advises max_treedepth", {
  g_mock <- structure(list(
    estimator = "brms",
    model = structure(list(), class = "brmsfit"),
    estimation_issues = list(
      divergent_transitions = TRUE,
      divergent_count = 3L,
      treedepth_exceeded = TRUE,
      treedepth_count = 5L,
      max_treedepth = 10L,
      low_ebfmi = TRUE,
      low_ebfmi_chains = 1L,
      min_ebfmi = 0.12
    )
  ), class = "gstudy")

  msgs <- character()
  withCallingHandlers(
    facet:::check_estimation_issues(g_mock),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("divergent transition", msgs, ignore.case = TRUE)))
  expect_true(any(grepl("max_treedepth", msgs, fixed = TRUE)))
  expect_false(any(grepl("treedepth.*adapt_delta", msgs, ignore.case = TRUE)))
  expect_true(any(grepl("E-BFMI", msgs, fixed = TRUE)))
})

test_that("prmse computes prmse_mv for aov, honors flags with weights, handles singular matrices, and has scale-invariant explained_variance", {
  set.seed(606)
  df <- expand.grid(person = factor(1:40), item = factor(1:5))
  u1 <- rnorm(40, 0, 2)
  u2 <- 0.6 * u1 + rnorm(40, 0, 1.6)
  u3 <- 0.3 * u1 + rnorm(40, 0, 1.8)
  df$A <- u1[df$person] + rnorm(5, 0, 0.5)[df$item] + rnorm(nrow(df), 0, 1)
  df$B <- u2[df$person] + rnorm(5, 0, 0.5)[df$item] + rnorm(nrow(df), 0, 1)
  df$C <- u3[df$person] + rnorm(5, 0, 0.5)[df$item] + rnorm(nrow(df), 0, 1)

  g <- gstudy(mvbind(A, B, C) ~ (1 | p | person) + (1 | item), df, estimator = "aov")
  d <- dstudy(g, n = list(item = 5))

  p_base <- suppressWarnings(prmse(d))
  mv_rel <- as.numeric(attr(p_base, "prmse_mv_rel")["mean"])
  expect_true(is.finite(mv_rel))
  expect_gte(mv_rel, min(p_base$prmse_p_rel) - 1e-10)
  expect_lte(mv_rel, max(p_base$prmse_p_rel) + 1e-10)

  # Default n=NULL dstudy(g) uses scaled coefficients consistently with scaled var_results
  d_default_n <- suppressMessages(dstudy(g))
  p_default_n <- suppressWarnings(prmse(d_default_n, include_composite = TRUE))
  p_explicit_n <- suppressWarnings(prmse(d, include_composite = TRUE))
  expect_equal(p_default_n$prmse_s_rel, p_explicit_n$prmse_s_rel, tolerance = 1e-10)
  expect_equal(p_default_n$prmse_s_abs, p_explicit_n$prmse_s_abs, tolerance = 1e-10)
  expect_equal(p_default_n$var_rel, p_explicit_n$var_rel, tolerance = 1e-10)

  # prmse(d, weights = ...) honors include_composite, include_profile, unnamed weights, and prmse_mv attrs
  p_w <- suppressWarnings(prmse(d, weights = c(0.5, 0.3, 0.2), include_composite = FALSE, include_profile = FALSE))
  expect_false("Composite" %in% p_w$dim)
  expect_false("prmse_p_rel" %in% names(p_w))
  expect_true(is.finite(attr(p_w, "prmse_mv_rel")["mean"]))

  # Singular matrix in compute_var_haberman_draws returns NA_real_, not 0
  U <- array(diag(c(1, 1)), dim = c(1, 2, 2))
  S_sing <- array(matrix(1, 2, 2), dim = c(1, 2, 2))
  res_sing <- facet:::compute_var_haberman_draws(U, S_sing, S_sing, c("A", "B"), c(A = 0.5, B = 0.5))
  expect_true(is.na(res_sing$prmse_mv_rel[1]))
  expect_true(all(is.na(res_sing$prmse_p_rel[1, ])))

  # explained_variance in optimize="composite" is invariant to rescaling scores by 10x
  df10 <- transform(df, A = 10 * A, B = 10 * B, C = 10 * C)
  g10 <- gstudy(mvbind(A, B, C) ~ (1 | p | person) + (1 | item), df10, estimator = "aov")
  d10 <- dstudy(g10, n = list(item = 5))
  opt1 <- suppressWarnings(prmse(d, optimize = "composite"))
  opt10 <- suppressWarnings(prmse(d10, optimize = "composite"))
  expect_equal(opt1$explained_variance, opt10$explained_variance, tolerance = 1e-10)
  expect_gt(opt1$explained_variance, 0)
  expect_lte(opt1$explained_variance, 1)
})

test_that("resolve_dim_n sets facets absent from n_global", {
  n_per_dim <- list(n_list = list(A = list(rater = 7)))
  res <- facet:::resolve_dim_n("A", n_per_dim, list(item = 5))
  expect_equal(res$item, 5)
  expect_equal(res$rater, 7)
})
