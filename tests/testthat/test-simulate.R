# Tests for simulate_gtheory_data function

test_that("simulate_gtheory_data creates basic univariate data", {
  data <- simulate_gtheory_data(
    facets = list(person = 20, item = 10),
    vc = list(person = 1, item = 0.5),
    sd_residual = 1,
    seed = 123
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 200)
  expect_true("person" %in% names(data))
  expect_true("item" %in% names(data))
  expect_true("y" %in% names(data))
  expect_equal(nlevels(data$person), 20)
  expect_equal(nlevels(data$item), 10)
})

test_that("simulate_gtheory_data creates univariate data with interactions", {
  data <- simulate_gtheory_data(
    facets = list(person = 50, item = 10),
    vc = list(person = 1, item = 0.5, "person:item" = 0.3),
    sd_residual = 1,
    seed = 456
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 500)
  expect_true("y" %in% names(data))
})

test_that("simulate_gtheory_data creates wide-format multivariate data", {
  data <- simulate_gtheory_data(
    facets = list(person = 30, item = 5),
    vc = list(person = 1, item = 0.5),
    multivariate = TRUE,
    n_dims = 2,
    format = "wide",
    seed = 789
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 150)
  expect_true("person" %in% names(data))
  expect_true("item" %in% names(data))
  expect_true("y1" %in% names(data))
  expect_true("y2" %in% names(data))
  expect_equal(nlevels(data$person), 30)
  expect_equal(nlevels(data$item), 5)
})

test_that("simulate_gtheory_data creates long-format multivariate data", {
  data <- simulate_gtheory_data(
    facets = list(person = 25, item = 8),
    vc = list(person = 1, item = 0.5),
    multivariate = TRUE,
    n_dims = 2,
    format = "long",
    dim_var = "dimension",
    response_var = "score",
    seed = 101
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 400) # 25 * 8 * 2
  expect_true("person" %in% names(data))
  expect_true("item" %in% names(data))
  expect_true("dimension" %in% names(data))
  expect_true("score" %in% names(data))
  expect_equal(nlevels(data$person), 25)
  expect_equal(nlevels(data$item), 8)
  expect_equal(nlevels(data$dimension), 2)
})

test_that("simulate_gtheory_data respects custom dimension names", {
  data <- simulate_gtheory_data(
    facets = list(person = 10, item = 5),
    vc = list(person = 1, item = 0.5),
    multivariate = TRUE,
    n_dims = 3,
    dim_names = c("math", "reading", "writing"),
    format = "wide",
    seed = 202
  )

  expect_true("math" %in% names(data))
  expect_true("reading" %in% names(data))
  expect_true("writing" %in% names(data))
})

test_that("simulate_gtheory_data handles residual correlations", {
  cor_matrix <- matrix(c(1, 0.7, 0.7, 1), nrow = 2)

  data <- simulate_gtheory_data(
    facets = list(person = 50, item = 20),
    vc = list(person = 0, item = 0),
    multivariate = TRUE,
    n_dims = 2,
    format = "wide",
    residual_cor = cor_matrix,
    sd_residual = 1,
    seed = 303
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 1000)

  cor_est <- cor(data$y1, data$y2)
  expect_true(abs(cor_est - 0.7) < 0.1)
})

test_that("simulate_gtheory_data handles random effect correlations", {
  cor_matrix <- matrix(c(1, 0.6, 0.6, 1), nrow = 2)

  data <- simulate_gtheory_data(
    facets = list(person = 100, item = 10),
    vc = list(person = 1, item = 0.5),
    multivariate = TRUE,
    n_dims = 2,
    format = "wide",
    re_cor = list(person = cor_matrix),
    seed = 404
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 1000)
})

test_that("simulate_gtheory_data validates correlation matrices", {
  bad_cor <- matrix(c(1, 1.5, 1.5, 1), nrow = 2)

  expect_error(
    simulate_gtheory_data(
      facets = list(person = 10, item = 5),
      multivariate = TRUE,
      n_dims = 2,
      residual_cor = bad_cor
    ),
    "positive definite"
  )

  wrong_size_cor <- matrix(c(1, 0.5, 0.5, 1, 0.3, 0.3), nrow = 2)

  expect_error(
    simulate_gtheory_data(
      facets = list(person = 10, item = 5),
      multivariate = TRUE,
      n_dims = 2,
      residual_cor = wrong_size_cor
    ),
    "2x2"
  )
})

test_that("simulate_gtheory_data requires facets or formula", {
  expect_error(
    simulate_gtheory_data(vc = list(person = 1)),
    "Either 'facets' or 'formula'"
  )
})

test_that("simulate_gtheory_data extracts facets from formula", {
  data <- simulate_gtheory_data(
    formula = y ~ (1 | person) + (1 | item),
    sd_residual = 1,
    seed = 505
  )

  expect_s3_class(data, "data.frame")
  expect_true("person" %in% names(data))
  expect_true("item" %in% names(data))
  expect_true("y" %in% names(data))
})

test_that("simulate_gtheory_data produces reproducible results with seed", {
  data1 <- simulate_gtheory_data(
    facets = list(person = 20, item = 10),
    vc = list(person = 1, item = 0.5),
    sd_residual = 1,
    seed = 42
  )

  data2 <- simulate_gtheory_data(
    facets = list(person = 20, item = 10),
    vc = list(person = 1, item = 0.5),
    sd_residual = 1,
    seed = 42
  )

  expect_equal(data1$y, data2$y)
})

test_that("simulate_gtheory_data works with nested designs", {
  nested_cor <- list(item = "person")

  data <- simulate_gtheory_data(
    facets = list(person = 20, item = 5),
    vc = list(person = 1, item = 0.5),
    nested = nested_cor,
    sd_residual = 1,
    seed = 909
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 100)
})

test_that("simulate_gtheory_data handles zero variance components", {
  data <- simulate_gtheory_data(
    facets = list(person = 20, item = 10),
    vc = list(person = 0, item = 0),
    sd_residual = 1,
    seed = 1010
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 200)
})

test_that("long format has correct structure for brms models", {
  data <- simulate_gtheory_data(
    facets = list(person = 30, rater = 5),
    vc = list(person = 1, rater = 0.5),
    multivariate = TRUE,
    n_dims = 3,
    format = "long",
    dim_var = "dimension",
    response_var = "score",
    seed = 1111
  )

  expect_true("dimension" %in% names(data))
  expect_true("score" %in% names(data))
  expect_true("person" %in% names(data))
  expect_true("rater" %in% names(data))

  expect_equal(length(unique(data$dimension)), 3)
  expect_true(all(c("dim1", "dim2", "dim3") %in% unique(data$dimension)))

  expect_equal(
    nrow(data),
    length(unique(data$person)) * length(unique(data$rater)) * length(unique(data$dimension))
  )
})

test_that("simulate_gtheory_data handles multiple interactions", {
  data <- simulate_gtheory_data(
    facets = list(person = 30, item = 10, rater = 3),
    vc = list(
      person = 1,
      item = 0.5,
      rater = 0.3,
      "person:item" = 0.2,
      "person:rater" = 0.15,
      "item:rater" = 0.1
    ),
    sd_residual = 1,
    seed = 1212
  )

  expect_s3_class(data, "data.frame")
  expect_equal(nrow(data), 900)
  expect_true("y" %in% names(data))
})

test_that("simulate_gtheory_data variance components affect data variability", {
  data_high_vc <- simulate_gtheory_data(
    facets = list(person = 100, item = 10),
    vc = list(person = 2, item = 1),
    sd_residual = 0.5,
    seed = 1313
  )

  data_low_vc <- simulate_gtheory_data(
    facets = list(person = 100, item = 10),
    vc = list(person = 0.2, item = 0.1),
    sd_residual = 0.5,
    seed = 1414
  )

  var_person_high <- var(tapply(data_high_vc$y, data_high_vc$person, mean))
  var_person_low <- var(tapply(data_low_vc$y, data_low_vc$person, mean))

  expect_true(var_person_high > var_person_low)
})

test_that("prefix parameter affects level names", {
  data <- simulate_gtheory_data(
    facets = list(person = 10, item = 5),
    vc = list(person = 1, item = 0.5),
    prefix = "P",
    seed = 1515
  )

  expect_true(all(grepl("^P", levels(data$person))))
})

test_that("prefix is applied exactly once (BUG-4 regression)", {
  # Crossed design: levels must be P1..P10 / I1..I5, not PP1.. / II1..
  crossed <- simulate_gtheory_data(
    facets = list(person = 10, item = 5),
    vc = list(person = 1, item = 0.5),
    prefix = "P",
    seed = 1516
  )
  expect_setequal(levels(crossed$person), paste0("P", seq_len(10)))
  expect_setequal(levels(crossed$item), paste0("P", seq_len(5)))

  # Nested design: rater nested in person, prefix must still be applied once
  nested <- simulate_gtheory_data(
    facets = list(person = 4, rater = 3, item = 2),
    vc = list(person = 1, `person:rater` = 0.5, item = 0.3,
              `person:item` = 0.2, residual = 0.5),
    nested = list(rater = "person"),
    prefix = "X",
    seed = 1517
  )
  expect_setequal(levels(nested$person), paste0("X", seq_len(4)))
  # Nested facet levels are numbered within each nesting unit (raters 1..3 per person)
  expect_setequal(levels(nested$rater), paste0("X", seq_len(3)))
  expect_setequal(levels(nested$item), paste0("X", seq_len(2)))

  # prefix = NA behaves like no prefix (plain numeric labels)
  na_pref <- simulate_gtheory_data(
    facets = list(person = 3, item = 2),
    vc = list(person = 1, item = 0.5),
    prefix = NA,
    seed = 1518
  )
  expect_setequal(levels(na_pref$person), as.character(seq_len(3)))
  expect_false(any(grepl("NA", levels(na_pref$person))))
})

test_that("nested designs are balanced (P1-C regression)", {
  # Previously the nested column was built with a positional rep() that ignored
  # the nesting column's cycle, giving person x rater counts of 4/2/0 -- person 1
  # never met rater 3. Every (person, rater) unit must appear equally often.
  design <- facet:::generate_design_structure(
    list(person = 4, rater = 3, item = 2),
    nested = list(rater = "person")
  )

  expect_equal(nrow(design), 24)

  counts <- table(design$person, design$rater)
  expect_true(all(counts == 2))
  expect_false(any(counts == 0))

  # Each person must meet every within-unit rater index, and each (person, rater)
  # unit must be crossed with every item.
  expect_equal(ncol(counts), 3)
  expect_true(all(table(design$person, design$item) == 3))

  # The label-reuse convention must survive: nested levels stay numbered 1..n
  # within each nesting unit rather than being made globally unique.
  expect_setequal(unique(design$rater), as.character(seq_len(3)))

  # A crossed design with the same facets is unaffected.
  crossed <- facet:::generate_design_structure(list(person = 4, rater = 3, item = 2))
  expect_true(all(table(crossed$person, crossed$rater) == 2))
})

test_that("nested facets draw one effect per nesting unit (P1-B regression)", {
  skip_if_not_installed("lme4")

  # Effects were previously drawn per LABEL and indexed by label. Because nested
  # labels repeat inside every nesting unit, one draw was shared across all units,
  # making the data crossed rather than nested: a crossed model recovered the
  # rater variance (~1.24) and the nested model recovered ~0. Correct behaviour is
  # the exact inverse.
  data <- simulate_gtheory_data(
    facets = list(person = 30, rater = 4, item = 3),
    vc = list(person = 1, rater = 1),
    nested = list(rater = "person"),
    sd_residual = 0.5,
    seed = 42
  )

  crossed_vc <- as.data.frame(lme4::VarCorr(
    lme4::lmer(y ~ (1 | person) + (1 | rater), data = data)
  ))
  nested_vc <- as.data.frame(lme4::VarCorr(
    lme4::lmer(y ~ (1 | person) + (1 | person:rater), data = data)
  ))

  crossed_rater <- crossed_vc$vcov[crossed_vc$grp == "rater"]
  nested_rater <- nested_vc$vcov[nested_vc$grp == "person:rater"]

  # Treating a nested facet as crossed must recover essentially no variance.
  expect_lt(crossed_rater, 0.2)
  # The nested component must recover the specified sigma^2(r:p) = 1.
  expect_gt(nested_rater, 0.6)
  expect_lt(nested_rater, 1.4)

  # One independent effect per (person, rater) pair, not one per rater label.
  idx <- facet:::facet_effect_index(data, "rater", list(rater = "person"))
  expect_equal(idx$n, 30 * 4)
})

test_that("facet_effect_index distinguishes crossed from nested facets", {
  design <- facet:::generate_design_structure(
    list(person = 4, rater = 3, item = 2),
    nested = list(rater = "person")
  )

  # Crossed facet: one effect per level.
  crossed_idx <- facet:::facet_effect_index(design, "item", list(rater = "person"))
  expect_equal(crossed_idx$n, 2)

  # Nested facet: one effect per (nesting unit, level) pair.
  nested_idx <- facet:::facet_effect_index(design, "rater", list(rater = "person"))
  expect_equal(nested_idx$n, 12)
  expect_length(nested_idx$index, nrow(design))

  # With no nesting spec the same facet falls back to one effect per label.
  expect_equal(facet:::facet_effect_index(design, "rater", NULL)$n, 3)
})

test_that("nested multivariate designs are balanced in both formats", {
  for (fmt in c("wide", "long")) {
    data <- simulate_gtheory_data(
      facets = list(person = 4, rater = 3, item = 2),
      vc = list(person = 1, rater = 0.5),
      nested = list(rater = "person"),
      multivariate = TRUE, n_dims = 2, format = fmt,
      seed = 7
    )
    counts <- table(data$person, data$rater)
    expect_true(all(counts == counts[1]), info = fmt)
    expect_false(any(counts == 0), info = fmt)
    expect_setequal(as.character(unique(data$rater)), as.character(seq_len(3)))
  }
})
