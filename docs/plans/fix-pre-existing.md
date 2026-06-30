---
plan name: fix-pre-existing
plan description: Resolve 8 pre-existing failures
plan status: active
---

## Idea
Fix 8 clusters of pre-existing test failures discovered after the refactor + mom→aov rename. Most are test expectations that drifted from current source behavior; one (dstudy:1465) is a real source bug in aov multivariate composite math.

Categorization:
- **Test-only fixes (5)**: Test expectations drifted from source. Update test, no source change.
- **Source fix (1)**: test-gstudy:328 — warning for unbalanced=TRUE was hardcoded to lme4; needs to fire for aov too.
- **Deep source bug (1)**: test-dstudy:1465 — sigma2_delta > sigma2_delta_abs in aov multivariate composite (relative error should be ≤ absolute error). Investigate composite coefficient math.

Order by risk: test-only first, then the small source change, then the deep source bug last (with verification).

## Implementation
- **Fix 1: test-gstudy.R:175** — `VarCorr.gstudy works with lme4 estimator`. Current `vc` is an `lme4::VarCorr.merMod` list (no `$Name` field). Update `expect_true("person" %in% vc$Name[vc$Name != ""])` to `expect_true("person" %in% names(vc))`. Test-only change, ~1 line.
- **Fix 2: test-dstudy.R:1913** — `validate_n_tibble rejects unknown dimensions`. Test data has dim "A","C" but `dimensions = c("A","B")`. The function's "missing dimensions" check (R/sample-sizes.R:683-688) fires first with message "n tibble missing dimensions: B", which doesn't contain "unknown". Two options: (a) update test data to `dim = c("A","B")` with `dimensions = c("A","C")` so the unknown branch fires, or (b) update test expectation to `grepl("missing", ...)`. Recommend (a) — keep the test description matching the actual branch it exercises.
- **Fix 3: test-mgstudy.R:956-957** — `dstudy with per-dim n tibble uses per-dim sample sizes`. Test's expected divisor is wrong: `vc_A_resid / (20 * 5)` multiplies n_id × n_item, but in facet theory the residual divides by non-object facets only (n_item = 5). Actual is `vc_A_resid / 5 = 0.206` which matches `dstudy` output. Update expectations to `vc_A_resid / 5` and `vc_B_resid / 4`. Test-only change, ~2 lines.
- **Fix 4: test-dstudy.R:1145** — `estimate column is first when both estimates present`. `dstudy(g)` with no `n` returns coefficients with columns `dim, estimate, uni, ...`. `dim` is at position 1, `estimate` at position 2. Test expects `estimate` at position 1. Two options: (a) update test to expect `dim` at 1 and `estimate` at 2, or (b) drop `dim` column from `dstudy()` output when dim is just the response name. Recommend (a) — `dim` is informative, keep it.
- **Fix 5: test-viable.R:1032,1055,1078,1155** — Haberman H1–H5. `result$prmse_s_rel[result$dim == "A"]` returns an unnamed scalar; `ref$prmse_s_rel["A"]` returns a named scalar. `expect_equal` fails on the name mismatch even when values are within tolerance. Fix: wrap actuals with `unname()` in all 4 tests, or use `as.numeric()` to strip attributes. Test-only change, ~4 lines.
- **Fix 6: test-gstudy.R:328** — `unbalanced = TRUE warns for univariate models`. R/gstudy.R:194 warning only fires for `selected_estimator == "lme4"`. Test uses `estimator = "aov"`. Extend the condition to also warn for `"aov"`. Source change, ~3 lines (change `if (selected_estimator == "lme4")` to `if (selected_estimator %in% c("lme4", "aov"))`). Also verify the unbalanced=TRUE branch handles aov multivariate correctly.
- **Fix 7: test-dstudy.R:1465** — `dstudy computes composite coefficients for multivariate designs`. DEEP SOURCE BUG. For aov multivariate, `composite g < phi` (g=0.636, phi=0.756), but theory says g ≥ phi because sigma2_delta ≤ sigma2_delta_abs. Actual: sigma2_delta (rel) = 0.692, sigma2_delta_abs = 0.389. The relative composite error is LARGER than absolute — wrong direction. The bug is in R/composite-coefficients.R where aov multivariate composite sigma2_delta is computed. Steps: (a) read `calculate_composite_variance_draws` / `calculate_dstudy_variance_composite` for aov path, (b) trace the math to find where the residual/allocation is miscounted, (c) fix. May need ~50-100 lines. Verify with the test-dstudy.R:1465 case and the Haberman H1-H11 cases (H1-H5 should also start passing after the math is fixed, so Fix 5's `unname()` may not even be needed).
- **Verify** — run all test files, confirm 0 pre-existing failures remain. Specifically: test-dstudy.R, test-gstudy.R, test-mgstudy.R, test-viable.R. The 7+ brms-dependent failures (test-gt-draws.R) are out of scope — they need brms sample data fixes that are unrelated to the rename.

## Required Specs
<!-- SPECS_START -->
<!-- SPECS_END -->