# facet — Bug-Fixing TODO List

**Source of assessment:** Full code review of all `R/` sources (~16k lines), conducted 2026, cross-checked against G-theory identities (expected mean squares, method-of-moments decomposition, g/phi coefficient definitions) plus a full run of the test suite (`testthat`, via `pkgload::load_all()`).

**Test suite status at time of writing:** `FAIL 8 | WARN 149 | SKIP 100 | PASS 889`

**Legend:** P1 = severe, silently produces wrong numbers or broken functionality; must fix before release. P2 = moderate / edge-case / latent hazard. P3 = test-suite hygiene.

---

## P1 — Severe bugs

### [x] BUG-1: Composite posterior covariances silently zeroed when `dimensions` is not alphabetically ordered — **FIXED (commit 00c82c9)**

- **Files:** `R/composite-coefficients.R` (~line 713, in `calculate_composite_coefficients_from_draws`) vs. `R/variance-components.R` (lines ~1320 and ~1379, in `extract_covariance_draws`)
- **Severity:** P1 — silently corrupts composite g/phi credible intervals and all Haberman VAR/PRMSE results.

**The problem**

The *producer* names covariance draws in **vector order** of the `dimensions` argument:

```r
# R/variance-components.R ~1320
result$residual[[paste0(dimensions[j], "_", dimensions[i])]] <- cov_draws
# ~1379 (random_effect)
result$random_effect[[clean_grp]][[paste0(dimensions[j], "_", dimensions[i])]] <- cov_draws
```

(Loop is `for (i in 2:n_dim) for (j in 1:(i-1))`, so the key is `<earlier-vector-element>_<later-vector-element>`.)

The *consumer* reconstructs the key in **lexicographic order**:

```r
# R/composite-coefficients.R ~713
pair_name <- paste0(pmin(d1, d2), "_", pmax(d1, d2))
```

Whenever the user's `dimensions` vector is not sorted alphabetically, these disagree.

**Concrete example:** `dimensions = c("Reading", "Math")`
- Producer key: `"Reading_Math"` (vector order)
- Consumer lookup: `pmin("Reading","Math") = "Math"` → `"Math_Reading"`
- Lookup misses → off-diagonal entries of `uni_cov_draws`, `total_rel_cov_draws`, and `total_abs_cov_draws` are left at 0 → composite variance w′Σw omits all cross-dimension covariance terms, with **no warning**.

Note the frequentist path (`build_component_covariance_matrix`) is safe because it uses explicit `dim1`/`dim2` columns — only the draws-based path is affected.

**Suggested fix (pick one):**
1. In the consumer, look up both orderings:
   ```r
   key_a <- paste0(d1, "_", d2); key_b <- paste0(d2, "_", d1)
   nm <- names(cov_list)
   idx <- if (key_a %in% nm) key_a else if (key_b %in% nm) key_b else NA
   ```
2. Preferred long-term: stop round-tripping dimension pairs through strings entirely. Attach structured attributes to each draw vector, e.g. `attr(cov_draws, "dims") <- c(dim_j, dim_i)`, or return a list keyed by a canonical pair id built from matched dimension names.

**How to verify:** Write a regression test that fits a small multivariate brms model (or mocks draws) with `dimensions` deliberately in non-alphabetical order and asserts that the off-diagonal posterior means of `uni_cov_draws` match `cov(draws)` from the raw model draws. Currently it will fail (zeros).

---

### [x] BUG-2: Covariances silently dropped when dimension names contain `_` — **FIXED (commit 00c82c9)**

- **File:** `R/composite-coefficients.R` lines ~428–435 (in `calculate_composite_variance_draws`)
- **Severity:** P1 — same silent-corruption class as BUG-1.

**The problem**

```r
if (!is.null(cov_list)) {
  for (pair_name in names(cov_list)) {
    dims_pair <- strsplit(pair_name, "_")[[1]]
    if (length(dims_pair) == 2 && all(dims_pair %in% dimensions)) {
      ...
    }
  }
}
```

Dimension names containing an underscore are valid inputs (e.g., long-format multivariate dimensions such as `"self_efficacy"`, or user-supplied names like `"math_score"`). The producer builds keys as `paste0(dim_j, "_", dim_i)` (see BUG-1), so `"self_efficacy_reading"` splits into 3 parts, fails the `length == 2` guard, and the covariance term is **silently skipped** from w′Σw.

**Suggested fix:** Same as BUG-1 fix option 2 — eliminate string splitting by carrying dim1/dim2 as attributes or in a parallel structure. If keeping strings short-term, split using the known dimension names instead of `"_"`: check whether any known dimension is a prefix and another is the suffix.

**How to verify:** Regression test with two dimensions named e.g. `"self_est"` and `"ability"`; assert composite variance includes the covariance term.

---

### [x] BUG-3: `conf_level` ignored everywhere — intervals always 95% regardless of request — **FIXED (commit a863dd2)**

- **Files:**
  - `R/variance-components.R` line ~110 (in `extract_vc_lme4`, CI block)
  - `R/variance-components.R` lines **435–436** (`extract_single_variance_from_draws`)
  - `R/variance-components.R` lines **1825–1826** (`extract_single_variance_from_draws_long_format`)
  - Also the covariance extractors at approximately lines **1028–1029**, **2085–2086**, **2272–2273**
- **Severity:** P1 — intervals are mislabeled (a requested 90% or 99% interval is silently returned as 95%).

**The problem (lme4 path)**

`extract_vc_lme4(model, ci_method, conf_level = 0.95, ...)` documents `conf_level` ("Confidence level for intervals") but never maps it to `confint.merMod`'s `level` argument:

```r
ci_args <- list(object = model, method = ci_method)
if (ci_method == "boot") { ci_args$nsim <- nsim; ... }
ci_args <- modifyList(ci_args, list(...))
ci_result <- do.call(lme4::confint.merMod, ci_args)   # no level= anywhere
```

A repo-wide grep confirms no `level =` is ever passed.

**The problem (brms paths)**

Quantiles are hardcoded at 2.5% / 97.5%:

```r
estimate <- mean(var_draws)
lower <- as.numeric(quantile(var_draws, 0.025))
upper <- as.numeric(quantile(var_draws, 0.975))
```

**Suggested fix:**
- lme4: add `ci_args$level <- conf_level` before `do.call`.
- brms helpers: thread `conf_level` through to each helper and use
  ```r
  probs <- c((1 - conf_level) / 2, 1 - (1 - conf_level) / 2)
  lower <- as.numeric(quantile(var_draws, probs[1]))
  upper <- as.numeric(quantile(var_draws, probs[2]))
  ```
  Check all call sites so the argument actually reaches the helpers (grep for `extract_single_variance_from_draws(`).

**How to verify:** Unit tests asserting CI width increases monotonically with `conf_level` for both estimators; for lme4 use `ci_method = "profile"` on a small model and check `attr(ci_result, "level")` semantics indirectly via interval endpoints.

---

### [x] BUG-4: Simulated data gets double-prefixed factor levels — **FIXED (commit e4e9077)**

- **File:** `R/simulate.R` — `generate_design_structure()`, main-effect branch ~line 338, nested branch ~line 316, and the trailing loop at ~lines 342–346.
- **Severity:** P1 for data correctness (labels), though variance estimates remain unbiased because factor coding is internally consistent.

**The problem**

The prefix is applied inside both design branches:

```r
design[[facet_name]] <- paste0(prefix,
  rep(seq_len(n_levels), each = n_total / cycle_length, length.out = n_total))
```

and then again afterwards:

```r
for (facet_name in facet_names) {
  if (!is.na(prefix) && prefix != "") {
    design[[facet_name]] <- paste0(prefix, design[[facet_name]])
  }
}
```

With `prefix = "P"`, levels become `"PP1"`, `"PP2"`, … instead of `"P1"`, `"P2"`. This breaks label matching against external data merged onto the simulation.

**Why tests don't catch it:** `tests/testthat/test-simulate.R:288` only asserts `grepl("^P", levels(...))`, which `"PP1"` satisfies.

**Suggested fix:** Delete the trailing loop (it uniformly covers both branches); keep the in-loop application. Alternatively remove the in-loop `paste0` calls — but the trailing loop alone does not cover ordering guarantees identically, so removing the trailing loop is the smaller change.

**How to verify:** Change the existing test to assert exact levels, e.g. `expect_setequal(levels(design$Person), paste0("P", 1:n_p))`.

---

## P3 — Test suite failures (must be fixed so CI is green)

### [ ] TEST-1: Multivariate wide-format fixtures cannot be fit by current brms (7 failures)

- **Failing tests:** all multivariate cases in `tests/testthat/test-gt-draws.R` (lines 162, 197, 222, 259, 295, 326, 358)
- **Error:** `Error fitting model with brms: All observations in the data were removed presumably because of NA values.`

**Root cause (reproduced independently of facet):** Current brms drops **every row containing an NA in any `mvbind()` response** (plain `na.omit` semantics over responses). The fixture pivots the long-format `rajaratnam` dataset wide,

```r
rajl <- raj |> pivot_wider(names_from = Subtest, values_from = Score)
g <- gstudy(bf(mvbind(test1,test2,test3) ~ (1|pr|Person) + (1|ItemId)) + set_rescor(FALSE),
            data = rajl, estimator = "brms", ...)
```

and every row of the wide frame has exactly one non-missing subtest score → zero complete rows → error. A minimal repro outside facet confirms brms behavior:

```r
d <- data.frame(test1=c(rnorm(4), rep(NA,8)), test2=c(rep(NA,4), rnorm(4), rep(NA,4)),
                test3=c(rep(NA,8), rnorm(4)), Person=factor(rep(1:6,each=2)),
                Item=factor(rep(1:2,6)))
brm(bf(mvbind(test1,test2,test3) ~ (1|pr|Person) + (1|Item)) + set_rescor(FALSE), data=d)
# Error: All observations in the data were removed presumably because of NA values.
```

(Note: a toy model with *some* complete rows "fits" but only because the incomplete rows are dropped — do not rely on partial-NA wide frames.)

**Options to fix:**
1. **Preferred:** rewrite the fixtures using the package's own recommended long-format sparse syntax (documented in `?gstudy`):
   `bf(Score ~ 0 + Dimension + (0+Dimension|Person), sigma ~ 0 + Dimension)` style models.
2. Keep wide format but construct balanced-complete fixture data (every person has every subtest score).
3. Additionally consider improving UX in `fit_brms()` (`R/estimators.R:~160`): detect this specific brms error and re-raise with actionable guidance ("sparse wide-format multivariate data is not supported by brms na.omit; use long-format specification — see ?gstudy").

### [ ] TEST-2: Stale expectation in `test-gstudy.R:359`

- **Failing test:** `unbalanced = TRUE errors for lme4 multivariate`
- The test expects error text `"Multivariate models are not supported by lme4"`, but `validate_formula()` (`R/gstudy.R:154`) now fires first with *"Multivariate formulas (containing mvbind or set_rescor) require brms estimator."* Update the expected message (or reorder validation if the unbalanced check is meant to come first).

### [ ] TEST-3: Tests must run against source, not the installed binary

Running `library(facet); test_dir(...)` against installed **facet 0.0.11** produces spurious `could not find function` errors (`glance`, `validate_n_tibble`, `compute_residual_divisor`, `compute_scale_factor_from_facets`, `compute_component_scale_factor`, `compute_scale_factors_for_viable`) — those functions exist in `R/` but predate/were added after the last install. Always run tests via `pkgload::load_all()` or `R CMD check`. Consider documenting this in CONTRIBUTING/AGENTS notes.

---

## P2 — Moderate bugs and latent hazards

### [ ] BUG-5: Weight optimization drops error covariances from the objective

- **File:** `R/viable-optimization.R` — `extract_variance_variance_matrices()` (~lines 95–150)
- Off-diagonal covariances are added only to `Sigma_tau`; `Sigma_delta_rel` / `Sigma_delta_abs` accumulate diagonals only. Consequently `solve_generalized_eigenvalue()` optimizes weights under an independence-of-errors assumption even when correlated residuals / correlated random effects exist, while the reported metrics (`recalculate_var_with_weights()`) **do** include them → optimized weights differ from metrics-optimal weights.
- **Fix:** populate the off-diagonals of `Sigma_delta_rel[i,j]` / `Sigma_delta_abs[i,j]` from `cov_draws` alongside `Sigma_tau`.
- **Verify:** test with a model having nonzero residual rescor; assert optimized weights reproduce the maximum of the metric computed by `recalculate_var_with_weights()` over a weight grid.

### [ ] BUG-6: `abs(w_raw)` on eigenvectors destroys sign structure

- **File:** `R/viable-optimization.R` — `solve_generalized_eigenvalue()` (~lines 176, 205)
- If the leading generalized eigenvector has mixed signs (negatively correlated dimensions), `abs()/sum(abs())` returns a different vector than the one attaining the reported eigenvalue, so the reported "optimal" weights need not maximize composite reliability.
- **Fix options:** either search across sign flips of the eigenvector and report the eigenvalue recomputed at the chosen weights, or document explicitly that weights are constrained positive and recompute/reported value at the clipped weights.

### [ ] BUG-7: HMC diagnostics check is dead code

- **File:** `R/estimation-warnings.R` line ~139
- `check_hmc_diagnostics(model)` is unqualified (NAMESPACE has no brms imports; everything else uses `brms::`). Without brms attached, the call errors and is swallowed by the surrounding `tryCatch`; even when resolved, brms' function prints diagnostics and returns invisible NULL, so `diag$max_treedepth` is always NULL and treedepth/divergence issues are never warned about.
- **Fix:** compute diagnostics directly from `model$fit` draws via `posterior::summarise_draws` / rstan-style counts of `divergent__` and `treedepth__`, with qualified calls.

### [ ] BUG-8: Wrong `postVar` indexing for random-slope terms in ranef plots

- **File:** `R/plot-ranef.R` — `prepare_ranef_lme4()` ~line 160
- `post_var[, j, j]` indexes dimension 1 over q; correct indexing for lme4's `(q, q, n_levels)` array is `post_var[j, j, ]`. Produces wrong SEs/CIs whenever q > 1 (random slopes). Harmless for intercept-only G-study designs (q = 1).
- **Fix:** `post_var[j, j, ]`.

### [ ] BUG-9: D-study sweep composite rows mislabeled and inconsistently scaled

- **File:** `R/dstudy.R` lines ~515 and ~538–539
- `est_type <- coefficients$estimate[1]` is always `"unscaled"` (first row of the concatenated table) and is applied to every grid point's composite row. Additionally, in the `!n_provided` branch, `d_vc_iter` still gets rescaled when `aggregation` is set, so composite rows can be scaled estimates labeled `"unscaled"`. Composite scaling uses `calculate_dstudy_variance` while table rows use `calculate_divided_variance` (these differ for interaction components).
- **Fix:** compute labels per grid point matching how `d_vc_iter` was actually scaled; align composite scaling with the coefficient rows.

### [ ] BUG-10: Model-based composite error variance ignores aggregation facets

- **File:** `R/composite-coefficients.R` ~lines 660–680 (`compute_composite_error_variance`)
- This path classifies error components with a plain `setdiff(components, universe_spec)`, never excluding single-facet aggregation main effects. The draws-based composite path and the univariate path use `classify_error_components()` (which excludes them, matching documented `dstudy()` behavior). Result: for the same multivariate model with `aggregation`, model-based composite phi differs from posterior composite phi and from per-dimension phi.
- **Fix:** reuse `classify_error_components()` here.

### [ ] BUG-11: Loop variable shadowing in posterior sweep

- **File:** `R/coefficients-posterior.R` lines ~102/119 (also 213)
- Inner loop `for (i in seq_len(nrow(dim_n)))` shadows outer sweep index `i`; after the inner loop, `results[[i]]` would write to the wrong grid index. Traced reachability: currently unreachable (`expand_n_per_dim(sweep = TRUE)` supplies lists, not data frames) — latent hazard only.
- **Fix:** rename inner variable to `k` (also rename at line 213 for hygiene).

### [ ] BUG-12: Nested-pattern detection overwritten by reverse-direction scan

- **File:** `R/estimator-aov.R` ~lines 467–505 (`detect_crossing_patterns_from_data`)
- Both ordered iterations write to the same sorted key `paste(sort(c(f_i, f_j)), collapse=":")`; the later reverse scan (which yields `"partial"` or `"crossed"`) overwrites the earlier correct `"nested"` result whenever the nested facet sorts before the nesting facet in `base_facets`. Flows into `compute_n_effective()` (~556–569) so displayed `n_eff` uses the wrong branch. Verified display-only (`n_eff` not consumed downstream). Note also a comment/code contradiction at ~557–560 (comment says `n_unique_pairs`, code divides).
- **Fix:** determine directionality explicitly (prefer the asymmetric relation found in either scan order), and resolve the comment/code mismatch.

### [ ] BUG-13: Zero-df residual propagates NaN into `var`/`pct`

- **File:** `R/estimator-aov.R` — `compute_aov_vc_from_results` ~L717–730 vs. `solve_ems_bottom_up` ~L1005
- The solver guards non-finite residuals (`var_values["Residual"] <- if (is.na(residual_ms)) 0 ...`), but the reported Residual row uses `resid_item$ms` raw. For saturated specs (one obs per p×i cell), Within-stratum df = 0, `Mean Sq = NaN`, and since `sum(x, na.rm = TRUE)` does not remove `NaN`, every component's `pct` becomes `NaN`.
- **Fix:** mirror the solver's guard: `var = if (is.finite(resid_item$ms)) max(0, resid_item$ms) else 0`.
- **Verify:** fit `y ~ (1|p)+(1|i)+(1|p:i)` with one observation per cell and assert `pct` sums to 100 without NaN.

### [ ] BUG-14 (residual risk): refit drops gstudy options

- **File:** `R/dstudy-helpers.R` ~62–70 (`resolve_estimation_method`)
- Posterior-requested refits call brms with only `formula`/`data`/`estimator = "brms"`, silently dropping other gstudy options (`unbalanced`, MCMC settings like chains/iter/cores/prior). Behavior for mgstudy objects under `estimation = "posterior"` also not fully verified.
- **Fix:** forward stored fitting arguments from the original gstudy object.

### [ ] BUG-15 (residual risk): univariate dstudy output missing `dim` column

- **Files:** `R/prmse.R` univariate branch (~line 300) relying on `coefficients.R:559–577`
- Univariate dstudy coefficients are built without a `dim` column, so `tibble::tibble(dim = NULL, ...)` returns a tibble missing the documented column rather than filling it with the response name.
- **Fix:** fill `dim` with the response/outcome name in the univariate path.

### [ ] BUG-16 (residual risk): per-dimension sweep grid pools values across dimensions

- **File:** `R/sample-sizes.R` — `expand_n_per_dim()` ~736–760
- Sweep-mode grid uses `unique(n_tibble$n[n_tibble$facet == f])` pooled across ALL dimensions, producing cross-dimension combinations nobody requested when two dimensions specify different sweep values for the same facet. Sweep-mode `n_list` entries also use duplicate names (`setNames(as.list(dim_data$n), dim_data$facet)`), where downstream `[[facet]]` resolves to only the first value.
- **Fix:** build the grid per dimension and key entries by dimension × facet.

---

## Verified-correct areas (no action needed)

These were checked analytically and need no fixes; listed so reviewers don't re-litigate them:

- EMS coefficient matrix construction & bottom-up solver (`estimator-aov.R`) — hand-verified on fully crossed p×i×r with replications and nested p × t × (r:t) designs.
- Satterthwaite approximate DFs; aov CIs (`alpha`/`z_crit` usage correct).
- Core coefficients (`R/coefficients.R`): g, phi, phi_cut formulas verified on a worked p×i example; scaling divisors traced for n/aggregation/residual combinations.
- `coefficient-helpers.R` parsing and `compute_residual_divisor`.
- `scale_variance_draws` over-divide-then-multiply-back logic nets out correctly.
- All six `calculate_coefficients_posterior()` calls pass `probs` correctly.
- PRMSE/VAR Haberman forms (`prmse.R` draws path) consistent with corrected Eq.-38 definition.
- Nesting detection, harmonic-mean sample sizes, draw-index alignment, S3 predicates.

## Suggested fix order

1. **BUG-1 + BUG-2** together (same root cause; restructure `cov_draws` keys once) + regression tests.
2. **BUG-3** (thread `conf_level`) + width-monotonicity tests.
3. **TEST-1 + TEST-2** (green CI; decide fixture strategy).
4. **BUG-4** (+ strengthen the simulate test).
5. P2 items in numeric order; BUG-13 first among them (user-visible NaN output).

---

## Fix log (2026)

All four P1 bugs fixed as three commits, one per logical unit:

| Commit | Unit | Tests added |
|---|---|---|
| `e4e9077` | BUG-4 — removed double prefix application in `generate_design_structure()`; normalized `prefix = NA` to `""` | Exact level assertions for crossed, nested, and NA-prefix cases (`test-simulate.R`) |
| `00c82c9` | BUG-1 + BUG-2 — new internal `resolve_cov_draws()` helper (exact match either key order, then prefix/suffix fallback for underscored names); replaced fragile lookups at 4 consumer sites (`composite-coefficients.R` ×2, `viable.R`, `viable-optimization.R`). Producer naming deliberately unchanged. | 13 synthetic-draw tests in `test-composite-coefficients.R`; verified 5/13 fail on pre-fix code |
| `a863dd2` | BUG-3 — `level = conf_level` passed to `confint.merMod`; `conf_level` parameter added to 5 brms draw helpers and threaded through `extract_vc_brms`/`extract_vc_brms_long_format` to all 7 quantile sites | CI-width monotonicity tests for lme4 + brms + a synthetic-draw unit test (`test-conf-level.R`) |

**Verification notes:**
- Full suite after fixes: only the 8 pre-existing failures remain (TEST-1/TEST-2, out of scope) plus intermittent brms-MCMC flakes.
- Flakiness A/B: `test-dstudy.R` and `test-viable.R` failures reproduce identically at pre-fix commit `0542448` via git worktree — they are pre-existing environment drift (current brms defaults `rescor`, MCMC seed variability), not regressions from these fixes.
- Tests must run via `pkgload::load_all()` / `R CMD check` against source, not the stale installed binary (see TEST-3).
