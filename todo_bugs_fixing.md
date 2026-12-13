# facet — Bug-Fixing TODO List (pending issues only)

**Scope of this file:** *Only unresolved backlog items.* Resolved issues (including all Tier 1–4 fixes completed in 2026) are removed from the active list and summarized briefly at the bottom (full details remain in git history).

**Legend:** P1 = severe, silently produces wrong numbers or broken functionality. P2 = moderate / edge-case / latent hazard. P3 = hygiene, docs, packaging.

**Note on running tests:** Always run tests against source via `pkgload::load_all()` or `R CMD check` (never against a stale installed binary), and set `TESTTHAT_MAX_FAILS=10000` for untruncated runs.

---

## P1 — Severe

*(None remaining in active backlog.)*

---

## P2 — Moderate bugs and latent hazards

### [ ] P2-E (BUG-9): D-study sweep composite rows mislabeled and inconsistently scaled

- **File:** `R/dstudy.R` ~590–595
- `est_type <- coefficients$estimate[1]` is always `"unscaled"` (first row of the concatenated table) yet is applied to every grid point's composite row. In the `!n_provided` branch `d_vc_iter` is still rescaled when `aggregation` is set, so composite rows can be scaled estimates labeled `"unscaled"`. Composite scaling uses `calculate_dstudy_variance` while table rows use `calculate_divided_variance` (these differ for interaction components).
- **Fix:** compute labels per grid point matching how `d_vc_iter` was actually scaled; align composite scaling with the coefficient rows.

### [ ] P2-F (BUG-13): zero-df residual propagates `NaN` into `var`/`pct`

- **File:** `R/estimator-aov.R` — `compute_aov_vc_from_results` vs `solve_ems_bottom_up`
- The solver guards non-finite residuals, but the reported Residual row uses `resid_item$ms` raw. For saturated specs (one obs per p×i cell) Within-stratum df = 0, `Mean Sq = NaN`, and since `sum(x, na.rm = TRUE)` does not remove `NaN`, every component's `pct` becomes `NaN`.
- **Fix:** mirror the solver's guard: `var = if (is.finite(resid_item$ms)) max(0, resid_item$ms) else 0`.

### [ ] P2-G (BUG-12): nested-pattern detection overwritten by reverse-direction scan

- **File:** `R/estimator-aov.R` (`detect_crossing_patterns_from_data`)
- Both ordered iterations write the same sorted key `paste(sort(c(f_i, f_j)), collapse=":")`; the later reverse scan (yielding `"partial"`/`"crossed"`) overwrites the earlier correct `"nested"` result whenever the nested facet sorts first. Flows into `compute_n_effective()`, so displayed `n_eff` uses the wrong branch (display-only; `n_eff` is not consumed downstream). Also resolve the comment/code contradiction in `compute_n_effective()`.
- **Fix:** determine directionality explicitly (prefer the asymmetric relation found in either scan order).

### [ ] P2-J (BUG-15 + R2-P3-6): inconsistent return shapes vs documentation

- **Files:** `R/prmse.R` univariate branch; `R/gt-draws.R` (`what = "all"`)
- Univariate dstudy coefficients may omit `dim` when built via certain paths, dropping the documented column in `prmse()`. Separately, `gt_draws()` with `what = "all"` on a univariate dstudy returns a list of two tibbles although `@return` promises a single tibble.
- **Fix:** guarantee `dim` is populated with the response name in the univariate path; either document the `"all"` list return or merge into a single tibble for univariate objects.

### [ ] P2-L (BUG-14, residual risk): refit drops gstudy options

- **File:** `R/dstudy-helpers.R` (`resolve_estimation_method`)
- Posterior-requested refits call `brms` with only `formula`/`data`/`estimator = "brms"`, silently dropping other gstudy options (`unbalanced`, `chains`, `iter`, `cores`, `prior`).
- **Fix:** forward stored fitting arguments from the original `gstudy` object.

---

## P3 — Hygiene, docs, packaging

### [ ] P3-A (R2-P3-4): optimizer convergence never checked; weight-grid scaling

The subscale/minimax optimization paths in `R/viable-optimization.R` do not inspect `opt_result$convergence`. Also `subscale` is validated only after the full per-subscale loop and minimax optimization have run — move the check earlier. Separately, `generate_weight_grid()` grows as `10^(k-1)` rows for `k >= 4` at `resolution = 0.1`, and for `k == 2` `seq(0.01, 0.99, by = 0.1)` misses near-boundary weights like `0.95`.

### [ ] P3-B (R2-P3-8, policy question): unspecified facet sizes

Weighted calculations treat an unspecified facet as unaveraged (`sf = 1`), matching partial-`n` D-study behavior. Decide whether this should be documented more prominently or produce an optional warning.

### [ ] P3-C (R2-P3-9): silent `NULL` conversions and division-by-zero harmonic mean

`create_n_tibble_from_list()` (`R/sample-sizes.R`) returns `NULL` silently whenever any list element has length > 1; in `resolve_dstudy_sample_sizes()` this can leave `n_per_dim` `NULL`. `calculate_nested_sample_sizes()` computes `length(counts_per_group) / sum(1 / counts_per_group)`, yielding `0`/`Inf` if any group has zero nested units.

### [ ] P3-D (R2-P3-7, remaining portion): incomplete simulator input validation

`sd_residual`, `dim_names`, and `vc` in `R/simulate.R` are not validated for length/name consistency, and `residual_cor`/`re_cor` are silently ignored when `multivariate = FALSE`.

### [ ] P3-F: EMS solver residual risks

The EMS coefficient-matrix + bottom-up solver in `R/estimator-aov.R` is exact for balanced designs (including nested $p \times t \times (r:t)$). Two residual risks remain:
- **Unbalanced designs are approximated, not solved** (`n_obs_per_cell = n_total / n_cells_per_component` is exact only under balance; add an unbalanced accuracy test with documented bounds).
- **Silent zero on missing/NA cell counts** (`if (is.na(self_coef) || self_coef == 0) next` silently leaves a component at `0` without warning).

### [ ] P3-H: Rebuild `docs/` pkgdown site when ready for release

`_pkgdown.yml` URL (`https://github.com/michaelides/facet`), Rd files, and vignettes have been updated in source; run `pkgdown::build_site()` before publishing the next release to refresh `docs/`.

---

## Recently Resolved (2026 Tier 1–4 Passes)

- **Tier 1 & Tier 2:** Ancestor-closure nested-facet D-study scaling (`expand_nested_facets()`, Brennan exact `G = 0.551, Phi = 0.464`, `harmonic_mean_per_group` defaults), `aov` factor coercion, `aov` polarization MCP covariances & `bf(mvbind())` support, multi-term Satterthwaite `approx_df`, `lme4` `withCallingHandlers()` profile/boot CIs, per-dimension `pct` grouping, mean-score default composite weights (`rep(1/k, k)`) & shared `resolve_cut_scores()`, end-to-end long-format `bf(..., sigma ~ 0 + Dim)` support, `latent()` non-transposed interaction lookup, live `brms::nuts_params()` HMC diagnostics (`P2-K`), `lme4::VarCorr`/`lme4::ranef` re-exports, `aov` interaction `ranef()` subtraction, `prmse()`/`viable` fixes (`aov` `prmse_mv`, scaled-row filtering, singular-matrix `NA`, scale-invariant `explained_variance`), and `P1-C`/`P1-F`/`P2-M`.
- **Tier 3 & Tier 4:** Full `R CMD check` gate (`DESCRIPTION`, `.Rbuildignore`, `NAMESPACE` imports, NSE `.data$` globals, `extract_grand_mean()` docs, `prmse.Rd` link, internal `parse_residual_facets` `\dontrun{}`, complete `gstudy()` multivariate example), `plot_ranef()` multi-facet `which` / within-panel sorting / `plot_ranef.mgstudy()` (`P3-E`), `glance.dstudy()` / `plot.dstudy()` / `summary.dstudy()` / `summary.aovfit()` edge cases, CRAN `skip_on_cran()` gates across all slow `brms` tests, repaired `test-gt-draws.R` (`TEST-1`) and `test-dstudy.R` (`pivot_wider()` + no-op test) and reconciled `test-mgstudy.R`/`test-viable.R` expectations (`TEST-4`), corrected `vignettes/introduction.Rmd` EMS tables / $\Phi(\lambda)$ / centered-vs-non-centered prose / broken snippets, updated `_pkgdown.yml` URL (`P3-G`), and cleaned tracked/local build artifacts.
