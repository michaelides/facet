#' @keywords internal
#' @details
#' The facet package provides tools for conducting generalizability theory analyses
#' using variance component models. It supports multiple estimators including lme4
#' for frequentist analyses and brms for Bayesian analyses.
#'
#' brms and posterior are in `Depends`, so both are attached automatically by
#' `library(facet)`; there is no need to call `library(brms)` or
#' `library(posterior)` separately when using the brms estimator or working
#' with posterior draws.
#'
#' Key functions:
#' - [gstudy()]: Conduct a G-study to estimate variance components
#' - [dstudy()]: Conduct a D-study to compute reliability coefficients
#'
#' @seealso
#' Useful links:
#' - <https://github.com/michaelides/facet>
#'
#' @importFrom brms bf brm
#' @importFrom posterior as_draws_matrix extract_variable
#' @importFrom lme4 lmer
#' @importFrom reformulas findbars
#' @importFrom tibble tibble as_tibble
#' @importFrom dplyr filter mutate select bind_rows case_when any_of arrange bind_cols c_across desc everything group_by relocate rowwise slice ungroup
#' @importFrom magrittr %>%
#' @importFrom tidyr pivot_longer crossing pivot_wider
#' @importFrom rlang as_name as_label is_formula .data
#' @importFrom stats as.formula formula terms quantile rnorm sd cor var cov
#' @importFrom stats qnorm optim complete.cases aggregate setNames aov reorder
#' @importFrom utils modifyList
#' @importFrom methods is
#' @importFrom ggplot2 ggplot aes geom_bar geom_col geom_errorbar labs theme_minimal coord_flip
#' @importFrom ggplot2 geom_pointrange geom_hline theme element_text facet_wrap
#' @importFrom ggplot2 geom_point geom_line ylim facet_grid
#' @importFrom broom tidy glance
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
NULL
