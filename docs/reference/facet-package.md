# facet: facet: framework for Generalizability Theory

Conduct generalizability theory analyses using variance component models
estimated with various methods (including the aov estimator for
ANOVA-based estimation, also known as the method of moments; REML with
lme4; and NUTS with brms). Provides functions for G-studies (estimating
variance components) and D-studies (computing generalizability and
dependability coefficients).

## Details

The facet package provides tools for conducting generalizability theory
analyses using variance component models. It supports multiple
estimators including lme4 for frequentist analyses and brms for Bayesian
analyses.

brms and posterior are in `Depends`, so both are attached automatically
by [`library(facet)`](https://rdrr.io/r/base/library.html); there is no
need to call [`library(brms)`](https://github.com/paul-buerkner/brms) or
[`library(posterior)`](https://mc-stan.org/posterior/) separately when
using the brms estimator or working with posterior draws.

Key functions:

- [`gstudy()`](https://github.com/yourorg/facet/reference/gstudy.md):
  Conduct a G-study to estimate variance components

- [`dstudy()`](https://github.com/yourorg/facet/reference/dstudy.md):
  Conduct a D-study to compute reliability coefficients

## See also

Useful links:

- <https://github.com/yourusername/mgt>

## Author

**Maintainer**: George Michaelides <g.michaelides@uea.ac.uk>

Authors:

- George Michaelides <g.michaelides@uea.ac.uk>

- Duncan Jackson <duncan.jackson@kcl.ac.uk>
