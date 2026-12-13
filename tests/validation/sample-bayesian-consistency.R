# Run from the package root. Real fits are cached outside the test suite so
# mathematical regression tests stay fast and do not compile Stan on every run.
# Rscript --vanilla tests/validation/sample-bayesian-consistency.R [cache-dir] [model ...]
args <- commandArgs(trailingOnly = TRUE)
cache <- if (length(args)) args[1] else "docs-ai/validation/bayesian-consistency"
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
cache <- normalizePath(cache)
pkgload::load_all(".", quiet = TRUE)
options(mc.cores = 4)

set.seed(20261022)
uni <- expand.grid(person = factor(seq_len(30)), item = factor(seq_len(8)),
  rater = factor(seq_len(4)))
effect <- function(columns, variance) {
  index <- interaction(uni[columns], drop = TRUE)
  rnorm(nlevels(index), sd = sqrt(variance))[as.integer(index)]
}
uni$y <- effect("person", 2) + effect("item", 0.3) + effect("rater", 0.2) +
  effect(c("person", "item"), 0.4) + effect(c("person", "rater"), 0.3) +
  effect(c("item", "rater"), 0.15) + rnorm(nrow(uni), sd = sqrt(1.2))

set.seed(20261023)
wide <- expand.grid(person = factor(seq_len(32)), item = factor(seq_len(8)))
person_effect <- MASS::mvrnorm(32, c(0, 0), matrix(c(2, 0.7, 0.7, 1.5), 2))
item_effect <- MASS::mvrnorm(8, c(0, 0), matrix(c(0.3, 0.08, 0.08, 0.2), 2))
noise <- MASS::mvrnorm(nrow(wide), c(0, 0), matrix(c(1, 0.3, 0.3, 0.8), 2))
y <- person_effect[as.integer(wide$person), ] + item_effect[as.integer(wide$item), ] + noise
wide$A <- y[, 1]
wide$B <- y[, 2]
long <- tidyr::pivot_longer(wide, c("A", "B"), names_to = "dimension", values_to = "score")
long <- long[long$dimension == "A" | as.integer(long$item) <= 5, ]
long$dimension <- factor(long$dimension, levels = c("A", "B"))

fixtures <- list(
  crossed = list(data = uni,
    formula = y ~ (1 | person) + (1 | item) + (1 | rater) +
      (1 | person:item) + (1 | person:rater) + (1 | item:rater)),
  multivariate = list(data = wide,
    formula = brms::bf(brms::mvbind(A, B) ~ (1 | p | person) + (1 | i | item)) +
      brms::set_rescor(TRUE)),
  long = list(data = long,
    formula = brms::bf(score ~ 0 + dimension + (0 + dimension | person) +
      (0 + dimension | item), sigma ~ 0 + dimension)),
  nested = list(data = facet::brennan,
    formula = Score ~ (1 | Person) + (1 | Task) + (1 | Rater) + (1 | Person:Task))
)
saveRDS(fixtures, file.path(cache, "fixtures.rds"))

failures <- character()
selected <- if (length(args) > 1) args[-1] else names(fixtures)
stopifnot(all(selected %in% names(fixtures)))
for (name in selected) {
  fixture <- fixtures[[name]]
  cat(format(Sys.time()), "START", name, "\n")
  flush.console()
  result <- tryCatch(gstudy(
    formula = fixture$formula, data = fixture$data, estimator = "brms",
    backend = "cmdstanr", chains = 4, cores = 4, iter = 4000, warmup = 2000,
    seed = 20261024, refresh = 0, control = list(adapt_delta = 0.999, max_treedepth = 12),
    file = file.path(cache, paste0(name, "-model")), file_refit = "always"
  ), error = function(e) e)
  if (inherits(result, "error")) {
    failures <- c(failures, name)
    cat("FAILED", name, conditionMessage(result), "\n")
    writeLines(conditionMessage(result), file.path(cache, paste0(name, "-error.txt")))
  } else {
    saveRDS(result, file.path(cache, paste0(name, "-gstudy.rds")))
    cat(format(Sys.time()), "COMPLETE", name, "\n")
  }
  flush.console()
}
writeLines(if (length(failures)) paste("FAILED", paste(failures, collapse = ",")) else "COMPLETE",
  file.path(cache, "sampling-status.txt"))
if (length(failures)) quit(status = 1)
