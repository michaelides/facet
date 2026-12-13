# Independent test oracle: no facet implementation helpers are used here.
gref_divisors <- function(components, n, object, residual, aggregation = NULL,
  facet_n = NULL, scaled = TRUE) {
  out <- stats::setNames(rep(1, length(components)), components)
  if (!scaled) return(out)
  for (f in aggregation) {
    if (is.null(n[[f]]) && !is.null(facet_n[[f]])) n[[f]] <- facet_n[[f]]
  }
  for (component in components) {
    if (component == object) next
    facets <- strsplit(if (component == "Residual") residual else component, ":", fixed = TRUE)[[1]]
    facets <- setdiff(facets, object)
    out[component] <- prod(unlist(n[intersect(facets, names(n))]))
  }
  out
}

gref_metrics <- function(variances, n, object = "person", universe = object,
  residual = "person:item:rater", aggregation = NULL, error = NULL,
  facet_n = c(person = 30, item = 8, rater = 4), scaled = TRUE,
  cut_score = 0, mu_y = 0.5) {
  components <- names(variances)
  divisor <- gref_divisors(components, n, object, residual, aggregation, facet_n, scaled)
  absolute <- !(components %in% universe) & !(components %in% aggregation)
  if (!is.null(error)) absolute <- absolute & components %in% error
  relative <- absolute & vapply(components, function(comp) {
    comp == "Residual" || object %in% strsplit(comp, ":", fixed = TRUE)[[1]]
  }, logical(1))
  u <- sum(variances[universe])
  er <- sum((variances / divisor)[relative])
  ea <- sum((variances / divisor)[absolute])
  adjustment <- (mu_y - cut_score)^2
  c(uni = u, sigma2_delta = er, sigma2_delta_abs = ea,
    g = u / (u + er), phi = u / (u + ea),
    sem_rel = sqrt(er), sem_abs = sqrt(ea),
    phi_cut = (u + adjustment) / (u + ea + adjustment))
}

gref_composite <- function(matrices, weights, n_per_dim, universe = "person",
  object = "person", residual = "person:item:rater", aggregation = NULL,
  error = NULL, facet_n = c(person = 30, item = 8, rater = 4), scaled = TRUE) {
  components <- names(matrices)
  dims <- names(weights)
  factors <- lapply(n_per_dim, function(n) {
    gref_divisors(components, n, object, residual, aggregation, facet_n, scaled)
  })
  unscaled <- vapply(matrices, function(m) as.numeric(t(weights) %*% m %*% weights), numeric(1))
  divided <- vapply(components, function(comp) {
    sf <- vapply(dims, function(d) factors[[d]][comp], numeric(1))
    as.numeric(t(weights) %*% (matrices[[comp]] / sqrt(outer(sf, sf))) %*% weights)
  }, numeric(1))
  absolute <- !(components %in% universe) & !(components %in% aggregation)
  if (!is.null(error)) absolute <- absolute & components %in% error
  relative <- absolute & vapply(components, function(comp) {
    comp == "Residual" || object %in% strsplit(comp, ":", fixed = TRUE)[[1]]
  }, logical(1))
  u <- sum(unscaled[universe]); er <- sum(divided[relative]); ea <- sum(divided[absolute])
  c(uni = u, sigma2_delta = er, sigma2_delta_abs = ea,
    g = u / (u + er), phi = u / (u + ea), sem_rel = sqrt(er), sem_abs = sqrt(ea))
}
