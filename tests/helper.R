# Functions used by the expressions in data/distributions

# distributional returns a list with one element per distribution
dens1 <- function(dist, x) density(dist, x)[[1]]
cdf1 <- function(dist, x) cdf(dist, x)[[1]]

quad <- function(f, lower, upper, tol = 1e-9) {
  integrate(f, lower, upper, rel.tol = tol, subdivisions = 2000)$value
}

# The distribution for an entry at one set of parameters
make_dist <- function(entry, parameters) {
  if (is_multivariate(entry) || has_labels(entry)) {
    # The constructors take lists of vectors and matrices
    parameters <- lapply(parameters, \(p) if (length(p) > 1) list(p) else p)
  }
  do.call(getExportedValue("distributional", entry$constructor), parameters)
}

# Evaluate an R expression from the data file
evaluate <- function(expr, ...) {
  eval(parse(text = expr), list(...), parent.env(environment()))
}

# Whether a fact holds for these parameters. Some moments don't always exist
applies <- function(fact, parameters, ...) {
  is.null(fact$r_when) || do.call(evaluate, c(fact$r_when, parameters, list(...)))
}

# The value from distributional, or NULL if it has no method for the distribution
package_value <- function(f, dist) {
  tryCatch(f(dist), error = \(e) {
    if (!grepl("no applicable method", conditionMessage(e))) {
      stop(e)
    }
    NULL
  })
}

is_discrete <- function(dist) {
  value <- generate(dist, 1)[[1]]
  is.integer(value) || is.logical(value) # Bernoulli variables are logical
}

# As a number, because the quantiles of a Bernoulli distribution are logical
quantiles <- function(dist, p) as.numeric(unlist(quantile(dist, p)))

# E[g(X)] by summation for counts, or by integration, split at quantiles to cope
# with peaks and long tails, plus the contribution of any point mass
expectation <- function(dist, g, tol = 1e-9) {
  if (is_discrete(dist)) {
    x <- seq(0, 2 * quantiles(dist, 1 - 1e-12) + 20)
    return(sum(g(x) * dens1(dist, x)))
  }
  integrand <- function(x) {
    f <- dens1(dist, x)
    ifelse(f == 0, 0, g(x) * f) # g can overflow where the density underflows
  }
  # A mixed distribution has positive probability at the lower limit of the support
  lower <- quantiles(dist, 0)
  mass <- if (is.finite(lower)) cdf1(dist, lower) else 0
  # The first and last are the limits of the support
  breaks <- quantiles(dist, mass + (1 - mass) * c(0, 0.001, 0.1, 0.5, 0.9, 0.999, 1))
  integrals <- mapply(
    \(a, b) quad(integrand, a, b, tol),
    head(breaks, -1),
    tail(breaks, -1)
  )
  sum(integrals) + if (mass > 0) mass * g(lower) else 0
}

entries <- distribution_data()
# Distributions of labels have no numerical quantiles or moments, so their facts are
# tested in their own files
univariate <- Filter(\(d) !is_multivariate(d) && !has_labels(d), entries)
multivariate <- Filter(is_multivariate, entries)

# Call test(entry, name, parameters, label) for all parameters of the entries, which
# are all the univariate distributions unless others are given
for_each_case <- function(test, entries = univariate) {
  for (name in names(entries)) {
    for (parameters in entries[[name]]$tests) {
      label <- paste0(name, "(", toString(parameters), ")")
      test(entries[[name]], name, parameters, label)
    }
  }
}

# A few distinct points from a multivariate distribution, one in each row
points_of <- function(dist, n) {
  withr::with_seed(1, unique(generate(dist, n)[[1]]))
}
