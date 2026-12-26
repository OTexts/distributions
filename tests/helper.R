# Functions used by the expressions in data/distributions

# distributional returns a list with one element per distribution
dens1 <- function(dist, x) density(dist, x)[[1]]
cdf1 <- function(dist, x) cdf(dist, x)[[1]]

quad <- function(f, lower, upper) {
  integrate(f, lower, upper, rel.tol = 1e-9, subdivisions = 2000)$value
}

# The distribution for an entry at one set of parameters
make_dist <- function(entry, parameters) {
  if (is_multivariate(entry)) {
    # The constructors take lists of vectors and matrices
    parameters <- lapply(parameters, \(p) if (length(p) > 1) list(p) else p)
  }
  do.call(getExportedValue("distributional", entry$constructor), parameters)
}

# Evaluate an R expression from the data file
evaluate <- function(expr, ...) {
  eval(parse(text = expr), list(...), parent.env(environment()))
}

is_discrete <- function(dist) {
  value <- generate(dist, 1)[[1]]
  is.integer(value) || is.logical(value) # Bernoulli variables are logical
}

# As a number, because the quantiles of a Bernoulli distribution are logical
quantiles <- function(dist, p) as.numeric(unlist(quantile(dist, p)))

# E[g(X)] by summation for counts, or by integration, split at quantiles to cope
# with peaks and long tails
expectation <- function(dist, g) {
  if (is_discrete(dist)) {
    x <- seq(0, 2 * quantiles(dist, 1 - 1e-12) + 20)
    return(sum(g(x) * dens1(dist, x)))
  }
  integrand <- function(x) {
    f <- dens1(dist, x)
    ifelse(f == 0, 0, g(x) * f) # g can overflow where the density underflows
  }
  # The first and last are the limits of the support
  breaks <- quantiles(dist, c(0, 0.001, 0.1, 0.5, 0.9, 0.999, 1))
  sum(mapply(
    \(a, b) quad(integrand, a, b),
    head(breaks, -1),
    tail(breaks, -1)
  ))
}

entries <- distribution_data()
univariate <- Filter(Negate(is_multivariate), entries)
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
