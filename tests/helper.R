# Functions used by the expressions in data/distributions

# distributional returns a list with one element per distribution
dens1 <- function(dist, x) {
  if (is_studentised_range(dist)) {
    do.call(studentised_range_density, c(list(x), unname(parameters(dist))))
  } else {
    density(dist, x)[[1]]
  }
}
cdf1 <- function(dist, x) cdf(dist, x)[[1]]

log_dens1 <- function(dist, x) {
  if (is_studentised_range(dist)) {
    log(dens1(dist, x))
  } else {
    density(dist, x, log = TRUE)[[1]]
  }
}

# distributional has no density for the Studentised Range distribution. Its cdf, from
# ptukey(), is not accurate for extreme values, and its quantiles, from qtukey(), are often
# NaN. So the density and quantiles are found here
is_studentised_range <- function(dist) family(dist) == "studentized_range"

# An average over the distribution of the estimated standard deviation s, as a sum over
# equally spaced values of log(s). The density at a large x comes from small s
studentised_range_average <- function(f, df, x) {
  lower <- min(-20 / df - 5 / sqrt(df), -log(x) - 5)
  log_s <- seq(lower, 4 / sqrt(df), length.out = 2001)
  weight <- exp(df * (log_s - expm1(2 * log_s) / 2))
  sum(weight * f(exp(log_s))) / sum(weight)
}
studentised_range_density <- function(x, k, df, m) {
  range <- log_range_density(k, m)
  sapply(x, \(x) {
    f <- \(s) s * exp(range(log(x * s)))
    if (x > 0 && x < Inf) studentised_range_average(f, df, x) else 0
  })
}
studentised_range_cdf <- function(x, k, df, m) {
  range <- range_cdf(k, m)
  sapply(x, \(x) studentised_range_average(\(s) range(pmin(x * s, 20)), df, x))
}
# The cdf of the largest of m independent ranges, and its log density as a function of log(w)
range_cdf <- local({
  known <- list()
  function(k, m) {
    key <- paste(k, m)
    if (is.null(known[[key]])) {
      w <- seq(0, 20, 0.01)
      known[[key]] <<- splinefun(w, normal_range(w, k)^m)
    }
    known[[key]]
  }
})
log_range_density <- local({
  known <- list()
  function(k, m) {
    key <- paste(k, m)
    if (is.null(known[[key]])) {
      w <- exp(seq(log(1e-3), log(40), length.out = 600))
      y <- log(m * normal_range_density(w, k)) + (m - 1) * log(normal_range(w, k))
      known[[key]] <<- splinefun(log(w), pmax(y, -1e3), method = "natural")
    }
    known[[key]]
  }
})

quad <- function(f, lower, upper, tol = 1e-9) {
  integrate(f, lower, upper, rel.tol = tol, subdivisions = 2000)$value
}

# For distributions with no closed form for these, m(r) gives the rth moment about zero
skewness_from <- function(m) {
  (m(3) - 3 * m(1) * m(2) + 2 * m(1)^3) / (m(2) - m(1)^2)^1.5
}
kurtosis_from <- function(m) {
  fourth <- m(4) - 4 * m(1) * m(3) + 6 * m(1)^2 * m(2) - 3 * m(1)^4
  fourth / (m(2) - m(1)^2)^2 - 3
}

# The cdf and density of the range of k standard Normal variables. The sums are very
# accurate, because the functions are smooth and are almost zero at both ends
normal_range <- function(w, k, z = seq(-9, 9, 0.05)) {
  cdf <- \(w) sum(stats::dnorm(z) * (stats::pnorm(z) - stats::pnorm(z - w))^(k - 1))
  0.05 * k * sapply(w, cdf)
}
normal_range_density <- function(w, k, z = seq(-9, 30, 0.05)) {
  inside <- \(w) pmax(stats::pnorm(z) - stats::pnorm(z - w), 0)^(k - 2)
  density <- \(w) sum(stats::dnorm(z) * stats::dnorm(z - w) * inside(w))
  0.05 * k * (k - 1) * sapply(w, density)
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
  if (is_studentised_range(dist)) {
    return(NULL) # the default methods need a density
  }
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
quantiles <- function(dist, p) {
  if (!is_studentised_range(dist)) {
    return(as.numeric(unlist(quantile(dist, p))))
  }
  par <- unname(parameters(dist))
  sapply(p, \(p) {
    f <- \(log_x) studentised_range_cdf(exp(log_x), par[[1]], par[[2]], par[[3]]) - p
    if (p %in% 0:1) {
      c(0, Inf)[p + 1]
    } else {
      exp(uniroot(f, c(-1, 3), extendInt = "upX", tol = 1e-12)$root)
    }
  })
}

# E[g(X)] by summation for counts, or by integration, split at quantiles to cope
# with peaks and long tails, plus the contribution of any point mass
expectation <- function(dist, g, tol = 1e-9) {
  # The density is approximate and not smooth, so use the transformation of a Normal variable
  if (family(dist) %in% c("gh", "gk")) {
    transform <- if (family(dist) == "gh") {
      \(...) gk:::z2gh(..., type = "generalised")
    } else {
      gk:::z2gk
    }
    x <- \(z) do.call(transform, c(list(z), parameters(dist)))
    integrand <- \(z) ifelse(dnorm(z) == 0, 0, g(x(z)) * dnorm(z))
    return(quad(integrand, -Inf, 0, tol) + quad(integrand, 0, Inf, tol))
  }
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

# Run the R code in one chunk of a chapter, to test a function defined there
source_chunk <- function(chapter, label, envir = parent.frame()) {
  code <- readLines(here::here(paste0(chapter, ".qmd")))
  start <- which(code == paste("#| label:", label))
  end <- start - 1 + which(code[start:length(code)] == "```")[1]
  eval(parse(text = code[start:(end - 1)]), envir)
}

# Values from the JavaScript for one distribution
evaluate_js <- function(name, parameters, x, p = 0.5) {
  input <- list(list(name = name, parameters = parameters, x = I(x), p = I(p)))
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  )
  jsonlite::fromJSON(output, simplifyDataFrame = FALSE)[[1]]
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
