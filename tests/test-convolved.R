# Formulas and claims in convolved.qmd. Those about distributional describe version
# 0.9.0.9000: if one of them fails, the package has changed, so check the text

G <- dist_gamma(3, 1)

test_that("the convolution integral gives the density and cdf of a sum", {
  f <- \(s) quad(\(x) dgamma(x, 3) * dexp(s - x, 0.5), 0, s)
  F <- \(s) quad(\(x) dgamma(x, 3) * pexp(s - x, 0.5), 0, s)
  total <- G + dist_exponential(0.5)
  expect_equal(dens1(total, 5), f(5), tolerance = 1e-5)
  expect_equal(cdf1(total, 5), F(5), tolerance = 1e-5)
  # A discrete variable plus a continuous one is continuous
  mixed <- dist_poisson(3) + G
  expect_equal(
    cdf1(mixed, 5),
    sum(dpois(0:5, 3) * pgamma(5 - 0:5, 3)),
    tolerance = 1e-5
  )
  # Average of three variables
  average <- sum(rep(dist_exponential(1), 3)) / 3
  expect_equal(dens1(average, 1.2), 3 * dgamma(3.6, 3), tolerance = 1e-4)
})

test_that("JavaScript densities of sums agree with integration", {
  skip_if(Sys.which("node") == "", "node is not installed")
  s <- c(0.5, 3, 5, 7.9, 9)
  script <- paste0(
    "import { convolutions } from './js/distributions.js';\n",
    "const s = [",
    toString(s),
    "];\nconsole.log(JSON.stringify(Object.values(convolutions).map((f) =>",
    " ({ x: s.map(f.x), y: s.map(f.y), sum: s.map(f.sum) }))));"
  )
  js <- withr::with_dir(
    here::here(),
    system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  pairs <- list(
    list(\(x) dgamma(x, 3), \(y) dexp(y, 0.5)),
    list(\(x) dunif(x, 0, 4), \(y) dunif(y, 0, 4)),
    list(\(x) dunif(x, 0, 8), dnorm)
  )
  for (i in seq_along(pairs)) {
    fx <- pairs[[i]][[1]]
    fy <- pairs[[i]][[2]]
    expect_equal(js[[i]]$x, fx(s))
    expect_equal(js[[i]]$y, fy(s))
    exact <- purrr::map_dbl(s, \(s) {
      # Split where a Uniform density or the reversed density starts or stops
      breaks <- sort(unique(pmin(pmax(c(0, 4, 8, 12, s, s - 4), 0), 12)))
      sum(mapply(
        \(a, b) quad(\(x) fx(x) * fy(s - x), a, b),
        head(breaks, -1),
        breaks[-1]
      ))
    })
    expect_equal(js[[i]]$sum, exact, tolerance = 1e-7)
  }
})

test_that("moments of a sum are as stated", {
  # Gamma: skewness 2 / sqrt(shape), excess kurtosis 6 / shape. The sum has shape 5
  shapes <- c(2, 3)
  sd <- sqrt(shapes)
  expect_equal(sum(sd^3 * 2 / sqrt(shapes)) / sum(sd^2)^1.5, 2 / sqrt(5))
  expect_equal(sum(sd^4 * 6 / shapes) / sum(sd^2)^2, 6 / 5)
  expect_error(skewness(dist_convolved(G, G)), "no applicable method")
  expect_error(kurtosis(dist_convolved(G, G)), "no applicable method")
  # Intervals which are too wide
  added <- 2 * qgamma(c(0.05, 0.95), 3)
  expect_gt(diff(pgamma(added, 6)), 0.9)
})

test_that("densities of the sums with names are correct", {
  hypoexponential <- \(s, a, b) a * b / (b - a) * (exp(-a * s) - exp(-b * s))
  expect_equal(
    hypoexponential(1.3, 1, 2.5),
    quad(\(x) dexp(x, 1) * dexp(1.3 - x, 2.5), 0, 1.3)
  )
  modified <- \(s, mu, sigma, beta) {
    beta *
      exp(beta^2 * sigma^2 / 2 - beta * (s - mu)) *
      pnorm((s - mu) / sigma - beta * sigma)
  }
  expect_equal(
    modified(1.3, 0.5, 2, 0.7),
    quad(\(y) dexp(y, 0.7) * dnorm(1.3 - y, 0.5, 2), 0, Inf)
  )
  difference <- dist_poisson(3) - dist_poisson(2)
  k <- -2:3
  expect_equal(
    dens1(difference, k),
    exp(-5) * 1.5^(k / 2) * besselI(2 * sqrt(6), abs(k)),
    tolerance = 1e-6
  )
})

test_that("operators return the distributions described", {
  s <- dist_sample(list(c(1, 2, 3)))
  expect_equal(family(G + 3), "transformed")
  expect_equal(family(dist_normal(0, 1) + 3), "normal")
  expect_equal(unlist(parameters(s + s)$x), c(2, 4, 6))
  expect_equal(mean(s + G), 5)
  expect_equal(family(G + dist_degenerate(3)), "transformed")
  # Sums with a known distribution
  known <- function(sum, exact) {
    expect_equal(family(sum), family(exact))
    expect_equal(parameters(sum), parameters(exact))
  }
  known(dist_cauchy(0, 1) + dist_cauchy(1, 2), dist_cauchy(1, 3))
  known(dist_cauchy(0, 1) - dist_cauchy(1, 2), dist_cauchy(-1, 3))
  known(dist_poisson(2) + dist_poisson(3), dist_poisson(5))
  known(dist_chisq(2) + dist_chisq(3), dist_chisq(5))
  known(dist_binomial(3, 0.2) + dist_binomial(4, 0.2), dist_binomial(7, 0.2))
  known(
    dist_negative_binomial(3, 0.2) + dist_negative_binomial(4, 0.2),
    dist_negative_binomial(7, 0.2)
  )
  known(G + dist_exponential(1), dist_gamma(4, 1))
  known(sum(rep(dist_exponential(1), 3)), dist_gamma(3, 1))
  expect_equal(family(dist_convolved(G, G)), "convolved")
  # The smallest value of a sample is lost, unless a zero is added. An atom is centred
  # on an interval, so half of it is included at the value itself
  two <- dist_sample(list(c(1, 2)))
  expect_equal(cdf(dist_convolved(two, two), 3.1), 0, tolerance = 1e-6)
  expect_equal(cdf(dist_convolved(two, two, dist_degenerate(0)), 3.1), 0.75)
  expect_equal(cdf(dist_convolved(two, two, dist_degenerate(0)), 2), 0.125)
  # Integers
  two <- dist_sample(list(1:2))
  expect_gt(cdf(dist_convolved(two, two), 2), 0.4)
  expect_equal(length(dist_convolved(c(G, G, G), dist_exponential(1:3))), 3)
  mvn <- dist_multivariate_normal(list(c(0, 1)), list(diag(2)))
  expect_error(mvn + mvn, "not yet supported")
  expect_equal(mean(G + dist_exponential(0.5)), 5)
  expect_equal(variance(G + dist_exponential(0.5)), 7)
})

test_that("the accuracy of sums is as described", {
  for (f in c("density", "cdf", "quantile", "generate")) {
    method <- getS3method(f, "dist_convolved", envir = asNamespace("distributional"))
    expect_equal(as.numeric(eval(formals(method)$n)), 4096)
    expect_equal(formals(method)$tail_p, 1e-6)
  }
  wide <- dist_exponential(1) + dist_exponential(1000)
  expect_warning(cdf(wide, 0.01), "too coarse")
  expect_no_warning(
    cauchy <- cdf(dist_convolved(dist_cauchy(0, 1), dist_cauchy(0, 1)), 2)
  )
  expect_lt(cauchy, 0.6)
})

# If this fails, the fault has been fixed, so remove the warning
test_that("an atom at the smallest value is lost from a sum", {
  claim <- dist_inflated(G, prob = 0.3)
  exact <- 0.09 + 0.42 * pgamma(1, 3) + 0.49 * pgamma(1, 6)
  expect_lt(cdf(claim + claim, 1), 0.001)
  zero <- dist_degenerate(0)
  expect_equal(cdf(dist_convolved(claim, claim, zero), 1), exact, tolerance = 1e-4)
  expect_equal(cdf(dist_convolved(claim, zero), 0), 0.15, tolerance = 1e-4)
  expect_lt(cdf(claim + claim + zero, 1), 0.001)
  rain <- dist_tweedie(1, 1, 1.5)
  expect_equal(cdf(rain, 0), exp(-2))
  expect_lt(cdf(rain + rain, 0.001), 0.001) # should be more than exp(-4)
  # Kept if another variable is an integer, or can be negative
  expect_equal(
    cdf(claim + dist_poisson(1), 0.5),
    dpois(0, 1) * (0.3 + 0.7 * pgamma(0.5, 3)),
    tolerance = 1e-4
  )
  expect_equal(
    cdf(claim + dist_normal(0, 1), 1),
    0.3 * pnorm(1) + 0.7 * quad(\(x) dgamma(x, 3) * pnorm(1 - x), 0, Inf),
    tolerance = 1e-3
  )
})

test_that("mean, variance and generating function of a random sum are correct", {
  # N Negative Binomial and Y Poisson, by summation
  pn <- dnbinom(0:200, 4, 0.5)
  s <- 0:300
  f <- colSums(pn * t(outer(s, 0:200, \(s, n) dpois(s, 1.5 * n))))
  mean_s <- sum(s * f)
  expect_equal(mean_s, 4 * 1.5)
  expect_equal(sum(s^2 * f) - mean_s^2, 4 * 1.5 + 8 * 1.5^2)
  g <- \(z) (0.5 / (1 - 0.5 * z))^4
  expect_equal(sum(exp(0.1 * s) * f), g(exp(1.5 * (exp(0.1) - 1))))
  expect_equal(f[1], g(exp(-1.5)))
  # Negative Binomial as a Poisson sum of Logarithmic variables, by generating functions
  size <- 2.5
  p <- 0.4
  z <- c(0, 0.3, 0.9)
  logarithmic <- log(1 - (1 - p) * z) / log(p)
  expect_equal(exp(-size * log(p) * (logarithmic - 1)), (p / (1 - (1 - p) * z))^size)
})

test_that("Wald's equation holds when adding variables until they exceed a limit", {
  # Exponential(1) variables until the total is more than 5. The number of terms is
  # one more than a Poisson(5) variable, and the excess is Exponential(1)
  set.seed(1)
  totals <- replicate(5000, {
    y <- cumsum(rexp(60))
    n <- which(y > 5)[1]
    c(n, y[n])
  })
  expect_equal(rowMeans(totals), c(6, 6), tolerance = 0.02)
})
