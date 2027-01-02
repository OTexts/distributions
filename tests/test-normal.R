# Results in normal.qmd which are not in the data file

test_that("the table of probabilities is correct", {
  inside <- \(z) round(pnorm(z) - pnorm(-z), 4)
  expect_equal(inside(1:3), c(0.6827, 0.9545, 0.9973))
  expect_equal(round(inside(c(1.645, 1.96, 2.576)), 2), c(0.9, 0.95, 0.99))
})

test_that("central moments and Stein's identity are correct", {
  for (p in entries$normal$tests) {
    X <- dist_normal(p$mu, p$sigma)
    for (r in c(2, 4, 6)) {
      moment <- expectation(X, \(x) (x - p$mu)^r)
      expect_equal(moment, prod(seq(r - 1, 1, by = -2)) * p$sigma^r, tolerance = 1e-5)
    }
    expect_equal(expectation(X, \(x) abs(x - p$mu)), p$sigma * sqrt(2 / pi))
    expect_equal(
      expectation(X, \(x) (x - p$mu) * sin(x)),
      p$sigma^2 * expectation(X, cos),
      tolerance = 1e-5
    )
  }
})

test_that("the approximations are as accurate as stated", {
  z <- c(3, 5)
  tail <- pnorm(z, lower.tail = FALSE)
  expect_equal(round(dnorm(z) / z / tail - 1, 2), c(0.09, 0.04))
  z <- seq(0.1, 20, by = 0.1)
  tail <- pnorm(z, lower.tail = FALSE)
  expect_true(all((1 / z - 1 / z^3) * dnorm(z) < tail & tail < dnorm(z) / z))

  z <- seq(-6, 6, by = 0.001)
  error <- \(n) max(abs(pgamma(n + z * sqrt(n), n) - pnorm(z)))
  expect_equal(round(c(error(10), error(20)), 3), c(0.042, 0.030))
  uniform_sum <- \(x, n) {
    k <- 0:floor(x)
    sum((-1)^k * choose(n, k) * (x - k)^n) / factorial(n)
  }
  z <- seq(-4, 0, by = 0.01) # the error is symmetric
  exact <- sapply(6 + z, uniform_sum, n = 12)
  expect_equal(round(max(abs(exact - pnorm(z))), 3), 0.002)
})

test_that("results for related distributions are correct", {
  half <- dist_truncated(dist_normal(0, 2), lower = 0)
  expect_equal(dens1(half, 1:3), 2 * dnorm(1:3 / 2) / 2)
  expect_equal(mean(half), 2 * sqrt(2 / pi))
  expect_equal(variance(half), 4 * (1 - 2 / pi))

  mu <- 0.7
  sigma <- 1.3
  folded <- quad(\(x) x * (dnorm(x, mu, sigma) + dnorm(x, -mu, sigma)), 0, Inf)
  expect_equal(
    folded,
    sigma * sqrt(2 / pi) * exp(-mu^2 / (2 * sigma^2)) + mu * (1 - 2 * pnorm(-mu / sigma))
  )
  z <- (c(-1, 2) - mu) / sigma
  expect_equal(
    quad(\(x) x * dnorm(x, mu, sigma), -1, 2) / diff(pnorm(z)),
    mu + sigma * (dnorm(z[1]) - dnorm(z[2])) / (pnorm(z[2]) - pnorm(z[1]))
  )
  rate <- 0.8
  modified <- \(x) {
    rate *
      exp(-rate * (x - mu) + rate^2 * sigma^2 / 2) *
      pnorm((x - mu) / sigma - rate * sigma)
  }
  for (x in c(-1, 0.5, 3)) {
    exact <- quad(\(e) dnorm(x - e, mu, sigma) * dexp(e, rate), 0, Inf)
    expect_equal(modified(x), exact)
  }
})

test_that("the Fisher information is correct", {
  X <- dist_normal(1, 2)
  expect_equal(expectation(X, \(x) ((x - 1) / 4)^2), 1 / 4, tolerance = 1e-5)
  expect_equal(expectation(X, \(x) ((x - 1)^2 / 8 - 1 / 2)^2), 2 / 4, tolerance = 1e-5)
})

test_that("the variances of the variants are correct", {
  mu <- 0.7
  sigma <- 1.3
  folded <- \(x) dnorm(x, mu, sigma) + dnorm(x, -mu, sigma)
  expect_equal(quad(\(x) x^2 * folded(x), 0, Inf), mu^2 + sigma^2)

  for (limits in list(c(-1, 2), c(1, Inf), c(-Inf, 0))) {
    z <- (limits - mu) / sigma
    p <- diff(pnorm(z))
    moment <- \(r) quad(\(x) x^r * dnorm(x, mu, sigma), limits[1], limits[2]) / p
    zphi <- ifelse(is.finite(z), z * dnorm(z), 0)
    delta <- -diff(dnorm(z)) / p
    expect_equal(moment(1), mu + sigma * delta)
    expect_equal(moment(2) - moment(1)^2, sigma^2 * (1 - diff(zphi) / p - delta^2))
  }

  # The exponentially modified Gaussian, with rate 0.8
  modified <- \(x) {
    0.8 *
      exp(-0.8 * (x - mu) + 0.8^2 * sigma^2 / 2) *
      pnorm((x - mu) / sigma - 0.8 * sigma)
  }
  moment <- \(r) quad(\(x) x^r * modified(x), -15, 40)
  expect_equal(moment(1), mu + 1 / 0.8)
  expect_equal(moment(2) - moment(1)^2, sigma^2 + 1 / 0.8^2)
})

test_that("the variants can be constructed with distributional", {
  sigma <- 2
  for (mu in c(-3, 0, 1, 5)) {
    dist <- dist_normal(mu, sigma)
    folded <- dist_mixture(
      dist_truncated(dist, lower = 0),
      dist_truncated(-dist, lower = 0),
      weights = c(cdf(dist, 0, tail = "upper"), cdf(dist, 0))
    )
    x <- c(0.5, 1, 3, 8)
    expect_equal(dens1(folded, x), dnorm(x, mu, sigma) + dnorm(x, -mu, sigma))
    m <- sigma *
      sqrt(2 / pi) *
      exp(-mu^2 / (2 * sigma^2)) +
      mu * (1 - 2 * pnorm(-mu / sigma))
    expect_equal(mean(folded), m)
    expect_equal(variance(folded), mu^2 + sigma^2 - m^2)

    modified <- dist + dist_exponential(rate = 0.5)
    x <- mu + c(-4, 0, 2, 6)
    exact <- 0.5 * exp(-0.5 * (x - mu) + 0.5) * pnorm((x - mu) / sigma - 1)
    expect_equal(dens1(modified, x), exact, tolerance = 1e-4)
    expect_equal(mean(modified), mu + 2)
    expect_equal(variance(modified), sigma^2 + 4)
  }
})

test_that("the Box-Muller transform gives independent Normal variables", {
  # The joint characteristic function, integrated over the unit square
  joint <- \(s, t) {
    quad(
      \(u) {
        sapply(u, \(u1) {
          r <- sqrt(-2 * log(u1))
          quad(\(u2) cos(r * (s * cospi(2 * u2) + t * sinpi(2 * u2))), 0, 1)
        })
      },
      0,
      1
    )
  }
  expect_equal(joint(0.7, 0), exp(-0.7^2 / 2), tolerance = 1e-6)
  expect_equal(joint(0.7, 1.1), exp(-(0.7^2 + 1.1^2) / 2), tolerance = 1e-6)
})

test_that("the error function gives the cdf", {
  erf <- \(z) 2 / sqrt(pi) * quad(\(t) exp(-t^2), 0, z)
  z <- c(-2, 0.5, 1.7)
  expect_equal(pnorm(z), (1 + sapply(z / sqrt(2), erf)) / 2)
})

test_that("the estimators and natural parameters are correct", {
  # E[S^2] = sigma^2, so the maximum likelihood estimator has mean (n - 1) sigma^2 / n
  n <- 6
  s2 <- \(v) 4 * v / (n - 1)
  expect_equal(quad(\(v) s2(v) * dchisq(v, n - 1), 0, Inf), 4)

  eta <- c(1.5 / 0.6^2, -1 / (2 * 0.6^2))
  expect_equal(-eta[1] / (2 * eta[2]), 1.5)
  expect_equal(1 / sqrt(-2 * eta[2]), 0.6)
  x <- -1:3
  expect_equal(
    log(dens1(dist_normal(1.5, 0.6), x)),
    eta[1] * x + eta[2] * x^2 - 1.5^2 / (2 * 0.6^2) - log(0.6 * sqrt(2 * pi))
  )

  # The posterior for a known variance is proportional to prior times likelihood
  y <- c(1.2, 0.4, 2.5)
  v <- 1 / (1 / 2 + 3 / 4) # prior N(1, 2) and sigma^2 = 4
  posterior <- dnorm(x, v * (1 / 2 + 3 * mean(y) / 4), sqrt(v), log = TRUE)
  target <- dnorm(x, 1, sqrt(2), log = TRUE) +
    sapply(x, \(m) sum(dnorm(y, m, 2, log = TRUE)))
  expect_equal(diff(posterior), diff(target))
})

test_that("the variance of s^2, the mean of s and the variance of the median are correct", {
  mean_s <- \(n) sqrt(2 / (n - 1)) * exp(lgamma(n / 2) - lgamma((n - 1) / 2))
  for (n in c(2, 5, 10)) {
    moment <- \(r) quad(\(v) (v / (n - 1))^r * dchisq(v, n - 1), 0, Inf)
    expect_equal(moment(2) - 1, 2 / (n - 1), tolerance = 1e-5)
    expect_equal(moment(1 / 2), mean_s(n), tolerance = 1e-5)
  }
  expect_equal(round(mean_s(c(5, 10)), 3), c(0.940, 0.973))

  # The median of n = 2m + 1 values has the quantile function at a Beta(m + 1, m + 1) variable
  ratio <- \(n) n * quad(\(u) qnorm(u)^2 * dbeta(u, (n + 1) / 2, (n + 1) / 2), 0, 1)
  expect_equal(ratio(101), pi / 2, tolerance = 0.01)
  expect_equal(round(pi / 2, 2), 1.57)
})

test_that("the prediction interval has the right coverage", {
  # Given s, the new observation minus the mean is Normal with variance 1 + 1/n
  n <- 6
  margin <- \(v) qt(0.975, n - 1) * sqrt(v / (n - 1)) * sqrt(1 + 1 / n)
  coverage <- quad(
    \(v) (2 * pnorm(margin(v) / sqrt(1 + 1 / n)) - 1) * dchisq(v, n - 1),
    0,
    Inf
  )
  expect_equal(coverage, 0.95, tolerance = 1e-6)
})

test_that("the JavaScript distributions of sums are correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  # The density or probabilities of the sum of n variables at x
  js <- function(name, x, n) {
    script <- sprintf(
      "import { variableSums } from './js/distributions.js';
      const { pdf, mean, sd } = variableSums['%s'];
      console.log(JSON.stringify({ f: %s.map((x) => pdf(x, %d)), mean, sd }))",
      name,
      jsonlite::toJSON(x, digits = NA),
      n
    )
    output <- withr::with_dir(
      here::here(),
      system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
    )
    jsonlite::fromJSON(output)
  }
  variables <- list(
    Uniform = dist_uniform(0, 1),
    Normal = dist_normal(0, 1),
    Laplace = dist_laplace(0, 1),
    Exponential = dist_exponential(1),
    "Gamma(2, 1)" = dist_gamma(2, 1),
    "Chi-squared(1)" = dist_chisq(1),
    "Inverse Gaussian(1, 2)" = dist_inverse_gaussian(1, 2),
    "Bernoulli(0.2)" = dist_binomial(1, 0.2),
    "Binomial(4, 0.5)" = dist_binomial(4, 0.5),
    "Poisson(1)" = dist_poisson(1),
    "Geometric(0.5)" = dist_geometric(0.5),
    "Negative Binomial(2, 0.6)" = dist_negative_binomial(2, 0.6),
    "Poisson-Inverse Gaussian(1, 1)" = dist_poisson_inverse_gaussian(1, 1),
    Cauchy = dist_cauchy(0, 1)
  )
  # Characteristic functions of the continuous variables
  cf <- list(
    Uniform = \(t) ifelse(t == 0, 1, (exp(1i * t) - 1) / (1i * t)),
    Normal = \(t) exp(-t^2 / 2) + 0i,
    Laplace = \(t) 1 / (1 + t^2) + 0i,
    Exponential = \(t) 1 / (1 - 1i * t),
    "Gamma(2, 1)" = \(t) 1 / (1 - 1i * t)^2,
    "Chi-squared(1)" = \(t) 1 / sqrt(1 - 2i * t),
    "Inverse Gaussian(1, 2)" = \(t) exp(2 * (1 - sqrt(1 - 1i * t))),
    Cauchy = \(t) exp(-abs(t)) + 0i
  )
  listed <- system2(
    "node",
    c("--input-type=module", "-"),
    input = sprintf(
      "import { variableSums } from '%s'; console.log(Object.keys(variableSums).join('\\n'))",
      here::here("js/distributions.js")
    ),
    stdout = TRUE
  )
  expect_setequal(listed, names(variables))

  for (name in names(variables)) {
    dist <- variables[[name]]
    one <- js(name, c(0.3, 1, 2), 1)
    expect_equal(one$f[2:3], dens1(dist, c(1, 2)), tolerance = 1e-8, label = name)
    if (name != "Cauchy") {
      expect_equal(one$mean, mean(dist), tolerance = 1e-8, label = name)
      expect_equal(one$sd, sqrt(variance(dist)), tolerance = 1e-8, label = name)
    }
    for (n in c(6, 50)) {
      if (is.null(cf[[name]])) {
        # Repeated convolution of the probabilities
        x <- 0:150
        f <- dens1(dist, x)
        exact <- Reduce(
          \(a, b) sapply(x, \(s) sum(a[1:(s + 1)] * b[(s + 1):1])),
          rep(list(f), n)
        )
      } else {
        centre <- if (name == "Cauchy") 0 else n * mean(dist)
        scale <- if (name == "Cauchy") n else sqrt(n * variance(dist))
        x <- centre + c(-1.5, -0.5, 0, 0.7, 2, 3) * scale
        exact <- sapply(x, \(x) {
          quad(\(t) Re(exp(-1i * t * x) * cf[[name]](t)^n), 0, 10) /
            pi +
            quad(\(t) Re(exp(-1i * t * x) * cf[[name]](t)^n), 10, 400) / pi
        })
      }
      expect_lt(
        max(abs(js(name, x, n)$f - exact)) / max(exact),
        1e-5,
        label = paste(name, n)
      )
    }
  }
})

test_that("the interval for the variance needs an excess kurtosis of zero in large samples", {
  # s^2 has variance sigma^4 (kurtosis / n + 2 / (n - 1)), checked for Bernoulli(0.5) variables,
  # where the excess kurtosis is -2
  n <- 6
  s2 <- \(y) n / (n - 1) * (y / n) * (1 - y / n)
  p <- dbinom(0:n, n, 0.5)
  m <- sum(s2(0:n) * p)
  expect_equal(m, 1 / 4)
  expect_equal(sum((s2(0:n) - m)^2 * p), (-2 / n + 2 / (n - 1)) / 16)
})
