# Results in poisson-inverse-gaussian.qmd which are not in the data file

pig <- dist_poisson_inverse_gaussian
omega <- \(mu, lambda) sqrt(2 * lambda + lambda^2 / mu^2)
theta <- \(mu, lambda) 2 * mu^2 / (2 * mu^2 + lambda)

test_that("the parameterisations are correct", {
  mu <- 4
  tau <- 0.6
  expect_equal(variance(pig(mu, mu / tau)), mu + tau * mu^2)
  expect_equal(
    variance(dist_negative_binomial(1 / tau, 1 / (1 + tau * mu))),
    mu + tau * mu^2
  )
  expect_equal(variance(pig(mu, 1 / tau)), mu + tau * mu^3)
  w <- omega(mu, 7)
  th <- theta(mu, 7)
  expect_equal(w * th / (2 * sqrt(1 - th)), mu)
  expect_equal(w^2 * th / 2, 7)
  expect_equal(mu + mu * th / (2 * (1 - th)), variance(pig(mu, 7)))
  # In terms of a mean and variance
  expect_equal(variance(pig(5, 5^3 / (30 - 5))), 30)
})

test_that("the recurrence is correct", {
  for (par in entries$`poisson-inverse-gaussian`$tests) {
    mu <- par$mean
    lambda <- par$shape
    w <- omega(mu, lambda)
    th <- theta(mu, lambda)
    x <- 2:20
    f <- dens1(pig(mu, lambda), 0:20)
    expect_equal(f[1:2], exp(lambda / mu - w) * c(1, lambda / w))
    expect_equal(
      f[x + 1],
      th * (1 - 3 / (2 * x)) * f[x] + lambda^2 / (w^2 * x * (x - 1)) * f[x - 1]
    )
  }
})

test_that("the numbers in clusters have the stated distribution", {
  mu <- 5
  lambda <- 3
  th <- theta(mu, lambda)
  k <- 1:2000
  h <- exp(lgamma(k - 0.5) - lgamma(k + 1) + k * log(th)) /
    (2 * sqrt(pi) * (1 - sqrt(1 - th)))
  expect_equal(sum(h), 1)
  clusters <- omega(mu, lambda) * (1 - sqrt(1 - th))
  s <- c(0.2, 0.9)
  pgf <- sapply(s, \(s) sum(dens1(pig(mu, lambda), 0:1000) * s^(0:1000)))
  expect_equal(sapply(s, \(s) exp(clusters * (sum(h * s^k) - 1))), pgf)
})

test_that("comparisons with the Negative Binomial are correct", {
  for (mu in c(0.1, 1, 5, 40)) {
    for (ratio in c(1.05, 2, 10, 60)) {
      size <- mu / (ratio - 1)
      nb <- dist_negative_binomial(size, 1 / ratio)
      X <- pig(mu, mu * size)
      expect_equal(c(mean(X), variance(X)), c(mean(nb), variance(nb)))
      expect_lt(dens1(X, 0), dens1(nb, 0))
      facts <- entries$`poisson-inverse-gaussian`$facts
      expect_gt(evaluate(facts$skewness$r, mean = mu, shape = mu * size), skewness(nb))
      expect_gt(evaluate(facts$kurtosis$r, mean = mu, shape = mu * size), kurtosis(nb))
      expect_gt(theta(mu, mu * size), 1 - 1 / ratio)
      expect_equal(1 - 1 / ratio, mu^2 / (mu^2 + mu * size))
    }
  }
  # The limit of the ratio of successive probabilities
  f <- dens1(pig(5, 3), 4000:4001)
  expect_equal(f[2] / f[1], theta(5, 3), tolerance = 1e-3)
})

test_that("each distribution has a single peak", {
  for (mu in c(0.5, 3, 20)) {
    for (lambda in c(0.5, 5, 100)) {
      change <- sign(diff(log(dens1(pig(mu, lambda), 0:150))))
      expect_lte(sum(diff(change) != 0), 1)
      expect_equal(change[1] > 0, mu^2 * (lambda - 2) > lambda)
    }
  }
  # Two modes, at 0 and 1
  expect_equal(diff(dens1(pig(2, 8 / 3), 0:1)), 0)
})

test_that("the expected Poisson mean is updated correctly", {
  mu <- 3
  lambda <- 5
  w <- omega(mu, lambda)
  g <- \(y) dens1(dist_inverse_gaussian(mu, lambda), y)
  for (x in c(0, 1, 6)) {
    f <- dens1(pig(mu, lambda), x + 0:1)
    posterior <- quad(\(y) y * stats::dpois(x, y) * g(y), 0, Inf) / f[1]
    expect_equal(posterior, (x + 1) * f[2] / f[1])
    # Generalised Inverse Gaussian
    y <- c(0.5, 2, 9)
    ratio <- stats::dpois(x, y) *
      g(y) /
      (y^(x - 3 / 2) * exp(-(w^2 / lambda * y + lambda / y) / 2))
    expect_equal(ratio, rep(ratio[1], 3))
  }
})

test_that("it is an exponential family when omega is known", {
  w <- 4
  shape <- c(1, 3, 6)
  # From omega^2 = 2 lambda + lambda^2 / mu^2
  mean <- shape / sqrt(w^2 - 2 * shape)
  log_f <- sapply(1:3, \(i) density(pig(mean[i], shape[i]), 0:8, log = TRUE)[[1]])
  slope <- \(i) log_f[, i] - log_f[, 1] - (0:8) * (log(shape[i] / w) - log(shape[1] / w))
  expect_equal(slope(2), rep(slope(2)[1], 9))
  expect_equal(slope(3), rep(slope(3)[1], 9))
})

test_that("the maximum likelihood estimate of the mean is the sample mean", {
  source_chunk("poisson-inverse-gaussian", "fit-pig")
  x <- c(0, 0, 1, 7, 2, 0, 0, 3, 15, 1)
  fit <- parameters(fit_poisson_inverse_gaussian(x))
  minus_log_lik <- \(p) -sum(density(pig(exp(p[1]), exp(p[2])), x, log = TRUE)[[1]])
  best <- exp(optim(c(0, 0), minus_log_lik, control = list(reltol = 1e-14))$par)
  expect_equal(best, c(mean(x), fit$s), tolerance = 1e-3)
  expect_equal(fit$m, mean(x))
  # With no overdispersion, the shape is near the upper limit of the search
  x <- c(1, 2, 2, 2, 3, 3)
  shape <- parameters(fit_poisson_inverse_gaussian(x))$s
  expect_equal(log(shape), 2 * log(mean(x)) + 10, tolerance = 1e-3)
})

test_that("the moment estimate of the shape is inaccurate when the tail is long", {
  # The efficiency with a known mean, from the information and the variance of the
  # estimate of the dispersion, {mean((x - mu)^2) - mu} / mu^2
  efficiency <- \(mu, lambda) {
    x <- 0:20000
    f <- \(tau) dens1(pig(mu, mu / tau), x)
    tau <- mu / lambda
    h <- tau * 1e-4
    keep <- f(tau) > 1e-250
    score <- (log(f(tau + h)[keep]) - log(f(tau - h)[keep])) / (2 * h)
    information <- sum(f(tau)[keep] * score^2)
    estimate <- ((x - mu)^2 - mu) / mu^2
    1 / (information * sum(f(tau) * (estimate - tau)^2))
  }
  expect_gt(efficiency(1, 10), 0.6)
  expect_gt(theta(5, 2), 0.9)
  expect_lt(efficiency(5, 2), 0.3)
})

test_that("density() and cdf() underflow when f(0) does", {
  # The fault described in the notes. If this fails, delete the note
  expect_equal(dens1(pig(2000, 4e6), 2000), 0)
  expect_equal(dens1(pig(1e6, 1e6), 1e6), 0)
  expect_equal(cdf1(pig(2000, 4e6), 2000), 0)
  # quantile() doesn't finish, and only stopping the process interrupts it
  code <- "distributional::dist_poisson_inverse_gaussian(2000, 4e6) |> quantile(0.5)"
  expect_warning(
    status <- system2(
      file.path(R.home("bin"), "Rscript"),
      c("-e", shQuote(code)),
      stdout = FALSE,
      stderr = FALSE,
      timeout = 10
    ),
    "timed out"
  )
  expect_equal(status, 124)
})

test_that("the JavaScript is accurate for extreme parameters", {
  skip_if(Sys.which("node") == "", "node is not installed")
  # By integration, with the Inverse Gaussian density centred near its peak
  exact <- \(f, mu, lambda) {
    g <- \(y) sqrt(lambda / (2 * pi * y^3)) * exp(-lambda * (y - mu)^2 / (2 * mu^2 * y))
    sd <- sqrt(mu + mu^3 / lambda)
    breaks <- sort(unique(pmax(
      0,
      c(0, mu / c(20, 5, 2, 1), mu + c(-8, -4, -2, 2, 4, 8, 30, 100) * sd)
    )))
    sum(mapply(\(a, b) quad(\(y) f(y) * g(y), a, b), head(breaks, -1), tail(breaks, -1)))
  }
  for (par in list(c(1e4, 1e4), c(2000, 4e6), c(20, 1), c(5, 1e9))) {
    mu <- par[1]
    lambda <- par[2]
    x <- round(mu * c(0.7, 1, 1.4))
    js <- evaluate_js("poisson-inverse-gaussian", list(mean = mu, shape = lambda), x)
    if (lambda == 1e9) {
      expect_equal(js$pdf, stats::dpois(x, mu), tolerance = 1e-6)
      next
    }
    pdf <- sapply(x, \(x) exact(\(y) stats::dpois(x, y), mu, lambda))
    cdf <- sapply(x, \(x) exact(\(y) stats::ppois(x, y), mu, lambda))
    expect_equal(js$pdf, pdf, tolerance = 1e-6, label = toString(par))
    expect_equal(js$cdf, cdf, tolerance = 1e-6, label = toString(par))
  }
})
