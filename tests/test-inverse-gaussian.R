# Results in inverse-gaussian.qmd which are not in the data file

for_each_inverse_gaussian <- function(test) {
  for (p in entries$`inverse-gaussian`$tests) {
    X <- dist_inverse_gaussian(p$mean, p$shape)
    test(X, p$mean, p$shape, paste0("inverse gaussian(", toString(p), ")"))
  }
}

test_that("an infinite mean gives the Lévy distribution", {
  x <- c(0.5, 2, 10)
  expect_equal(
    dens1(dist_inverse_gaussian(Inf, 3), x),
    dens1(dist_inverse_gamma(1 / 2, scale = 3 / 2), x)
  )
})

test_that("the parameterisations of other software are correct", {
  x <- c(0.5, 2, 10)
  f <- dens1(dist_inverse_gaussian(2, 3), x)
  expect_equal(actuar::dinvgauss(x, 2, 3), f)
  expect_equal(actuar::dinvgauss(x, 2, dispersion = 1 / 3), f)
  # The variance function of the generalised linear model
  expect_equal(inverse.gaussian()$variance(2), 8)
  expect_equal(variance(dist_inverse_gaussian(2, 3)), 8 / 3)
})

test_that("the first passage time is Inverse Gaussian", {
  # The integral of the first passage density with the Normal density of later
  # movements is the density of the position beyond the level
  d <- 1.3
  v <- 0.8
  sigma <- 0.6
  passage <- dist_inverse_gaussian(d / v, d^2 / sigma^2)
  t <- 2.5
  y <- d + 0.4
  later <- quad(
    \(s) dens1(passage, s) * dnorm(y, d + v * (t - s), sigma * sqrt(t - s)),
    0,
    t,
    1e-8
  )
  expect_equal(later, dnorm(y, v * t, sigma * sqrt(t)), tolerance = 1e-6)
  expect_equal(variance(passage), d * sigma^2 / v^3)

  # The first term of the cdf is the probability of being beyond d at time x
  mu <- d / v
  lambda <- d^2 / sigma^2
  a <- sqrt(lambda / t) * (t / mu - 1)
  expect_equal(pnorm(a), 1 - pnorm(d, v * t, sigma * sqrt(t)))
})

test_that("the sum has an Inverse Gaussian distribution if shape / mean^2 is the same", {
  ratio <- 0.7
  means <- c(1, 2.5)
  dists <- lapply(means, \(m) dist_inverse_gaussian(m, ratio * m^2))
  total <- dist_inverse_gaussian(sum(means), ratio * sum(means)^2)
  for (z in c(1, 3, 8)) {
    p <- quad(\(y) cdf1(dists[[1]], z - y) * dens1(dists[[2]], y), 0, z)
    expect_equal(p, cdf1(total, z), tolerance = 1e-6)
  }
})

test_that("moments of the reciprocal are correct", {
  for_each_inverse_gaussian(\(X, mean, shape, label) {
    m <- 1 / mean + 1 / shape
    expect_equal(expectation(X, \(x) 1 / x), m, tolerance = 1e-5, label = label)
    v <- expectation(X, \(x) (1 / x - m)^2)
    expect_equal(v, 1 / (mean * shape) + 2 / shape^2, tolerance = 1e-5, label = label)
  })
})

test_that("the exponential family form is correct", {
  for_each_inverse_gaussian(\(X, mean, shape, label) {
    x <- c(0.4, 1, 3)
    rest <- log(dens1(X, x)) + shape * x / (2 * mean^2) + shape / (2 * x) + 1.5 * log(x)
    expect_equal(rest, rep(rest[1], 3), label = label)
  })
})

test_that("the smaller root has the probability stated", {
  for_each_inverse_gaussian(\(X, mean, shape, label) {
    for (x in mean * c(0.2, 0.6, 0.95)) {
      larger <- mean^2 / x
      q <- \(x) shape * (x - mean)^2 / (mean^2 * x)
      expect_equal(q(larger), q(x), label = label)
      slope <- \(x) abs(shape / mean^2 * (1 - mean^2 / x^2))
      weights <- c(dens1(X, x) / slope(x), dens1(X, larger) / slope(larger))
      expect_equal(weights[1] / sum(weights), mean / (mean + x), label = label)
    }
  })
})

test_that("the hazard rises, then falls towards its limit", {
  # Using logs, because the survival function can be very small
  hazard <- \(x, mean, shape) {
    log_survival <- actuar::pinvgauss(x, mean, shape, lower.tail = FALSE, log.p = TRUE)
    exp(actuar::dinvgauss(x, mean, shape, log = TRUE) - log_survival)
  }
  for_each_inverse_gaussian(\(X, mean, shape, label) {
    limit <- shape / (2 * mean^2)
    h <- hazard(mean * 10^seq(-2.5, 3, by = 0.02), mean, shape)
    peak <- which.max(h)
    expect_true(all(diff(h[1:peak]) >= 0), label = label)
    expect_true(all(diff(h[peak:length(h)]) < 0), label = label)
    expect_lt(h[1], 0.02 * limit)
    expect_equal(tail(h, 1), limit, tolerance = 0.01, label = label)
  })
  # For a large ratio of shape to mean, the peak is far into the tail
  x <- 10^seq(-1, 2, by = 0.01)
  peak <- x[which.max(hazard(x, 1, 5))]
  expect_lt(1 - cdf1(dist_inverse_gaussian(1, 5), peak), 0.003)
})

test_that("the skewness is between those of the Gamma and Lognormal", {
  cv <- c(0.1, 0.5, 1, 3)
  expect_equal(3 * cv, 3 * sqrt(1 / (1 / cv^2))) # mean 1, shape 1 / cv^2
  gamma <- skewness(dist_gamma(1 / cv^2, 1 / cv^2))
  lognormal <- skewness(dist_lognormal(0, sqrt(log(1 + cv^2))))
  expect_equal(gamma, 2 * cv)
  expect_true(all(gamma < 3 * cv & 3 * cv < lognormal))
})

# The density of the Generalised Inverse Gaussian distribution
dgig <- function(x, p, psi, chi) {
  k <- besselK(sqrt(psi * chi), abs(p))
  (psi / chi)^(p / 2) / (2 * k) * x^(p - 1) * exp(-(psi * x + chi / x) / 2)
}

test_that("the Generalised Inverse Gaussian density, moments and cases are correct", {
  x <- c(0.3, 1, 3)
  psi <- 1.3
  chi <- 2.1
  for (p in c(-2.2, -0.5, 0, 0.5, 1.7)) {
    expect_equal(quad(\(x) dgig(x, p, psi, chi), 0, Inf), 1, tolerance = 1e-6)
    for (r in c(-1, 0.6, 2)) {
      moment <- (chi / psi)^(r / 2) *
        besselK(sqrt(psi * chi), abs(p + r)) /
        besselK(sqrt(psi * chi), abs(p))
      expect_equal(
        quad(\(x) x^r * dgig(x, p, psi, chi), 0, Inf),
        moment,
        tolerance = 1e-6
      )
    }
    expect_equal(dgig(1 / x, p, psi, chi) / x^2, dgig(x, -p, chi, psi))
  }
  expect_equal(
    dgig(x, -0.5, psi, chi),
    dens1(dist_inverse_gaussian(sqrt(chi / psi), chi), x)
  )
  reciprocal <- dist_inverse_gaussian(sqrt(psi / chi), psi)
  expect_equal(dgig(x, 0.5, psi, chi), dens1(reciprocal, 1 / x) / x^2)
  expect_equal(dgig(x, 1.7, psi, 1e-8), dgamma(x, 1.7, psi / 2), tolerance = 1e-4)
  expect_equal(
    dgig(x, -1.7, 1e-8, chi),
    dens1(dist_inverse_gamma(1.7, scale = chi / 2), x),
    tolerance = 1e-4
  )
})

test_that("the estimators and their distributions are correct", {
  set.seed(1)
  x <- generate(dist_inverse_gaussian(2, 5), 100)[[1]]
  estimates <- c(mean(x), 1 / (mean(1 / x) - 1 / mean(x)))
  minus_log_lik <- \(p) {
    -sum(density(dist_inverse_gaussian(exp(p[1]), exp(p[2])), x, log = TRUE)[[1]])
  }
  fit <- optim(c(0, 0), minus_log_lik, control = list(reltol = 1e-14))
  expect_equal(exp(fit$par), estimates, tolerance = 1e-4)

  n <- 5
  samples <- matrix(generate(dist_inverse_gaussian(2, 5), 2e5)[[1]], ncol = n)
  means <- rowMeans(samples)
  inverse_shape <- rowMeans(1 / samples) - 1 / means
  scaled <- n * 5 * inverse_shape
  p <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  expect_equal(ecdf(scaled)(qchisq(p, n - 1)), p, tolerance = 0.02)
  expect_equal(
    ecdf(means)(quantiles(dist_inverse_gaussian(2, n * 5), p)),
    p,
    tolerance = 0.02
  )
  expect_lt(abs(cor(rank(scaled), rank(means))), 0.02)
  # E[1/V] = 1/(df - 2) for a Chi-squared variable V, so E[estimate] = n shape / (n - 3)
  expect_equal(quad(\(v) dchisq(v, 7) / v, 0, Inf), 1 / 5, tolerance = 1e-6)
})

test_that("the cumulant generating functions are inverses, apart from signs", {
  v <- 0.8
  sigma <- 0.6
  position <- \(s) v * s + sigma^2 * s^2 / 2
  log_mgf <- \(t) {
    mean <- 1 / v
    shape <- 1 / sigma^2
    shape / mean * (1 - sqrt(1 - 2 * mean^2 * t / shape))
  }
  t <- c(-2, -0.5, 0.3)
  expect_equal(position(-log_mgf(t)), -t)
})

test_that("a Birnbaum-Saunders distribution is an equal mixture", {
  # Shape a and scale b: (sqrt(X / b) - sqrt(b / X)) / a is Normal
  a <- 0.7
  b <- 1.5
  x <- c(0.5, 1.5, 4)
  birnbaum_saunders <- pnorm((sqrt(x / b) - sqrt(b / x)) / a)
  first <- cdf1(dist_inverse_gaussian(b, b / a^2), x)
  second <- 1 - cdf1(dist_inverse_gaussian(1 / b, 1 / (a^2 * b)), 1 / x)
  expect_equal((first + second) / 2, birnbaum_saunders)
})

test_that("the cdf is accurate where its usual formula overflows", {
  expect_lt(exp(2 * 354), Inf)
  expect_equal(exp(2 * 356), Inf)
  p <- cdf1(dist_inverse_gaussian(1, 1000), c(0.95, 1, 1.05))
  density <- \(x) dens1(dist_inverse_gaussian(1, 1000), x)
  expect_equal(p[3] - p[1], quad(density, 0.95, 1.05), tolerance = 1e-6)
  expect_equal(p[2], quad(density, 0.5, 1), tolerance = 1e-6)
})
