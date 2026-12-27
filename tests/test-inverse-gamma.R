# Results in inverse-gamma.qmd which are not in the data file

for_each_inverse_gamma <- function(test) {
  # The first two have infinite means
  cases <- c(
    list(list(shape = 0.5, scale = 1), list(shape = 1, scale = 3)),
    entries$`inverse-gamma`$tests
  )
  for (p in cases) {
    X <- dist_inverse_gamma(p$shape, scale = p$scale)
    test(X, p$shape, p$scale, paste0("inverse gamma(", toString(p), ")"))
  }
}

test_that("the second argument is the reciprocal of the scale", {
  # https://github.com/mitchelloharawild/distributional/issues/108
  expect_equal(formalArgs(dist_inverse_gamma), c("shape", "rate", "scale"))
  expect_equal(format(dist_inverse_gamma(3, 2)), "InvGamma(3, 0.5)")
  expect_equal(format(dist_inverse_gamma(shape = 3, scale = 2)), "InvGamma(3, 2)")
  expect_equal(mean(dist_inverse_gamma(3, 2)), 0.5 / (3 - 1))
  expect_equal(mean(dist_inverse_gamma(3, scale = 2)), 2 / (3 - 1))
})

test_that("the other packages have the parameterisations stated", {
  density <- \(x) dens1(dist_inverse_gamma(3, scale = 2), x)
  x <- c(0.3, 1, 4)
  expect_equal(actuar::dinvgamma(x, 3, 1 / 2), density(x))
  expect_equal(actuar::dinvgamma(x, 3, scale = 2), density(x))
})

test_that("the Inverse Exponential is the case with shape 1", {
  for (beta in c(0.3, 1, 4)) {
    X <- dist_inverse_exponential(rate = 1 / beta)
    x <- beta * c(0.2, 1, 5)
    p <- c(0.1, 0.5, 0.95)
    expect_equal(cdf1(X, x), exp(-beta / x))
    expect_equal(cdf1(dist_inverse_gamma(1, scale = beta), x), exp(-beta / x))
    expect_equal(quantiles(X, p), -beta / log(p))
    # The reciprocal of an Exponential variable with rate beta
    expect_equal(cdf1(X, x), 1 - cdf1(dist_exponential(beta), 1 / x))
    expect_equal(median(X), beta / log(2))
  }
  expect_equal(round(1 / log(2), 2), 1.44)
})

test_that("moments of the reciprocal and logarithm are correct", {
  for_each_inverse_gamma(\(X, shape, scale, label) {
    expect_equal(
      expectation(X, \(x) 1 / x),
      shape / scale,
      tolerance = 1e-5,
      label = label
    )
    m <- log(scale) - digamma(shape)
    # By the change of variable y = log(x)
    of_log <- \(g) quad(\(y) g(y) * dens1(X, exp(y)) * exp(y), -8, 60, 1e-8)
    expect_equal(of_log(identity), m, tolerance = 1e-5, label = label)
    expect_equal(of_log(\(y) (y - m)^2), trigamma(shape), tolerance = 1e-5, label = label)
  })
})

test_that("the tail is a power law", {
  for_each_inverse_gamma(\(X, shape, scale, label) {
    x <- 1e5 * scale
    tail <- pgamma(scale / x, shape) # P(1/X < 1/x) without rounding error
    expect_equal(
      tail,
      (scale / x)^shape / gamma(shape + 1),
      tolerance = 1e-4,
      label = label
    )
    expect_equal(1 - cdf1(X, 5 * scale), pgamma(1 / 5, shape), label = label)
  })
})

test_that("the averages are in order, and the bounds for the median are correct", {
  for (shape in c(0.34, 0.5, 1, 1.5, 3, 10, 100)) {
    m <- median(dist_inverse_gamma(shape, scale = 1))
    expect_gt(m, 1 / (shape + 1))
    expect_gt(m, 1 / shape)
    expect_lt(m, 1 / (shape - 1 / 3))
    if (shape > 1) expect_lt(m, 1 / (shape - 1))
  }
})

test_that("the posterior for a Normal variance is correct", {
  set.seed(1)
  y <- rnorm(7, 3, 2)
  n <- length(y)
  v <- mean((y - 3)^2)
  prior <- dist_inverse_gamma(2.5, scale = 1.5)
  joint <- \(s) dens1(prior, s) * s^(-n / 2) * exp(-n * v / (2 * s))
  constant <- quad(joint, 0, Inf)
  posterior <- dist_inverse_gamma(2.5 + n / 2, scale = 1.5 + n * v / 2)
  s <- c(1, 3, 8)
  expect_equal(joint(s) / constant, dens1(posterior, s), tolerance = 1e-6)

  # With degrees of freedom and a scale
  df <- 5
  scale <- 1.5 / 2.5
  new_df <- df + n
  new_scale <- (df * scale + n * v) / new_df
  expect_equal(
    dens1(dist_inverse_gamma(new_df / 2, scale = new_df * new_scale / 2), s),
    dens1(posterior, s)
  )
})

test_that("the posterior is eventually narrower than the prior, but not always at first", {
  # The prior scale is 1 and the average squared deviation is 2, as in the figure
  posterior_variance <- \(prior_df, n) {
    df <- prior_df + n
    variance(dist_inverse_gamma(df / 2, scale = (prior_df + 2 * n) / 2))
  }
  expect_true(all(posterior_variance(5, 1:100) < posterior_variance(5, 0)))
  expect_gt(posterior_variance(50, 20), posterior_variance(50, 0))
  expect_lt(posterior_variance(50, 200), posterior_variance(50, 0))
})

test_that("the scaled inverse Chi-squared is an Inverse Gamma", {
  nu <- 5
  tau2 <- 1.7
  X <- dist_inverse_gamma(nu / 2, scale = nu * tau2 / 2)
  x <- c(0.5, 2, 6)
  expect_equal(cdf1(X, x), 1 - pchisq(nu * tau2 / x, nu))
  expect_equal(mean(X), nu * tau2 / (nu - 2))
  mode <- optimize(\(x) dens1(X, x), c(0, 5), maximum = TRUE, tol = 1e-8)$maximum
  expect_equal(mode, nu * tau2 / (nu + 2), tolerance = 1e-5)
  expect_lt(mode, tau2)
  expect_gt(mean(X), tau2)
})

test_that("the exponential family form is correct", {
  for_each_inverse_gamma(\(X, shape, scale, label) {
    x <- c(0.4, 1, 3)
    log_density <- shape * log(scale) - lgamma(shape) - (shape + 1) * log(x) - scale / x
    expect_equal(log(dens1(X, x)), log_density, label = label)
  })
})

test_that("the estimators are correct", {
  set.seed(2)
  x <- 1 / rgamma(200, 3, 2)
  target <- log(mean(1 / x)) + mean(log(x))
  shape <- uniroot(\(a) log(a) - digamma(a) - target, c(1e-3, 1e4), tol = 1e-10)$root
  minus_log_lik <- \(p) {
    -sum(density(dist_inverse_gamma(exp(p[1]), scale = exp(p[2])), x, log = TRUE)[[1]])
  }
  fit <- optim(c(0, 0), minus_log_lik, control = list(reltol = 1e-14))
  expect_equal(exp(fit$par), c(shape, shape / mean(1 / x)), tolerance = 1e-4)

  for_each_inverse_gamma(\(X, shape, scale, label) {
    if (shape > 2) {
      estimate <- 2 + mean(X)^2 / variance(X)
      expect_equal(estimate, shape, label = label)
      expect_equal(mean(X) * (estimate - 1), scale, label = label)
    }
  })
})

test_that("the conjugate priors for Exponential and Laplace parameters are correct", {
  y <- c(0.4, 1.1, 2.9, 0.2)
  prior <- dist_inverse_gamma(2.5, scale = 1.5)
  posterior <- dist_inverse_gamma(2.5 + 4, scale = 1.5 + sum(y))
  theta <- c(0.5, 1, 2)
  exponential <- sapply(theta, \(m) prod(dexp(y, 1 / m)))
  laplace <- sapply(theta, \(b) prod(exp(-y / b) / (2 * b)))
  for (likelihood in list(exponential, laplace)) {
    ratio <- dens1(prior, theta) * likelihood / dens1(posterior, theta)
    expect_equal(ratio, rep(ratio[1], 3))
  }
})
