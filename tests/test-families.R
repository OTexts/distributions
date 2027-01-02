# Results and tables in families.qmd

# ---- Transformations ----

test_that("the table of transformations is correct", {
  p <- c(0.05, 0.3, 0.6, 0.95)
  # An increasing transformation maps quantiles to quantiles, and a decreasing one
  # reverses their order
  maps <- function(from, g, to, increasing = TRUE) {
    q <- g(quantiles(from, p))
    expect_equal(cdf1(to, q), if (increasing) p else 1 - p, tolerance = 1e-6)
  }
  maps(dist_uniform(0, 1), \(x) -log(x), dist_exponential(1), FALSE)
  maps(dist_normal(1, 0.5), exp, dist_lognormal(1, 0.5))
  maps(dist_exponential(1), \(x) x^(1 / 2.5), dist_weibull(2.5, 1))
  # dist_pareto() is type II, so subtract the minimum
  maps(dist_exponential(1.7), \(x) exp(x) - 1, dist_pareto(1.7, 1))
  maps(dist_gamma(2.5, 3), \(x) 1 / x, dist_inverse_gamma(2.5, scale = 3), FALSE)
  # Beta prime, as beta * Y / alpha has an F distribution
  maps(dist_beta(2, 3), \(x) 3 / 2 * x / (1 - x), dist_f(4, 6))
  # A square takes both tails
  x <- c(0.2, 1, 3)
  Z <- dist_normal(0, 1)
  expect_equal(
    (dens1(Z, sqrt(x)) + dens1(Z, -sqrt(x))) / (2 * sqrt(x)),
    dens1(dist_chisq(1), x)
  )
})

test_that("the density of a transformed variable is correct", {
  y <- c(0.5, 2, 4)
  X <- dist_normal(1, 0.5)
  expect_equal(dens1(X, log(y)) / y, dens1(dist_lognormal(1, 0.5), y))
})

test_that("the logarithms of three families are in location-scale families", {
  x <- c(0.5, 1, 3)
  mu <- 0.7
  sigma <- 0.4
  # -X is Gumbel with location -mu
  expect_equal(
    1 - cdf1(dist_gumbel(-mu, sigma), -log(x)),
    cdf1(dist_weibull(1 / sigma, exp(mu)), x)
  )
  # Log-logistic with scale exp(mu) and shape 1 / sigma
  expect_equal(
    cdf1(dist_logistic(mu, sigma), log(x)),
    1 / (1 + (x / exp(mu))^(-1 / sigma))
  )
})

# ---- Order statistics ----

order_cdf <- function(F, n, k) {
  purrr::map_dbl(F, \(u) sum(choose(n, k:n) * u^(k:n) * (1 - u)^(n - k:n)))
}

test_that("the cdf and density of an order statistic are correct", {
  X <- dist_gamma(2, 1)
  x <- c(0.5, 1.5, 4)
  n <- 7
  k <- 3
  u <- cdf1(X, x)
  density <- \(x) {
    u <- cdf1(X, x)
    factorial(n) /
      factorial(k - 1) /
      factorial(n - k) *
      u^(k - 1) *
      (1 - u)^(n - k) *
      dens1(X, x)
  }
  expect_equal(purrr::map_dbl(x, \(b) quad(density, 0, b)), order_cdf(u, n, k))
  expect_equal(order_cdf(u, n, k), cdf1(dist_beta(k, n - k + 1), u))
  expect_equal(mean(dist_beta(k, n - k + 1)), k / (n + 1))
  expect_equal(order_cdf(u, n, n), u^n)
  expect_equal(order_cdf(u, n, 1), 1 - (1 - u)^n)
})

test_that("the cdf of an order statistic holds for a discrete distribution", {
  # The second of three Bernoulli(0.3) values is 0 if at least two are
  x <- as.matrix(expand.grid(0:1, 0:1, 0:1))
  f <- apply(x, 1, \(x) prod(dbinom(x, 1, 0.3)))
  second <- apply(x, 1, \(x) sort(x)[2])
  expect_equal(sum(f[second == 0]), order_cdf(0.7, 3, 2))
})

test_that("the minimum or maximum stays in the same family", {
  x <- c(0.3, 1, 2)
  upper <- \(dist, x) 1 - cdf1(dist, x)
  expect_equal(
    upper(dist_exponential(1), x) * upper(dist_exponential(2.5), x),
    upper(dist_exponential(3.5), x)
  )
  shape <- 1.7
  expect_equal(
    upper(dist_weibull(shape, 1), x) * upper(dist_weibull(shape, 3), x),
    upper(dist_weibull(shape, (1 + 3^-shape)^(-1 / shape)), x)
  )
  expect_equal(
    upper(dist_geometric(0.2), 0:4) * upper(dist_geometric(0.5), 0:4),
    upper(dist_geometric(1 - 0.8 * 0.5), 0:4)
  )
  expect_equal(
    cdf1(dist_gumbel(1, 2), x) * cdf1(dist_gumbel(0, 2), x),
    cdf1(dist_gumbel(2 * log(exp(1 / 2) + 1), 2), x)
  )
})

test_that("the cdf of the range is correct", {
  n <- 4
  range_cdf <- \(f, F, r, lower, upper) {
    n * quad(\(x) f(x) * (F(x + r) - F(x))^(n - 1), lower, upper)
  }
  # The range of Uniform variables is Beta(n - 1, 2), split where F reaches 1
  expect_equal(
    range_cdf(dunif, punif, 0.6, 0, 0.4) + range_cdf(dunif, punif, 0.6, 0.4, 1),
    pbeta(0.6, n - 1, 2)
  )
  expect_equal(range_cdf(dnorm, pnorm, 2, -Inf, Inf), ptukey(2, n, Inf), tolerance = 1e-6)
})

test_that("the figure of order statistics is as described", {
  # The smallest of five is Exponential with rate 5, and the largest has mode log(5)
  largest <- \(x) 5 * pexp(x)^4 * dexp(x)
  mode <- optimise(largest, c(0, 5), maximum = TRUE)$maximum
  expect_equal(mode, log(5), tolerance = 1e-4)
  expect_equal(round(mode, 1), 1.6)
})

# ---- Sums ----

test_that("the table of sums is correct for continuous distributions", {
  s <- c(0.7, 2, 5)
  positive <- function(X, Y, sum) {
    f <- purrr::map_dbl(s, \(s) quad(\(x) dens1(X, x) * dens1(Y, s - x), 0, s))
    expect_equal(f, dens1(sum, s), tolerance = 1e-6)
  }
  real <- function(X, Y, sum) {
    f <- purrr::map_dbl(s, \(s) quad(\(x) dens1(X, x) * dens1(Y, s - x), -Inf, Inf))
    expect_equal(f, dens1(sum, s), tolerance = 1e-6)
  }
  real(dist_normal(1, 2), dist_normal(-0.5, 1.5), dist_normal(0.5, 2.5))
  real(dist_cauchy(1, 2), dist_cauchy(-0.5, 0.7), dist_cauchy(0.5, 2.7))
  positive(dist_gamma(1.5, 2), dist_gamma(2.2, 2), dist_gamma(3.7, 2))
  positive(dist_exponential(1.3), dist_exponential(1.3), dist_gamma(2, 1.3))
  positive(dist_chisq(3), dist_chisq(4), dist_chisq(7))
  positive(
    dist_inverse_gaussian(1, 0.8 * 1),
    dist_inverse_gaussian(2, 0.8 * 2^2),
    dist_inverse_gaussian(3, 0.8 * 3^2)
  )
})

test_that("the table of sums is correct for discrete distributions", {
  s <- 0:6
  counts <- function(X, Y, sum) {
    f <- purrr::map_dbl(s, \(s) sum(dens1(X, 0:s) * dens1(Y, s - 0:s)))
    expect_equal(f, dens1(sum, s))
  }
  # Without distributional's warnings for values other than 0 and 1
  bernoulli <- dist_binomial(1, 0.3)
  expect_equal(dens1(bernoulli, 0:1), dens1(dist_bernoulli(0.3), 0:1))
  counts(bernoulli, bernoulli, dist_binomial(2, 0.3))
  counts(dist_binomial(4, 0.3), dist_binomial(3, 0.3), dist_binomial(7, 0.3))
  counts(dist_poisson(1.2), dist_poisson(2), dist_poisson(3.2))
  counts(dist_geometric(0.3), dist_geometric(0.3), dist_negative_binomial(2, 0.3))
  counts(
    dist_negative_binomial(1.5, 0.3),
    dist_negative_binomial(2, 0.3),
    dist_negative_binomial(3.5, 0.3)
  )
})

test_that("the table of sums is correct for multivariate distributions", {
  p <- c(0.2, 0.3, 0.5)
  target <- c(2, 1, 2)
  x <- subset(expand.grid(a = 0:2, b = 0:2, c = 0:2), a + b + c == 2)
  f <- apply(x, 1, \(x) {
    if (any(x > target)) {
      return(0)
    }
    dmultinom(x, prob = p) * dmultinom(target - x, prob = p)
  })
  expect_equal(sum(f), dmultinom(target, prob = p))

  sigma1 <- rbind(c(2, 0.5), c(0.5, 1))
  sigma2 <- rbind(c(1, -0.3), c(-0.3, 1.5))
  log_mgf <- \(t, mu, sigma) sum(t * mu) + drop(t %*% sigma %*% t) / 2
  t <- c(0.4, -0.7)
  expect_equal(
    log_mgf(t, c(1, 2), sigma1) + log_mgf(t, c(0, -1), sigma2),
    log_mgf(t, c(1, 1), sigma1 + sigma2)
  )
})

test_that("the mean and variance of a random sum are correct", {
  # N ~ Binomial(3, 0.4) and Y ~ Poisson(2), so S given N = n is Poisson(2n)
  n <- 0:3
  s <- 0:60
  f <- drop(outer(s, n, \(s, n) dpois(s, 2 * n)) %*% dbinom(n, 3, 0.4))
  expect_equal(sum(s * f), 1.2 * 2)
  expect_equal(sum(s^2 * f) - 2.4^2, 1.2 * 2 + 3 * 0.4 * 0.6 * 2^2)
})

test_that("compound Poisson distributions are as stated", {
  # Negative Binomial from Logarithmic variables, by its generating function
  size <- 2.5
  prob <- 0.3
  s <- c(0.1, 0.5, 0.9)
  logarithmic <- log(1 - (1 - prob) * s) / log(prob)
  expect_equal(
    exp(-size * log(prob) * (logarithmic - 1)),
    (prob / (1 - (1 - prob) * s))^size
  )
  # Tweedie: P(S = 0) and the mean and variance give the Poisson and Gamma parameters
  mu <- 2
  phi <- 0.8
  power <- 1.4
  lambda <- mu^(2 - power) / (phi * (2 - power))
  shape <- (2 - power) / (power - 1)
  scale <- phi * (power - 1) * mu^(power - 1)
  X <- dist_tweedie(mu, phi, power)
  expect_equal(cdf1(X, 0), exp(-lambda))
  expect_equal(mean(X), lambda * shape * scale)
  expect_equal(variance(X), lambda * scale^2 * shape * (1 + shape))
  n <- 1:80
  x <- 1.5
  expect_equal(dens1(X, x), sum(dpois(n, lambda) * dgamma(x, n * shape, scale = scale)))
})

# ---- Mixtures ----

test_that("the mixtures listed are correct", {
  x <- 0:4
  positive <- c(0.3, 1, 4)
  mix <- \(x, f, w, upper) {
    purrr::map_dbl(x, \(x) quad(\(t) f(x, t) * dens1(w, t), 0, upper))
  }
  expect_equal(
    mix(x, dpois, dist_gamma(2.5, 1.5), Inf),
    dens1(dist_negative_binomial(2.5, 1.5 / 2.5), x),
    tolerance = 1e-6
  )
  expect_equal(
    mix(x, \(x, p) dbinom(x, 4, p), dist_beta(2, 3), 1),
    choose(4, x) * beta(2 + x, 7 - x) / beta(2, 3),
    tolerance = 1e-6
  )
  expect_equal(
    mix(positive, dexp, dist_gamma(2.5, 1.5), Inf),
    dens1(dist_pareto(2.5, 1.5), positive),
    tolerance = 1e-6
  )
  expect_equal(
    mix(positive, \(x, t) dnorm(x, 0, 1 / sqrt(t)), dist_gamma(5 / 2, 5 / 2), Inf),
    dens1(dist_student_t(5), positive),
    tolerance = 1e-6
  )
})

test_that("the mean and variance of a mixture are correct", {
  # Poisson with a Gamma(2.5, 1.5) mean
  X <- dist_negative_binomial(2.5, 1.5 / 2.5)
  expect_equal(mean(X), 2.5 / 1.5)
  expect_equal(variance(X), 2.5 / 1.5 + 2.5 / 1.5^2)
})

# ---- Limits ----

test_that("the table of limits is correct", {
  p <- c(0.1, 0.5, 0.9)
  counts <- 0:5
  close <- \(x, y) expect_equal(x, y, tolerance = 1e-3)
  to_normal <- \(dist) {
    close(cdf1(dist, mean(dist) + qnorm(p) * sqrt(variance(dist))), p)
  }
  close(cdf1(dist_binomial(1e7, 2 / 1e7), counts), ppois(counts, 2))
  to_normal(dist_binomial(1e8, 0.3))
  close(cdf1(dist_hypergeometric(3e6, 7e6, 5), counts), pbinom(counts, 5, 0.3))
  close(cdf1(dist_negative_binomial(1e7, 1e7 / (1e7 + 2)), counts), ppois(counts, 2))
  close(cdf1(dist_geometric(1e-6), qexp(p) / 1e-6), p)
  to_normal(dist_poisson(1e8))
  to_normal(dist_gamma(1e8, 2))
  close(cdf1(dist_student_t(1e7), qnorm(p)), p)
  close(cdf1(dist_beta(1.5, 1e7), qgamma(p, 1.5) / 1e7), p)
  close(cdf1(dist_f(3, 1e7), qchisq(p, 3) / 3), p)
})

test_that("the Normal and Cauchy distributions are stable with a = 2 and a = 1", {
  t <- c(0.3, 1, 2)
  n <- 7
  expect_equal(exp(-t^2 / 2)^n, exp(-(n^(1 / 2) * t)^2 / 2))
  expect_equal(exp(-t)^n, exp(-n * t))
})

# ---- Skewing ----

azzalini <- \(x, f, G, alpha) 2 * f(x) * G(alpha * x)
fernandez_steel <- \(x, f, gamma) {
  2 / (gamma + 1 / gamma) * f(ifelse(x >= 0, x / gamma, x * gamma))
}
symmetric <- list(
  Normal = dist_normal(0, 1),
  Laplace = dist_laplace(0, 1),
  t = dist_student_t(3)
)
both_sides <- \(g) quad(g, -Inf, 0, 1e-8) + quad(g, 0, Inf, 1e-8)

test_that("both methods of skewing give densities with the stated properties", {
  x <- c(0.4, 1, 2.5)
  for (dist in symmetric) {
    f <- \(x) dens1(dist, x)
    G <- \(x) cdf1(dist, x)
    for (alpha in c(-3, 0.5, 2)) {
      g <- \(x) azzalini(x, f, G, alpha)
      expect_equal(both_sides(g), 1, tolerance = 1e-6)
      # Reflection, and the distribution of |X|
      expect_equal(g(-x), azzalini(x, f, G, -alpha))
      expect_equal(g(x) + g(-x), 2 * f(x))
    }
    for (gamma in c(0.4, 1.5, 3)) {
      g <- \(x) fernandez_steel(x, f, gamma)
      expect_equal(both_sides(g), 1, tolerance = 1e-6)
      expect_equal(quad(g, 0, Inf), gamma^2 / (1 + gamma^2), tolerance = 1e-6)
      expect_equal(g(-x), fernandez_steel(x, f, 1 / gamma))
      expect_true(all(g(c(-x, x)) < g(0)))
    }
    expect_equal(azzalini(x, f, G, 0), f(x))
    expect_equal(fernandez_steel(x, f, 1), f(x))
    # The limits
    expect_equal(azzalini(x, f, G, 1e6), 2 * f(x), tolerance = 1e-4)
    expect_equal(1e4 * fernandez_steel(1e4 * x, f, 1e4), 2 * f(x), tolerance = 1e-4)
  }
  # The tails of Student's t still decrease like |x|^-4
  g <- \(x) fernandez_steel(x, \(x) dens1(symmetric$t, x), 2)
  expect_equal(g(1e5) / g(1e4), 1e-4, tolerance = 1e-3)
  expect_equal(g(-1e5) / g(-1e4), 1e-4, tolerance = 1e-3)
})

test_that("Fernandez and Steel's method gives the two-piece Normal distribution", {
  # Standard deviation 1 / gamma below zero and gamma above
  x <- c(-1.5, -0.2, 0.5, 3)
  sd <- ifelse(x < 0, 1 / 1.5, 1.5)
  expect_equal(
    fernandez_steel(x, dnorm, 1.5),
    2 * sd / (1.5 + 1 / 1.5) * dnorm(x, 0, sd)
  )
})

# ---- Exponential family ----

# log f(x; theta) - log c(x) - sum(eta * T) must be a function of theta only, so its
# differences between points are zero. `f` gives densities at all the points
expect_exponential_family <- function(f, x, theta, eta, statistics, base = \(x) 1) {
  log_c <- log(base(x))
  statistics <- as.matrix(statistics(x))
  remainder <- purrr::map(theta, \(t) {
    log(do.call(f, c(list(x), t))) - log_c - drop(statistics %*% do.call(eta, as.list(t)))
  })
  remainder <- do.call(cbind, remainder)
  differences <- remainder[-1, , drop = FALSE] -
    rep(remainder[1, ], each = nrow(remainder) - 1)
  expect_equal(differences, 0 * differences, tolerance = 1e-7)
}

two <- list(c(0.7, 1.3), c(2, 0.6), c(1.4, 2.5))
one <- list(0.7, 2, 3.1)
probabilities <- list(0.2, 0.5, 0.9)

test_that("the continuous members of the exponential family are correct", {
  x <- c(0.2, 0.7, 1.5, 3, 6)
  check <- \(dist, theta, eta, statistics, points = x, ...) {
    f <- \(x, ...) dens1(dist(...), x)
    expect_exponential_family(f, points, theta, eta, statistics, ...)
  }
  normal <- \(mu, sigma) c(mu / sigma^2, -1 / (2 * sigma^2))
  check(dist_normal, two, normal, \(x) cbind(x, x^2), x - 2)
  check(dist_lognormal, two, normal, \(x) cbind(log(x), log(x)^2), base = \(x) 1 / x)
  check(\(s) dist_laplace(1, s), one, \(s) -1 / s, \(x) abs(x - 1))
  check(dist_exponential, one, \(b) -b, identity)
  check(dist_gamma, two, \(a, b) c(a - 1, -b), \(x) cbind(log(x), x))
  check(dist_gamma, two, \(a, b) c(a, -b), \(x) cbind(log(x), x), base = \(x) 1 / x)
  check(dist_chisq, one, \(v) v / 2 - 1, log, base = \(x) exp(-x / 2))
  check(\(s) dist_weibull(1.7, s), one, \(s) -s^-1.7, \(x) x^1.7, base = \(x) x^0.7)
  # Type I with minimum 1, from the type II
  pareto <- \(x, a) dens1(dist_pareto(a, 1), x - 1)
  expect_exponential_family(pareto, x + 1, one, \(a) -(a + 1), log)
  check(
    \(a, b) dist_inverse_gamma(a, scale = b),
    two,
    \(a, b) c(-(a + 1), -b),
    \(x) cbind(log(x), 1 / x)
  )
  check(
    dist_inverse_gaussian,
    two,
    \(m, l) c(-l / (2 * m^2), -l / 2),
    \(x) cbind(x, 1 / x),
    base = \(x) x^-1.5
  )
  check(
    dist_beta,
    two,
    \(a, b) c(a - 1, b - 1),
    \(x) cbind(log(x), log(1 - x)),
    c(0.1, 0.3, 0.6, 0.9)
  )
})

test_that("the discrete members of the exponential family are correct", {
  check <- \(dist, theta, eta, x = 1:5, ...) {
    f <- \(x, ...) dens1(dist(...), x)
    expect_exponential_family(f, x, theta, eta, identity, ...)
  }
  check(dist_bernoulli, probabilities, qlogis, 0:1)
  check(\(p) dist_binomial(6, p), probabilities, qlogis, base = \(x) choose(6, x))
  check(dist_geometric, probabilities, \(p) log(1 - p))
  check(\(p) dist_negative_binomial(2.5, p), probabilities, \(p) log(1 - p), base = \(x) {
    choose(1.5 + x, x)
  })
  check(dist_poisson, one, log, base = \(x) 1 / factorial(x))
  check(dist_logarithmic, probabilities, log, base = \(x) 1 / x)
})

test_that("the multivariate members of the exponential family are correct", {
  p <- list(c(0.2, 0.3, 0.5), c(0.6, 0.3, 0.1), c(0.1, 0.8, 0.1))
  # One argument for each set of probabilities
  p <- lapply(p, list)
  odds <- \(p) log(p[1:2] / p[3])
  categorical <- \(x, p) dens1(dist_categorical(list(p)), x)
  expect_exponential_family(categorical, 1:3, p, odds, \(x) cbind(x == 1, x == 2))
  counts <- rbind(c(4, 0, 0), c(1, 2, 1), c(0, 1, 3), c(2, 2, 0))
  multinomial <- \(x, p) dens1(dist_multinomial(4, list(p)), x)
  expect_exponential_family(multinomial, counts, p, odds, \(x) x[, 1:2], \(x) {
    24 / apply(factorial(x), 1, prod)
  })
  parts <- rbind(c(0.2, 0.3, 0.5), c(0.6, 0.3, 0.1), c(0.1, 0.8, 0.1))
  dirichlet <- \(x, a) dens1(dist_dirichlet(list(a)), x)
  shapes <- lapply(list(c(1, 2, 3), c(0.5, 1.5, 4), c(2, 2, 2)), list)
  expect_exponential_family(dirichlet, parts, shapes, \(a) a - 1, log)
  normal <- \(x, mu, sigma) dens1(dist_multivariate_normal(list(mu), list(sigma)), x)
  theta <- list(
    list(c(0, 0), diag(2)),
    list(c(1, 2), rbind(c(4, 2), c(2, 3))),
    list(c(-1, 0.5), rbind(c(1, -0.9), c(-0.9, 2)))
  )
  points <- rbind(c(0, 1), c(1, 1), c(-1, 2), c(0.5, -1))
  expect_exponential_family(
    normal,
    points,
    theta,
    \(mu, sigma) c(solve(sigma, mu), -solve(sigma) / 2),
    # x and all the elements of x x'
    \(x) cbind(x, t(apply(x, 1, \(x) x %o% x)))
  )
})

test_that("the families said not to be exponential families aren't", {
  # The double differences of log f(x; theta) have rank at most m in an
  # exponential family with m sufficient statistics
  rank <- \(f, theta, x) {
    L <- outer(x, theta, Vectorize(\(x, t) log(f(x, t))))
    d <- svd(sweep(L, 2, L[1, ])[-1, ] - (L[-1, 1] - L[1, 1]))$d
    sum(d > 1e-6 * d[1])
  }
  x <- c(-3.1, -1.7, -0.6, 0.2, 0.9, 1.8, 2.7, 4.2)
  theta <- c(0.4, 0.8, 1.3, 2, 2.9, 4.1, 5.5, 7.3)
  expect_equal(rank(\(x, t) dnorm(x, t, t), theta, x), 2)
  expect_equal(rank(\(x, t) exp(-abs(x) / t) / (2 * t), theta, x), 1)
  expect_gt(rank(dcauchy, theta, x), 4)
  expect_gt(rank(\(x, t) dcauchy(x, 0, t), theta, x), 4)
  expect_gt(rank(dlogis, theta, x), 4)
  expect_gt(rank(\(x, t) dlogis(x, 0, t), theta, x), 4)
  expect_gt(rank(dt, theta, x), 4)
})

test_that("derivatives of A give the moments of the sufficient statistics", {
  # Gamma(3, 2), where A = lgamma(eta1 + 1) - (eta1 + 1) log(-eta2)
  A <- \(eta) lgamma(eta[1] + 1) - (eta[1] + 1) * log(-eta[2])
  X <- dist_gamma(3, 2)
  h <- 1e-3
  a <- c(h, 0)
  b <- c(0, h)
  eta <- c(2, -2)
  first <- \(d) (A(eta + d) - A(eta - d)) / (2 * h)
  second <- \(d) (A(eta + d) - 2 * A(eta) + A(eta - d)) / h^2
  mixed <- (A(eta + a + b) - A(eta + a - b) - A(eta - a + b) + A(eta - a - b)) / (4 * h^2)
  e <- \(g) expectation(X, g)
  expect_equal(first(a), e(log), tolerance = 1e-5)
  expect_equal(first(b), e(identity), tolerance = 1e-5)
  expect_equal(second(a), e(\(x) log(x)^2) - e(log)^2, tolerance = 1e-4)
  expect_equal(second(b), variance(X), tolerance = 1e-4)
  expect_equal(mixed, e(\(x) x * log(x)) - e(log) * e(identity), tolerance = 1e-4)
})

test_that("the general conjugate prior gives the Gamma prior for a Poisson mean", {
  # eta = log(lambda) and A = lambda, so the prior is Gamma(a + 1, b)
  lambda <- c(0.5, 1, 3)
  ratio <- exp(2 * log(lambda) - 1.5 * lambda) / dgamma(lambda, 3, 1.5)
  expect_equal(diff(ratio), c(0, 0))
})

test_that("the table of variance functions is correct", {
  expect_equal(variance(dist_poisson(2.5)), 2.5)
  X <- dist_gamma(3, 0.7)
  expect_equal(variance(X), mean(X)^2 / 3)
  X <- dist_binomial(8, 0.3)
  expect_equal(variance(X), mean(X) - mean(X)^2 / 8)
  X <- dist_negative_binomial(2.5, 0.3)
  expect_equal(variance(X), mean(X) + mean(X)^2 / 2.5)
})

test_that("the hyperbolic secant family has a quadratic variance function", {
  # Density proportional to exp(theta * x) / cosh(pi * x / 2), so A = -log(cos(theta))
  theta <- 0.6
  f <- \(x) exp(theta * x) * cos(theta) / (2 * cosh(pi * x / 2))
  moment <- \(r) quad(\(x) x^r * f(x), -50, 50)
  expect_equal(moment(0), 1, tolerance = 1e-6)
  expect_equal(moment(2) - moment(1)^2, 1 + moment(1)^2, tolerance = 1e-6)
})

# ---- Pearson system ----

# The derivative of the log density
score <- function(dist, x, h = 1e-5) {
  (log_dens1(dist, x + h) - log_dens1(dist, x - h)) / (2 * h)
}

test_that("the members of the Pearson system satisfy the equation", {
  check <- function(dist, x, b, c) {
    expected <- (b[1] + b[2] * x) / (c[1] + c[2] * x + c[3] * x^2)
    expect_equal(score(dist, x), expected, tolerance = 1e-6)
  }
  x <- c(0.2, 0.5, 0.9)
  check(dist_normal(1, 2), x, c(1, -1), c(4, 0, 0))
  check(dist_gamma(2.5, 3), x, c(1.5, -3), c(0, 1, 0))
  check(dist_exponential(3), x, c(0, -3), c(0, 1, 0))
  check(dist_beta(2.5, 4), x, c(1.5, -4.5), c(0, 1, -1))
  check(dist_uniform(0, 1), x, c(0, 0), c(0, 1, -1))
  # Shapes that add to 2, so the numerator is constant (type XII)
  check(dist_beta(0.5, 1.5), x, c(-0.5, 0), c(0, 1, -1))
  # One shape equal to 1, and the other less or more than 1 (types VIII and IX)
  check(dist_beta(0.4, 1), x, c(-0.6, 0.6), c(0, 1, -1))
  check(dist_beta(3, 1), x, c(2, -2), c(0, 1, -1))
  check(dist_inverse_gamma(2.5, scale = 3), x, c(3, -3.5), c(0, 0, 1))
  # Beta prime with shapes 2 and 3, multiplied by 3/2, with roots 0 and -3/2
  check(dist_f(4, 6), x, c(1.5, -4), c(0, 1.5, 1))
  # Pareto type II with shape 2.5 and scale 1, with roots 0 and -1
  check(dist_pareto(2.5, 1), x, c(0, -3.5), c(0, 1, 1))
  # Pareto type I with shape 2.5 and minimum 1, with roots 0 and 1 (type XI)
  y <- x + 1
  expect_equal(
    score(dist_pareto(2.5, 1), y - 1),
    -3.5 * (y - 1) / (y * (y - 1)),
    tolerance = 1e-6
  )
  # Type IV with lambda = 0 and alpha = 3, where x = t / sqrt(nu)
  check(dist_student_t(5, 0, 1 / sqrt(5)), x, c(0, -6), c(1, 0, 1))
})

# Squared skewness and excess kurtosis
shape_of <- function(dist) c(skewness(dist)^2, kurtosis(dist))

# Less than 0 for type I, 0 to 1 for type IV, 1 for type V and more than 1 for type VI
criterion <- function(s, k) s * (k + 6)^2 / (4 * (4 * k + 12 - 3 * s) * (2 * k - 3 * s))

test_that("skewness and kurtosis determine the Pearson type", {
  for (shape in c(0.5, 1, 7)) {
    s <- shape_of(dist_gamma(shape, 2))
    expect_equal(s[2], 1.5 * s[1])
  }
  for (shape in c(4.5, 6, 20)) {
    s <- c(
      16 * (shape - 2) / (shape - 3)^2,
      6 * (5 * shape - 11) / ((shape - 3) * (shape - 4))
    )
    expect_equal(criterion(s[1], s[2]), 1)
  }
  for (shapes in list(c(0.3, 0.4), c(1, 5), c(3, 0.2), c(20, 30))) {
    s <- shape_of(dist_beta(shapes[1], shapes[2]))
    expect_lt(s[2], 1.5 * s[1])
    expect_gt(s[2], s[1] - 2)
  }
  for (df in list(c(1, 9), c(5, 12), c(50, 30))) {
    n <- df[1]
    m <- df[2]
    s <- (2 * n + m - 2)^2 * 8 * (m - 4) / ((m - 6)^2 * n * (n + m - 2))
    k <- 12 *
      (n * (5 * m - 22) * (n + m - 2) + (m - 4) * (m - 2)^2) /
      (n * (m - 6) * (m - 8) * (n + m - 2))
    expect_gt(k, 1.5 * s)
    expect_gt(criterion(s, k), 1)
  }
  # Two values
  for (p in c(0.1, 0.5)) {
    s <- shape_of(dist_bernoulli(p))
    expect_equal(s[2], s[1] - 2)
  }
  expect_equal(kurtosis(dist_logistic(0, 1)), 1.2)
  expect_equal(6 / (9 - 4), 1.2) # Student's t with 9 degrees of freedom
})

test_that("the Pearson system has a member for each skewness and kurtosis", {
  # Coefficients for mean 0 and variance 1, from Johnson, Kotz and Balakrishnan (1994,
  # p. 22), with the scaled moments found by integrating the equation
  moments <- function(s, k) {
    b <- c(-sqrt(s) * (k + 6), -(10 * k + 12 - 12 * s))
    c <- c(4 * k + 12 - 3 * s, sqrt(s) * (k + 6), 2 * k - 3 * s)
    roots <- sort(Re(polyroot(c)[abs(Im(polyroot(c))) < 1e-8]))
    lower <- max(roots[roots < 0], -Inf)
    upper <- min(roots[roots > 0], Inf)
    # Partial fractions for two real roots, otherwise arctan
    log_f <- if (length(roots) == 2) {
      m <- (b[1] + b[2] * roots) / (c[3] * (roots - rev(roots)))
      \(x) m[1] * log(abs(x - roots[1])) + m[2] * log(abs(x - roots[2]))
    } else {
      d <- sqrt(4 * c[1] * c[3] - c[2]^2)
      \(x) {
        b[2] /
          (2 * c[3]) *
          log(c[1] + c[2] * x + c[3] * x^2) +
          (2 * b[1] - b[2] * c[2] / c[3]) / d * atan((2 * c[3] * x + c[2]) / d)
      }
    }
    m <- sapply(0:4, \(r) {
      g <- \(x) x^r * exp(log_f(x) - log_f(0))
      integrate(g, lower, 0, rel.tol = 1e-9, subdivisions = 2000)$value +
        integrate(g, 0, upper, rel.tol = 1e-9, subdivisions = 2000)$value
    })
    m[-1] / m[1]
  }
  # Types I, I, VI, IV, VI and IV
  points <- list(c(0.5, 0), c(2, 1.5), c(2, 3.5), c(1, 4), c(3, 5.5), c(0.3, 2))
  kappa <- sapply(points, \(p) criterion(p[1], p[2]))
  expect_equal(kappa < 0, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(kappa > 1, c(FALSE, FALSE, TRUE, FALSE, TRUE, FALSE))
  for (p in points) {
    expect_equal(moments(p[1], p[2]), c(0, 1, sqrt(p[1]), p[2] + 3), tolerance = 1e-4)
  }
})

test_that("the eighth moment is infinite beyond a line", {
  # The density decreases like x^(-tail) for types IV, V and VI
  tail <- function(s, k) (10 * k + 12 - 12 * s) / (2 * k - 3 * s)
  for (s in c(0, 1, 3)) {
    expect_equal(tail(s, 15 / 8 * s + 1.5), 9)
    expect_gt(tail(s, 15 / 8 * s + 1.4), 9)
    expect_lt(tail(s, 15 / 8 * s + 1.6), 9)
    # The fourth moment is always finite
    expect_gt(tail(s, 1e6), 5)
  }
})

# ---- Power series and the Panjer class ----

test_that("the table of power series distributions is correct", {
  check <- function(dist, theta, c, C, x = 0:6) {
    expect_equal(dens1(dist, x), c(x) * theta^x / C(theta))
    # The mean, variance and probability generating function
    slope <- \(f, t, h = 1e-4) (f(t + h) - f(t - h)) / (2 * h)
    mu <- \(t) t * slope(C, t) / C(t)
    expect_equal(mu(theta), mean(dist), tolerance = 1e-5)
    expect_equal(theta * slope(mu, theta), variance(dist), tolerance = 1e-4)
    all <- if (min(x) == 0) 0:300 else 1:300
    expect_equal(sum(dens1(dist, all) * 0.6^all), C(0.6 * theta) / C(theta))
  }
  check(dist_binomial(5, 0.3), 3 / 7, \(x) choose(5, x), \(t) (1 + t)^5)
  check(dist_poisson(2.3), 2.3, \(x) 1 / factorial(x), exp)
  check(
    dist_negative_binomial(2.5, 0.4),
    0.6,
    \(x) choose(x + 1.5, x),
    \(t) (1 - t)^-2.5
  )
  check(dist_logarithmic(0.6), 0.6, \(x) 1 / x, \(t) -log(1 - t), 1:6)
})

panjer <- list(
  list(dist = dist_binomial(6, 0.3), a = -3 / 7, b = 7 * 3 / 7),
  list(dist = dist_poisson(2.3), a = 0, b = 2.3),
  list(dist = dist_negative_binomial(2.5, 0.4), a = 0.6, b = 1.5 * 0.6)
)

test_that("the table of the Panjer class is correct", {
  x <- 1:6
  for (member in panjer) {
    with(member, {
      expect_equal(dens1(dist, x) / dens1(dist, x - 1), a + b / x)
      expect_equal(mean(dist), (a + b) / (1 - a))
      expect_equal(variance(dist), mean(dist) / (1 - a))
    })
  }
  # Beyond the last value of the Binomial, both sides are zero
  x <- 1:10
  f <- dbinom(0:10, 6, 0.3)
  expect_equal(f[x + 1], (-3 / 7 + 3 / x) * f[x])
  # The Logarithmic has this ratio from x = 2, but not at x = 1, where f(0) = 0
  f <- dens1(dist_logarithmic(0.6), 1:6)
  expect_equal(f[-1] / f[-6], 0.6 - 0.6 / 2:6)
  expect_gt(f[1], 0)
})

test_that("the Panjer recursion agrees with convolution", {
  g <- c(0.5, 0.2, 0.3) # P(Y = 1), P(Y = 2), P(Y = 3)
  size <- 8
  # Row n + 1 has the distribution on 0, ..., size of the sum of n variables
  sums <- matrix(0, 41, size + 1)
  sums[1, 1] <- 1
  for (n in 1:40) {
    for (y in 1:3) {
      from <- seq_len(size + 1 - y)
      sums[n + 1, from + y] <- sums[n + 1, from + y] + g[y] * sums[n, from]
    }
  }
  for (member in panjer) {
    f <- dens1(member$dist, 0)
    for (s in 1:size) {
      y <- 1:min(s, 3)
      f[s + 1] <- sum((member$a + member$b * y / s) * g[y] * f[s - y + 1])
    }
    expect_equal(f, drop(dens1(member$dist, 0:40) %*% sums))
  }
})

test_that("the figure of the Panjer class is as described", {
  dists <- c(dist_negative_binomial(4, 0.5), dist_poisson(4), dist_binomial(12, 1 / 3))
  expect_equal(mean(dists), c(4, 4, 4))
  # Slopes and intercepts, and where the lines cross the Poisson line
  a <- c(0.5, 0, -0.5)
  b <- c(1.5, 4, 6.5)
  expect_equal((4 - b[c(1, 3)]) / a[c(1, 3)], c(5, 5))
})

# ---- Infinite divisibility ----

test_that("a Laplace variable is the difference of two Exponential variables", {
  t <- c(0.3, 1, 2)
  expect_equal((1 / (1 - 2i * t)) * (1 / (1 + 2i * t)), 1 / (1 + 4 * t^2) + 0i)
})

test_that("the Logistic and Gumbel distributions are limits of sums", {
  k <- 1:1e5
  for (t in c(0.3, 1, 2)) {
    # Laplace(0, 1 / k) variables
    expect_equal(prod(1 / (1 + t^2 / k^2)), pi * t / sinh(pi * t), tolerance = 1e-4)
    # Exponential(k) variables, moved by -log(1 + 1 / k). The limit is the
    # characteristic function of the Gumbel, with modulus sqrt(pi t / sinh(pi t))
    sum_cf <- exp(sum(-log(1 - 1i * t / k) - 1i * t * log1p(1 / k)))
    gumbel_cf <- integrate(\(x) cos(t * x) * exp(-x - exp(-x)), -5, 50)$value +
      1i * integrate(\(x) sin(t * x) * exp(-x - exp(-x)), -5, 50)$value
    expect_equal(sum_cf, gumbel_cf, tolerance = 1e-4)
  }
})

test_that("the excess kurtosis of a sum is that of each variable divided by n", {
  expect_equal(kurtosis(dist_binomial(7, 0.5)), kurtosis(dist_binomial(1, 0.5)) / 7)
  expect_equal(kurtosis(dist_binomial(1, 0.5)), -2)
})
