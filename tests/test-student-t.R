# Results in student-t.qmd which are not in the data file

test_that("the table of tail probabilities and quantiles is correct", {
  df <- c(1, 2, 3, 5, 10, 30, Inf)
  expect_equal(
    round(2 * pt(-3, df), 3),
    c(0.205, 0.095, 0.058, 0.030, 0.013, 0.005, 0.003)
  )
  expect_equal(round(qt(0.95, df), 3), c(6.314, 2.920, 2.353, 2.015, 1.812, 1.697, 1.645))
  expect_equal(
    round(qt(0.975, df), 3),
    c(12.706, 4.303, 3.182, 2.571, 2.228, 2.042, 1.960)
  )
  expect_equal(
    round(qt(0.995, df), 3),
    c(63.657, 9.925, 5.841, 4.032, 3.169, 2.750, 2.576)
  )
  expect_equal(round(2 * pt(-1.96, 30), 3), 0.059)
})

test_that("moments which don't exist are described correctly", {
  expect_identical(is.na(mean(dist_student_t(1))), TRUE)
  expect_identical(variance(dist_student_t(c(1.5, 2))), c(Inf, Inf))
  expect_identical(is.na(variance(dist_student_t(1))), TRUE)
})

test_that("the closed forms for small degrees of freedom are correct", {
  t <- c(-4, -0.3, 1, 6)
  p <- c(0.02, 0.4, 0.9)
  expect_equal(1 / 2 + atan(t) / pi, pt(t, 1))
  expect_equal(1 / 2 + t / (2 * sqrt(2 + t^2)), pt(t, 2))
  expect_equal(1 / 2 + (atan(t / sqrt(3)) + sqrt(3) * t / (3 + t^2)) / pi, pt(t, 3))
  expect_equal(tan(pi * (p - 1 / 2)), qt(p, 1))
  expect_equal((2 * p - 1) / sqrt(2 * p * (1 - p)), qt(p, 2))
})

test_that("the t statistics for means, predictions and correlations are correct", {
  # Each is the t statistic of a coefficient in a linear regression
  statistic <- function(formula, data) {
    fit <- summary(lm(formula, data))
    c(tail(unname(fit$coefficients[, "t value"]), 1), fit$df[2])
  }
  x1 <- c(1.2, 0.4, 2.5, 1.9)
  x2 <- c(3.1, 2.2, 4.0, 1.7, 2.9, 3.3)
  n <- length(x2)
  pooled <- sqrt((3 * var(x1) + 5 * var(x2)) / 8)
  expect_equal(
    c((mean(x2) - mean(x1)) / (pooled * sqrt(1 / 4 + 1 / 6)), 4 + 6 - 2),
    statistic(y ~ group, data.frame(y = c(x1, x2), group = rep(1:2, c(4, 6))))
  )
  # The last observation has its own coefficient, so it does not affect the variance
  expect_equal(
    c((5 - mean(x2)) / (sd(x2) * sqrt(1 + 1 / n)), n - 1),
    statistic(y ~ new, data.frame(y = c(x2, 5), new = rep(0:1, c(n, 1))))
  )
  y <- c(0.3, 1.9, 1.1, 0.2, 2.4, 1.0)
  r <- cor(x2, y)
  expect_equal(
    c(r * sqrt((n - 2) / (1 - r^2)), n - 2),
    statistic(y ~ x2, data.frame(x2, y))
  )
})

test_that("properties of the shape and tails are correct", {
  for (df in c(1.6, 4.3, 12)) {
    sigma <- 1.7
    X <- dist_student_t(df, 0.4, sigma)
    f <- \(x) dens1(X, x)
    curvature <- \(x) (f(x + 1e-3) - 2 * f(x) + f(x - 1e-3)) / 1e-6
    turn <- uniroot(curvature, 0.4 + sigma * c(0.2, 1.5), tol = 1e-8)$root
    expect_equal(turn, 0.4 + sigma * sqrt(df / (df + 2)), tolerance = 1e-4)
    expect_equal(
      expectation(X, \(x) abs(x - 0.4)),
      2 * sigma * sqrt(df) / ((df - 1) * beta(df / 2, 1 / 2)),
      tolerance = 1e-5
    )
    expect_equal(
      expectation(X, \(x) log1p((x - 0.4)^2 / (df * sigma^2))),
      digamma((df + 1) / 2) - digamma(df / 2),
      tolerance = 1e-5
    )
    tail <- df^(df / 2 - 1) / beta(df / 2, 1 / 2) * 1e4^(-df)
    expect_equal(pt(-1e4, df) / tail, 1, tolerance = 1e-5)
  }
})

test_that("results for the noncentral and generalised versions are correct", {
  df <- 6
  delta <- 1.3
  X <- dist_student_t(df, ncp = delta)
  m <- sqrt(df / 2) * gamma((df - 1) / 2) / gamma(df / 2)
  # Integrate over V, because pt() is not accurate enough in the tails
  first <- quad(\(v) delta * sqrt(df / v) * dchisq(v, df), 0, Inf)
  second <- quad(\(v) (1 + delta^2) * df / v * dchisq(v, df), 0, Inf)
  formula <- df * (1 + delta^2) / (df - 2) - delta^2 * m^2
  expect_equal(delta * m, first)
  expect_equal(formula, second - first^2)
  expect_equal(c(mean(X), variance(X)), c(delta * m, formula))
  # The square has a noncentral F distribution
  x <- c(0.3, 2, 10)
  expect_equal(
    cdf1(X, sqrt(x)) - cdf1(X, -sqrt(x)),
    cdf1(dist_f(1, df, ncp = delta^2), x)
  )
  # The power is the same as from power.t.test()
  critical <- qt(0.975, 19)
  statistic <- dist_student_t(19, ncp = sqrt(20) * 0.5)
  power <- power.t.test(20, 0.5, type = "one.sample", strict = TRUE)$power
  expect_equal(1 - cdf(statistic, critical) + cdf(statistic, -critical), power)

  cauchy <- \(x, k, h, s) (1 + abs(x / s)^k)^(-h)
  x <- c(-2, 0.5, 3)
  ratio <- cauchy(x, 2, (df + 1) / 2, 1.7 * sqrt(df)) /
    dens1(dist_student_t(df, 0, 1.7), x)
  expect_equal(ratio, rep(ratio[1], 3))
})

test_that("the Fisher information is correct", {
  df <- 5.3
  sigma <- 1.7
  X <- dist_student_t(df, 0, sigma)
  score <- list(
    \(x) (df + 1) * x / (df * sigma^2 + x^2),
    \(x) -1 / sigma + (df + 1) * x^2 / (sigma * (df * sigma^2 + x^2)),
    \(x) {
      z2 <- (x / sigma)^2
      (digamma((df + 1) / 2) - digamma(df / 2) - 1 / df - log1p(z2 / df)) /
        2 +
        (df + 1) * z2 / (2 * df * (df + z2))
    }
  )
  # The scores are the derivatives of the log density
  log_f <- \(par) dt((2.2 - par[1]) / par[2], par[3], log = TRUE) - log(par[2])
  for (i in 1:3) {
    h <- replace(numeric(3), i, 1e-5)
    par <- c(0, sigma, df)
    expect_equal(
      score[[i]](2.2),
      (log_f(par + h) - log_f(par - h)) / 2e-5,
      tolerance = 1e-6
    )
  }
  information <- outer(
    1:3,
    1:3,
    Vectorize(\(i, j) {
      expectation(X, \(x) score[[i]](x) * score[[j]](x))
    })
  )
  across <- -2 / (sigma * (df + 1) * (df + 3))
  J <- (trigamma(df / 2) - trigamma((df + 1) / 2)) /
    4 -
    (df + 5) / (2 * df * (df + 1) * (df + 3))
  expected <- diag(c((df + 1) / ((df + 3) * sigma^2), 2 * df / ((df + 3) * sigma^2), J))
  expected[2, 3] <- expected[3, 2] <- across
  expect_equal(information, expected, tolerance = 1e-5)
})

test_that("the estimation results are correct", {
  x <- c(-1.2, 0.3, 0.5, 1.1, 1.4, 9)
  df <- 3
  mu <- median(x)
  s2 <- var(x)
  for (i in 1:500) {
    w <- (df + 1) / (df + (x - mu)^2 / s2)
    mu <- sum(w * x) / sum(w)
    s2 <- mean(w * (x - mu)^2)
  }
  log_lik <- \(par) sum(dt((x - par[1]) / exp(par[2]), df, log = TRUE) - par[2])
  best <- optim(c(1, 0), log_lik, control = list(fnscale = -1, reltol = 1e-14))
  expect_equal(c(mu, sqrt(s2)), c(best$par[1], exp(best$par[2])), tolerance = 1e-4)

  # The likelihood is unbounded only below 1 / (n - 1) = 0.2
  at_observation <- \(sigma, df) sum(dt((x - x[1]) / sigma, df, log = TRUE) - log(sigma))
  expect_gt(at_observation(1e-60, 0.15), at_observation(1e-30, 0.15))
  expect_lt(at_observation(1e-60, 0.25), at_observation(1e-30, 0.25))

  # The kurtosis and variance give back the parameters
  X <- dist_student_t(7, 0, 1.7)
  expect_equal(4 + 6 / (6 / (7 - 4)), 7)
  expect_equal(variance(X) * (7 - 2) / 7, 1.7^2)
})

test_that("the fitting function gives a very large df for light tails", {
  x <- qunif(ppoints(20))
  make_dist <- \(par) dist_student_t(exp(par[1]), par[2], exp(par[3]))
  fit <- optim(
    c(log(5), median(x), log(mad(x))),
    \(par) -log_likelihood(make_dist(par), list(x)),
    control = list(reltol = 1e-12)
  )
  expect_identical(fit$convergence, 0L)
  expect_gt(exp(fit$par[1]), 1e6)
})

test_that("dependence makes the estimates for the DAX returns less precise", {
  x <- 100 * diff(log(as.numeric(EuStockMarkets[, "DAX"])))
  fit <- optim(
    c(mean(x), sd(x), 5),
    \(par) -sum(dt((x - par[1]) / par[2], par[3], log = TRUE) - log(par[2])),
    hessian = TRUE,
    control = list(reltol = 1e-14)
  )
  sigma <- fit$par[2]
  df <- fit$par[3]
  z2 <- ((x - fit$par[1]) / sigma)^2
  score <- cbind(
    (df + 1) * (x - fit$par[1]) / (sigma^2 * (df + z2)),
    -1 / sigma + (df + 1) * z2 / (sigma * (df + z2)),
    (digamma((df + 1) / 2) - digamma(df / 2) - 1 / df - log1p(z2 / df)) /
      2 +
      (df + 1) * z2 / (2 * df * (df + z2))
  )
  # The ratio of each standard error to its value for independent returns,
  # from the autocorrelations of the influence function
  influence <- score %*% solve(fit$hessian)
  for (lags in c(20, 100)) {
    ratio <- apply(influence, 2, \(u) {
      rho <- acf(u, lags, plot = FALSE)$acf[-1]
      sqrt(1 + 2 * sum((1 - seq_len(lags) / (lags + 1)) * rho))
    })
    expect_true(all(ratio[2:3] > 1.2))
  }
})

test_that("the posterior and predictive distributions are correct", {
  y <- c(1.2, 0.4, 2.5, 1.9)
  n <- length(y)
  # The integral over the precision u, for which the prior is proportional to 1 / u, of
  # u^(k / 2 - 1) * exp(-u * ss / 2), where k is the number of observations
  joint <- \(m, extra = NULL) {
    sapply(m, \(mu) {
      k <- n + length(extra)
      gamma(k / 2) * (sum((c(y, extra) - mu)^2) / 2)^(-k / 2)
    })
  }
  m <- c(0, 1, 2.5)
  posterior <- dens1(dist_student_t(n - 1, mean(y), sd(y) / sqrt(n)), m)
  expect_equal(joint(m) / joint(m[1]), posterior / posterior[1])

  predictive <- sapply(m, \(new) quad(\(mu) joint(mu, new), -Inf, Inf))
  exact <- dens1(dist_student_t(n - 1, mean(y), sd(y) * sqrt(1 + 1 / n)), m)
  expect_equal(predictive / predictive[1], exact / exact[1], tolerance = 1e-6)
})

test_that("the JavaScript density is accurate for large degrees of freedom", {
  skip_if(Sys.which("node") == "", "node is not installed")
  df <- c(150, 250, 1e6, 1e10)
  x <- c(0, 2, 5)
  input <- lapply(df, \(df) {
    list(
      name = "student-t",
      parameters = list(df = df, mu = 0, sigma = 1),
      x = x,
      p = c(0.5, 0.5)
    )
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  for (i in seq_along(df)) {
    expect_equal(output[[i]]$pdf, dt(x, df[i]), tolerance = 1e-9)
  }
})
