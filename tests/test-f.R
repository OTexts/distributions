# Results in f.qmd which are not in the data file

test_that("the table of quantiles is correct", {
  df1 <- c(1, 2, 3, 5, 10, 20)
  expect_quantiles <- function(df2, expected, digits = 2) {
    expect_equal(round(qf(0.95, df1, df2), digits), expected, label = df2)
  }
  expect_quantiles(1, c(161.4, 199.5, 215.7, 230.2, 241.9, 248.0), 1)
  expect_quantiles(2, c(18.51, 19.00, 19.16, 19.30, 19.40, 19.45))
  expect_quantiles(5, c(6.61, 5.79, 5.41, 5.05, 4.74, 4.56))
  expect_quantiles(10, c(4.96, 4.10, 3.71, 3.33, 2.98, 2.77))
  expect_quantiles(20, c(4.35, 3.49, 3.10, 2.71, 2.35, 2.12))
  expect_quantiles(50, c(4.03, 3.18, 2.79, 2.40, 2.03, 1.78))
  expect_quantiles(Inf, c(3.84, 3.00, 2.60, 2.21, 1.83, 1.57))
})

test_that("distributional gives NA for infinite moments", {
  # If these fail, delete the sentence in the chapter
  expect_identical(mean(dist_f(3, c(1, 2))), c(NA_real_, NA_real_))
  expect_identical(variance(dist_f(3, c(1, 3))), c(NA_real_, NA_real_))
})

test_that("the properties of the shape and tail are correct", {
  for (par in list(c(1, 3.5), c(5, 10), c(40, 7), c(8, 8))) {
    a <- par[1]
    b <- par[2]
    tail <- 2 / (b * beta(a / 2, b / 2)) * (b / (a * 1e7))^(b / 2)
    expect_equal(pf(1e7, a, b, lower.tail = FALSE) / tail, 1, tolerance = 1e-5)
    expect_equal(qf(0.1, a, b), 1 / qf(0.9, b, a))
    expect_lt(b * max(0, a - 2) / (a * (b + 2)), 1)
  }
  expect_equal(qf(0.5, 7, 7), 1)
  expect_equal(df(0, c(1.5, 2, 3), 6), c(Inf, 1, 0))
})

test_that("the closed forms for two degrees of freedom are correct", {
  x <- c(0.2, 1, 5)
  p <- c(0.05, 0.5, 0.95)
  nu <- 7.5
  expect_equal(1 - (1 + 2 * x / nu)^(-nu / 2), pf(x, 2, nu))
  expect_equal(nu / 2 * ((1 - p)^(-2 / nu) - 1), qf(p, 2, nu))
  expect_equal((nu * x / (nu * x + 2))^(nu / 2), pf(x, nu, 2))
  expect_equal(2 / nu / (p^(-2 / nu) - 1), qf(p, nu, 2))
})

test_that("the statistics for groups and regressions are correct", {
  # Groups with 12, 10, 12, 14, 12 and 11 chicks
  x <- split(chickwts$weight, chickwts$feed)
  n <- lengths(x)
  g <- length(x)
  between <- sum(n * (sapply(x, mean) - mean(chickwts$weight))^2) / (g - 1)
  within <- sum((n - 1) * sapply(x, var)) / (sum(n) - g)
  table <- anova(lm(weight ~ feed, chickwts))
  expect_equal(c(between, within), table[["Mean Sq"]])
  expect_equal(c(g - 1, sum(n) - g), table$Df)

  small <- lm(mpg ~ wt, mtcars)
  large <- lm(mpg ~ wt + hp + qsec, mtcars)
  r0 <- deviance(small)
  r1 <- deviance(large)
  comparison <- anova(small, large)
  expect_equal(((r0 - r1) / (4 - 2)) / (r1 / (32 - 4)), comparison$F[2])
  expect_equal(c(comparison$Df[2], comparison$Res.Df[2]), c(2, 28))
  one <- lm(mpg ~ wt + hp, mtcars)
  expect_equal(anova(small, one)$F[2], summary(one)$coefficients["hp", "t value"]^2)
})

test_that("results for the noncentral distribution are correct", {
  a <- 4
  b <- 9
  lambda <- 3
  X <- dist_f(a, b, lambda)
  # From the moments of the noncentral Chi-squared and the reciprocal of a Chi-squared
  inverse <- sapply(1:2, \(r) quad(\(v) (b / v)^r * dchisq(v, b), 0, Inf))
  first <- (a + lambda) / a * inverse[1]
  second <- (2 * (a + 2 * lambda) + (a + lambda)^2) / a^2 * inverse[2]
  mean <- b * (a + lambda) / (a * (b - 2))
  variance <- 2 *
    b^2 *
    ((a + lambda)^2 + (a + 2 * lambda) * (b - 2)) /
    (a^2 * (b - 2)^2 * (b - 4))
  expect_equal(c(mean, variance), c(first, second - first^2))
  expect_equal(c(mean(X), variance(X)), c(mean, variance))
  # The ratio of a noncentral Chi-squared variable to a central one
  ratio <- quad(\(v) pchisq(a * 2 * v / b, a, lambda) * dchisq(v, b), 0, Inf)
  expect_equal(cdf(X, 2), ratio, tolerance = 1e-6)

  power <- power.anova.test(3, 10, between.var = var(c(0, 0.5, 1)), within.var = 1)$power
  statistic <- dist_f(2, 27, 10 * sum((c(0, 0.5, 1) - 0.5)^2))
  expect_equal(cdf(statistic, qf(0.95, 2, 27), tail = "upper"), power)
  # The upper tail loses accuracy, as described in the notes. P(X > 200) is less than
  # that of a central distribution with more numerator degrees of freedom
  far <- quad(
    \(v) pchisq(3 * 200 * v / 20, 3, 2, lower.tail = FALSE) * dchisq(v, 20),
    0,
    60
  )
  expect_gt(cdf(dist_f(3, 20, 2), 200, tail = "upper"), 100 * far)
})

test_that("Hotelling's statistic for two samples is correct", {
  x1 <- as.matrix(iris[1:12, 1:3])
  x2 <- as.matrix(iris[31:50, 1:3])
  n1 <- nrow(x1)
  n2 <- nrow(x2)
  k <- 3
  m <- n1 + n2 - 2
  S <- ((n1 - 1) * cov(x1) + (n2 - 1) * cov(x2)) / m
  d <- colMeans(x1) - colMeans(x2)
  T2 <- n1 * n2 / (n1 + n2) * drop(d %*% solve(S, d))
  fit <- manova(rbind(x1, x2) ~ rep(1:2, c(n1, n2)))
  table <- summary(fit, test = "Hotelling-Lawley")$stats
  expect_equal((m - k + 1) / (k * m) * T2, table[1, "approx F"])
  expect_equal(c(k, m - k + 1), unname(table[1, c("num Df", "den Df")]))
})

test_that("results for Fisher's z distribution are correct", {
  a <- 5
  b <- 10
  z <- c(-1, 0, 0.7)
  f <- \(z) {
    2 *
      a^(a / 2) *
      b^(b / 2) /
      beta(a / 2, b / 2) *
      exp(a * z) /
      (a * exp(2 * z) + b)^((a + b) / 2)
  }
  Z <- log(dist_f(a, b)) / 2
  expect_equal(f(z), dens1(Z, z))
  expect_equal(quantile(Z, 0.95), log(qf(0.95, a, b)) / 2)
  expect_equal(optimise(f, c(-1, 1), maximum = TRUE)$maximum, 0, tolerance = 1e-4)
  # The approximate mean and variance for large degrees of freedom
  moment <- \(r, a, b) {
    quad(\(z) z^r * 2 * exp(2 * z) * df(exp(2 * z), a, b), -2, 2)
  }
  m <- moment(1, 200, 300)
  expect_equal(m, (1 / 300 - 1 / 200) / 2, tolerance = 0.01)
  expect_equal(moment(2, 200, 300) - m^2, (1 / 200 + 1 / 300) / 2, tolerance = 0.01)
  # The mean from distributional is poor for small degrees of freedom, as in the notes
  exact <- (digamma(a / 2) - log(a / 2) - digamma(b / 2) + log(b / 2)) / 2
  expect_equal(quad(\(z) z * f(z), -8, 8), exact)
  expect_gt(abs(mean(Z) / exact), 1.5)
})

test_that("the interval for a ratio of variances is correct", {
  x1 <- PlantGrowth$weight[1:10]
  x2 <- PlantGrowth$weight[11:25]
  ratio <- var(x1) / var(x2)
  expect_equal(
    ratio / qf(c(0.975, 0.025), 9, 14),
    as.numeric(var.test(x1, x2)$conf.int)
  )
  coverage <- 2 * pnorm(1.96 / sqrt(1 + 6 / 2)) - 1
  expect_equal(round(coverage, 2), 0.67)
  simulated <- withr::with_seed(1, {
    ratios <- replicate(4000, var(rexp(1000)) / var(rexp(1000)))
    mean(ratios > qf(0.025, 999, 999) & ratios < qf(0.975, 999, 999))
  })
  expect_equal(simulated, coverage, tolerance = 0.04)
})

test_that("the JavaScript functions for the noncentral distribution are correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  script <- paste(
    "const { noncentralFPdf: f, noncentralFUpper: S } = await import(process.argv[1]);",
    "const par = [[2, 27, 0], [1, 2, 0.8], [2, 27, 5], [5, 114, 120]];",
    "console.log(JSON.stringify(par.map(([df1, df2, ncp]) =>",
    "  [0.3, 2, 7].flatMap((x) => [f(x, { df1, df2, ncp }), S(x, { df1, df2, ncp })]))))"
  )
  output <- system2(
    "node",
    c("--input-type=module", "-e", shQuote(script), here::here("js/distributions.js")),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON()
  par <- rbind(c(2, 27, 0), c(1, 2, 0.8), c(2, 27, 5), c(5, 114, 120))
  for (i in 1:4) {
    x <- c(0.3, 2, 7)
    expected <- rbind(
      df(x, par[i, 1], par[i, 2], par[i, 3]),
      1 - pf(x, par[i, 1], par[i, 2], par[i, 3])
    )
    expect_equal(output[i, ], as.vector(expected), tolerance = 1e-7)
  }
})
