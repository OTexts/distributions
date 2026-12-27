# Results in multivariate-t.qmd which are not in the data file

mu <- c(1, 2, -1)
sigma <- rbind(c(4, 2, 1), c(2, 3, 0.5), c(1, 0.5, 2))
df <- 3.5
joint <- dist_multivariate_t(df, list(mu), list(sigma))

# A function defined in the chapter
chapter_function <- function(name) {
  code <- readLines(here::here("multivariate-t.qmd"))
  start <- which(startsWith(code, paste(name, "<- function")))
  end <- start + which(code[-seq_len(start)] == "}")[1]
  eval(parse(text = code[start:end]), globalenv())
}

test_that("marginal and conditional distributions are correct", {
  z <- c(3, 0)
  marginal <- dist_multivariate_t(df, list(mu[2:3]), list(sigma[2:3, 2:3]))
  # The joint density integrated over the first variable
  integral <- quad(\(v) dens1(joint, cbind(v, z[1], z[2])), -Inf, Inf)
  expect_equal(integral, dens1(marginal, rbind(z)))
  weights <- sigma[1, 2:3] %*% solve(sigma[2:3, 2:3])
  location <- c(mu[1] + weights %*% (z - mu[2:3]))
  d2 <- stats::mahalanobis(z, mu[2:3], sigma[2:3, 2:3])
  scale2 <- (df + d2) / (df + 2) * c(sigma[1, 1] - weights %*% sigma[2:3, 1])
  expect_equal(
    dens1(joint, cbind(-1:3, z[1], z[2])) / dens1(marginal, rbind(z)),
    dens1(dist_student_t(df + 2, location, sqrt(scale2)), -1:3)
  )
})

test_that("contours contain the stated probabilities", {
  alpha <- c(0.5, 0.1, 0.01)
  d2 <- df * (alpha^(-2 / df) - 1)
  expect_equal(d2, 2 * qf(1 - alpha, 2, df))
  # The breaks used in the R code, relative to the largest density
  pair <- dist_multivariate_t(df, list(c(0, 0)), list(diag(2)))
  expect_equal(
    dens1(pair, cbind(sqrt(d2), 0)) / dens1(pair, cbind(0, 0)),
    alpha^((df + 2) / df)
  )
})

test_that("JavaScript contours are correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  code <- readLines(here::here("js/widgets.js"))
  start <- which(startsWith(code, "export const tContour ="))
  script <- c(
    sub("export ", "", code[start + 0:1]),
    "console.log(JSON.stringify([1, 3, 30, 1e4].map((df) => tContour(0.99, df))))"
  )
  output <- system2("node", "-", input = script, stdout = TRUE)
  expect_equal(
    jsonlite::fromJSON(output),
    2 * qf(0.99, 2, c(1, 3, 30, 1e4)),
    tolerance = 1e-9
  )
})

test_that("the coefficient of tail dependence is the limit of the joint probability", {
  rho <- 0.5
  lambda <- \(df, rho) 2 * pt(-sqrt((df + 1) * (1 - rho) / (1 + rho)), df + 1)
  R <- list(rbind(c(1, rho), c(rho, 1)))
  joint_tail <- function(df, p) {
    q <- qt(p, df)
    cdf1(dist_multivariate_t(df, list(c(0, 0)), R), cbind(q, q)) / p
  }
  expect_equal(joint_tail(2, 1e-7), lambda(2, rho), tolerance = 1e-3)
  expect_equal(joint_tail(5, 1e-8), lambda(5, rho), tolerance = 5e-3)
  # As described in the alt text
  expect_equal(round(lambda(c(2, 5, 10), rho), 2), c(0.39, 0.21, 0.08))
  expect_equal(joint_tail(5, 0.5), 2 / 3)
  expect_gt(lambda(3, -0.5), 0)
  # Table 1 of Demarta and McNeil
  expect_equal(round(lambda(c(2, 4, 10), 0), 2), c(0.18, 0.08, 0.01))
})

test_that("results for the Multivariate Cauchy are correct", {
  cauchy <- dist_multivariate_t(1, list(mu), list(sigma))
  x <- rbind(c(0, 0, 0), c(3, 1, -2))
  d2 <- stats::mahalanobis(x, mu, sigma)
  expect_equal(dens1(cauchy, x), gamma(2) / pi^2 / sqrt(det(sigma)) * (1 + d2)^-2)
  # The characteristic function in the data file, for heavy tails, from the
  # distribution of a linear combination
  cf <- entries[["multivariate-t"]]$facts$cf$r
  t <- c(0.3, -0.2, 0.5)
  s <- sqrt(sum(t * sigma %*% t))
  expect_equal(
    evaluate(cf, t = t, mu = mu, sigma = sigma, df = 1),
    exp(1i * sum(mu * t) - s)
  )
  univariate_cf <- entries[["student-t"]]$facts$cf$r
  expect_equal(
    evaluate(cf, t = t, mu = mu, sigma = sigma, df = df),
    evaluate(univariate_cf, t = 1, mu = sum(mu * t), sigma = s, df = df)
  )
})

test_that("t statistics with a shared variance have the stated joint distribution", {
  withr::local_seed(1)
  x <- cbind(1, 1:6, c(2, 0, 1, 5, 3, 3))
  inverse <- solve(crossprod(x))
  t <- replicate(1e4, {
    y <- rnorm(6)
    estimate <- inverse %*% crossprod(x, y)
    s2 <- sum((y - x %*% estimate)^2) / 3
    estimate / sqrt(s2 * diag(inverse))
  })
  expect_gt(
    ks.test(
      stats::mahalanobis(t(t[, 1, ]), rep(0, 3), cov2cor(inverse)) / 3,
      "pf",
      3,
      3
    )$p.value,
    0.01
  )
})

test_that("fit_multivariate_t() maximises the likelihood", {
  fit_multivariate_t <- chapter_function("fit_multivariate_t")
  x <- withr::with_seed(1, generate(joint, 400)[[1]])
  fit <- fit_multivariate_t(x)
  p <- parameters(fit)
  log_lik <- \(df, mu, sigma) sum(mvtnorm::dmvt(x, mu, sigma, df))
  best <- log_lik(p$df, p$mu[[1]], p$sigma[[1]])
  expect_gt(best, log_lik(df, mu, sigma))
  bump <- matrix(0, 3, 3)
  bump[1, 2] <- bump[2, 1] <- 0.05
  for (e in c(-1, 1)) {
    expect_gt(best, log_lik(p$df + 0.1 * e, p$mu[[1]], p$sigma[[1]]))
    expect_gt(best, log_lik(p$df, p$mu[[1]] + c(0.02 * e, 0, 0), p$sigma[[1]]))
    expect_gt(best, log_lik(p$df, p$mu[[1]], p$sigma[[1]] + e * bump))
  }
  # Data with light tails
  light <- withr::with_seed(1, matrix(runif(400), ncol = 2))
  expect_equal(parameters(fit_multivariate_t(light))$df, 100, tolerance = 1e-3)
  # The likelihood is unbounded for very small degrees of freedom
  small <- x[1:5, ]
  shrink <- \(df) {
    sapply(10^-(c(4, 6, 8)), \(s) {
      sum(mvtnorm::dmvt(small, small[1, ], s * diag(3), df))
    })
  }
  expect_true(all(diff(shrink(0.7)) > 0)) # less than k / (n - 1) = 0.75
  expect_true(all(diff(shrink(0.8)) < 0))
})

test_that("the posterior distribution of a mean vector is correct", {
  # The posterior density of mu is proportional to |(n - 1)S + n(x - mu)(x - mu)'|^(-n/2)
  n <- 6
  k <- 3
  x <- withr::with_seed(1, generate(joint, n)[[1]])
  m <- colMeans(x)
  posterior <- dist_multivariate_t(n - k, list(m), list((n - 1) / (n * (n - k)) * cov(x)))
  points <- rbind(m, m + 1, m - c(2, 0, 1))
  kernel <- apply(points, 1, \(b) {
    det((n - 1) * cov(x) + n * (m - b) %o% (m - b))^(-n / 2)
  })
  f <- dens1(posterior, points)
  expect_equal(f / f[1], unname(kernel / kernel[1]))
})

test_that("the problems with cdf() and quantile() still exist, and the solution works", {
  # If this fails, change the "Problems with cdf()" paragraph in the chapter
  s <- list(rbind(c(4, 2), c(2, 3)))
  moved <- dist_multivariate_t(5, list(c(1, 2)), s)
  centred <- dist_multivariate_t(5, list(c(0, 0)), s)
  expect_equal(cdf(moved, cbind(2, 4), type = "shifted"), cdf(centred, cbind(1, 2)))
  expect_gt(abs(cdf(moved, cbind(2, 4)) - cdf(centred, cbind(1, 2))), 0.01)
  q <- quantile(moved, 0.9, type = "shifted")
  expect_equal(cdf(centred, q - c(1, 2)), 0.9, tolerance = 1e-3)
  expect_gt(abs(quantile(moved, 0.9) - q)[1], 0.1)
  expect_error(cdf(dist_multivariate_t(2.5, list(c(0, 0)), s), cbind(0, 0)), "integer")
  expect_error(
    cdf(dist_multivariate_t(2.5, list(c(0, 0)), s), cbind(0, 0), type = "shifted"),
    "integer"
  )
  expect_warning(v <- covariance(dist_multivariate_t(2, list(c(0, 0)), s)), "undefined")
  expect_true(all(is.na(v[[1]])))
  # The defaults for quantile()
  expect_equal(quantile(centred, 0.9)[1], quantile(centred, 0.9)[2])
  normal <- dist_multivariate_normal(list(c(0, 0)), s)
  expect_equal(c(quantile(normal, 0.9)), qnorm(0.9, 0, c(2, sqrt(3))))
})
