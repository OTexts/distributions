# The formulas for multivariate distributions must agree with distributional, and with
# sums over the support, or over a fine grid for a continuous distribution

support_grid <- function(name, parameters) {
  if (name == "multinomial") {
    n <- parameters$size
    x <- as.matrix(expand.grid(0:n, 0:n, 0:n))
    list(x = unname(x[rowSums(x) == n, ]), area = 1)
  } else {
    # A sum over a grid is very accurate for a smooth density with light tails
    sd <- sqrt(diag(parameters$sigma))
    z <- seq(-9, 9, by = 0.1)
    x <- expand.grid(parameters$mu[1] + sd[1] * z, parameters$mu[2] + sd[2] * z)
    list(x = unname(as.matrix(x)), area = prod(sd) * 0.1^2)
  }
}

test_that("formulas for multivariate distributions are correct", {
  for_each_case(entries = multivariate, \(entry, name, parameters, label) {
    X <- make_dist(entry, parameters)
    grid <- support_grid(name, parameters)
    x <- grid$x
    f <- dens1(X, x)
    average <- \(g) sum(g * f) * grid$area
    value <- \(fact, ...) {
      do.call(evaluate, c(entry$facts[[fact]]$r, parameters, list(...)))
    }
    expect_equal(average(1), 1, label = paste(label, "total probability"))
    points <- points_of(X, 10)
    fact <- intersect(c("density", "mass"), names(entry$facts))
    expect_equal(value(fact, x = points), dens1(X, points), label = paste(label, fact))

    m <- apply(x, 2, average)
    v <- crossprod(sweep(x, 2, m) * sqrt(f * grid$area))
    expect_equal(value("mean"), m, label = paste(label, "mean"))
    expect_equal(
      value("mean"),
      c(mean(X)),
      label = paste(label, "mean in distributional")
    )
    expect_equal(value("covariance"), v, label = paste(label, "covariance"))
    expect_equal(
      value("covariance"),
      unname(covariance(X)[[1]]),
      label = paste(label, "covariance in distributional")
    )
    expect_equal(value("correlation"), cov2cor(v), label = paste(label, "correlation"))

    if (!is.null(entry$facts$mode$r)) {
      mode <- value("mode")
      expect_equal(dens1(X, rbind(mode)), max(f), label = paste(label, "mode"))
    }
    if (!is.null(entry$facts$entropy$tex)) {
      entropy <- average(-pmax(log(f), -1e4))
      expect_equal(value("entropy"), entropy, label = paste(label, "entropy"))
    }
    t <- seq(0.3, -0.2, length.out = ncol(x))
    tx <- c(x %*% t)
    expect_equal(value("mgf", t = t), average(exp(tx)), label = paste(label, "mgf"))
    expect_equal(value("cf", t = t), average(exp(1i * tx)), label = paste(label, "cf"))
    if ("pgf" %in% names(entry$facts)) {
      s <- c(0.6, 0.9, 0.4)
      pgf <- average(apply(x, 1, \(z) prod(s^z)))
      expect_equal(value("pgf", s = s), pgf, label = paste(label, "pgf"))
    }
  })
})

test_that("conditional distributions of the Multivariate Normal are correct", {
  mu <- c(1, 2, -1)
  sigma <- rbind(c(4, 2, 1), c(2, 3, 0.5), c(1, 0.5, 2))
  joint <- dist_multivariate_normal(list(mu), list(sigma))
  # The first variable, given that the others are 3 and 0
  weights <- sigma[1, 2:3] %*% solve(sigma[2:3, 2:3])
  mean <- c(mu[1] + weights %*% (c(3, 0) - mu[2:3]))
  variance <- c(sigma[1, 1] - weights %*% sigma[2:3, 1])
  marginal <- dist_multivariate_normal(list(mu[2:3]), list(sigma[2:3, 2:3]))
  expect_equal(
    dens1(joint, cbind(-1:3, 3, 0)) / dens1(marginal, cbind(3, 0)),
    dnorm(-1:3, mean, sqrt(variance))
  )
  # With two variables
  rho <- 2 / sqrt(12)
  pair <- dist_multivariate_normal(list(mu[1:2]), list(sigma[1:2, 1:2]))
  expect_equal(
    dens1(pair, cbind(-1:3, 3)) / dnorm(3, 2, sqrt(3)),
    dnorm(-1:3, 1 + rho * 2 / sqrt(3) * (3 - 2), sqrt(4 * (1 - rho^2)))
  )
  # Partial correlation, from the covariance matrix given the third variable
  given <- sigma[1:2, 1:2] - sigma[1:2, 3] %o% sigma[1:2, 3] / sigma[3, 3]
  precision <- solve(sigma)
  expect_equal(
    -precision[1, 2] / sqrt(precision[1, 1] * precision[2, 2]),
    cov2cor(given)[1, 2]
  )
  expect_equal(round(pchisq(1, 2), 2), 0.39)
})

test_that("conditional distributions and modes of the Multinomial are correct", {
  p <- c(0.1, 0.2, 0.4, 0.3)
  expect_equal(
    dens1(dist_multinomial(7, list(p)), cbind(2, 1, 3, 1)) / dbinom(2, 7, p[1]),
    dens1(dist_multinomial(5, list(p[-1] / 0.9)), cbind(1, 3, 1))
  )
  for (case in entries$multinomial$tests) {
    n <- case$size
    x <- support_grid("multinomial", case)$x
    f <- dens1(make_dist(entries$multinomial, case), x)
    modes <- x[f > max(f) * (1 - 1e-10), , drop = FALSE]
    lower <- rep(n * case$prob - 1, each = nrow(modes))
    upper <- rep((n + 3 - 1) * case$prob, each = nrow(modes))
    expect_true(all(modes > lower & modes <= upper + 1e-10))
  }
})

test_that("JavaScript probabilities of the Multinomial are correct", {
  skip_if(Sys.which("node") == "", "node is not installed")
  script <- "import { multinomialPmf } from './js/distributions.js';
    console.log(JSON.stringify([[2, 1, 3], [0, 0, 6], [6, 0, 0]].flatMap((x) =>
      [[0.5, 0.3, 0.2], [0, 0.4, 0.6]].map((p) => multinomialPmf(x, p)))))"
  output <- withr::with_dir(
    here::here(),
    system2("node", c("--input-type=module", "-"), input = script, stdout = TRUE)
  )
  counts <- list(c(2, 1, 3), c(0, 0, 6), c(6, 0, 0))
  exact <- sapply(counts, \(x) {
    c(dmultinom(x, prob = c(0.5, 0.3, 0.2)), dmultinom(x, prob = c(0, 0.4, 0.6)))
  })
  expect_equal(jsonlite::fromJSON(output), c(exact), tolerance = 1e-10)
})
