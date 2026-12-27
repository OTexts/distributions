# The formulas for multivariate distributions must agree with distributional, and with
# sums over the support, or over a fine grid for a continuous distribution

support_grid <- function(name, parameters) {
  if (name == "multinomial") {
    n <- parameters$size
    x <- as.matrix(expand.grid(0:n, 0:n, 0:n))
    list(x = unname(x[rowSums(x) == n, ]), area = 1)
  } else if (name == "dirichlet") {
    # Even steps in log(x1 / x3) and log(x2 / x3), centred on the mode if there is
    # one, where the density is smooth with light tails
    alpha <- parameters$alpha
    centre <- if (all(alpha > 1)) alpha - 1 else alpha
    z <- seq(-150, 150) * 0.3
    y <- expand.grid(centre[1] * exp(z), centre[2] * exp(z), centre[3])
    x <- unname(as.matrix(y / rowSums(y)))
    list(x = x, area = 0.3^2 * x[, 1] * x[, 2] * x[, 3])
  } else if ("df" %in% names(parameters)) {
    # Heavy tails need a grid which extends much further, so space it out with sinh()
    sd <- sqrt(diag(parameters$sigma))
    u <- seq(-22, 22, by = 0.2)
    x <- expand.grid(
      parameters$mu[1] + sd[1] * sinh(u),
      parameters$mu[2] + sd[2] * sinh(u)
    )
    list(x = unname(as.matrix(x)), area = prod(sd) * 0.2^2 * c(cosh(u) %o% cosh(u)))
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
    average <- \(g) sum(g * f * grid$area)
    value <- \(fact, ...) {
      do.call(evaluate, c(entry$facts[[fact]]$r, parameters, list(...)))
    }
    exists <- \(fact) applies(entry$facts[[fact]], parameters)
    expect_equal(average(1), 1, label = paste(label, "total probability"))
    points <- points_of(X, 10)
    fact <- intersect(c("density", "mass"), names(entry$facts))
    expect_equal(value(fact, x = points), dens1(X, points), label = paste(label, fact))

    if (exists("mean")) {
      m <- apply(x, 2, average)
      expect_equal(value("mean"), m, label = paste(label, "mean"))
      expect_equal(
        value("mean"),
        c(mean(X)),
        label = paste(label, "mean in distributional")
      )
    }
    if (exists("covariance")) {
      v <- crossprod(sweep(x, 2, m) * sqrt(f * grid$area))
      expect_equal(value("covariance"), v, label = paste(label, "covariance"))
      expect_equal(
        value("covariance"),
        unname(covariance(X)[[1]]),
        label = paste(label, "covariance in distributional")
      )
      expect_equal(value("correlation"), cov2cor(v), label = paste(label, "correlation"))
    }

    if (!is.null(entry$facts$mode$r) && applies(entry$facts$mode, parameters)) {
      mode <- value("mode")
      expect_equal(dens1(X, rbind(mode)), max(f), label = paste(label, "mode"))
    }
    if (!is.null(entry$facts$entropy$tex)) {
      entropy <- average(-pmax(log(f), -1e4))
      expect_equal(value("entropy"), entropy, label = paste(label, "entropy"))
    }
    t <- seq(0.3, -0.2, length.out = ncol(x))
    tx <- c(x %*% t)
    # Some mgfs don't exist
    if (!is.null(entry$facts$mgf$r)) {
      expect_equal(value("mgf", t = t), average(exp(tx)), label = paste(label, "mgf"))
    }
    if (exists("cf")) {
      expect_equal(value("cf", t = t), average(exp(1i * tx)), label = paste(label, "cf"))
    }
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

test_that("the coin example in multivariate.qmd is correct", {
  p <- array(0, c(2, 2, 2)) # P(X = x, Y = y, Z = z), where Z = 1 if X and Y differ
  for (x in 0:1) {
    for (y in 0:1) {
      p[x + 1, y + 1, (x != y) + 1] <- 1 / 4
    }
  }
  for (pair in list(1:2, c(1, 3), 2:3)) {
    expect_equal(apply(p, pair, sum), matrix(1 / 4, 2, 2))
  }
  given <- p[,, 1] / sum(p[,, 1])
  expect_false(isTRUE(all.equal(given, rowSums(given) %o% colSums(given))))
})

test_that("variances of three variables can add when they are correlated", {
  sigma <- rbind(c(2, 1, -1), c(1, 2, 0), c(-1, 0, 2))
  expect_true(all(eigen(sigma)$values > 0))
  expect_equal(sum(sigma), sum(diag(sigma)))
})

test_that("Bayes' theorem and the laws of total expectation and variance hold", {
  # X is Gamma with shape 3 and rate 2, and Y given X is Poisson with mean X
  y <- 0:60
  f_y <- dnbinom(y, 3, mu = 1.5)
  expect_equal(sum(y * f_y), 3 / 2)
  expect_equal(sum((y - 3 / 2)^2 * f_y), 3 / 2 + 3 / 4)
  expect_equal(dpois(4, 1.2) * dgamma(1.2, 3, 2) / f_y[5], dgamma(1.2, 3 + 4, 2 + 1))
})

test_that("the density of a transformed vector is correct", {
  A <- rbind(c(2, 1), c(0.5, -1))
  mu <- c(1, 2)
  sigma <- rbind(c(4, 2), c(2, 3))
  X <- dist_multivariate_normal(list(mu), list(sigma))
  Y <- dist_multivariate_normal(list(c(A %*% mu)), list(A %*% sigma %*% t(A)))
  x <- cbind(c(0, 1, 3), c(1, 2, -1))
  expect_equal(dens1(Y, x %*% t(A)), dens1(X, x) / abs(det(A)))
})

test_that("claims about versions of a multivariate Poisson are correct", {
  covariance_of <- function(p, x) {
    sum(p * (x %o% x)) - sum(rowSums(p) * x) * sum(colSums(p) * x)
  }
  # Common shocks with means 0.5, 1 and 2
  x <- 0:40
  shocks <- outer(
    x,
    x,
    Vectorize(\(a, b) {
      y0 <- 0:min(a, b)
      sum(dpois(y0, 0.5) * dpois(a - y0, 1) * dpois(b - y0, 2))
    })
  )
  expect_equal(rowSums(shocks), dpois(x, 1.5))
  expect_equal(colSums(shocks), dpois(x, 2.5))
  expect_equal(covariance_of(shocks, x), 0.5)
  # The largest covariance is when one variable is the shared part alone
  same <- outer(x, x, \(a, b) dpois(a, 1.5) * dpois(b - a, 1))
  expect_equal(covariance_of(same, x), 1.5)

  # Poisson conditional distributions, with log means 0.5 + theta y and 0.8 + theta x
  log_f <- \(x, y, theta) {
    0.5 * x + 0.8 * y + theta * x * y - lgamma(x + 1) - lgamma(y + 1)
  }
  f <- exp(outer(x, x, log_f, theta = -0.3))
  f <- f / sum(f)
  expect_equal(f[, 4] / sum(f[, 4]), dpois(x, exp(0.5 - 0.3 * 3)))
  expect_lt(covariance_of(f, x), 0)
  marginal <- rowSums(f)
  expect_gt(max(abs(marginal - dpois(x, sum(x * marginal)))), 0.001)
  # The sum is infinite if theta is positive
  expect_gt(log_f(200, 200, 0.1), log_f(100, 100, 0.1) + 1000)
})

test_that("derivatives of the joint generating functions give moments and marginals", {
  mu <- c(1, 2)
  v <- rbind(c(2, 0.6), c(0.6, 1))
  M <- \(t1, t2) {
    t <- c(t1, t2)
    exp(sum(t * mu) + c(t %*% v %*% t) / 2)
  }
  h <- 1e-3
  mixed <- (M(h, h) - M(h, -h) - M(-h, h) + M(-h, -h)) / (4 * h^2)
  expect_equal(mixed, v[1, 2] + prod(mu), tolerance = 1e-4)

  # Multinomial, with the other two arguments equal to 1
  x <- support_grid("multinomial", list(size = 4))$x
  p <- c(0.5, 0.3, 0.2)
  G <- sum(apply(x, 1, dmultinom, prob = p) * 0.7^x[, 1])
  expect_equal(G, sum(dbinom(0:4, 4, 0.5) * 0.7^(0:4)))
})
