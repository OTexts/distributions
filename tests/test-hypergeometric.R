# Results in hypergeometric.qmd which are not in the data file

# Every distribution with a small population
small <- subset(expand.grid(m = 1:7, n = 1:7, k = 1:14), k <= m + n)
for_each_small <- function(test) {
  for (i in seq_len(nrow(small))) {
    with(small[i, ], test(m, n, k, m + n, paste(m, n, k)))
  }
}
summarise_mass <- function(f, x = seq_along(f) - 1) {
  mean <- sum(f * x)
  c(mean, sum(f * (x - mean)^2))
}

test_that("the median, mode and moments are correct for every small population", {
  facts <- entries$hypergeometric$facts
  for_each_small(\(m, n, k, N, label) {
    x <- 0:k
    f <- dhyper(x, m, n, k)
    moments <- summarise_mass(f)
    mu <- k * m / N
    expect_equal(moments[1], mu, label = label)
    expect_true(qhyper(0.5, m, n, k) %in% c(floor(mu), ceiling(mu)), label = label)

    mode <- (m + 1) * (k + 1) / (N + 2)
    expected <- if (mode == round(mode)) mode - 1:0 else floor(mode)
    expect_equal(x[dplyr::near(f, max(f))], expected, label = label)

    if (k < N) {
      z <- (x - mu) / sqrt(moments[2])
      value <- \(fact) evaluate(facts[[fact]]$r, m = m, n = n, k = k)
      kurtosis <- if (N > 3) value("kurtosis") else 1 / moments[2] - 6
      expect_equal(sum(f * z^4) - 3, kurtosis, label = label)
      expect_equal(kurtosis(dist_hypergeometric(m, n, k)), kurtosis, label = label)
      if (N > 2) {
        expect_equal(sum(f * z^3), value("skewness"), label = label)
      }
    }
  })
})

test_that("the approximate entropy is close for a large variance", {
  f <- dhyper(0:500, 1500, 2500, 500)
  variance <- summarise_mass(f)[2]
  entropy <- -sum(f[f > 0] * log(f[f > 0]))
  expect_equal(entropy, log(2 * pi * exp(1) * variance) / 2, tolerance = 1e-4)
})

test_that("the properties hold", {
  for_each_small(\(m, n, k, N, label) {
    p <- m / N
    variance <- k * p * (1 - p) * (N - k) / (N - 1)
    f <- dhyper(0:k, m, n, k)
    expect_equal(summarise_mass(f)[2], variance, label = label)
    x <- max(0, k - n):min(k, m)
    if (length(x) > 1) {
      ratio <- (m - x + 1) * (k - x + 1) / (x * (n - k + x))
      g <- dhyper(x, m, n, k)
      expect_equal(g[-1], (ratio[-1] * g[-length(g)]), label = label)
      # A sum of independent Bernoulli variables, because all the zeros of the probability
      # generating function are real and not positive
      zeros <- polyroot(g)
      expect_lt(max(abs(Im(zeros))), 1e-5, label = label)
      expect_lt(max(Re(zeros)), 1e-5, label = label)
      probs <- c(rep(1, x[1]), 1 / (1 - Re(zeros)))
      total <- Reduce(\(f, p) c(f, 0) * (1 - p) + c(0, f) * p, probs, 1)
      expect_equal(total, dhyper(seq_along(total) - 1, m, n, k), label = label)
    }
  })
})

test_that("the variance is largest at half the population, and the symmetry is as stated", {
  spread <- \(k) variance(dist_hypergeometric(6, 9, k))
  expect_equal(which.max(round(spread(1:15), 10)), 7)
  expect_equal(spread(7), spread(8))
  expect_equal(dhyper(0:5, 6, 6, 5), rev(dhyper(0:5, 6, 6, 5)))
  expect_equal(dhyper(0:6, 6, 10, 8), rev(dhyper(0:6, 6, 10, 8)))
})

test_that("results for the Negative Hypergeometric distribution are correct", {
  for (m in 1:4) {
    for (n in 1:4) {
      for (r in 1:m) {
        N <- m + n
        y <- 0:n
        # All arrangements of the successes are equally likely
        orders <- combn(N, m)
        failures <- orders[r, ] - r
        f <- choose(y + r - 1, y) * choose(N - r - y, n - y) / choose(N, n)
        expect_equal(f, as.numeric(prop.table(table(factor(failures, y)))))
        expect_equal(
          summarise_mass(f),
          c(r * n / (m + 1), r * n * (N + 1) * (m - r + 1) / ((m + 1)^2 * (m + 2)))
        )
        shape <- m - r + 1
        expect_equal(f, choose(n, y) * beta(r + y, shape + n - y) / beta(r, shape))
      }
    }
  }
})

test_that("results for the noncentral distributions are correct", {
  m <- 5
  n <- 6
  k <- 7
  odds <- 3
  x <- 0:m
  # Fisher: two Binomials with this odds ratio, given their sum
  p2 <- 0.3
  p1 <- odds * p2 / (1 - p2 + odds * p2)
  joint <- dbinom(x, m, p1) * dbinom(k - x, n, p2)
  fisher <- dhyper(x, m, n, k) * odds^x
  expect_equal(joint / sum(joint), fisher / sum(fisher))
  # Wallenius: the recursion in the figure agrees with the integral derived by Wallenius
  wallenius <- \(m, n, k, odds) {
    x <- 0:m
    f <- as.numeric(x == 0)
    for (draws in 0:(k - 1)) {
      success <- odds * (m - x) / (odds * (m - x) + n - (draws - x))
      f <- f * (1 - success) + dplyr::lag(f * success, default = 0)
    }
    f
  }
  integral <- sapply(x, \(x) {
    if (k - x > n) {
      return(0)
    }
    d <- odds * (m - x) + n - (k - x)
    choose(m, x) *
      choose(n, k - x) *
      quad(\(t) (1 - t^(odds / d))^x * (1 - t^(1 / d))^(k - x), 0, 1)
  })
  expect_equal(wallenius(m, n, k, odds), integral, tolerance = 1e-6)
  expect_equal(wallenius(15, 25, 20, 1), dhyper(0:15, 15, 25, 20))
  # In the figure, the mean of Wallenius' distribution is the largest, and the modes are as described
  fisher <- dhyper(0:15, 15, 25, 20) * 3^(0:15)
  unequal <- wallenius(15, 25, 20, 3)
  expect_equal(c(which.max(fisher), which.max(unequal)) - 1, c(10, 11))
  expect_gt(sum(0:15 * unequal), sum(0:15 * fisher) / sum(fisher))
})

test_that("the estimates are correct", {
  N <- 12
  for (k in 1:N) {
    for (x in 0:k) {
      likelihood <- dhyper(x, 0:N, N:0, k)
      best <- (0:N)[dplyr::near(likelihood, max(likelihood))]
      m <- (N + 1) * x / k
      expected <- if (x == k) {
        N
      } else if (x > 0 && m == round(m)) {
        m - 1:0
      } else {
        floor(m)
      }
      expect_equal(best, expected)
    }
    for (m in 0:N) {
      x <- 0:k
      f <- dhyper(x, m, N - m, k)
      expect_equal(sum(f * N * x / k), m)
      if (k > 1) {
        p <- x / k
        estimate <- sum(f * (1 - k / N) * p * (1 - p) / (k - 1))
        expect_equal(estimate, summarise_mass(f, p)[2])
      }
    }
  }
  # Capture-recapture
  for (case in list(c(6, 5, 2), c(10, 7, 3), c(8, 9, 5))) {
    m <- case[1]
    k <- case[2]
    x <- case[3]
    N <- (m + k - x):200
    likelihood <- dhyper(x, m, N - m, k)
    best <- N[dplyr::near(likelihood, max(likelihood), 1e-12)]
    expect_true(floor(m * k / x) %in% best)
  }
  chapman <- \(m, k, N) {
    x <- 0:k
    sum(dhyper(x, m, N - m, k) * ((m + 1) * (k + 1) / (x + 1) - 1))
  }
  expect_equal(chapman(7, 5, 12), 12)
  expect_equal(chapman(7, 8, 12), 12)
  expect_lt(chapman(7, 4, 12), 12)
})

test_that("Fisher's exact test is as described", {
  counts <- matrix(c(10, 2, 3, 15), 2)
  x <- 0:12
  f <- dhyper(x, 13, 17, 12)
  test <- fisher.test(counts)
  expect_equal(test$p.value, sum(f[f <= f[11] * (1 + 1e-7)]))
  one_sided <- fisher.test(counts, alternative = "greater")$p.value
  expect_equal(one_sided, sum(f[x >= 10]))
  noncentral <- f * test$estimate^x
  expect_equal(sum(x * noncentral) / sum(noncentral), 10, tolerance = 1e-4)
  expect_gt(abs(test$estimate - 10 * 15 / (2 * 3)), 1)
  # The tea-tasting experiment
  expect_equal(dhyper(4, 4, 4, 4), 1 / 70)
})

test_that("the JavaScript finds all the modes, and copes with extreme parameters", {
  skip_if(Sys.which("node") == "", "node is not installed")
  cases <- list(
    c(3, 3, 3),
    c(15, 25, 10),
    c(4, 9, 14 - 1),
    c(50, 1, 40),
    c(1e6, 3e6, 5e4)
  )
  input <- lapply(cases, \(p) {
    p <- as.list(setNames(p, c("m", "n", "k")))
    list(name = "hypergeometric", parameters = p, x = c(0, p$k), p = c(0.01, 0.5, 1))
  })
  output <- system2(
    "node",
    here::here("tests/evaluate.mjs"),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyDataFrame = FALSE)
  for (i in seq_along(cases)) {
    p <- input[[i]]$parameters
    x <- 0:p$k
    f <- dhyper(x, p$m, p$n, p$k)
    expect_equal(output[[i]]$modes, x[f > max(f) * (1 - 1e-8)])
    expect_equal(output[[i]]$quantile, qhyper(c(0.01, 0.5, 1), p$m, p$n, p$k))
  }
})
