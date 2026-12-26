# Each formula must agree with distributional, and with direct integration or summation

probs <- c(0.01, 0.25, 0.5, 0.9, 0.999)

test_that("functions of x agree with distributional", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    x <- unlist(quantile(dist, probs))
    expected <- list(
      density = dens1(dist, x),
      mass = dens1(dist, x),
      cdf = cdf1(dist, x),
      survival = 1 - cdf1(dist, x),
      hazard = dens1(dist, x) / (1 - cdf1(dist, x))
    )
    for (fact in intersect(names(expected), names(entry$facts))) {
      value <- do.call(evaluate, c(entry$facts[[fact]]$r, parameters, list(x = x)))
      expect_equal(value, expected[[fact]], label = paste(label, fact))
    }
    if (is_discrete(dist)) {
      value <- do.call(evaluate, c(entry$facts$cdf$r, parameters, list(x = x + 0.5)))
      expect_equal(
        value,
        cdf1(dist, x + 0.5),
        label = paste(label, "cdf between integers")
      )
    }
    total <- expectation(dist, \(x) rep(1, length(x)))
    expect_equal(total, 1, label = paste(label, "total probability"))
  })
})

test_that("moments agree with distributional and with integration", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    m <- expectation(dist, identity)
    v <- expectation(dist, \(x) (x - m)^2)
    integrated <- list(
      mean = m,
      variance = v,
      skewness = expectation(dist, \(x) (x - m)^3) / v^1.5,
      kurtosis = expectation(dist, \(x) (x - m)^4) / v^2 - 3
    )
    package <- list(
      mean = mean(dist),
      variance = variance(dist),
      skewness = skewness(dist),
      kurtosis = kurtosis(dist)
    )
    # The first four cumulants, from the central moments
    cumulants <- c(m, v, integrated$skewness * v^1.5, integrated$kurtosis * v^2)
    for (r in 1:4) {
      value <- \(fact) {
        do.call(evaluate, c(entry$facts[[fact]]$r, parameters, list(r = r)))
      }
      moment <- expectation(dist, \(x) x^r)
      expect_equal(
        value("moment"),
        moment,
        tolerance = 1e-5,
        label = paste(label, "moment", r)
      )
      expect_equal(
        value("cumulant"),
        cumulants[r],
        tolerance = 1e-5,
        label = paste(label, "cumulant", r)
      )
    }
    for (fact in names(integrated)) {
      value <- do.call(evaluate, c(entry$facts[[fact]]$r, parameters))
      expect_equal(
        value,
        integrated[[fact]],
        tolerance = 1e-5,
        label = paste(label, fact)
      )
      expect_equal(
        value,
        package[[fact]],
        label = paste(label, fact, "in distributional")
      )
    }
  })
})

test_that("mode, entropy and generating functions agree with integration", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    facts <- entry$facts
    value <- \(fact, ...) do.call(evaluate, c(facts[[fact]]$r, parameters, list(...)))

    when <- facts$mode$r_when
    if (is_discrete(dist)) {
      # There can be two modes, where the probabilities are equal
      mass <- dens1(dist, 0:quantile(dist, 0.999))
      expect_equal(dens1(dist, value("mode")), max(mass), label = paste(label, "mode"))
    } else if (is.null(when) || do.call(evaluate, c(when, parameters))) {
      mode <- optimize(
        \(x) density(dist, x, log = TRUE)[[1]],
        c(0, unlist(quantile(dist, 0.99))),
        maximum = TRUE,
        tol = 1e-8
      )$maximum
      expect_equal(value("mode"), mode, tolerance = 1e-4, label = paste(label, "mode"))
    }
    entropy <- expectation(dist, \(x) -density(dist, x, log = TRUE)[[1]])
    expect_equal(
      value("entropy"),
      entropy,
      tolerance = 1e-5,
      label = paste(label, "entropy")
    )

    t <- do.call(evaluate, c(facts$mgf$r_t, parameters))
    mgf <- expectation(dist, \(x) exp(t * x))
    expect_equal(value("mgf", t = t), mgf, tolerance = 1e-5, label = paste(label, "mgf"))

    t <- facts$cf$r_t
    cf <- complex(
      real = expectation(dist, \(x) cos(t * x)),
      imaginary = expectation(dist, \(x) sin(t * x))
    )
    expect_equal(value("cf", t = t), cf, tolerance = 1e-5, label = paste(label, "cf"))

    if ("pgf" %in% names(facts)) {
      s <- facts$pgf$r_s
      pgf <- expectation(dist, \(x) s^x)
      expect_equal(
        value("pgf", s = s),
        pgf,
        tolerance = 1e-5,
        label = paste(label, "pgf")
      )
    }
  })
})

test_that("settings of the interactive figures are pairs of numbers", {
  for (name in names(entries)) {
    spec <- jsonlite::fromJSON(jsonlite::toJSON(widget_data(name), auto_unbox = TRUE))
    expect_in(c("x", "y"), names(spec$figure))
    expect_equal(
      "hazard" %in% names(spec$figure),
      "hazard" %in% names(entries[[name]]$facts)
    )
    ranges <- c(asplit(do.call(rbind, spec$parameters$range), 1), spec$figure)
    for (range in ranges) {
      expect_true(is.numeric(range) && length(range) == 2 && range[1] < range[2])
    }
  }
})
