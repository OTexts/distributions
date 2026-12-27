# Each formula must agree with distributional, and with direct integration or summation

probs <- c(0.01, 0.25, 0.5, 0.9, 0.999)

test_that("functions of x agree with distributional", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    tolerance <- entry$tolerance %||% testthat_tolerance()
    x <- quantiles(dist, probs)
    if (is_mixed(entry)) {
      # Zero has a probability, not a density
      zero <- do.call(evaluate, c(entry$facts$zero$r, parameters))
      expect_equal(zero, cdf1(dist, 0), label = paste(label, "zero"))
      expect_true(zero > 0 && all(cdf1(dist, -1:-2) == 0), label = paste(label, "zero"))
      x <- quantiles(dist, zero + (1 - zero) * probs)
    }
    expected <- list(
      density = dens1(dist, x),
      mass = dens1(dist, x),
      cdf = cdf1(dist, x),
      survival = 1 - cdf1(dist, x),
      hazard = dens1(dist, x) / (1 - cdf1(dist, x))
    )
    for (fact in intersect(names(expected), names(entry$facts))) {
      value <- do.call(evaluate, c(entry$facts[[fact]]$r, parameters, list(x = x)))
      expect_equal(
        value,
        expected[[fact]],
        tolerance = tolerance,
        label = paste(label, fact)
      )
    }
    if (is_discrete(dist)) {
      value <- do.call(evaluate, c(entry$facts$cdf$r, parameters, list(x = x + 0.5)))
      # See the fault described in tests/test-logarithmic.R
      between <- if (name == "logarithmic") x else x + 0.5
      expect_equal(
        value,
        cdf1(dist, between),
        label = paste(label, "cdf between integers")
      )
    }
    if (!is.null(entry$facts$quantile$r)) {
      value <- do.call(evaluate, c(entry$facts$quantile$r, parameters, list(p = probs)))
      expect_equal(value, x, label = paste(label, "quantile"))
    }
    if (!is.null(entry$facts$median$r)) {
      value <- do.call(evaluate, c(entry$facts$median$r, parameters))
      expect_equal(value, quantiles(dist, 0.5), label = paste(label, "median"))
    }
    total <- expectation(dist, \(x) rep(1, length(x)))
    expect_equal(total, 1, label = paste(label, "total probability"))
  })
})

test_that("moments agree with distributional and with integration", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    tolerance <- entry$tolerance %||% testthat_tolerance()
    # Integrate only for the facts which apply, because the others can be infinite
    delayedAssign("m", expectation(dist, identity))
    delayedAssign("v", expectation(dist, \(x) (x - m)^2))
    delayedAssign("third", expectation(dist, \(x) (x - m)^3))
    delayedAssign("fourth", expectation(dist, \(x) (x - m)^4))
    integrated <- list(
      mean = \() m,
      variance = \() v,
      skewness = \() third / v^1.5,
      kurtosis = \() fourth / v^2 - 3
    )
    package <- list(
      mean = mean,
      variance = variance,
      skewness = skewness,
      kurtosis = kurtosis
    )
    # The first four cumulants, from the central moments
    cumulants <- list(\() m, \() v, \() third, \() fourth - 3 * v^2)
    for (r in 1:4) {
      expected <- list(
        moment = \() expectation(dist, \(x) x^r),
        cumulant = cumulants[[r]]
      )
      for (fact in names(expected)) {
        formula <- entry$facts[[fact]]$r
        # Some cumulants have no closed form
        if (is.null(formula) && is.null(entry$facts[[fact]]$tex)) {
          next
        }
        if (!applies(entry$facts[[fact]], parameters, r = r)) {
          next
        }
        expect_equal(
          do.call(evaluate, c(formula, parameters, list(r = r))),
          expected[[fact]](),
          tolerance = 1e-5,
          label = paste(label, fact, r)
        )
      }
    }
    for (fact in names(integrated)) {
      if (!applies(entry$facts[[fact]], parameters)) {
        next
      }
      value <- do.call(evaluate, c(entry$facts[[fact]]$r, parameters))
      expect_equal(
        value,
        integrated[[fact]](),
        tolerance = 1e-5,
        label = paste(label, fact)
      )
      from_package <- package_value(package[[fact]], dist)
      if (!is.null(from_package)) {
        expect_equal(
          value,
          from_package,
          tolerance = tolerance,
          label = paste(label, fact, "in distributional")
        )
      }
    }
  })
})

test_that("mode, entropy and generating functions agree with integration", {
  for_each_case(\(entry, name, parameters, label) {
    dist <- make_dist(entry, parameters)
    facts <- entry$facts
    value <- \(fact, ...) do.call(evaluate, c(facts[[fact]]$r, parameters, list(...)))

    if (is_mixed(entry)) {
      # Zero is the only value with positive probability, so there is no formula to test
      expect_null(facts$mode$r)
    } else if (is.null(facts$mode$r)) {
      # Every value is a mode
      expect_length(unique(dens1(dist, quantiles(dist, probs))), 1)
    } else if (is_discrete(dist)) {
      # There can be two modes, where the probabilities are equal
      mass <- dens1(dist, 0:quantiles(dist, 0.999))
      expect_equal(dens1(dist, value("mode")), max(mass), label = paste(label, "mode"))
    } else if (applies(facts$mode, parameters)) {
      mode <- optimize(
        \(x) log_dens1(dist, x),
        quantiles(dist, c(1e-6, 0.99)),
        maximum = TRUE,
        tol = 1e-8
      )$maximum
      expect_equal(value("mode"), mode, tolerance = 1e-4, label = paste(label, "mode"))
    }
    if (!is.null(facts$entropy[["tex"]])) {
      # Where the density or probability is 0, so is its contribution
      entropy <- expectation(dist, \(x) -pmax(log_dens1(dist, x), -1e4))
      expect_equal(
        value("entropy"),
        entropy,
        tolerance = 1e-5,
        label = paste(label, "entropy")
      )
    }

    # Some mgfs don't exist
    if (!is.null(facts$mgf[["tex"]])) {
      # not $tex, which would also match text
      t <- do.call(evaluate, c(facts$mgf$r_t, parameters))
      mgf <- expectation(dist, \(x) exp(t * x))
      expect_equal(
        value("mgf", t = t),
        mgf,
        tolerance = 1e-5,
        label = paste(label, "mgf")
      )
    }

    # Some cfs have no closed form
    if (!is.null(facts$cf[["tex"]])) {
      t <- facts$cf$r_t
      # The integrals converge slowly if the tails are heavy
      cf <- complex(
        real = expectation(dist, \(x) cos(t * x), tol = 1e-7),
        imaginary = expectation(dist, \(x) sin(t * x), tol = 1e-7)
      )
      expect_equal(value("cf", t = t), cf, tolerance = 1e-5, label = paste(label, "cf"))
    }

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

test_that("slider ranges are pairs of numbers", {
  for (name in names(univariate)) {
    spec <- jsonlite::fromJSON(jsonlite::toJSON(widget_data(name), auto_unbox = TRUE))
    ranges <- asplit(do.call(rbind, spec$parameters$range), 1)
    for (range in ranges) {
      expect_true(is.numeric(range) && length(range) == 2 && range[1] < range[2])
    }
  }
})

test_that("text is not changed by YAML or by the tables", {
  for (name in names(entries)) {
    # YAML reads some letters, such as n, as FALSE
    labels <- purrr::map(entries[[name]]$parameters, "label")
    expect_true(
      all(purrr::map_lgl(labels, \(x) is.null(x) || is.character(x))),
      label = name
    )
    # A vertical bar is changed to an HTML code, which breaks an equation
    expect_no_match(key_facts(name), "&#124;", fixed = TRUE)
  }
})
