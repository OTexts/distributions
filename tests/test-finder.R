# The properties in data/finder.yml, against distributional
source(here::here("R/finder.R"))

finder_yaml <- yaml::read_yaml(here::here("data/finder.yml"))
found <- finder_data()

test_that("every distribution has a complete entry", {
  # finder_data() stops if there is no entry
  expect_setequal(names(found), names(entries))
  for (name in names(finder_yaml$distributions)) {
    e <- finder_yaml$distributions[[name]]
    chapter <- entries[[name]]$chapter %||% name
    expect_true(file.exists(here::here(paste0(chapter, ".qmd"))), label = name)
    expect_in(c("summary", "shape", "tails", "uses"), names(e))
    expect_in(
      names(e),
      c("summary", "shape", "tails", "uses", "variants", "support", "sketch")
    )
    expect_in(e$shape, names(finder_shapes))
    expect_in(e$tails, names(finder_tails))
    expect_in(e$uses, names(finder_yaml$uses))
    expect_in(e$support %||% "real", names(finder_supports))
  }
})

test_that("variants are covered in the section given", {
  for (name in names(found)) {
    chapter <- readLines(here::here(paste0(entries[[name]]$chapter, ".qmd")))
    # Without links and other markup
    simplify <- \(x) tolower(gsub("\\]\\([^)]*\\)|[[*$^]", "", x))
    text <- simplify(paste(chapter, collapse = "\n"))
    for (variant in names(found[[name]]$variants)) {
      label <- paste(name, variant)
      # Without the superscript of Hotelling's T²
      expect_true(
        grepl(simplify(sub("²", "", variant)), text, fixed = TRUE),
        label = label
      )
      section <- found[[name]]$variants[[variant]]
      if (!is.null(section)) {
        expect_true(
          any(grepl(paste0("{#", section, "}"), chapter, fixed = TRUE)),
          label = label
        )
      }
    }
  }
})

# The tests in the data file, and combinations of values over the sliders
parameter_grid <- function(entry) {
  values <- lapply(entry$parameters, \(p) {
    x <- unique(c(seq(p$range[1], p$range[2], length.out = 5), p$default))
    if (identical(p$type, "count")) unique(round(x)) else x
  })
  names(values) <- purrr::map_chr(entry$parameters, "name")
  grid <- lapply(asplit(expand.grid(values), 1), as.list)
  grid <- c(entry$tests, grid)
  Filter(\(p) isTRUE(do.call(evaluate, c(entry$valid %||% "TRUE", p))), grid)
}

test_that("each distribution has the shapes given, and no others", {
  shape_of <- function(entry, parameters) {
    skewness <- entry$facts$skewness
    dist <- make_dist(entry, parameters)
    q <- quantiles(dist, c(0.1, 0.5, 0.9))
    if (!is.null(skewness$r) && applies(skewness, parameters)) {
      value <- do.call(evaluate, c(skewness$r, parameters))
    } else {
      value <- (q[3] + q[1] - 2 * q[2]) / (q[3] - q[1])
    }
    if (!is.finite(value)) {
      return(NULL) # all the probability is at one point
    }
    if (abs(value) > 1e-8) {
      return(if (value > 0) "right" else "left")
    }
    # Zero skewness doesn't imply symmetry
    centre <- if (is_discrete(dist)) mean(dist) else q[2]
    x <- quantiles(dist, c(0.01, 0.1, 0.2, 0.3, 0.4))
    expect_equal(dens1(dist, x), dens1(dist, 2 * centre - x), tolerance = 1e-6)
    "symmetric"
  }
  for (name in intersect(names(univariate), names(found))) {
    if (length(found[[name]]$shape) == 0) {
      next # not defined
    }
    shapes <- lapply(parameter_grid(entries[[name]]), \(p) shape_of(entries[[name]], p))
    expect_setequal(unique(unlist(shapes)), found[[name]]$shape)
  }
})

# The kind of right tail, from how the log density decreases
tail_of <- function(dist) {
  q <- quantiles(dist, c(0.5, 1 - 1e-8, 1))
  if (is.finite(q[3])) {
    return("light")
  }
  discrete <- is_discrete(dist)
  log_density <- function(x) log(dens1(dist, if (discrete) round(x) else x))
  decrease <- \(x) log_density(q[1] + x) - log_density(q[1] + 2 * x)
  # For a power law, the density is divided by the same factor each time x doubles
  # Use the largest x for which the density isn't rounded to zero, but not one that is
  # too large for mass functions calculated from a recurrence
  for (x in 2^c(if (!discrete) c(20, 15, 10), 5) * (q[2] - q[1])) {
    if (is.finite(decrease(4 * x))) {
      if (abs(decrease(4 * x) - decrease(x)) < 1e-3) {
        return("power")
      }
      break
    }
  }
  # For an exponential function, or anything lighter, it is divided by at least the
  # same factor each time x increases by the same amount
  x <- q[2] - q[1]
  rate <- c(decrease(x) / x, decrease(4 * x) / (4 * x))
  if (!is.finite(rate[2]) || rate[2] / rate[1] > 0.9) "light" else "heavy"
}

test_that("each distribution has the tails given, and no others", {
  tails <- list()
  for_each_case(\(entry, name, parameters, label) {
    if (length(found[[name]]$tails) > 0) {
      dist <- make_dist(entry, parameters)
      tails[[name]] <<- c(
        tails[[name]],
        tail_of(dist),
        if (any(quantiles(dist, 0) < 0)) tail_of(-dist)
      )
    }
  })
  for (name in names(tails)) {
    expect_setequal(unique(tails[[name]]), unlist(found[[name]]$tails))
  }
})

test_that("kinds of tail are recognised", {
  expect_equal(tail_of(dist_normal(3, 2)), "light")
  expect_equal(tail_of(dist_exponential(0.1)), "light")
  expect_equal(tail_of(dist_lognormal(0, 2)), "heavy")
  expect_equal(tail_of(dist_weibull(0.5, 1)), "heavy")
  expect_equal(tail_of(dist_student_t(30)), "power")
  expect_equal(tail_of(dist_burr(5, 10)), "power")
})

test_that("multivariate distributions agree with their marginal distributions", {
  marginal <- c(
    "multivariate-normal" = "normal",
    "multivariate-t" = "student-t",
    dirichlet = "beta",
    multinomial = "binomial"
  )
  expect_in(names(multivariate), names(marginal))
  for (name in names(marginal)) {
    properties <- c("shape", "tails")
    expect_equal(
      finder_yaml$distributions[[name]][properties],
      finder_yaml$distributions[[marginal[[name]]]][properties],
      label = name
    )
  }
})

test_that("the support is worked out from the distribution", {
  expected <- c(
    normal = "real",
    gamma = "positive",
    beta = "interval",
    uniform = "interval",
    poisson = "counts",
    binomial = "finite",
    bernoulli = "finite",
    multinomial = "vector"
  )
  expect_equal(purrr::map_chr(found[names(expected)], "support"), expected)
})

test_that("the search finds other names, whatever their accents and punctuation", {
  skip_if(Sys.which("node") == "", "node is not installed")
  first <- function(query) {
    script <- paste0(
      "import {finderRank} from '",
      here::here("js/widgets.js"),
      "';",
      "import {readFileSync} from 'node:fs';",
      "const {items, query} = JSON.parse(readFileSync(0, 'utf8'));",
      "const ranked = items.map((d) => [d.id, finderRank(d, query)]);",
      "ranked.sort((a, b) => b[1] - a[1]);",
      "console.log(ranked[0][1] > 0 ? ranked[0][0] : 'none');"
    )
    input <- list(items = finder_spec(found)$items, query = query)
    system2(
      "node",
      c("--input-type=module", "-e", shQuote(script)),
      input = jsonlite::toJSON(input, auto_unbox = TRUE),
      stdout = TRUE
    )
  }
  expect_equal(first("erlang"), "finder-gamma")
  expect_equal(first("polya"), "finder-negative-binomial")
  expect_equal(first("students t"), "finder-student-t")
  expect_equal(first("cauchy lorentz"), "finder-cauchy")
  expect_equal(first("Rayleigh"), "finder-weibull")
  expect_equal(first("irwin-hall"), "finder-uniform")
  expect_equal(first("beta distribution"), "finder-beta")
  expect_equal(first("Generalized logistic"), "finder-logistic")
  expect_equal(first("non-central t"), "finder-student-t")
  expect_equal(first("waiting rainfall"), "finder-gamma")
  expect_equal(first("xyz"), "none")
})

test_that("every distribution in the finder has a sketch", {
  sketches <- purrr::map_chr(found, \(e) sketch(e$dist, e$facts))
  expect_false(any(grepl("NaN|NA|Inf", sketches)))
})
