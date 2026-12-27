# The relationship map, comparison tool and property tables
source(here::here("R/finder.R"))
source(here::here("R/lookup.R"))

book <- book_distributions()

# Run some JavaScript which uses `input`, and return the value of the last expression
run_js <- function(code, input = NULL) {
  script <- paste0(
    "import * as lookup from '",
    here::here("js/lookup.js"),
    "';",
    "import {readFileSync} from 'node:fs';",
    "const input = JSON.parse(readFileSync(0, 'utf8'));",
    "console.log(JSON.stringify((() => {",
    code,
    "})()));"
  )
  system2(
    "node",
    c("--input-type=module", "-e", shQuote(script)),
    input = jsonlite::toJSON(input, auto_unbox = TRUE, digits = NA, null = "null"),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyVector = FALSE)
}

test_that("every distribution is included, in the order of the book", {
  expect_setequal(names(book), names(entries))
  expect_lt(match("normal", names(book)), match("gamma", names(book)))
  expect_lt(match("gamma", names(book)), match("poisson", names(book)))
  expect_equal(book$normal$group, "Real line")
  expect_equal(book$poisson$group, "Univariate discrete")
})

test_that("a distribution can share a chapter", {
  expect_equal(chapter_of("gamma", entries$gamma), "gamma")
  expect_equal(chapter_of("g-and-h", list(constructor = "dist_gh")), "g-and-k")
  expect_equal(chapter_of("new", list(constructor = "dist_new")), "new")
})

test_that("links within a chapter are changed to go to the chapter", {
  expect_equal(
    link_from("See [this](#a) and [that](b.qmd#c)", "x"),
    "See [this](x.qmd#a) and [that](b.qmd#c)"
  )
  expect_equal(
    link_from("is given [above](#a)", "x"),
    "is given [in the chapter](x.qmd#a)"
  )
  expect_equal(
    link_from("is [given below](#a)", "x"),
    "is [given in the chapter](x.qmd#a)"
  )
  pages <- c(
    map_list(book),
    density_table(book),
    fact_table(book, names(fact_labels))
  )
  expect_no_match(pages, "](#", fixed = TRUE)
  # and all go to sections that exist, in chapters that have been written
  links <- stringr::str_match_all(
    paste(pages, collapse = "\n"),
    "\\]\\(([\\w-]+)\\.qmd#([\\w-]+)\\)"
  )[[1]]
  expect_gt(nrow(links), 0)
  for (chapter in unique(links[, 2])) {
    lines <- readLines(here::here(paste0(chapter, ".qmd")))
    if ("To be completed." %in% lines) {
      next
    }
    ids <- stringr::str_match(lines, "\\{#([\\w-]+)")[, 2]
    headings <- stringr::str_match(lines, "^#+ ([^{]+?)\\s*$")[, 2]
    expect_in(links[links[, 2] == chapter, 3], c(ids, gsub(" ", "-", tolower(headings))))
  }
})

# ---- Relationship map ----

test_that("the map has an edge for each pair of related distributions", {
  spec <- map_spec(book)
  expect_equal(purrr::map_chr(spec$nodes, "id"), names(book))
  edges <- purrr::map_chr(spec$edges, \(e) paste(e$a, e$b))
  expect_equal(anyDuplicated(edges), 0)
  relations <- relationships(book)
  expect_setequal(
    edges,
    paste(pmin(relations$from, relations$to), pmax(relations$from, relations$to))
  )
  expect_true("exponential gamma" %in% edges)
  used <- unique(unlist(purrr::map(spec$edges, "types")))
  expect_setequal(used, unlist(spec$types))
  expect_in(purrr::map_dbl(spec$nodes, "group"), seq_along(spec$groups) - 1)
})

test_that("each relationship is in the list", {
  list <- map_list(book)
  relations <- relationships(book)
  expect_equal(stringr::str_count(list, "\\.map-row"), nrow(relations))
  for (text in relations$text) {
    expect_true(grepl(text, list, fixed = TRUE), label = text)
  }
})

test_that("a variant isn't taken for the distribution whose chapter it is in", {
  # The Logit-Normal is in the chapter on the Beta
  expect_identical(
    related_name(list(to = "beta", name = "Logit-Normal"), book),
    NA_character_
  )
  expect_equal(related_name(list(to = "beta", name = "beta"), book), "beta")
  expect_equal(related_name(list(to = "beta"), book), "beta")
  expect_identical(related_name(list(to = "wishart"), book), NA_character_)
  shared <- c(
    book,
    list(
      `g-and-h` = list(name = "g-and-h", chapter = "g-and-k"),
      `g-and-k` = list(name = "g-and-k", chapter = "g-and-k")
    )
  )
  expect_equal(related_name(list(to = "g-and-k", name = "g-and-h"), shared), "g-and-h")
  expect_equal(related_name(list(to = "g-and-k"), shared), "g-and-k")
})

test_that("a distribution with no relationships can be added", {
  new <- c(book$normal[c("name", "notation", "group")], chapter = "new")
  extra <- c(book, list(new = new))
  expect_match(map_list(extra), "#map-new", fixed = TRUE)
  expect_length(map_spec(extra)$nodes, length(book) + 1)
})

test_that("names on the map don't overlap, with up to 45 distributions", {
  skip_if(Sys.which("node") == "", "node is not installed")
  spec <- map_spec(book)
  # Add distributions with long names, each related to a few others
  extra <- 45 - length(spec$nodes)
  n <- length(spec$nodes)
  more <- purrr::map(seq_len(max(extra, 0)), \(i) {
    list(id = paste0("new", i), name = "Generalised Extreme Value", group = i %% 5)
  })
  links <- purrr::map(seq_along(more), \(i) {
    purrr::map(c(1, 7, 12), \(j) {
      list(a = more[[i]]$id, b = spec$nodes[[(i * j) %% n + 1]]$id)
    })
  }) |>
    purrr::list_flatten()
  small <- list(nodes = spec$nodes, edges = spec$edges)
  large <- list(nodes = c(spec$nodes, more), edges = c(spec$edges, links))
  for (graph in list(small, large)) {
    # Inside the frame on a narrow phone, a phone and a computer
    for (width in c(270, 298, 654)) {
      layout <- run_js(
        "return lookup.mapLayout(input.nodes, input.edges, input.width)",
        c(graph, width = width)
      )
      boxes <- purrr::map(layout$boxes, \(b) {
        tibble::as_tibble(b[c("x", "y", "w", "h")])
      }) |>
        purrr::list_rbind()
      expect_true(all(boxes$x - boxes$w / 2 >= 0 & boxes$x + boxes$w / 2 <= width))
      expect_true(all(
        boxes$y - boxes$h / 2 >= 0 & boxes$y + boxes$h / 2 <= layout$height
      ))
      apart <- \(x, w) abs(outer(x, x, "-")) >= outer(w, w, "+") / 2
      separate <- apart(boxes$x, boxes$w) | apart(boxes$y, boxes$h)
      expect_true(all(separate[upper.tri(separate)]), label = paste("width", width))
      expect_lt(layout$height, 1300)
    }
  }
})

# ---- Comparison ----

defaults <- function(entry) {
  setNames(
    purrr::map(entry$parameters, "default"),
    purrr::map_chr(entry$parameters, "name")
  )
}

test_that("distributions are matched on the mean and variance", {
  skip_if(Sys.which("node") == "", "node is not installed")
  specs <- comparison_spec(book)
  names(specs) <- purrr::map_chr(specs, "name")
  # The first distributions, with a finite mean and variance
  targets <- purrr::imap(entries[names(specs)], \(entry, name) {
    # A few are enough for the others, because some moments are slow to calculate
    all <- name %in% c("gamma", "beta", "negative-binomial", "poisson")
    cases <- c(list(defaults(entry)), if (all) entry$tests)
    purrr::keep(cases, \(p) {
      applies(entry$facts$mean, p) &&
        applies(entry$facts$variance, p) &&
        !is.null(entry$facts$variance[["r"]]) &&
        !is.null(entry$facts$mean[["r"]])
    }) |>
      purrr::map(\(p) {
        list(
          mean = do.call(evaluate, c(entry$facts$mean$r, p)),
          sd = sqrt(do.call(evaluate, c(entry$facts$variance$r, p)))
        )
      })
  }) |>
    purrr::list_flatten() |>
    purrr::keep(\(m) m$sd > 0)
  results <- run_js(
    paste(
      "return input.specs.map((spec) => input.targets.map((target) =>",
      "lookup.matchMoments(spec, Object.fromEntries(spec.parameters.map((p) => [p.name, p.default])), target)))"
    ),
    list(specs = unname(specs), targets = unname(targets))
  )
  names(results) <- names(specs)
  for (name in names(specs)) {
    entry <- entries[[name]]
    for (i in seq_along(targets)) {
      result <- results[[name]][[i]]
      if (is.null(result)) {
        next
      }
      label <- paste(name, "matched to", names(targets)[i])
      if (is.null(entry$facts$mean[["r"]]) || is.null(entry$facts$variance[["r"]])) {
        next
      }
      expect_true(
        do.call(evaluate, c(entry$valid %||% "TRUE", result$par)),
        label = label
      )
      mean <- do.call(evaluate, c(entry$facts$mean$r, result$par))
      sd <- sqrt(do.call(evaluate, c(entry$facts$variance$r, result$par)))
      target <- targets[[i]]
      if (result$mean) {
        expect_lt(abs(mean - target$mean), 1e-4 * target$sd, label = label)
      }
      if (result$sd) {
        expect_equal(sd, target$sd, tolerance = 1e-4, label = label)
      }
    }
  }
  # A location and scale can match anything
  for (name in c("normal", "laplace", "logistic", "uniform", "student-t")) {
    expect_true(
      all(purrr::map_lgl(results[[name]], \(r) isTRUE(r$mean) && isTRUE(r$sd))),
      label = name
    )
  }
  positive <- purrr::map_lgl(targets, \(m) m$mean > 0)
  for (name in c("gamma", "weibull", "lognormal")) {
    matched <- purrr::map_lgl(results[[name]], \(r) isTRUE(r$mean) && isTRUE(r$sd))
    expect_equal(matched, unname(positive), label = name)
  }
  underdispersed <- purrr::map_lgl(targets, \(m) {
    m$mean > 0 && m$sd^2 > m$mean * (1 + 1e-6)
  })
  matched <- purrr::map_lgl(results$`negative-binomial`, \(r) {
    isTRUE(r$mean) && isTRUE(r$sd)
  })
  expect_equal(matched, unname(underdispersed))
  inside <- purrr::map_lgl(targets, \(m) {
    m$mean > 0 && m$mean < 1 && m$sd^2 < m$mean * (1 - m$mean) * (1 - 1e-6)
  })
  matched <- purrr::map_lgl(results$beta, \(r) isTRUE(r$mean) && isTRUE(r$sd))
  expect_equal(matched, unname(inside))
  # The Student's t keeps its degrees of freedom, and the Cauchy has no mean
  expect_equal(results$`student-t`[[1]]$chosen, list("mu", "sigma"))
  expect_true(all(purrr::map_lgl(results$cauchy, is.null)))
  expect_equal(results$poisson[[1]]$chosen %||% list("lambda"), list("lambda"))
})

test_that("a parameter that must be a whole number gives the closest match", {
  skip_if(Sys.which("node") == "", "node is not installed")
  specs <- comparison_spec(book)
  names(specs) <- purrr::map_chr(specs, "name")
  match_to <- function(name, mean, sd) {
    run_js(
      paste(
        "return lookup.matchMoments(input.spec, Object.fromEntries(",
        "input.spec.parameters.map((p) => [p.name, p.default])), input.target)"
      ),
      list(spec = specs[[name]], target = list(mean = mean, sd = sd))
    )
  }
  # The probability gives the mean exactly, even if the variance is out of reach
  result <- match_to("binomial", 1, 1)
  expect_true(result$mean)
  expect_equal(result$par, list(size = 10, prob = 0.1), tolerance = 1e-6)
  # The best size, from all of those with the same mean
  target <- c(mean = 1.1972, sd = 0.7881)
  size <- 2:50
  sd <- sqrt(target[["mean"]] * (1 - target[["mean"]] / size))
  result <- match_to("binomial", target[["mean"]], target[["sd"]])
  expect_equal(result$par$size, size[which.min(abs(log(sd / target[["sd"]])))])
  expect_true(result$mean)
  expect_false(result$sd)
  # Both of the parameters chosen are whole numbers
  result <- match_to("hypergeometric", 3, sqrt(2.1))
  dist <- do.call(dist_hypergeometric, result$par)
  expect_equal(mean(dist), 3, tolerance = 0.01)
  expect_equal(variance(dist), 2.1, tolerance = 0.01)
  # The mean alone is better than a pair of whole numbers with the wrong variance
  expect_equal(match_to("hypergeometric", 0.7, 0.05)$chosen, list("n"))
  # There is time for the mean alone after a search over enormous numbers
  expect_true(match_to("hypergeometric", 0.3, 0.001)$mean)
  # The mean is out of reach
  expect_null(match_to("hypergeometric", 1e-9, 1e-3))
})

test_that("the R code gives the initial comparison", {
  gamma <- dist_gamma(3, 1)
  sigma2 <- log(1 + variance(gamma) / mean(gamma)^2)
  lognormal <- dist_lognormal(log(mean(gamma)) - sigma2 / 2, sqrt(sigma2))
  expect_equal(mean(lognormal), mean(gamma))
  expect_equal(variance(lognormal), variance(gamma))
})

# ---- Property tables ----

test_that("each table has a row for each distribution", {
  tables <- list(
    summary_table(book),
    density_table(book),
    fact_table(book, c("cdf", "quantile")),
    fact_table(book, c("mean", "median", "mode"))
  )
  for (table in tables) {
    rows <- unclass(table)[-(1:2)]
    expect_length(rows, length(book))
    # No stray | from an equation
    expect_length(unique(stringr::str_count(unclass(table)[-2], "\\|")), 1)
  }
})

test_that("facts are ranked by whether they hold", {
  expect_equal(fact_rank(entries$gamma$facts$mean), 1)
  expect_equal(fact_rank(entries$pareto$facts$mean), 2)
  expect_equal(fact_rank(entries$gamma$facts$quantile), 3)
  expect_equal(fact_rank(entries$cauchy$facts$mean), 3) # given in words
  expect_equal(fact_rank(NULL), 4)
})

test_that("finite moments are those in distributional", {
  for (name in names(univariate)) {
    for (moment in c("mean", "variance")) {
      cell <- finite_cell(book[[name]], moment)
      fact <- entries[[name]]$facts[[moment]]
      if (grepl("Always|Never", cell)) {
        value <- purrr::map_dbl(entries[[name]]$tests, \(p) {
          as.numeric(package_value(get(moment), make_dist(entries[[name]], p)) %||% NA)
        })
        expect_equal(
          any(is.finite(value)),
          grepl("Always", cell),
          label = paste(name, moment)
        )
      }
    }
  }
  expect_match(finite_cell(book$pareto, "variance"), "If $\\alpha > 2$", fixed = TRUE)
  expect_match(finite_cell(book$cauchy, "mean"), "Never")
  expect_match(finite_cell(book$categorical, "mean"), "–")
})

test_that("rows are sorted by number and then by name", {
  skip_if(Sys.which("node") == "", "node is not installed")
  order <- \(keys, direction) {
    unlist(run_js(
      "return lookup.sortedOrder(input.keys, input.direction)",
      list(keys = keys, direction = direction)
    ))
  }
  expect_equal(order(c("2", "10", "1"), 1), c(2, 0, 1))
  expect_equal(order(c("Gamma", "beta", "F"), 1), c(1, 2, 0))
  # Ties stay in the order of the book, in either direction
  expect_equal(order(c("1", "2", "1"), -1), c(1, 0, 2))
})
