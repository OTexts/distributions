# The names in data/software.yml, for software-names.qmd
source(here::here("R/finder.R"))
source(here::here("R/lookup.R"))

software <- software_data()
columns <- c("base", "scipy", "stan", "wikipedia")
# A list of the functions in one kind of software, which is empty if there are none
functions_of <- function(entry, column) {
  e <- entry[[column]]
  if (is.null(e) || is.null(names(e))) as.list(e) else list(e)
}

test_that("every distribution with a data file has an entry", {
  expect_setequal(intersect(names(entries), names(software)), names(entries))
})

test_that("entries are complete", {
  for (name in names(software)) {
    # NULL entries are kept by read_yaml(), so a column can't be forgotten
    expect_setequal(names(software[[name]]), columns)
    for (column in columns) {
      for (f in functions_of(software[[name]], column)) {
        id <- if (column == "wikipedia") "page" else "call"
        expect_in(c(id, "args"), names(f))
        expect_in(names(f), c(id, "args", "only", "note", "shift"))
        expect_type(names(f$args), "character")
        expect_false(any(names(f$args) %in% c("TRUE", "FALSE")), label = name)
      }
    }
  }
})

test_that("every value is written in the parameters of the data file", {
  for (name in intersect(names(software), names(entries))) {
    for (column in columns) {
      for (f in functions_of(software[[name]], column)) {
        for (value in f$args) {
          expect_no_error(expression_tex(value, entries[[name]]))
        }
      }
    }
  }
})

test_that("expressions are written as TeX", {
  gamma <- entries$gamma
  expect_equal(expression_tex("shape", gamma), "\\alpha")
  expect_equal(expression_tex("1 / rate", gamma), "1/\\beta")
  # Only the rate is in the data file
  expect_equal(expression_tex("scale", gamma), "1/\\beta")
  expect_equal(expression_tex("1", gamma), "1")
  expect_equal(expression_tex("-shape", gamma), "-\\alpha")
  expect_equal(expression_tex("rate^2", gamma), "\\beta^{2}")
  expect_equal(expression_tex("shape / (1 - rate)", gamma), "\\alpha/(1 - \\beta)")
  expect_equal(
    expression_tex("shape * (1 - rate) / rate", gamma),
    "\\alpha(1 - \\beta)/\\beta"
  )
  expect_equal(expression_tex("shape - (rate - 1)", gamma), "\\alpha - (\\beta - 1)")
  expect_equal(expression_tex("1 / (shape * rate)", gamma), "1/(\\alpha\\beta)")
  expect_error(expression_tex("size", gamma), "No parameter called size")
})

# The sets of parameters in the tests which a function allows
cases_for <- function(f, entry) {
  cases <- lapply(entry$tests, \(case) utils::modifyList(case, as.list(f$only)))
  unique(cases)
}
# The parameters, with the reciprocal of a rate or scale
with_reciprocal <- function(case, entry) {
  lapply(parameter_expressions(entry), eval, envir = case)
}

test_that("functions in base R agree with distributional", {
  for (name in names(univariate)) {
    for (f in functions_of(software[[name]], "base")) {
      p_function <- getExportedValue("stats", paste0("p", f$call))
      for (case in cases_for(f, entries[[name]])) {
        dist <- make_dist(entries[[name]], case)
        x <- quantiles(dist, c(0.1, 0.5, 0.9))
        args <- lapply(f$args, \(value) {
          do.call(
            evaluate,
            c(as.character(value), with_reciprocal(case, entries[[name]]))
          )
        })
        expect_equal(
          do.call(p_function, c(list(x), args)),
          cdf1(dist, x),
          tolerance = 1e-6,
          label = paste(name, f$call)
        )
      }
    }
  }
})

test_that("functions in SciPy agree with distributional", {
  python <- Sys.which("python3")
  skip_if(python == "", "Python is not installed")
  has_scipy <- suppressWarnings(
    system2(
      python,
      c("-c", shQuote("import scipy.stats")),
      stdout = FALSE,
      stderr = FALSE
    )
  )
  skip_if(has_scipy != 0, "SciPy is not installed")
  cases <- purrr::imap(univariate, \(entry, name) {
    purrr::map(functions_of(software[[name]], "scipy"), \(f) {
      purrr::map(cases_for(f, entry), \(case) {
        dist <- make_dist(entry, case)
        x <- quantiles(dist, c(0.1, 0.5, 0.9))
        args <- lapply(f$args, \(value) {
          do.call(evaluate, c(as.character(value), with_reciprocal(case, entry)))
        })
        list(
          label = paste(name, f$call),
          call = f$call,
          args = args,
          x = I(x + (f$shift %||% 0)),
          expected = cdf1(dist, x)
        )
      })
    }) |>
      purrr::list_flatten()
  }) |>
    purrr::list_flatten()
  script <- paste(
    "import json, sys, scipy.stats as s",
    "cases = json.load(sys.stdin)",
    "print(json.dumps([[float(p) for p in getattr(s, c['call']).cdf(c['x'], **c['args'])] for c in cases]))",
    sep = "; "
  )
  output <- system2(
    python,
    c("-c", shQuote(script)),
    input = jsonlite::toJSON(unname(cases), auto_unbox = TRUE, digits = NA),
    stdout = TRUE
  ) |>
    jsonlite::fromJSON(simplifyMatrix = FALSE)
  expect_length(output, length(cases))
  for (i in seq_along(cases)) {
    expect_equal(
      output[[i]],
      cases[[i]]$expected,
      tolerance = 1e-6,
      label = cases[[i]]$label
    )
  }
})

test_that("the table has a row for each distribution", {
  rows <- unclass(software_table())[-(1:2)]
  expect_length(rows, length(entries))
  # Six columns, with no stray | from an equation
  expect_equal(unique(stringr::str_count(rows, "\\|")), 7)
})

test_that("a chapter and the table give the same functions", {
  # Those in the tables of the chapters, such as `norm(loc, scale)`
  for (name in names(entries)) {
    text <- readLines(here::here(paste0(chapter_of(name, entries[[name]]), ".qmd")))
    for (column in c("scipy", "stan")) {
      row <- c(scipy = "^\\| *SciPy", stan = "^\\| *Stan")[[column]]
      in_chapter <- grep(row, text, value = TRUE)
      for (f in functions_of(software[[name]], column)) {
        if (length(in_chapter) > 0) {
          expect_true(
            any(grepl(paste0("`", f$call, "("), in_chapter, fixed = TRUE)),
            label = paste(name, column, f$call)
          )
        }
      }
    }
  }
})
