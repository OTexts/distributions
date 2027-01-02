# The data sets in data/examples.yml, for data-index.qmd
source(here::here("R/people.R"))
source(here::here("R/data-index.R"))

examples <- example_data()
sections <- purrr::map(examples, \(d) c(d$described, d$used))
chapters <- setdiff(list.files(here::here(), "\\.qmd$"), "data-index.qmd")
text <- purrr::map(purrr::set_names(chapters), \(chapter) {
  readLines(here::here(chapter), warn = FALSE)
})

test_that("entries are complete, and in alphabetical order", {
  for (d in examples) {
    expect_in(names(d), c("data", "file", "object", "package", "described", "used"))
    expect_length(d$described, 1)
    expect_false(!is.null(d$file) && !is.null(d$object), label = d$data)
  }
  data <- purrr::map_chr(examples, "data")
  expect_equal(data, stringr::str_sort(data, locale = "en"))
})

test_that("every section exists, and is listed once for each data set", {
  for (x in sections) {
    expect_equal(anyDuplicated(x), 0)
  }
  for (section in unique(unlist(sections))) {
    parts <- strsplit(section, "#")[[1]]
    expect_in(parts[2], names(section_titles(parts[1])))
  }
})

test_that("every chapter that uses a data set is listed", {
  for (i in seq_along(examples)) {
    d <- examples[[i]]
    pattern <- if (!is.null(d$file)) {
      paste0("data/", d$file)
    } else if (!is.null(d$object)) {
      # In code, or in the text as code. Some names are also ordinary words
      paste0("`", d$object, "`")
    } else {
      next
    }
    uses <- names(purrr::keep(text, \(x) any(grepl(pattern, x, fixed = TRUE))))
    listed <- unique(sub("#.*", "", sections[[i]]))
    expect_in(uses, listed)
    # Every chapter listed mentions the data in its code
    for (chapter in listed) {
      expect_true(
        any(grepl(d$file %||% paste0("\\b", d$object, "\\b"), text[[chapter]])),
        label = paste(d$data, chapter)
      )
    }
  }
})

test_that("every data file is listed", {
  files <- list.files(here::here("data"), "\\.csv$")
  expect_setequal(unlist(purrr::map(examples, "file")), files)
})

test_that("every example is listed", {
  for (chapter in chapters) {
    titles <- section_titles(chapter)
    ids <- names(titles)[startsWith(titles, "Example")]
    if (length(ids) > 0) {
      expect_in(paste0(chapter, "#", ids), unlist(sections))
    }
  }
})

test_that("data sets in packages exist", {
  for (d in purrr::keep(examples, \(d) !is.null(d$object))) {
    package <- d$package %||% "datasets"
    found <- utils::data(list = d$object, package = package, envir = environment())
    expect_true(exists(d$object, inherits = FALSE), label = d$object)
  }
})
