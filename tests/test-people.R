# The entries in people.qmd, and the links to them
source(here::here("R/people.R"))

people <- people_data()
links <- people_links()

test_that("entries are complete", {
  fields <- c("name", "surname", "lived", "who", "text", "history", "wikipedia", "url")
  for (id in names(people)) {
    p <- people[[id]]
    expect_match(id, "^[a-z-]+$")
    expect_in(names(p), fields)
    expect_in(c("name", "who", "text"), names(p))
    if (!is.null(p$lived)) {
      expect_match(p$lived, "^(c\\. )?\\d{4}–\\d{4}$|^(born|died) \\d{4}$", label = id)
    }
    expect_match(p$text, "\\.$", label = id)
  }
  expect_equal(anyDuplicated(names(people)), 0)
})

test_that("the history of a person has a source, which is in the references", {
  keys <- grep("^@", readLines(here::here("references.bib")), value = TRUE) |>
    stringr::str_match("\\{([^,]+),")
  for (id in names(purrr::keep(people, \(p) !is.null(p$history)))) {
    cited <- stringr::str_extract_all(people[[id]]$history, "(?<=@)\\w+")[[1]]
    expect_gt(length(cited), 0, label = id)
    expect_in(cited, keys[, 2])
  }
})

test_that("links go to an entry, and every entry is linked", {
  expect_setequal(unlist(links), names(people))
})

test_that("chapters leave the dates of people to their entries", {
  dates <- "\\((c\\. |born )?1[5-9]\\d\\d–\\d{4}\\)|\\(born \\d{4}\\)"
  for (chapter in names(links)) {
    text <- readLines(here::here(chapter), warn = FALSE)
    expect_equal(grep(dates, text, value = TRUE), character(), label = chapter)
  }
})

test_that("people are sorted by surname, without accents", {
  ids <- names(people)
  expect_lt(match("laplace", ids), match("levy", ids))
  expect_lt(match("pearson-egon", ids), match("pearson-karl", ids))
  expect_lt(match("polya", ids), match("quetelet", ids))
})

test_that("addresses in Wikipedia are links", {
  expect_equal(
    wikipedia_badge("David_Cox_(statistician)"),
    "[[]{.bi .bi-wikipedia} Wikipedia](https://en.wikipedia.org/wiki/David_Cox_%28statistician%29){.wikipedia-badge}"
  )
  expect_match(
    wikipedia_badge("fr:Robert_Gibrat"),
    "Wikipedia \\(French\\)\\]\\(https://fr.wikipedia.org/wiki/Robert_Gibrat\\)"
  )
})

test_that("the names of chapters are short", {
  expect_equal(chapter_title("gamma.qmd"), "Gamma")
  expect_equal(chapter_title("estimation.qmd"), "Estimation")
  expect_equal(chapter_title("choosing.qmd"), "Choosing and checking")
})
