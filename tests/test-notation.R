# The tables in notation.qmd

page <- readLines(here::here("notation.qmd"))

test_that("every distribution with a data file is in the table", {
  rows <- unclass(notation_table())[-(1:2)]
  expect_length(rows, length(entries))
  for (name in names(entries)) {
    d <- entries[[name]]
    link <- paste0("[", d$name, "](", d$chapter, ".qmd)")
    row <- rows[grepl(link, rows, fixed = TRUE)]
    expect_length(row, 1)
    expected <- c(
      math(d$notation),
      purrr::map_chr(d$parameters, \(p) {
        paste0(math(parameter_symbol(p)), " (`", p$name, "`)")
      })
    )
    for (text in expected) {
      expect_match(row, text, fixed = TRUE, label = name)
    }
    # Name, notation and arguments, with no stray | from an equation
    expect_equal(stringr::str_count(row, "\\|"), 4, label = name)
  }
})

test_that("symbols of parameters are found, and are those in the notation", {
  symbols <- purrr::map(entries, \(d) purrr::map_chr(d$parameters, parameter_symbol))
  expect_equal(symbols$multinomial, c("n", "p_1,\\dots,p_k"))
  expect_equal(
    symbols$`multivariate-normal`,
    c("\\boldsymbol{\\mu}", "\\boldsymbol{\\Sigma}")
  )
  for (name in names(entries)) {
    # Vectors have no `symbol`, and are in bold only in the notation
    for (symbol in unlist(purrr::map(entries[[name]]$parameters, "symbol"))) {
      expect_match(entries[[name]]$notation, symbol, fixed = TRUE, label = name)
    }
  }
})

test_that("two distributions never have the same notation", {
  notation <- purrr::map_chr(entries, "notation")
  expect_equal(anyDuplicated(notation), 0)
})

test_that("links go to sections that exist", {
  links <- stringr::str_match_all(page, "\\]\\(([\\w-]+\\.qmd)#([\\w-]+)\\)") |>
    do.call(what = rbind)
  expect_gt(nrow(links), 0)
  for (chapter in unique(links[, 2])) {
    lines <- readLines(here::here(chapter))
    ids <- stringr::str_match(lines, "\\{#([\\w-]+)")[, 2]
    headings <- stringr::str_match(lines, "^#+ ([^{]+?)\\s*$")[, 2]
    headings <- gsub(" ", "-", tolower(gsub("[^\\w -]", "", headings, perl = TRUE)))
    expect_in(links[links[, 2] == chapter, 3], c(ids, headings))
  }
})

test_that("Greek letters used in several chapters are listed", {
  letters <- c(
    c("alpha", "beta", "gamma", "delta", "epsilon", "varepsilon", "zeta", "eta"),
    c("theta", "vartheta", "iota", "kappa", "lambda", "mu", "nu", "xi", "pi"),
    c("rho", "sigma", "tau", "upsilon", "phi", "varphi", "chi", "psi", "omega"),
    c("Gamma", "Delta", "Theta", "Lambda", "Xi", "Pi", "Sigma", "Upsilon", "Phi"),
    c("Psi", "Omega")
  )
  uses <- \(text) {
    purrr::map_lgl(letters, \(l) {
      any(grepl(paste0("\\\\", l, "(?![a-zA-Z])"), text, perl = TRUE))
    })
  }
  chapters <- setdiff(list.files(here::here(), "\\.qmd$"), "notation.qmd")
  counts <- rowSums(
    purrr::map(chapters, \(f) uses(readLines(here::here(f)))) |> do.call(what = cbind)
  )
  expect_equal(letters[counts > 2 & !uses(page)], character())
})
