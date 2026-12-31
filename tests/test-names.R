# names.lua links the names of distributions when the book is rendered

links_in <- function(text, chapter = "estimation.qmd") {
  folder <- withr::local_tempdir()
  file <- file.path(folder, chapter)
  writeLines(text, file)
  html <- withr::with_dir(
    here::here(),
    system2(
      "quarto",
      c(
        "pandoc",
        shQuote(file),
        "-f",
        "markdown",
        "-t",
        "html",
        "--wrap=none",
        "-L",
        "names.lua"
      ),
      stdout = TRUE
    )
  )
  found <- stringr::str_match_all(
    paste(html, collapse = " "),
    '<a href="([^"]+)">(.*?)</a>'
  )[[1]]
  setNames(found[, 2], stringr::str_remove_all(found[, 3], "<[^>]+>"))
}

test_that("every mention of a distribution is linked", {
  expect_equal(
    links_in(
      "A Cauchy distribution, a Gamma\ndistribution (Normal), and a Gamma(2, 1) distribution."
    ),
    c(
      "Cauchy distribution" = "cauchy.qmd",
      "Gamma distribution" = "gamma.qmd",
      Normal = "normal.qmd",
      Gamma = "gamma.qmd"
    )
  )
  expect_equal(
    unname(links_in(
      "Student's *t* distribution, the *t* distribution and the Multivariate *t*."
    )),
    c("student-t.qmd", "student-t.qmd", "multivariate-t.qmd")
  )
})

test_that("the longest name is used", {
  expect_equal(
    unname(links_in(
      "Inverse Gamma, Poisson-Inverse Gaussian, noncentral Chi-squared, Beta prime."
    )),
    c(
      "inverse-gamma.qmd",
      "poisson-inverse-gaussian.qmd",
      "chi-squared.qmd#noncentral",
      "beta-prime.qmd"
    )
  )
})

test_that("other uses of the names are not linked", {
  expect_length(
    links_in("# Gamma distribution\n\n**Normal distribution.** [Beta](x.html)"),
    1
  )
  expect_length(
    links_in("Exponential family, Poisson process, F statistic, Jacob Bernoulli."),
    0
  )
  expect_length(links_in("Laplace had used it. [Poisson]{.no-link} `Gamma`"), 0)
  expect_length(links_in("The Cauchy distribution.", "cauchy.qmd"), 0)
})

test_that("the variants link to sections which exist", {
  targets <- readLines(here::here("names.lua")) |>
    stringr::str_match('= "([a-z0-9-]+)\\.qmd#?([a-z0-9-]*)"')
  targets <- targets[!is.na(targets[, 1]), ]
  known <- c(
    tools::file_path_sans_ext(list.files(here::here(), "\\.qmd$")),
    readLines(here::here("data/planned-chapters.txt"))
  )
  expect_in(targets[, 2], known)
  for (i in which(targets[, 3] != "")) {
    text <- readLines(here::here(paste0(targets[i, 2], ".qmd")))
    expect_true(
      any(grepl(paste0("{#", targets[i, 3], "}"), text, fixed = TRUE)),
      label = targets[i, 1]
    )
  }
})
