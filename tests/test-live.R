# The copy of quarto-live 0.1.3-dev in _extensions has two patches, which updating
# the extension would undo. Both are in asHtml() for webR, in live-runtime.js.
runtime <- here::here("_extensions/r-wasm/live/resources/live-runtime.js") |>
  readLines(warn = FALSE) |>
  paste(collapse = "\n")

# Without `a=null`, a cell with `echo: true` puts all its output after the first call
test_that("live R code shows each result below its call", {
  expect_true(grepl("n.appendChild(p),a=null}r.length=0}", runtime, fixed = TRUE))
})

# R prints a blank line after a list. knitr removes it, but quarto-live doesn't
test_that("live R output has no blank lines at the end", {
  expect_true(grepl(r"[O.textContent=p.replace(/\n+$/,"\n")]", runtime, fixed = TRUE))
})

# Without the include, a {webr} chunk is shown as plain text, and knitr only warns
test_that("chapters with live R code have what it needs", {
  chapters <- fs::dir_ls(here::here(), glob = "*.qmd")
  text <- purrr::map(chapters, readLines, warn = FALSE)
  live <- purrr::map_lgl(text, \(x) any(startsWith(x, "```{webr")))
  registered <- purrr::map_lgl(text, \(x) any(grepl("live/_knitr.qmd", x, fixed = TRUE)))
  expect_equal(basename(chapters[live & !registered]), character())
  # Quarto leaves out the Observable runtime, which live cells need, from a page with no ojs cell
  ojs <- purrr::map_lgl(text, \(x) any(startsWith(x, "```{ojs")))
  expect_equal(basename(chapters[live & !ojs]), character())
})

# Some distributions need another package, which is loaded only if the page asks for it
test_that("live R code has the packages that its distributions need", {
  needs <- c(
    dist_logarithmic = "actuar",
    dist_pareto = "actuar",
    dist_burr = "actuar",
    dist_tweedie = "tweedieDistr",
    dist_inverse_exponential = "actuar",
    dist_inverse_gamma = "actuar",
    dist_inverse_gaussian = "actuar",
    dist_poisson_inverse_gaussian = "actuar",
    dist_multivariate_normal = "mvtnorm",
    dist_multivariate_t = "mvtnorm",
    dist_dirichlet = "LaplacesDemon",
    dist_gk = "gk",
    dist_gh = "gk"
  )
  for (chapter in fs::dir_ls(here::here(), glob = "*.qmd")) {
    text <- paste(readLines(chapter, warn = FALSE), collapse = "\n")
    cells <- stringr::str_extract_all(text, "(?s)```\\{webr\\}.*?```")[[1]]
    used <- needs[purrr::map_lgl(names(needs), \(f) any(grepl(f, cells, fixed = TRUE)))]
    listed <- stringr::str_match(text, "packages: \\[(.*?)\\]")[2]
    for (package in used) {
      expect_match(listed, package, label = paste(basename(chapter), "packages"))
    }
  }
})
