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
    cells <- stringr::str_extract_all(text, "(?s)```\\{webr[^}]*\\}.*?```")[[1]]
    expect_equal(length(cells), stringr::str_count(text, stringr::fixed("```{webr")))
    used <- needs[purrr::map_lgl(names(needs), \(f) any(grepl(f, cells, fixed = TRUE)))]
    listed <- stringr::str_match(text, "packages: \\[(.*?)\\]")[2]
    for (package in used) {
      expect_match(listed, package, label = paste(basename(chapter), "packages"))
    }
  }
})

test_that("live R code for estimation gives the maximum likelihood estimates", {
  run_cell <- function(chapter) {
    text <- paste(readLines(here::here(chapter)), collapse = "\n")
    cell <- stringr::str_match(text, "(?s)```\\{webr[^}]*\\}\n(.*?)```")[2]
    env <- new.env()
    withr::with_pdf(withr::local_tempfile(), print(eval(parse(text = cell), env)))
    env
  }
  rain <- read.csv(here::here("data/melbourne_rain.csv"))
  rain <- rain$rain[rain$month == 2 & rain$year > 1990]

  # optim() tries some impossible values
  fit <- \(d) suppressWarnings(MASS::fitdistr(rain, d))

  choosing <- run_cell("choosing.qmd")
  expect_equal(choosing$x, rain)
  expect_equal(
    as.numeric(log_likelihood(choosing$fits, list(rain))),
    purrr::map_dbl(
      c("exponential", "gamma", "lognormal"),
      \(d) fit(d)$loglik
    ),
    tolerance = 1e-6
  )

  estimation <- run_cell("estimation.qmd")
  expect_equal(estimation$x, rain)
  # The solution of the likelihood equations
  shape <- uniroot(
    \(k) 1 / k + mean(log(rain)) - weighted.mean(log(rain), rain^k),
    c(0.1, 10),
    tol = 1e-10
  )$root
  expect_equal(
    estimation$fit$estimate,
    c(shape = shape, scale = mean(rain^shape)^(1 / shape)),
    tolerance = 1e-5
  )
  expect_equal(
    estimation$fit$estimate * estimation$fit$log_se,
    fit("weibull")$sd,
    tolerance = 1e-2
  )
})
