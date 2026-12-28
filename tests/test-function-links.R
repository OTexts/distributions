test_that("each distributional function links to its help page", {
  js <- readLines(here::here("js/function-links.html")) |>
    stringr::str_match('^    "(\\w+)": "([\\w.-]+)",$')
  js <- js[!is.na(js[, 1]), ]
  pages <- setNames(js[, 3], js[, 2])

  # Each help topic has a page with the same name on the pkgdown site
  topics <- readRDS(system.file("help/aliases.rds", package = "distributional"))
  expect_in(pages, topics)

  exports <- getNamespaceExports("distributional")
  # Replacement functions, such as `variates<-`, share the page of the function
  exports <- unique(sub("<-$", "", exports))
  unlisted <- setdiff(exports, names(pages))
  # Constructors which aren't listed need a page of the same name
  expect_match(unlisted, "^dist_")
  expect_equal(unname(topics[unlisted]), unlisted)

  # Functions from base R with a help page for distributions, such as family()
  methods <- stringr::str_match(topics, "^(\\w+)\\.distribution$")[, 2]
  expect_in(setdiff(methods, c(NA, "Ops")), names(pages))
})
