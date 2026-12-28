source(here::here("R/navigation.R"))
source(here::here("R/front-page.R"))

test_that("the arrows on the front page link to written chapters", {
  arrows <- front_arrows()
  expect_true(all(file.exists(here::here(paste0(arrows$chapter, ".qmd")))))
  expect_false(any(c(arrows$chapter, "normal") %in% unwritten_chapters()))
  expect_in(arrows$type, names(arrow_colours))
})

test_that("the arrows are drawn without missing values", {
  svg <- as.character(front_page_art())
  expect_equal(stringr::str_count(svg, 'class="front-arrow"'), nrow(front_arrows()))
  expect_no_match(svg, "NA|NaN|Inf")
})
