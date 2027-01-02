# preload.lua names the files that Quarto's Observable runtime downloads. After an update to
# Quarto, a different version would be downloaded as well as the one that is preloaded

test_that("the preloaded libraries are those used by Quarto", {
  skip_if(Sys.which("quarto") == "", "Quarto is not installed")
  share <- grep("share$", system2("quarto", "--paths", stdout = TRUE), value = TRUE)
  runtime <- readLines(
    file.path(share, "formats/html/ojs/quarto-ojs-runtime.js"),
    warn = FALSE
  )
  used <- stringr::str_match(
    runtime,
    '^const (?:d3|plot|inputs) = dependency\\("(.*)", "(.*)", "(.*)"\\);$'
  )
  used <- used[!is.na(used[, 1]), ]
  preloaded <- stringr::str_match(
    readLines(here::here("preload.lua")),
    '^  "(.*\\.js)",$'
  )[, 2]
  expect_setequal(
    preloaded[!is.na(preloaded)],
    paste0(used[, 2], "@", used[, 3], "/", used[, 4])
  )
})
