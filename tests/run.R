# Run from the top folder of the project, for all the tests or only some of them:
#   Rscript tests/run.R
#   Rscript tests/run.R gamma normal
suppressPackageStartupMessages({
  library(testthat)
  library(distributional)
})
source("R/book.R")
names <- commandArgs(trailingOnly = TRUE)
filter <- if (length(names) > 0) paste0("^(", paste(names, collapse = "|"), ")$")
test_dir("tests", filter = filter, stop_on_failure = TRUE)
