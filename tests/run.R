# Run from the top folder of the project: Rscript tests/run.R
suppressPackageStartupMessages({
  library(testthat)
  library(distributional)
})
source("R/book.R")
test_dir("tests", stop_on_failure = TRUE)
