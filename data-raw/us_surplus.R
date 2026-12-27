# Surplus of the US federal government as a percentage of gross domestic product, by
# fiscal year from 1929 to 2025. Deficits are negative. The figures are from the US
# Office of Management and Budget and the Federal Reserve Bank of St. Louis, are in the
# public domain, and come from https://fred.stlouisfed.org/series/FYFSGDA188S.
# They are revised from time to time, so downloading them again may give slightly
# different data.

library(dplyr)
library(lubridate)
library(readr)

# The site refuses R's own connections
file <- tempfile(fileext = ".csv")
download.file(
  "https://fred.stlouisfed.org/graph/fredgraph.csv?id=FYFSGDA188S",
  file,
  method = "curl"
)
read_csv(file) |>
  transmute(year = year(observation_date), surplus = FYFSGDA188S) |>
  filter(year <= 2025) |>
  write_csv("data/us_surplus.csv")
