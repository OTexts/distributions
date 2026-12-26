# Times of all earthquakes of magnitude 7 or more, 1976-2025, from the catalogue of the
# US Geological Survey (https://earthquake.usgs.gov/fdsnws/event/1/), which is in the
# public domain. The catalogue is revised from time to time, so downloading it again may
# give slightly different data.

library(dplyr)
library(readr)

url <- paste0(
  "https://earthquake.usgs.gov/fdsnws/event/1/query.csv",
  "?starttime=1976-01-01&endtime=2026-01-01&minmagnitude=7",
  "&eventtype=earthquake&orderby=time-asc"
)
read_csv(url) |>
  select(time, magnitude = mag, latitude, longitude, depth) |>
  write_csv("data/earthquakes.csv")
