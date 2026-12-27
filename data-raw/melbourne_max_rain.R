# The largest daily rainfall in each year at the Melbourne Regional Office, 1856 to
# 2010, in millimetres, from the Global Historical Climatology Network daily data
# (NOAA, station ASN00086071).
library(dplyr)
library(lubridate)
library(readr)

url <- "https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/ASN00086071.csv.gz"
largest <- read_csv(
  url,
  col_names = c("id", "date", "element", "value", "mflag", "qflag", "sflag", "time"),
  col_types = "cccicccc"
) |>
  filter(element == "PRCP", is.na(qflag)) |>
  mutate(date = ymd(date), year = year(date)) |>
  filter(between(year, 1856, 2010)) |> # the complete years
  arrange(date) |>
  summarise(
    days = n(),
    date = date[which.max(value)],
    rain = max(value) / 10, # from tenths of mm
    .by = year
  )
# No days are missing
stopifnot(
  setequal(largest$year, 1856:2010),
  largest$days == 365 + leap_year(largest$year)
)
largest |>
  select(year, date, rain) |>
  write_csv(here::here("data/melbourne_max_rain.csv"))
