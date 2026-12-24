# Monthly rainfall at the Melbourne Regional Office, 1855-2014, from the Global
# Historical Climatology Network daily data (NOAA, station ASN00086071).
# Only months with a rainfall observation on every day are kept.
library(tidyverse)

url <- "https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/ASN00086071.csv.gz"
read_csv(
  url,
  col_names = c("id", "date", "element", "value", "mflag", "qflag", "sflag", "time"),
  col_types = "cccicccc"
) |>
  filter(element == "PRCP", is.na(qflag)) |>
  mutate(date = ymd(date), year = year(date), month = month(date)) |>
  summarise(
    days = n(),
    rain = sum(value) / 10, # tenths of mm
    .by = c(year, month)
  ) |>
  filter(days == days_in_month(make_date(year, month))) |>
  arrange(year, month) |>
  select(year, month, rain) |>
  write_csv(here::here("data/melbourne_rain.csv"))
