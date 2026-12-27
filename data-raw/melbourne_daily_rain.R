# Daily rainfall at the Melbourne Regional Office, 1981 to 2010, in millimetres,
# from the Global Historical Climatology Network daily data (NOAA, station
# ASN00086071).
library(dplyr)
library(lubridate)
library(readr)

url <- "https://www.ncei.noaa.gov/pub/data/ghcn/daily/by_station/ASN00086071.csv.gz"
rain <- read_csv(
  url,
  col_names = c("id", "date", "element", "value", "mflag", "qflag", "sflag", "time"),
  col_types = "cccicccc"
) |>
  filter(element == "PRCP", is.na(qflag)) |>
  transmute(date = ymd(date), rain = value / 10) |> # from tenths of mm
  filter(between(year(date), 1981, 2010)) |>
  arrange(date)
# No days are missing
stopifnot(
  setequal(rain$date, seq(ymd("1981-01-01"), ymd("2010-12-31"), by = "day")),
  !anyDuplicated(rain$date)
)
write_csv(rain, here::here("data/melbourne_daily_rain.csv"))
