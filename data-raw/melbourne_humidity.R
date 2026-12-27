# Relative humidity (%) at 3 pm each day at the Melbourne Regional Office, 2000-2013,
# from the Global Historical Climatology Network hourly data (NOAA, station
# ASN00086071). The file is about 110 MB.
# Before 2000, many days are missing. The station closed in January 2015.
# The humidity is used as recorded. Don't calculate it from the dew point, because that
# column has the wet-bulb temperature at almost all times for this station.
library(dplyr)
library(lubridate)
library(readr)

url <- paste0(
  "https://www.ncei.noaa.gov/oa/global-historical-climatology-network/hourly/",
  "access/by-station/GHCNh_ASN00086071_por.psv"
)
read_delim(
  url,
  delim = "|",
  col_select = c(DATE, relative_humidity, relative_humidity_Quality_Code),
  col_types = cols(DATE = "T", relative_humidity = "d", .default = "c")
) |>
  filter(!is.na(relative_humidity), is.na(relative_humidity_Quality_Code)) |>
  mutate(time = with_tz(DATE, "Australia/Melbourne")) |> # the file is in UTC
  filter(hour(time) == 15, minute(time) == 0, year(time) %in% 2000:2013) |>
  transmute(
    year = year(time),
    month = month(time),
    day = day(time),
    humidity = relative_humidity
  ) |>
  distinct(year, month, day, .keep_all = TRUE) |>
  arrange(year, month, day) |>
  write_csv(here::here("data/melbourne_humidity.csv"))
