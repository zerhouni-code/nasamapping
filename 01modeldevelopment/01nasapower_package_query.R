library(nasapower)
library(ggplot2)

# 1. Get data ----

rain <- get_power(
  community = "ag", # (Agroclimatology Archive) community: A case-insensitive character vector providing community name: “AG”, “RE” or “SB”. See argument details for more.
  pars = "PRECTOTCORR", # (Precipitation Total Corrected) pars: case-insensitive character vector of solar, meteorological or climatology parameters to download. When requesting a single point of x, y coordinates, a maximum of twenty (20) pars can be specified at one time, for “daily”, “monthly” and “climatology” temporal_apis. If the temporal_api is specified as “hourly” only 15 pars can be specified in a single query. See temporal_api for more. These values are checked internally for validity before sending the query to the POWER API.
  lonlat = c(-77.04, 38.90),
  temporal_api = "daily",
  dates = c('2026-10-01', "2026-10-31")
)

ggplot(rain, aes(x = YYYYMMDD, y = PRECTOTCORR)) +
  geom_col(fill = "steelblue") +
  labs(title = "Daily rainfall, October 2026",
       x = NULL, y = "mm/day")

rain$rained <- rain$PRECTOTCORR >= 0.1

mean(rain$rained)

long_rain <- get_power(
  community    = "ag",
  pars         = "PRECTOTCORR",
  lonlat       = c(-77.04, 38.90),
  temporal_api = "daily",
  dates        = c("2021-01-01", "2025-12-31")
)

long_rain$rained <- long_rain$PRECTOTCORR >= 0.1

oct <- long_rain[format(long_rain$YYYYMMDD, "%m") == "10", ]

mean(oct$rained)

big_rain <- get_power(
  community    = "ag",
  pars         = "PRECTOTCORR",
  lonlat       = c(-77.04, 38.90),
  temporal_api = "daily",
  dates        = c("1995-01-01", "2025-12-31")
)

big_rain$rained <- big_rain$PRECTOTCORR >= 0.1

oct_big <- big_rain[format(big_rain$YYYYMMDD, "%m") == "10", ]

mean(oct_big$rained)

# 2. Climatology baseline ----

#kept only to show the format() convention for day of year (doy)
big_rain$doy <- as.numeric(format(big_rain$YYYYMMDD, "%j")) # %j means day of year, %d means day of month

clim <- aggregate(rained ~ DOY, data = big_rain, FUN = mean)

ggplot(clim, aes(DOY, rained)) +
  geom_line(color = "grey50") +
  labs(x = "Day of year", y = "Chance of rain")

n <- nrow(clim)

month_window <- function(i) {
  idx <- ((i - 15):(i + 15) - 1) %% n + 1
  return(mean(clim$rained[idx]))
}

clim$smooth <- sapply(1:n, function(i) {
  idx <- ((i - 15):(i + 15) - 1) %% n + 1   # wraps around the new year (the plus 1 is not part of the modulo and fixes the integer count back to 1-366)
  mean(clim$rained[idx])
})

ggplot(clim, aes(DOY)) +
  geom_line(aes(y = rained), color = "grey50") +
  geom_line(aes(y = smooth), color = "gold", linewidth = 1.5) +
  labs(x = "Day of year", y = "Chance of rain")

target <- as.Date("2026-11-09")
target_doy <- as.numeric(format(target, "%j"))

clim$smooth[clim$DOY == target_doy]

baseline <- function(date) {
  d <- as.numeric(format(as.Date(date), "%j"))
  clim$smooth[clim$DOY == d]
}

baseline("2026-11-09")
baseline("2026-07-04")

# 3. Lagged features (persistence) ----

big_rain$yesterday <- c(NA, head(big_rain$rained, -1)) # -1 in head takes every value except the last one
# This creates a lagged feature.

mean(big_rain$rained[big_rain$yesterday == TRUE],  na.rm = TRUE) # set up days where it rained yesterday
mean(big_rain$rained[big_rain$yesterday == FALSE], na.rm = TRUE) # set of days where it did not rain yesterday

# concept is called persistence

big_rain$base <- clim$smooth[match(big_rain$DOY, clim$DOY)]

mean(big_rain$base[big_rain$yesterday == TRUE],  na.rm = TRUE)
mean(big_rain$base[big_rain$yesterday == FALSE], na.rm = TRUE)

# 4. Scoring: Brier score ----

# The Brier Score

# https://en.wikipedia.org/wiki/Brier_score

brier_season <- mean((big_rain$base - big_rain$rained)^2)

brier_season

p_wet <- mean(big_rain$rained[big_rain$yesterday == TRUE],  na.rm = TRUE)
p_dry <- mean(big_rain$rained[big_rain$yesterday == FALSE], na.rm = TRUE)

big_rain$fc_persist <- ifelse(big_rain$yesterday, p_wet, p_dry)

brier_persist <- mean((big_rain$fc_persist - big_rain$rained)^2, na.rm = TRUE)

brier_persist

# 5. Model: season + yesterday (logistic regression) ----

fit <- glm(rained ~ base + yesterday, data = big_rain, family = binomial)

big_rain$fc_combo <- predict(fit, newdata = big_rain, type = "response")

brier_combo <- mean((big_rain$fc_combo - big_rain$rained)^2, na.rm = TRUE)

brier_combo

# 6. Train/test split and calibration ----

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit2 <- glm(rained ~ base + yesterday, data = train, family = binomial)

test$fc_combo <- predict(fit2, newdata = test, type = "response")

mean((test$fc_combo - test$rained)^2, na.rm = TRUE)

test2 <- test[!is.na(test$fc_combo), ]

test2$bin <- cut(test2$fc_combo, breaks = seq(0, 1, by = 0.1))

calib <- aggregate(cbind(fc_combo, rained) ~ bin, data = test2, FUN = mean)

calib

# 7. Second lag (yesterday2) and accuracy ----

big_rain$yesterday2 <- c(NA, NA, head(big_rain$rained, -2))

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit3 <- glm(rained ~ base + yesterday + yesterday2, data = train, family = binomial)

test$fc_lag2 <- predict(fit3, newdata = test, type = "response")

mean((test$fc_lag2 - test$rained)^2, na.rm = TRUE)

summary(fit3)

# Accuracy (1 minus classification error) of hard yes/no calls at a 50% threshold
mean((test$fc_lag2 > 0.5) == test$rained, na.rm = TRUE)

# 8. Leak fix: baseline built from training years only ----

clim_train <- aggregate(rained ~ DOY, 
                        data = big_rain[big_rain$YEAR <= 2015, ], 
                        FUN = mean)

n_t <- nrow(clim_train)

clim_train$smooth <- sapply(1:n_t, function(i) {
  idx <- (((i - 15):(i + 15) - 1) %% n_t) + 1
  mean(clim_train$rained[idx])
})

big_rain$base_train <- clim_train$smooth[match(big_rain$DOY, clim_train$DOY)]

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit4 <- glm(rained ~ base_train + yesterday + yesterday2, data = train, family = binomial)

test$fc_clean <- predict(fit4, newdata = test, type = "response")

mean((test$fc_clean - test$rained)^2, na.rm = TRUE)

# 9. More predictors ----

# pars codebook:
# T2M = temperature at 2 m above ground (°C)
# RH2M = relative humidity at 2 m (%)
# PS = surface pressure (kPa)
# WS10M = wind speed at 10 m (m/s)

wx <- get_power(
  community    = "ag",
  pars         = c("T2M", "RH2M", "PS", "WS10M"),
  lonlat       = c(-77.04, 38.90),
  temporal_api = "daily",
  dates        = c("1995-01-01", "2025-12-31")
)

big_rain <- merge(big_rain, wx[, c("YYYYMMDD", "T2M", "RH2M", "PS", "WS10M")],
                  by = "YYYYMMDD")

nrow(big_rain)

# Rename codebook:
# T2M = temp2meters
# RH2M = humidity2meters
# PS = pressure
# WS10M = wind10meters

old_names <- c("T2M", "RH2M", "PS", "WS10M")
new_names <- c("temp2meters", "humidity2meters", "pressure", "wind10meters")

names(big_rain)[match(old_names, names(big_rain))] <- new_names
# 10. Lagged weather predictors ----

# Lag codebook:
# temp2meters_lag = yesterday's temperature
# humidity2meters_lag = yesterday's humidity
# pressure_lag = yesterday's pressure
# wind10meters_lag = yesterday's wind speed

big_rain$temp2meters_lag     <- c(NA, head(big_rain$temp2meters, -1)) # returns everything except the last value when using head(data,-1)
big_rain$humidity2meters_lag <- c(NA, head(big_rain$humidity2meters, -1))
big_rain$pressure_lag        <- c(NA, head(big_rain$pressure, -1))
big_rain$wind10meters_lag    <- c(NA, head(big_rain$wind10meters, -1))

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit5 <- glm(rained ~ base_train + yesterday + yesterday2 +
              temp2meters_lag + humidity2meters_lag +
              pressure_lag + wind10meters_lag,
            data = train, family = binomial)

test$fc_wx <- predict(fit5, newdata = test, type = "response")

mean((test$fc_wx - test$rained)^2, na.rm = TRUE)

# 10b. Open model summary in TextEdit ----

open_summary <- function(model, file = paste0(deparse(substitute(model)), "_summary.txt")) {
  path <- file.path(getwd(), file)
  writeLines(capture.output(summary(model)), path)
  system2("open", c("-a", "TextEdit", shQuote(path)))
}

open_summary(fit5)

summary(fit5)

# 11. Calibration of the weather model ----

# fc_wx -> forecasted weather
# rained -> actual rain frequency

test3 <- test[!is.na(test$fc_wx), ]

test3$bin <- cut(test3$fc_wx, breaks = seq(0, 1, by = 0.1))

calib_wx <- aggregate(cbind(fc_wx, rained) ~ bin, data = test3, FUN = mean)

calib_wx$n <- as.vector(table(test3$bin)[as.character(calib_wx$bin)])

calib_wx

calib_wx$se  <- sqrt(calib_wx$fc_wx * (1 - calib_wx$fc_wx) / calib_wx$n)
calib_wx$gap <- (calib_wx$rained - calib_wx$fc_wx) / calib_wx$se

calib_wx

# 12. Pressure change ----

# Codebook:
# pressure_lag2 = pressure two days ago
# pressure_change = yesterday's pressure minus pressure two days ago (negative = falling)

big_rain$pressure_lag2   <- c(NA, NA, head(big_rain$pressure, -2))
big_rain$pressure_change <- big_rain$pressure_lag - big_rain$pressure_lag2

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit6 <- glm(rained ~ base_train + yesterday + yesterday2 +
              temp2meters_lag + humidity2meters_lag +
              pressure_lag + wind10meters_lag + pressure_change,
            data = train, family = binomial)

test$fc_pc <- predict(fit6, newdata = test, type = "response")

mean((test$fc_pc - test$rained)^2, na.rm = TRUE)

# 13. Brier skill score ----

# Codebook:
# bs_base  = Brier score of the seasonal baseline (test years)
# bs_model = Brier score of the weather model (test years)
# bss      = skill score: 0 = no better than baseline, 1 = perfect

test$fc_wx <- predict(fit5, newdata = test, type = "response")

bs_base  <- mean((test$base_train - test$rained)^2, na.rm = TRUE)
bs_model <- mean((test$fc_wx - test$rained)^2, na.rm = TRUE)

bss <- 1 - bs_model / bs_base

bs_base
bs_model
bss

# 14. Latest data ----

# Codebook:
# PRECTOTCORR = precipitation (mm/day)
# T2M = temperature, RH2M = humidity, PS = pressure, WS10M = wind
# -999 = missing value (POWER's placeholder)

recent <- get_power(
  community    = "ag",
  pars         = c("PRECTOTCORR", "T2M", "RH2M", "PS", "WS10M"),
  lonlat       = c(-77.04, 38.90),
  temporal_api = "daily",
  dates        = c(as.character(Sys.Date() - 14), as.character(Sys.Date()))
)

tail(recent[, c("YYYYMMDD", "PRECTOTCORR", "T2M")], 5)



# 15. IMERG: find the latest files ----

# login for NASA stored ~/.netrc

# Codebook:
# GPM_3IMERGHHE = IMERG half-hourly "Early" run (about 4 hour delay)
# sort_key = "-start_date" puts the newest files first
# page_size = how many files to return

library(httr2)
library(purrr)

# Common Metadata Repository -> CMR

# CMR API Documentation
# https://cmr.earthdata.nasa.gov/search/site/docs/search/api.html

q <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "GPM_3IMERGHHE",
    sort_key   = "-start_date",
    page_size  = 3
  ) |>
  req_perform() |>
  resp_body_json()

map_chr(q$feed$entry, "title")
map_chr(q$feed$entry, "time_start")

# 16. IMERG: download one file ----

# Codebook:
# entry = the newest file's catalog record
# links = every link in that record
# url = the one link ending in .HDF5 (the data file)
# netrc = 1L tells R to use your ~/.netrc login
# req_cookie_preserve() saves the login cookie NASA sets during the redirect

# Goddard Earth Sciences Data and Information Services Center

entry <- q$feed$entry[[1]]
links <- map_chr(entry$links, "href", .default = NA_character_) # "href" is a built in shortcut to the anonymous function \(l) l$href
# We are looking for links in the HDF5 format.
# Hierarchical Data Format, version 5 -> Has Groups, Datasets, and Attributes
# https://support.hdfgroup.org/documentation/hdf5/latest/_h5_d_m__u_g.html
# https://support.hdfgroup.org/documentation/hdf5/latest/_intro_h_d_f5.html
url   <- links[grepl("^https.*\\.HDF5$", links)][1]

request(url) |>
  req_options(netrc = 1L) |>
  req_cookie_preserve("nasa_cookies.txt") |>
  req_perform(path = "imerg_latest.HDF5")

file.size("imerg_latest.HDF5")

# 17. IMERG: look inside the file ----

# Codebook:
# describe(..., sds = TRUE) lists the datasets (subdatasets) inside the file
# name = the full internal address of each dataset
# var  = the dataset's short name

library(terra)

contents <- describe("imerg_latest.HDF5", sds = TRUE)

contents[, c("id", "var")]

# 18. IMERG: load the precipitation layer ----

# Codebook:
# subds = 9 picks dataset number 9 (//Grid/precipitation)
# the printout shows: dimensions (rows, columns), resolution, extent, crs

rain_rast <- rast("imerg_latest.HDF5", subds = 9)

rain_rast