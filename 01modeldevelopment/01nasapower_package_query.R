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

rain_rast <- rast("imerg_latest.HDF5", subds = "//Grid/precipitation")

rain_rast

# 19. IMERG: crop and plot ----
  
  # Codebook:
  # ext(xmin, xmax, ymin, ymax) = the box to keep, in degrees
  # crop() cuts the raster to that box
  # as.data.frame(xy = TRUE) turns each cell into a row: x (lon), y (lat), value
  
area  <- ext(-80, -74, 36, 41)

local <- crop(rain_rast, area)

local_df <- as.data.frame(local, xy = TRUE)

names(local_df)[3] <- "rain_mm_hr"

ggplot(local_df, aes(x, y, fill = rain_mm_hr)) +
  geom_raster() +
  scale_fill_viridis_c(direction = -1) +
  coord_fixed() +
  labs(x = "Longitude", y = "Latitude", fill = "mm/hr")

# 20. IMERG: map with borders ----
  
  # Codebook:
  # map_data("state") = US state outline coordinates (needs the maps package)
  # rain below 0.1 mm/hr is set to NA so those cells draw blank
  # ratio = 1 / cos(39 degrees) stretches the map so shapes look right at DC's latitude
  #         (a degree of longitude is shorter than a degree of latitude here)
  
states <- map_data("state")

local_df$rain_mm_hr[local_df$rain_mm_hr < 0.1] <- NA

ggplot() +
  geom_raster(data = local_df, aes(x, y, fill = rain_mm_hr)) +
  geom_path(data = states, aes(long, lat, group = group),
            color = "grey30", linewidth = 0.3) +
  scale_fill_viridis_c(direction = -1, na.value = "transparent") +
  coord_fixed(ratio = 1 / cos(39 * pi / 180),
              xlim = c(-80, -74), ylim = c(36, 41), expand = FALSE) +
  labs(x = "Longitude", y = "Latitude", fill = "mm/hr")

# 21. IMERG: find several files ----
  
  # Codebook:
  # page_size = 6 returns the 6 newest half-hour files
  # sort_key = "-start_date" puts the newest first
  # entries = the list of 6 file records
  # shortname code:
  # GPM -> Global Precipitation Measurement mission.
  # 3 -> Level 3, gridded data.
  # IMERG is the Integrated Multi-satellitE Retrievals for GPM product.
  # HH means half-hourly.
  # E for Early, L for Late, and nothing for Final.
  
  q6 <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "GPM_3IMERGHHE",
    sort_key   = "-start_date",
    page_size  = 6
  ) |>
  req_perform() |>
  resp_body_json()

entries <- q6$feed$entry

map_chr(entries, "time_start")

# 21b. Reference: list dataset short names ----

# Find dataset short names ----

# Codebook:
# collections.json = search datasets (collections), not individual files
# keyword = word to search for in dataset metadata
# provider = "GES_DISC" limits results to that archive
# short_name, title = fields from each dataset's record

res <- request("https://cmr.earthdata.nasa.gov/search/collections.json") |>
  req_url_query(keyword = "IMERG", provider = "GES_DISC", page_size = 20) |>
  req_perform() |>
  resp_body_json()

short_name.df <- data.frame(
  short_name = map_chr(res$feed$entry, "short_name"),
  title      = map_chr(res$feed$entry, "title")
)

# 22. IMERG: download several files ----

# Codebook:
# dir.create("imerg") = make a folder called imerg in your working directory
# for (entry in entries) = repeat the steps below once per file record
# basename(url) = the file name at the end of the web address
# if (!file.exists(path)) = skip files you already downloaded

dir.create("imerg", showWarnings = FALSE)

for (entry in entries) {
  links <- map_chr(entry$links, \(l) l$href)
  url   <- links[grepl("^https.*\\.HDF5$", links)][1]
  path  <- file.path("imerg", basename(url))
  
  if (!file.exists(path)) {
    request(url) |>
      req_options(netrc = 1L) |>
      req_cookie_preserve("nasa_cookies.txt") |>
      req_perform(path = path)
  }
}

file.size(list.files("imerg", full.names = TRUE))

# 23. IMERG: stack into a time series ----

# Codebook:
# list.files() returns file names alphabetically. The names contain the date and
#   time, so alphabetical order is also time order.
# lapply() runs the function once per file and returns a list of rasters
# rast(list) combines the list into one raster with one layer per file
# time() reads the timestamp stored on each layer

files <- list.files("imerg", full.names = TRUE)

layers <- lapply(files, \(f) crop(rast(f, subds = "//Grid/precipitation"), area))

rain_stack <- rast(layers)

nlyr(rain_stack)
time(rain_stack)

# 24. IMERG: long table for animation ----

# Codebook:
# wide = one row per cell, one column per time (6 time columns)
# pivot_longer() stacks those 6 columns into one: valid_time + rain_mm_hr
# rain under 0.1 mm/hr is set to NA so dry cells draw blank (same rule as before)

library(tidyr)

wide <- as.data.frame(rain_stack, xy = TRUE)
names(wide)[-(1:2)] <- format(time(rain_stack), "%Y-%m-%d %H:%M:%S")

rain_long <- pivot_longer(wide, cols = -(1:2),
                          names_to = "valid_time", values_to = "rain_mm_hr")

rain_long$valid_time <- as.POSIXct(rain_long$valid_time, tz = "UTC")
rain_long$rain_mm_hr[rain_long$rain_mm_hr < 0.1] <- NA

nrow(rain_long)
head(rain_long)

# 25. IMERG: animation ----
  
  # Codebook:
  # transition_manual(valid_time) = one frame per distinct time, no blending between them
  # {current_frame} = the time label for the frame being shown
  # limits = fixed color range, so colors mean the same thing in every frame
  # fps = 2 means 2 frames per second (6 frames, so about 3 seconds)
  
library(gganimate)

p <- ggplot() +
  geom_raster(data = rain_long, aes(x, y, fill = rain_mm_hr)) +
  geom_path(data = states, aes(long, lat, group = group),
            color = "grey30", linewidth = 0.3) +
  scale_fill_viridis_c(direction = -1, na.value = "transparent",
                       limits = c(0.1, max(rain_long$rain_mm_hr, na.rm = TRUE))) +
  coord_fixed(ratio = 1 / cos(39 * pi / 180),
              xlim = c(-80, -74), ylim = c(36, 41), expand = FALSE) +
  labs(title = "IMERG Early precipitation rate",
       subtitle = "Valid: {current_frame} UTC",
       x = "Longitude", y = "Latitude", fill = "mm/hr") +
  transition_manual(valid_time)

gganimate::animate(p, fps = 5, width = 700, height = 600,
                   renderer = gifski_renderer())

# 26. Save the animation ----

# Codebook:
# anim_save(filename, animation) writes the GIF to your working directory

anim <- gganimate::animate(p, fps = 5, width = 700, height = 600,
                           renderer = gifski_renderer())

anim_save("imerg_observed.gif", animation = anim)

# 27. Nowcast: estimate motion ----

# Codebook:
# m1, m2 = the second-to-last and last frames as plain number grids (rows = north to south)
# shift_mat(m, dr, dc) = slide a grid dr rows down (south) and dc columns right (east),
#   filling the empty edge with 0
# grid = every shift to try, from 4 cells up/left to 4 cells down/right
# mse = how badly the shifted old frame matches the new frame (lower = better)

m1 <- as.matrix(rain_stack[[5]], wide = TRUE)
m2 <- as.matrix(rain_stack[[6]], wide = TRUE)
m1[is.na(m1)] <- 0
m2[is.na(m2)] <- 0

shift_mat <- function(m, dr, dc) {
  out   <- matrix(0, nrow(m), ncol(m))
  r_idx <- max(1, 1 + dr):min(nrow(m), nrow(m) + dr)
  c_idx <- max(1, 1 + dc):min(ncol(m), ncol(m) + dc)
  out[r_idx, c_idx] <- m[r_idx - dr, c_idx - dc]
  out
}

grid <- expand.grid(dr = -4:4, dc = -4:4)
grid$mse <- mapply(function(dr, dc) mean((shift_mat(m1, dr, dc) - m2)^2),
                   grid$dr, grid$dc)

grid[which.min(grid$mse), ]
grid[grid$dr == 0 & grid$dc == 0, ]

# Article on nowcasts
# https://gmd.copernicus.org/articles/12/4185/2019/

# 28. Nowcast: wider motion search ----

# Codebook:
# -8:8 = try shifts up to 8 cells (about 80 km) in each direction
# order(grid2$mse) sorts shifts from best to worst
# head(..., 5) keeps the 5 best

grid2 <- expand.grid(dr = -8:8, dc = -8:8)
grid2$mse <- mapply(function(dr, dc) mean((shift_mat(m1, dr, dc) - m2)^2),
                    grid2$dr, grid2$dc)

head(grid2[order(grid2$mse), ], 5)

# 29. Nowcast: motion search by correlation ----

# Codebook:
# corr_shift(a, b, dr, dc) = correlation between frame a shifted by (dr, dc) and frame b,
#   using only the cells where the shifted frame has real data (the overlap)
# correlation runs from -1 to 1; higher = patterns line up better
# NA = a shift where one side is all zeros, so correlation can't be computed

corr_shift <- function(a, b, dr, dc) {
  nr <- nrow(a); nc <- ncol(a)
  r_idx <- max(1, 1 + dr):min(nr, nr + dr)
  c_idx <- max(1, 1 + dc):min(nc, nc + dc)
  x <- as.vector(a[r_idx - dr, c_idx - dc])
  y <- as.vector(b[r_idx, c_idx])
  if (sd(x) == 0 || sd(y) == 0) return(NA)
  cor(x, y)
}

grid3 <- expand.grid(dr = -8:8, dc = -8:8)
grid3$corr <- mapply(function(dr, dc) corr_shift(m1, m2, dr, dc),
                     grid3$dr, grid3$dc)

head(grid3[order(-grid3$corr), ], 5)
grid3[grid3$dr == 0 & grid3$dc == 0, ]

# 30. Larger area for motion estimation ----

# Codebook:
# big_area = a box from 90°W to 65°W and 30°N to 47°N (the eastern US and nearby Atlantic)
# files = the 6 downloaded file names, from section 23
# big_stack = same idea as rain_stack, on the bigger box
# dim() prints rows, columns, and layers

big_area <- ext(-90, -65, 30, 47)

big_layers <- lapply(files, \(f) crop(rast(f, subds = "//Grid/precipitation"), big_area))

big_stack <- rast(big_layers)

dim(big_stack)
time(big_stack)

# 31. Nowcast: motion search on the larger box ----

# Codebook:
# big1, big2 = the second-to-last and last frames of big_stack, as number grids
# corr_shift() = the correlation function from section 29
# grid4 = every shift from -8 to 8 in each direction

big1 <- as.matrix(big_stack[[5]], wide = TRUE)
big2 <- as.matrix(big_stack[[6]], wide = TRUE)
big1[is.na(big1)] <- 0
big2[is.na(big2)] <- 0

grid4 <- expand.grid(dr = -8:8, dc = -8:8)
grid4$corr <- mapply(function(dr, dc) corr_shift(big1, big2, dr, dc),
                     grid4$dr, grid4$dc)

head(grid4[order(-grid4$corr), ], 5)
grid4[grid4$dr == 0 & grid4$dc == 0, ]

# 32. Motion consistency across frame pairs ----

# Codebook:
# frames = list of the 6 frames as number grids
# best_shift(a, b) = the shift with the highest correlation between frames a and b
# pairs = one row per frame pair: "from" is the earlier frame's time (UTC)
# each pair covers 30 minutes (23:00 to 23:30, and so on)

frames <- lapply(1:6, \(i) {
  m <- as.matrix(big_stack[[i]], wide = TRUE)
  m[is.na(m)] <- 0
  m
})

best_shift <- function(a, b, rng = -8:8) {
  g <- expand.grid(dr = rng, dc = rng)
  g$corr <- mapply(\(dr, dc) corr_shift(a, b, dr, dc), g$dr, g$dc)
  g[which.max(g$corr), ]
}

pairs <- do.call(rbind, lapply(1:5, \(i) {
  cbind(from = format(time(big_stack)[i], "%H:%M", tz = "UTC"),
        best_shift(frames[[i]], frames[[i + 1]]))
}))

pairs

# NOTE: motion-estimation method (provisional) ----
# Current choices were made from ONE event (6 frames, 2026-12-05 23:00 to 2026-12-06 01:30 UTC),
# not tuned or validated:
#   - search range: +/- 8 cells
#   - score: correlation on overlapping cells
#   - one shift for the whole box (rigid motion)
#   - estimate: median over the 5 consecutive frame pairs
#   - estimation box: 90W-65W, 30N-47N
# To do for rigorous tuning:
#   - backtest over many events and seasons (IMERG Final run for history)
#   - choose each setting by forecast skill on held-out events, not by eye
#   - always compare against persistence (no motion) and climatology baselines
#   - score with Brier score and reliability, as in the regression work

# 33. Nowcast: build forecast frames ----

# Codebook:
# motion_dr, motion_dc = median shift per 30 minutes, across the 5 frame pairs
# last_frame = the newest observed frame (01:30 UTC), as a number grid
# k * motion = how far the rain has moved after k half-hours
# shift_mat() = slides a grid (section 27); the newly empty edge is filled with 0
# rast(matrix, extent, crs) = turn a number grid back into a map layer
# fc_stack = forecast frames, 02:00 to 04:30 UTC

motion_dr <- round(median(pairs$dr))
motion_dc <- round(median(pairs$dc))

last_frame <- frames[[6]]
n_ahead    <- 6

fc_layers <- lapply(1:n_ahead, \(k) {
  rast(shift_mat(last_frame, k * motion_dr, k * motion_dc),
       extent = ext(big_stack), crs = crs(big_stack))
})

fc_stack <- rast(fc_layers)
time(fc_stack) <- time(big_stack)[6] + (1:n_ahead) * 1800

c(motion_dr, motion_dc)
nlyr(fc_stack)
time(fc_stack)

# 34. Animation: observed + forecast ----

# Codebook:
# crop(..., area) = cut the big-box frames down to your display area
# c(a, b) = join two stacks of layers into one
# label = "HH:MM UTC - Observed" or "... - Forecast" for each frame's subtitle
# factor(levels = ...) makes the frames play in time order, not alphabetical order

obs_part <- crop(big_stack[[4:6]], area)
fc_part  <- crop(fc_stack, area)

all_stack <- c(obs_part, fc_part)
time(all_stack) <- c(time(big_stack)[4:6], time(fc_stack))

wide <- as.data.frame(all_stack, xy = TRUE)
names(wide)[-(1:2)] <- format(time(all_stack), "%Y-%m-%d %H:%M:%S", tz = "UTC")

all_long <- pivot_longer(wide, cols = -(1:2),
                         names_to = "valid_time", values_to = "rain_mm_hr")

all_long$valid_time <- as.POSIXct(all_long$valid_time, tz = "UTC")
all_long$type  <- ifelse(all_long$valid_time <= time(big_stack)[6], "Observed", "Forecast")
all_long$label <- paste0(format(all_long$valid_time, "%H:%M", tz = "UTC"), " UTC - ", all_long$type)
all_long$label <- factor(all_long$label,
                         levels = unique(all_long$label[order(all_long$valid_time)]))
all_long$rain_mm_hr[all_long$rain_mm_hr < 0.1] <- NA

p2 <- ggplot() +
  geom_raster(data = all_long, aes(x, y, fill = rain_mm_hr)) +
  geom_path(data = states, aes(long, lat, group = group),
            color = "grey30", linewidth = 0.3) +
  scale_fill_viridis_c(direction = -1, na.value = "transparent",
                       limits = c(0.1, max(all_long$rain_mm_hr, na.rm = TRUE))) +
  coord_fixed(ratio = 1 / cos(39 * pi / 180),
              xlim = c(-80, -74), ylim = c(36, 41), expand = FALSE) +
  labs(title = "IMERG Early: observed and nowcast",
       subtitle = "{current_frame}",
       x = "Longitude", y = "Latitude", fill = "mm/hr") +
  transition_manual(label)

gganimate::animate(p2, fps = 6, width = 700, height = 600,
                   renderer = gifski_renderer())
# 35. Verification: find the actual frames ----

# Codebook:
# temporal = "start,end" limits the search to files in that time window (UTC)
# sort_key = "start_date" returns the oldest first (no minus sign)
# ver_entries = the list of matching file records

q_ver <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "GPM_3IMERGHHE",
    temporal   = "2026-12-06T02:00:00Z,2026-12-06T04:59:59Z",
    sort_key   = "start_date",
    page_size  = 6
  ) |>
  req_perform() |>
  resp_body_json()

ver_entries <- q_ver$feed$entry

length(ver_entries)
map_chr(ver_entries, "time_start")

# 36. Verification: download and stack ----

# Codebook:
# imerg_verify = a separate folder, so these don't mix with the earlier 6 files
# ver_stack = the 4 actual frames, cropped to big_area (same box as big_stack)

dir.create("imerg_verify", showWarnings = FALSE)

for (entry in ver_entries) {
  links <- map_chr(entry$links, \(l) l$href)
  url   <- links[grepl("^https.*\\.HDF5$", links)][1]
  path  <- file.path("imerg_verify", basename(url))
  
  if (!file.exists(path)) {
    request(url) |>
      req_options(netrc = 1L) |>
      req_cookie_preserve("nasa_cookies.txt") |>
      req_perform(path = path)
  }
}

ver_files <- list.files("imerg_verify", full.names = TRUE)

ver_stack <- rast(lapply(ver_files, \(f) {
  crop(rast(f, subds = "//Grid/precipitation"), big_area)
}))

dim(ver_stack)
time(ver_stack)

# 37. Verification: score nowcast vs persistence ----

# Codebook:
# actual = the 4 real frames (02:00 to 03:30 UTC) as number grids
# nowcast = last_frame shifted forward k half-hours (section 33)
# persist = last_frame unchanged (the "no motion" baseline)
# cols = columns 9 to the east edge; the nowcast's zero-filled strip (up to 8
#   columns on the west) is left out for both, so the comparison is fair
# mse = mean squared error (lower is better); cor = correlation (higher is better)

actual <- lapply(1:4, \(i) {
  m <- as.matrix(ver_stack[[i]], wide = TRUE)
  m[is.na(m)] <- 0
  m
})

nowcast <- lapply(1:4, \(k) shift_mat(last_frame, k * motion_dr, k * motion_dc))
persist <- last_frame
cols    <- 9:ncol(last_frame)

score <- data.frame(
  lead_min    = 30 * (1:4),
  mse_nowcast = sapply(1:4, \(k) mean((nowcast[[k]][, cols] - actual[[k]][, cols])^2)),
  mse_persist = sapply(1:4, \(k) mean((persist[, cols]      - actual[[k]][, cols])^2)),
  cor_nowcast = sapply(1:4, \(k) cor(as.vector(nowcast[[k]][, cols]), as.vector(actual[[k]][, cols]))),
  cor_persist = sapply(1:4, \(k) cor(as.vector(persist[, cols]),      as.vector(actual[[k]][, cols])))
)

score

# 38. Ensemble nowcast: probability of precipitation ----

# Codebook:
# set.seed(1) = makes the random numbers repeatable
# members = 30 motion vectors: the median motion plus random noise
#   (standard deviation of 1 cell per half-hour step), rounded to whole cells
# for lead k, member j moves the rain k * (its dr, dc) cells
# prob_fc[[k]] = grid of probabilities: share of members with rain >= 0.1 mm/hr
#   in each cell, at lead k half-hours (k = 1 to 6)

set.seed(1)
n_members <- 30

members <- data.frame(
  dr = round(motion_dr + rnorm(n_members, 0, 1)),
  dc = round(motion_dc + rnorm(n_members, 0, 1))
)

prob_fc <- lapply(1:6, \(k) {
  hits <- Reduce(`+`, lapply(1:n_members, \(j) {
    shift_mat(last_frame, k * members$dr[j], k * members$dc[j]) >= 0.1
  }))
  hits / n_members
})

colMeans(members)
sapply(c(1, 6), \(k) mean(prob_fc[[k]] > 0 & prob_fc[[k]] < 1))

# 39. Verification: Brier score of the ensemble ----

# Codebook:
# obs_rain = TRUE/FALSE grids: did it rain (>= 0.1 mm/hr) in the real frame?
# brier(p, o) = mean squared difference between probability p and outcome o
# brier_ensemble = the 30-member probabilities (section 38)
# brier_persist = last frame's rain/no-rain used as a 100%/0% forecast
# brier_constant = the same probability everywhere: the share of cells that were
#   raining in the last frame (a crude stand-in for climatology)
# cols = same columns as section 37, to keep the comparison fair

obs_rain  <- lapply(1:4, \(i) actual[[i]] >= 0.1)
base_rate <- mean(last_frame[, cols] >= 0.1)
brier     <- \(p, o) mean((p - o)^2)

score_prob <- data.frame(
  lead_min       = 30 * (1:4),
  brier_ensemble = sapply(1:4, \(k) brier(prob_fc[[k]][, cols], obs_rain[[k]][, cols])),
  brier_persist  = sapply(1:4, \(k) brier(last_frame[, cols] >= 0.1, obs_rain[[k]][, cols])),
  brier_constant = sapply(1:4, \(k) brier(base_rate, obs_rain[[k]][, cols]))
)

score_prob

# 40. Verification: reliability of the ensemble ----

# Codebook:
# p_all = every forecast probability (4 leads, all cells, overlap columns only)
# o_all = whether it actually rained (1) or not (0) in the same cells
# bin groups forecasts: exactly 0, 0-10%, 10-25%, 25-50%, 50-75%, 75-99.9%, exactly 100%
# p = average forecast in the bin; o = how often it actually rained
# n = number of cells in the bin
# gap = (o - p) in standard errors, as in Step 16; NA for the 0% and 100% bins

p_all <- unlist(lapply(1:4, \(k) as.vector(prob_fc[[k]][, cols])))
o_all <- unlist(lapply(1:4, \(k) as.vector(obs_rain[[k]][, cols]))) * 1

d <- data.frame(
  p   = p_all,
  o   = o_all,
  bin = cut(p_all, breaks = c(-0.01, 0, 0.1, 0.25, 0.5, 0.75, 0.999, 1))
)

rel <- aggregate(cbind(p, o) ~ bin, data = d, FUN = mean)
rel$n   <- as.vector(table(d$bin)[as.character(rel$bin)])
rel$gap <- ifelse(rel$p > 0 & rel$p < 1,
                  (rel$o - rel$p) / sqrt(rel$p * (1 - rel$p) / rel$n), NA)

rel

# 41. Recalibration demo ----

# Codebook:
# dd = one row per cell per lead: lead (1 to 4), p (ensemble probability), o (rained = 1)
# train_d = leads 1-2 (30 and 60 min); test_d = leads 3-4 (90 and 120 min)
# cal_fit = logistic regression of o on p: learns how raw probabilities map to reality
# p_cal = the corrected probabilities
# the final line compares Brier scores on test_d (lower is better)

dd <- do.call(rbind, lapply(1:4, \(k) {
  data.frame(lead = k,
             p = as.vector(prob_fc[[k]][, cols]),
             o = as.numeric(as.vector(obs_rain[[k]][, cols])))
}))

train_d <- dd[dd$lead <= 2, ]
test_d  <- dd[dd$lead >= 3, ]

cal_fit <- glm(o ~ p, data = train_d, family = binomial)

test_d$p_cal <- predict(cal_fit, newdata = test_d, type = "response")

coef(cal_fit)

c(raw        = mean((test_d$p     - test_d$o)^2),
  calibrated = mean((test_d$p_cal - test_d$o)^2),
  constant   = mean((base_rate    - test_d$o)^2))

# 42. Training data: download, crop, keep ----

# Codebook:
# temporal = "start,end" (UTC); here 2026-10-01 00:00 to 01:59 = 4 half-hour files
# tmp = a temporary file for the global download, deleted after cropping
# writeRaster() saves the cropped map as a small .tif in the imerg_train folder
# the time is NOT stored in the .tif; it is in the file name (e.g. 20261001-S003000)

dir.create("imerg_train", showWarnings = FALSE)

q_test <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "GPM_3IMERGHHE",
    temporal   = "2026-10-01T00:00:00Z,2026-10-01T01:59:59Z",
    sort_key   = "start_date",
    page_size  = 2000
  ) |>
  req_perform() |>
  resp_body_json()

test_entries <- q_test$feed$entry
length(test_entries)

for (entry in test_entries) {
  links <- map_chr(entry$links, \(l) l$href)
  url   <- links[grepl("^https.*\\.HDF5$", links)][1]
  tmp   <- tempfile(fileext = ".HDF5")
  
  request(url) |>
    req_options(netrc = 1L) |>
    req_cookie_preserve("nasa_cookies.txt") |>
    req_perform(path = tmp)
  
  r <- crop(rast(tmp, subds = "//Grid/precipitation"), big_area)
  writeRaster(r, file.path("imerg_train", sub("\\.HDF5$", ".tif", basename(url))),
              overwrite = TRUE)
  unlink(tmp)
}

list.files("imerg_train")

# 43. Training data: download one week ----

# Codebook:
# temporal = Oct 1 to Oct 7, 2026 (UTC): 7 days x 48 half-hours = 336 files
# if (file.exists(out)) next = skip files already saved, so you can rerun after a failure
# req_retry(max_tries = 3) = retry a failed download up to 3 times
# tryCatch(...) = on an error, record the file name in `failed` and keep going
# message() prints progress every 24 files

q_week <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "GPM_3IMERGHHE",
    temporal   = "2026-10-01T00:00:00Z,2026-10-07T23:59:59Z",
    sort_key   = "start_date",
    page_size  = 2000
  ) |>
  req_perform() |>
  resp_body_json()

week_entries <- q_week$feed$entry
length(week_entries)

failed <- character()

for (i in seq_along(week_entries)) {
  links <- map_chr(week_entries[[i]]$links, \(l) l$href)
  url   <- links[grepl("^https.*\\.HDF5$", links)][1]
  out   <- file.path("imerg_train", sub("\\.HDF5$", ".tif", basename(url)))
  if (file.exists(out)) next
  
  ok <- tryCatch({
    tmp <- tempfile(fileext = ".HDF5")
    request(url) |>
      req_options(netrc = 1L) |>
      req_cookie_preserve("nasa_cookies.txt") |>
      req_retry(max_tries = 3) |>
      req_perform(path = tmp)
    r <- crop(rast(tmp, subds = "//Grid/precipitation"), big_area)
    writeRaster(r, out, overwrite = TRUE)
    unlink(tmp)
    TRUE
  }, error = function(e) FALSE)
  
  if (!ok) failed <- c(failed, basename(url))
  if (i %% 24 == 0) message(i, " of ", length(week_entries))
}

length(list.files("imerg_train", pattern = "\\.tif$"))
failed

# 44. MERRA-2: find one granule's links ----

# Codebook:
# short_name = "M2T1NXSLV" = MERRA-2 hourly single-level fields (temperature, humidity, pressure, wind)
# temporal = Oct 1, 2026 (UTC); MERRA-2 files hold one day each
# page_size = 5 = return at most 5 granules (we only need to inspect one)

q_m2 <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "M2T1NXSLV",
    temporal   = "2026-10-01T00:00:00Z,2026-10-01T23:59:59Z",
    page_size  = 5
  ) |>
  req_perform() |>
  resp_body_json()

length(q_m2$feed$entry)
map_chr(q_m2$feed$entry[[1]]$links, \(l) l$href)

# 45. MERRA-2: test download (one variable, one day, our box) ----

# Codebook:
# opendap_url = link #4 from CMR (the OPeNDAP address of that day's file)
# .dap.nc4 = ask the server to send the result as a netCDF file
# dap4.ce = "constraint expression": which variables, and which slice of each
# T2M[0:1:23][240:1:274][144:1:184] = all 24 hours; lat index 240-274; lon index 144-184
#   (index = position in the grid: lat = (degrees + 90) / 0.5, lon = (degrees + 180) / 0.625)
#   (lat 240-274 = 30 to 47 N; lon 144-184 = -90 to -65)
# /lat, /lon, /time = also send the coordinates, so the file knows where it is

links_m2 <- map_chr(q_m2$feed$entry[[1]]$links, \(l) l$href)
opendap_url <- links_m2[grepl("opendap\\.earthdata", links_m2) & !grepl("\\.html$", links_m2)][1]

ce <- "/T2M[0:1:23][240:1:274][144:1:184];/lat[240:1:274];/lon[144:1:184];/time"
test_url <- paste0(opendap_url, ".dap.nc4?dap4.ce=", ce)

request(test_url) |>
  req_options(netrc = 1L) |>
  req_cookie_preserve("nasa_cookies.txt") |>
  req_perform(path = "merra_test.nc4")

file.size("merra_test.nc4")
rast("merra_test.nc4")

# 45b. Read the server's error message ----

# Codebook:
# req_error(is_error = \(r) FALSE) = never treat a status as an error, so we can inspect the reply
# resp_status() = the HTTP status number
# resp_body_string() = the reply text (a 400 usually includes a reason)

resp <- request(test_url) |>
  req_options(netrc = 1L) |>
  req_cookie_preserve("nasa_cookies.txt") |>
  req_error(is_error = \(r) FALSE) |>
  req_perform()

resp_status(resp)
resp_body_string(resp)
test_url

# 45c. Retry with brackets encoded ----

# Codebook:
# gsub("\\[", "%5B", x) = replace every "[" with its web-safe code %5B
# gsub("\\]", "%5D", x) = same for "]" -> %5D
# (the backslashes are needed because [ and ] have special meaning in regex)

ce_safe  <- ce |> gsub("\\[", "%5B", x = _) |> gsub("\\]", "%5D", x = _)
test_url <- paste0(opendap_url, ".dap.nc4?dap4.ce=", ce_safe)

request(test_url) |>
  req_options(netrc = 1L) |>
  req_cookie_preserve("nasa_cookies.txt") |>
  req_perform(path = "merra_test.nc4")

file.size("merra_test.nc4")
rast("merra_test.nc4")

# 46. MERRA-2: download one week, 5 variables ----

# Codebook:
# T2M   = 2-meter air temperature (K)
# QV2M  = 2-meter specific humidity (kg/kg)
# PS    = surface pressure (Pa)
# U10M  = 10-meter eastward wind (m/s)
# V10M  = 10-meter northward wind (m/s)
# [0:1:23][240:1:274][144:1:184] = all 24 hours, our box (same slice as the test)
# one file per day goes into the folder merra/

dir.create("merra", showWarnings = FALSE)

vars <- c("T2M", "QV2M", "PS", "U10M", "V10M")
ce <- paste0(
  paste0("/", vars, "[0:1:23][240:1:274][144:1:184]", collapse = ";"),
  ";/lat[240:1:274];/lon[144:1:184];/time"
) |>
  gsub("\\[", "%5B", x = _) |>
  gsub("\\]", "%5D", x = _)

q_m2_week <- request("https://cmr.earthdata.nasa.gov/search/granules.json") |>
  req_url_query(
    short_name = "M2T1NXSLV",
    temporal   = "2026-10-01T00:00:00Z,2026-10-07T23:59:59Z",
    sort_key   = "start_date",
    page_size  = 20
  ) |>
  req_perform() |>
  resp_body_json()

m2_entries <- q_m2_week$feed$entry
length(m2_entries)

failed_m2 <- character()

for (i in seq_along(m2_entries)) {
  links <- map_chr(m2_entries[[i]]$links, \(l) l$href)
  base  <- links[grepl("opendap\\.earthdata", links) & !grepl("\\.html$", links)][1]
  day   <- sub(".*\\.([0-9]{8})\\.nc4$", "\\1", base)
  out   <- file.path("merra", paste0("merra_", day, ".nc4"))
  if (file.exists(out)) next
  
  ok <- tryCatch({
    request(paste0(base, ".dap.nc4?dap4.ce=", ce)) |>
      req_options(netrc = 1L) |>
      req_cookie_preserve("nasa_cookies.txt") |>
      req_retry(max_tries = 3) |>
      req_perform(path = out)
    TRUE
  }, error = function(e) FALSE)
  
  if (!ok) failed_m2 <- c(failed_m2, day)
}

list.files("merra")
failed_m2
rast(list.files("merra", full.names = TRUE)[1])

# 47. Load the IMERG week and read times from file names ----

# Codebook:
# list.files() sorts alphabetically; the names start with the date, so that is also time order
# sub(...) pulls "20261001" and "000000" out of "...IMERG.20261001-S000000-E..."
#   [0-9]{8} = exactly 8 digits (the date); [0-9]{6} = exactly 6 digits (the start time)
#   \\1 and \\2 = the two captured parts, in order
# as.POSIXct(..., format = "%Y%m%d%H%M%S") = turn that text into a date-time (UTC)
# diff(...) = gaps between neighboring times; we expect every gap to be 30 minutes

imerg_files <- list.files("imerg_train", pattern = "\\.tif$", full.names = TRUE)
imerg       <- rast(imerg_files)

imerg_times <- as.POSIXct(
  sub(".*IMERG\\.([0-9]{8})-S([0-9]{6}).*", "\\1\\2", imerg_files),
  format = "%Y%m%d%H%M%S", tz = "UTC"
)

dim(imerg)
range(imerg_times)
all(as.numeric(diff(imerg_times), units = "mins") == 30)

# 48. MERRA-2: load the week and resample to the IMERG grid ----

# Codebook:
# subds = v = read only variable v from each daily file
# rast(list_of_rasters) = stack the 7 days into one 168-layer raster (7 days x 24 hours)
# resample(r, imerg[[1]], method = "bilinear") = re-draw r on the IMERG grid;
#   each new cell blends the 4 nearest MERRA cells, weighted by distance
#   (this makes the grids match; it adds no new detail)
# wx_times = the time stamp of each weather layer (UTC, stamped at :30)

merra_files <- list.files("merra", pattern = "\\.nc4$", full.names = TRUE)
vars <- c("T2M", "QV2M", "PS", "U10M", "V10M")

wx_raw <- lapply(vars, \(v) rast(lapply(merra_files, \(f) rast(f, subds = v))))
names(wx_raw) <- vars

wx_times <- time(wx_raw[["T2M"]])
wx <- lapply(wx_raw, \(r) resample(r, imerg[[1]], method = "bilinear"))

dim(wx$T2M)
range(wx_times)
global(wx$T2M[[1]], "range", na.rm = TRUE)

# 49. Training table: rain only ----

# Codebook:
# rows, cols = every 5th row / column of the 170 x 250 IMERG grid
# cellFromRowCol() = turn (row, column) pairs into cell numbers
# values(imerg)[cell_id, ] = matrix: one row per chosen cell, one column per half-hour
# lead = 2 = forecast 2 frames ahead (2 x 30 min = 1 hour)
# origins = the frames we forecast FROM; we need one frame before and `lead` frames after
# as.vector(matrix) = flatten column by column, so the cell number varies fastest
# rain_now / rain_prev = rain at the origin and 30 min earlier
# rained = 1 if the rain at the forecast time is >= 0.1 mm/hr

rows    <- seq(1, nrow(imerg), by = 5)
cols    <- seq(1, ncol(imerg), by = 5)
cell_id <- cellFromRowCol(imerg, rep(rows, times = length(cols)), rep(cols, each = length(rows)))

rain <- values(imerg)[cell_id, ]
sum(is.na(rain))

lead    <- 2
origins <- 2:(ncol(rain) - lead)

tab <- data.frame(
  cell      = rep(seq_along(cell_id), times = length(origins)),
  t         = rep(origins, each = length(cell_id)),
  rain_now  = as.vector(rain[, origins]),
  rain_prev = as.vector(rain[, origins - 1]),
  rain_next = as.vector(rain[, origins + lead])
)
tab$rained <- as.integer(tab$rain_next >= 0.1)
tab <- tab[complete.cases(tab), ]

nrow(tab)
mean(tab$rained)
mean(tab$rain_now >= 0.1)

# 50. Time split and baselines ----

# Codebook:
# train = origins up to frame 240 (end of day 5; 48 frames per day)
# test  = origins from frame 244 (skips 241-243, so train and test share no frames)
# brier(p, o) = mean squared error of probabilities (same function as before)
# constant = every row gets the training wet share
# persistence = 1 if raining now, else 0

brier <- \(p, o) mean((p - o)^2)

train <- tab[tab$t <= 240, ]
test  <- tab[tab$t >= 244, ]

nrow(train)
nrow(test)
mean(train$rained)
mean(test$rained)

brier(rep(mean(train$rained), nrow(test)), test$rained)
brier(as.integer(test$rain_now >= 0.1), test$rained)

# 51. Logistic model: rain history only ----

# Codebook:
# log1p(x) = log(1 + x): keeps 0 at 0 and stops a few downpours from dominating
# family = binomial = logistic regression (output is a probability between 0 and 1)
# predict(..., type = "response") = probabilities (not log-odds) for the test rows

fit_rain <- glm(rained ~ log1p(rain_now) + log1p(rain_prev),
                data = train, family = binomial)

p_rain <- predict(fit_rain, newdata = test, type = "response")

brier(p_rain, test$rained)
coef(fit_rain)

# 52. Attach weather to the training table ----

# Codebook:
# trunc(imerg_times, "hours") = round each frame time down to the hour
# - 3600 + 1800 = step back one hour, then add 30 min = the stamp of the last completed MERRA hour
# match() = position of that stamp among the weather layers (NA if we don't have it)
# values(wx[[v]])[cell_id, ] = weather matrix: one row per chosen cell, one column per hour
# m[cbind(cell, layer)] = pick one value per table row (row = its cell, column = its weather layer)
# Units: T2M K -> deg C; QV2M kg/kg -> g/kg; PS Pa -> hPa; winds stay in m/s

imerg_hour <- as.POSIXct(trunc(imerg_times, "hours"), tz = "UTC")
w_idx      <- match(as.numeric(imerg_hour - 3600 + 1800), as.numeric(wx_times))

for (v in vars) {
  m <- values(wx[[v]])[cell_id, ]
  tab[[v]] <- m[cbind(tab$cell, w_idx[tab$t])]
}

tab$T2M  <- tab$T2M - 273.15
tab$QV2M <- tab$QV2M * 1000
tab$PS   <- tab$PS / 100

tab   <- tab[complete.cases(tab), ]
train <- tab[tab$t <= 240, ]
test  <- tab[tab$t >= 244, ]

nrow(tab)
summary(tab[, vars])

# 53. Logistic model: rain history + weather ----

# Codebook:
# fit_wx = same as fit_rain, plus T2M, QV2M, PS, U10M, V10M
# p_rain recomputed on the rebuilt test table, so both models are scored on identical rows
# gain = 1 - (weather Brier / rain-only Brier): share of the error removed by adding weather

fit_wx <- glm(rained ~ log1p(rain_now) + log1p(rain_prev) + T2M + QV2M + PS + U10M + V10M,
              data = train, family = binomial)

p_rain <- predict(fit_rain, newdata = test, type = "response")
p_wx   <- predict(fit_wx,   newdata = test, type = "response")

bs_rain <- brier(p_rain, test$rained)
bs_wx   <- brier(p_wx,   test$rained)

c(rain_only = bs_rain, with_weather = bs_wx, gain = 1 - bs_wx / bs_rain)
round(coef(fit_wx), 3)

# 54. Motion estimate for one origin ----

# Codebook:
# frames_all = every IMERG frame as a plain matrix (rows x columns), NA -> 0
# estimate_motion(t) = how far the rain moved from frame t-1 to frame t
#   max_shift = 6 -> try every shift from -6 to +6 cells in both directions
#   (6 cells = about 60 km per 30 min; the same search as before, a bit wider)
#   expand.grid() = every (dr, dc) combination: 13 x 13 = 169 trial shifts
#   corr_shift(a, b, dr, dc) = correlation after sliding a by (dr, dc) (from section 29)
#   which.max() = the shift with the highest correlation
#   if no rain in either frame, correlation is NA everywhere -> return no motion (0, 0)
# dr = rows (positive = south), dc = columns (positive = east)
# t_test = the frame with the most total rain in the week
# system.time() = how long the call takes (elapsed = seconds)

frames_all <- lapply(seq_len(nlyr(imerg)), \(i) {
  m <- as.matrix(imerg[[i]], wide = TRUE)
  m[is.na(m)] <- 0
  m
})

estimate_motion <- function(t, max_shift = 6) {
  a    <- frames_all[[t - 1]]
  b    <- frames_all[[t]]
  grid <- expand.grid(dr = -max_shift:max_shift, dc = -max_shift:max_shift)
  grid$r <- mapply(\(dr, dc) corr_shift(a, b, dr, dc), grid$dr, grid$dc)
  if (all(is.na(grid$r))) return(c(dr = 0, dc = 0, r = NA))
  best <- grid[which.max(grid$r), ]
  c(dr = best$dr, dc = best$dc, r = best$r)
}

t_test <- which.max(sapply(frames_all, sum))
t_test
system.time(m_test <- estimate_motion(t_test))
m_test

# 55. Motion for every origin ----

# Codebook:
# sapply(origins, estimate_motion) = run the search for each forecast origin frame
# t(...) = flip the result so each row is one origin (columns dr, dc, r)
# table(paste0(...)) = how often each (dr, dc) shift was picked
# is.na(r) = origins with no rain in either frame (no motion to measure)

system.time(
  motion <- data.frame(t = origins, t(sapply(origins, estimate_motion)))
)

sort(table(paste0("(", motion$dr, ", ", motion$dc, ")")), decreasing = TRUE)[1:8]
mean(is.na(motion$r))
summary(motion$r)

# 56. Upwind rain using each origin's own motion ----

# Codebook:
# motion = one row per origin: shift in cells per 30 min (dr = rows, dc = columns)
# rowFromCell() / colFromCell() = the row and column number of each chosen cell
# match(tab$t, motion$t) = which motion row belongs to each table row
# lead * motion$dr / lead * motion$dc = how far rain travels in `lead` frames (1 hour)
# up_row, up_col = where the rain at this row's cell comes FROM
# cellFromRowCol() = cell number of that source (NA if off the map)
# rain_full[cbind(up_id, t)] = rain at the source cell, at the origin frame
# Rows whose source is off the map are dropped
# update(f, . ~ . + term) = copy formula f and add one more term

cell_row  <- rowFromCell(imerg, cell_id)
cell_col  <- colFromCell(imerg, cell_id)
rain_full <- values(imerg)

m_idx  <- match(tab$t, motion$t)
up_row <- cell_row[tab$cell] - lead * motion$dr[m_idx]
up_col <- cell_col[tab$cell] - lead * motion$dc[m_idx]
up_id  <- cellFromRowCol(imerg, up_row, up_col)

tab$rain_up <- rain_full[cbind(up_id, tab$t)]
tab   <- tab[complete.cases(tab), ]
train <- tab[tab$t <= 240, ]
test  <- tab[tab$t >= 244, ]

f_wx <- rained ~ log1p(rain_now) + log1p(rain_prev) + T2M + QV2M + PS + U10M + V10M
f_up <- update(f_wx, . ~ . + log1p(rain_up))

fit_wx <- glm(f_wx, data = train, family = binomial)
fit_up <- glm(f_up, data = train, family = binomial)

bs_wx <- brier(predict(fit_wx, newdata = test, type = "response"), test$rained)
bs_up <- brier(predict(fit_up, newdata = test, type = "response"), test$rained)

nrow(tab)
c(weather = bs_wx, weather_plus_upwind = bs_up, gain = 1 - bs_up / bs_wx)

# 57. Calibration of the weather + upwind model ----

# Codebook:
# p_up = predicted probability for each test row
# cut(p, breaks = seq(0, 1, 0.1)) = sort rows into bins: 0-0.1, 0.1-0.2, ...
# aggregate(cbind(p, o) ~ bin, FUN = mean) = per bin: mean prediction (p) and observed rain rate (o)
# n = rows in the bin
# se = standard error of the observed rate if the forecasts were perfect
# gap = (o - p) / se = how many standard errors the bin is off (same gap as section 13)

p_up  <- predict(fit_up, newdata = test, type = "response")
calib <- data.frame(p = p_up, o = test$rained)
calib$bin <- cut(calib$p, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)

rel    <- aggregate(cbind(p, o) ~ bin, data = calib, FUN = mean)
rel$n  <- as.vector(table(calib$bin)[as.character(rel$bin)])
rel$se <- sqrt(rel$p * (1 - rel$p) / rel$n)
rel$gap <- (rel$o - rel$p) / rel$se
rel

# 58. Calibration on the training days ----

# Codebook:
# calib_table(p, o) = same binning as section 57: per bin, mean prediction (p),
#   observed rain rate (o), and rows (n); no standard errors this time
# Here the model predicts the training rows it was fit on

calib_table <- function(p, o) {
  d     <- data.frame(p = p, o = o)
  d$bin <- cut(d$p, breaks = seq(0, 1, by = 0.1), include.lowest = TRUE)
  r     <- aggregate(cbind(p, o) ~ bin, data = d, FUN = mean)
  r$n   <- as.vector(table(d$bin)[as.character(r$bin)])
  r
}

calib_table(predict(fit_up, newdata = train, type = "response"), train$rained)

# 59. Is Python / conda available? ----

# Codebook:
# Sys.which() = full path of each program, or "" if it isn't installed

Sys.which(c("python3", "conda"))
