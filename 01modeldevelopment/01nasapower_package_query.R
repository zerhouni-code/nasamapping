library(nasapower)

rain <- get_power(
  community = "ag", # (Agroclimatology Archive) community: A case-insensitive character vector providing community name: “AG”, “RE” or “SB”. See argument details for more.
  pars = "PRECTOTCORR", # (Precipitation Total Corrected) pars: case-insensitive character vector of solar, meteorological or climatology parameters to download. When requesting a single point of x, y coordinates, a maximum of twenty (20) pars can be specified at one time, for “daily”, “monthly” and “climatology” temporal_apis. If the temporal_api is specified as “hourly” only 15 pars can be specified in a single query. See temporal_api for more. These values are checked internally for validity before sending the query to the POWER API.
  lonlat = c(-77.04, 38.90),
  temporal_api = "daily",
  dates = c('2026-10-01', "2026-10-31")
)

library(ggplot2)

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

#kept only to show the format() convention for day of year (doy)
g_rain$doy <- as.numeric(format(big_rain$YYYYMMDD, "%j")) # %j means day of year, %d means day of month 

clim <- aggregate(rained ~ DOY, data = big_rain, FUN = mean)

plot(clim$DOY, clim$rained, type = "l",
     xlab = "Day of year", ylab = "Chance of rain")

n <- nrow(clim)

month_window <- function(i) {
  idx <- ((i - 15):(i + 15) - 1) %% n + 1 
  return(mean(clim$rained[idx]))
}

clim$smooth <- sapply(1:n, function(i) {
  idx <- ((i - 15):(i + 15) - 1) %% n + 1   # wraps around the new year (the plus 1 is not part of the modulo and fixes the integer count back to 1-366)
  mean(clim$rained[idx])
})

plot(clim$DOY, clim$rained, type = "l", col = "grey50",
     xlab = "Day of year", ylab = "Chance of rain")
lines(clim$DOY, clim$smooth, col = "gold", lwd = 3)

target <- as.Date("2026-11-09")
target_doy <- as.numeric(format(target, "%j"))

clim$smooth[clim$DOY == target_doy]

baseline <- function(date) {
  d <- as.numeric(format(as.Date(date), "%j"))
  clim$smooth[clim$DOY == d]
}

baseline("2026-11-09")
baseline("2026-07-04")

big_rain$yesterday <- c(NA, head(big_rain$rained, -1)) # -1 in head takes every value except the last one
# This creates a lagged feature.

mean(big_rain$rained[big_rain$yesterday == TRUE],  na.rm = TRUE) # set up days where it rained yesterday
mean(big_rain$rained[big_rain$yesterday == FALSE], na.rm = TRUE) # set of days where it did not rain yesterday

# concept is called persistence

big_rain$base <- clim$smooth[match(big_rain$DOY, clim$DOY)]

mean(big_rain$base[big_rain$yesterday == TRUE],  na.rm = TRUE)
mean(big_rain$base[big_rain$yesterday == FALSE], na.rm = TRUE)

# The Brier Score

# https://en.wikipedia.org/wiki/Brier_score

brier_season <- mean((big_rain$base - big_rain$rained)^2)

brier_season

p_wet <- mean(big_rain$rained[big_rain$yesterday == TRUE],  na.rm = TRUE)
p_dry <- mean(big_rain$rained[big_rain$yesterday == FALSE], na.rm = TRUE)

big_rain$fc_persist <- ifelse(big_rain$yesterday, p_wet, p_dry)

brier_persist <- mean((big_rain$fc_persist - big_rain$rained)^2, na.rm = TRUE)

brier_persist

fit <- glm(rained ~ base + yesterday, data = big_rain, family = binomial)

big_rain$fc_combo <- predict(fit, newdata = big_rain, type = "response")

brier_combo <- mean((big_rain$fc_combo - big_rain$rained)^2, na.rm = TRUE)

brier_combo

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit2 <- glm(rained ~ base + yesterday, data = train, family = binomial)

test$fc_combo <- predict(fit2, newdata = test, type = "response")

mean((test$fc_combo - test$rained)^2, na.rm = TRUE)

test2 <- test[!is.na(test$fc_combo), ]

test2$bin <- cut(test2$fc_combo, breaks = seq(0, 1, by = 0.1))

calib <- aggregate(cbind(fc_combo, rained) ~ bin, data = test2, FUN = mean)

calib

big_rain$yesterday2 <- c(NA, NA, head(big_rain$rained, -2))

train <- big_rain[big_rain$YEAR <= 2015, ]
test  <- big_rain[big_rain$YEAR >= 2016, ]

fit3 <- glm(rained ~ base + yesterday + yesterday2, data = train, family = binomial)

test$fc_lag2 <- predict(fit3, newdata = test, type = "response")

mean((test$fc_lag2 - test$rained)^2, na.rm = TRUE)

summary(fit3)
