start_date <- "2026-12-01"
end_date <- "2026-12-12"
refdate <- Sys.Date()
season <- "winter"

library(ggplot2); theme_set(theme_bw())
## Okabe-Ito palette minus black and yellow
okabe_ito <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")
options(ggplot2.discrete.colour = okabe_ito)
library(purrr)
library(dplyr)

## https://stackoverflow.com/questions/14483629/how-convert-decimal-to-posix-time
to_time <- \(x) format(as.POSIXct(x*3600, origin="2001-01-01", "GMT"), "%H:%M:%S")

datevec <- seq.Date(as.Date(start_date), as.Date(end_date), by = "1 day")

lonlat <- list(
  Hamilton_ON = c(-79.844, 43.255),
  Somerville_MA = c(-71.1022, 42.388),
  Dover_NH = c(-71.0284,43.3267),
  Newton_MA = c(-71.2053,  42.3612))
tzones <- c(Hamilton_ON = "America/Toronto",
            Somerville_MA = "America/New_York",
            Dover_NH = "America/New_York",
            Newton_MA = "America/New_York")

## local clock time (decimal hours) of a POSIXct time in time zone tz
## (daylight saving time is handled by the tz database)
clock_hours <- function(t, tz) {
    lt <- as.POSIXlt(t, tz = tz)
    lt$hour + lt$min / 60 + lt$sec / 3600
}

## sunrise and sunset (POSIXct) on one local date: times when the sun's altitude
## (oce::sunAngle) crosses -0.833 deg (refraction + solar semidiameter).
## Bracket the crossings on a 5-minute grid, then refine with uniroot().
## (suncalc::getSunlightTimes() is ~75 s off, enough to shift the date
##  of the earliest sunset.)
sun_events <- function(date, lon, lat, tz, h0 = -0.833) {
    t0 <- as.numeric(as.POSIXct(paste(date, "00:00"), tz = tz))
    alt <- function(s) {
        oce::sunAngle(as.POSIXct(s, tz = "UTC"),
                      longitude = lon, latitude = lat)$altitude - h0
    }
    grid <- t0 + seq(0, 86400, by = 300)
    sg <- sign(alt(grid))
    crossing <- function(i) {
        if (length(i) == 0) return(NA_real_)
        uniroot(alt, grid[c(i[1], i[1] + 1)], tol = 0.01)$root
    }
    c(sunrise = crossing(which(diff(sg) > 0)),
      sunset = crossing(which(diff(sg) < 0)))
}

## sunrise/sunset clock times (decimal hours) for one location
clock_sun <- function(date, lon, lat, tz) {
    s <- t(sapply(date, sun_events, lon = lon, lat = lat, tz = tz))
    data.frame(sunrise = clock_hours(as.POSIXct(s[, "sunrise"], tz = "UTC"), tz),
               sunset = clock_hours(as.POSIXct(s[, "sunset"], tz = "UTC"), tz))
}

## compute sunrise/sunset clock times for all locations
dd <- purrr::imap_dfr(lonlat,
                      \(ll, place) data.frame(
                          place = place,
                          date = datevec,
                          clock_sun(datevec, lon = ll[1], lat = ll[2],
                                    tz = tzones[[place]])))

## extreme sunset for each place: earliest in winter, latest in summer
extreme <- if (season == "winter") min else max
dd |>
  mutate(sunrise_time = to_time(sunrise), sunset_time = to_time(sunset)) |>
  filter(sunset == extreme(sunset), .by = place)

sdiff_fun <- function(x, time = "sunset", season = "summer") {
    if ((season == "summer" && time == "sunset")  ||
        (season == "winter" && time == "sunrise"))
        return(max(x) - x)
    ## else
    return(x - min(x))
}

## minutes from the extreme time within each place: 0 at the earliest sunset
## (winter) or latest sunset (summer), and at the latest sunrise (winter) or
## earliest sunrise (summer)
dd2 <- (dd
    |> group_by(place)
    |> mutate(sunset_diff = sdiff_fun(sunset, "sunset", season)*60,
              sunrise_diff = sdiff_fun(sunrise, "sunrise", season)*60)
    |> ungroup()
)
    
                                                 
ggplot(dd2, aes(date, sunset_diff, colour = place)) +
    geom_line(aes(linetype = place)) +
    geom_vline(xintercept = as.Date(refdate), lty = 2) +
    labs(y = "sunset diff (minutes)")
ggsave("analemma.png", width = 5, height = 5)

