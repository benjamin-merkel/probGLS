# Solar geometry ---------------------------------------------------------------
#
# probGLS needs three astronomical calculations:
#
#   solar_position()     where the sun is at a given time
#   threshold_estimate() the location at which a given sunrise and sunset occur
#   twilight_time()      the time of sunrise or sunset at a given location
#
# They follow the NOAA solar calculator (https://gml.noaa.gov/grad/solcalc/) and
# give the same numbers as solar(), thresholdEstimate() and twilight() of the
# SGAT package (S. Wotherspoon, M. Sumner, S. Lisovski); GeoLight contains the
# same calculations (solar, twilight and coord). They are kept inside probGLS
# so that SGAT (and with it the packages 'sp' and 'raster') is no longer needed.
#
# All angles are in degrees unless a name says otherwise. All times are either
# POSIXct or seconds since 1970-01-01 00:00 UTC.

DEGREES_TO_RADIANS <- pi / 180


#' Position of the sun at given times
#'
#' @param time POSIXct times, or seconds since 1970-01-01 00:00 UTC
#' @return A list with one value per time:
#'   \item{solar_time}{solar time at longitude 0, as an angle in degrees (360 degrees = 24 hours)}
#'   \item{equation_of_time}{equation of time in minutes}
#'   \item{sin_declination, cos_declination}{sine and cosine of the solar declination}
#' @noRd
solar_position <- function(time) {
  rad <- DEGREES_TO_RADIANS

  # time as Julian day and as Julian centuries since the year 2000
  julian_day     <- as.numeric(time) / 86400 + 2440587.5
  julian_century <- (julian_day - 2451545) / 36525
  jc             <- julian_century

  # geometric mean longitude and mean anomaly of the sun (degrees)
  mean_longitude <- (280.46646 + jc * (36000.76983 + 0.0003032 * jc)) %% 360
  mean_anomaly   <- 357.52911 + jc * (35999.05029 - 0.0001537 * jc)

  # eccentricity of the earth's orbit
  eccentricity <- 0.016708634 - jc * (0.000042037 + 0.0000001267 * jc)

  # true and apparent longitude of the sun (degrees)
  equation_of_centre <- sin(rad * mean_anomaly) * (1.914602 - jc * (0.004817 + 0.000014 * jc)) +
    sin(rad * 2 * mean_anomaly) * (0.019993 - 0.000101 * jc) +
    sin(rad * 3 * mean_anomaly) * 0.000289
  true_longitude     <- mean_longitude + equation_of_centre
  omega              <- 125.04 - 1934.136 * jc
  apparent_longitude <- true_longitude - 0.00569 - 0.00478 * sin(rad * omega)

  # obliquity of the ecliptic, i.e. the tilt of the earth's axis (degrees)
  arc_seconds    <- 21.448 - jc * (46.815 + jc * (0.00059 - jc * 0.001813))
  mean_obliquity <- 23 + (26 + (arc_seconds / 60)) / 60
  obliquity      <- mean_obliquity + 0.00256 * cos(rad * omega)

  # equation of time: difference between sundial time and clock time (minutes)
  y <- tan(rad * obliquity / 2)^2
  equation_of_time <- 4 / rad * (y * sin(rad * 2 * mean_longitude) -
                                   2 * eccentricity * sin(rad * mean_anomaly) +
                                   4 * eccentricity * y * sin(rad * mean_anomaly) * cos(rad * 2 * mean_longitude) -
                                   0.5 * y^2 * sin(rad * 4 * mean_longitude) -
                                   1.25 * eccentricity^2 * sin(rad * 2 * mean_anomaly))

  # declination: latitude at which the sun is directly overhead (radians)
  declination <- asin(sin(rad * obliquity) * sin(rad * apparent_longitude))

  # solar time at longitude 0: minutes since midnight plus the equation of time,
  # converted to degrees (4 minutes of time = 1 degree)
  minutes_since_midnight <- (julian_day - 0.5) %% 1 * 1440
  solar_time             <- (minutes_since_midnight + equation_of_time) / 4

  list(solar_time       = solar_time,
       equation_of_time = equation_of_time,
       sin_declination  = sin(declination),
       cos_declination  = cos(declination))
}


#' Location from the times of one sunrise and one sunset (threshold method)
#'
#' Longitude follows from the time of local noon (or midnight), which lies half
#' way between the two twilights. Latitude follows from the length of the day
#' (or night); it is calculated once from the sunrise and once from the sunset
#' and the two values are averaged.
#'
#' Close to the equinoxes day length is nearly the same at all latitudes, so
#' latitude cannot be estimated. Latitude is returned as NA where the absolute
#' sine of the solar declination is not larger than \code{tol}.
#'
#' @param sunrise,sunset POSIXct times, or seconds since 1970-01-01 00:00 UTC
#' @param zenith solar zenith angle that defines twilight (90 - sun elevation
#'   angle), one value or one per twilight pair
#' @param tol tolerance on the sine of the solar declination
#' @return A matrix with the columns \code{lon} (-180 to 180) and \code{lat}.
#' @noRd
threshold_estimate <- function(sunrise, sunset, zenith, tol = 0) {
  sun_at_rise <- solar_position(sunrise)
  sun_at_set  <- solar_position(sunset)
  cos_zenith  <- cos(DEGREES_TO_RADIANS * zenith)

  # longitude at which the middle between sunrise and sunset is local noon
  lon <- -(sun_at_rise$solar_time + sun_at_set$solar_time +
             ifelse(sun_at_rise$solar_time < sun_at_set$solar_time, 360, 0)) / 2
  lon <- (lon + 180) %% 360 - 180

  lat_from_rise <- latitude_from_twilight(sun_at_rise, lon, cos_zenith, tol)
  lat_from_set  <- latitude_from_twilight(sun_at_set,  lon, cos_zenith, tol)

  # average of the two estimates; if only one exists use that one
  lat <- rowMeans(cbind(lat_from_rise, lat_from_set), na.rm = TRUE)
  lat[is.nan(lat)] <- NA

  cbind(lon = lon, lat = lat)
}


#' Latitude at which the sun has a given zenith angle
#'
#' Solves  cos(zenith) = sin(lat) * a + cos(lat) * b  for the latitude, with
#' a = sin(declination) and b = cos(declination) * cos(hour angle).
#'
#' @param sun output of \code{solar_position} for the twilight times
#' @param lon longitude of the observer
#' @param cos_zenith cosine of the zenith angle that defines twilight
#' @param tol tolerance on the sine of the solar declination
#' @return latitudes; NA where latitude cannot be determined
#' @noRd
latitude_from_twilight <- function(sun, lon, cos_zenith, tol) {
  rad        <- DEGREES_TO_RADIANS
  hour_angle <- sun$solar_time + lon - 180

  a <- sun$sin_declination
  b <- sun$cos_declination * cos(rad * hour_angle)

  # sqrt() and asin() return NaN where no latitude fits these twilight times
  sin_lat <- suppressWarnings((a * cos_zenith - sign(a) * b * sqrt(a^2 + b^2 - cos_zenith^2)) / (a^2 + b^2))
  lat     <- suppressWarnings(asin(sin_lat) / rad)

  lat[!(abs(a) > tol)] <- NA
  lat
}


#' Time of sunrise or sunset at given locations
#'
#' Starts from 6 am (sunrise) or 6 pm (sunset) local time and refines this
#' estimate \code{iterations} times.
#'
#' @param time POSIXct (UTC) times; only their date is used
#' @param lon,lat location of the observer
#' @param rise TRUE to calculate sunrise, FALSE to calculate sunset
#' @param zenith solar zenith angle that defines twilight
#' @param iterations number of refinements of the first estimate
#' @return POSIXct times (UTC) of the twilight on the dates of \code{time}; NA
#'   where the sun does not reach the zenith angle on that date
#' @noRd
twilight_time <- function(time, lon, lat, rise, zenith = 96, iterations = 3) {
  rad      <- DEGREES_TO_RADIANS
  midnight <- floor(as.numeric(time) / 86400) * 86400
  lon      <- (lon + 180) %% 360 - 180

  # first guess: 6 am or 6 pm local time (240 seconds of time per degree longitude)
  twilight <- midnight + 240 * (ifelse(rise, 90, 270) - lon)

  for (i in seq_len(iterations)) {
    sun            <- solar_position(twilight)
    sun$solar_time <- sun$solar_time %% 360

    # hour angle of the sun when it is at the requested zenith angle
    cos_hour_angle <- (cos(rad * zenith) - sin(rad * lat) * sun$sin_declination) /
      (cos(rad * lat) * sun$cos_declination)
    hour_angle     <- suppressWarnings(acos(cos_hour_angle) / rad)
    
    # the sun is east of the meridian at sunrise (360 - angle) and west of it at sunset (angle)
    hour_angle     <- ifelse(rise, 360, 0) + ifelse(rise, -1, 1) * hour_angle

    # solar time of the twilight, taken on the same day as the current estimate
    solar_time <- (hour_angle + 180 - lon) %% 360
    solar_time <- (solar_time - sun$solar_time + 180) %% 360 - 180 + sun$solar_time

    twilight <- midnight + 60 * (4 * solar_time - sun$equation_of_time)
  }

  as.POSIXct(twilight, origin = "1970-01-01", tz = "UTC")
}
