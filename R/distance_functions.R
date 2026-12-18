# Great circle distances ------------------------------------------------------
#
# Distances between points given as longitude and latitude in degrees. Both
# functions are vectorised: they work on whole vectors at once, which is what
# makes them fast. They replace sp::spDists() and sf::st_distance().
#
#   distance_ellipsoid()  distance on the WGS84 ellipsoid
#   distance_sphere()     distance on a sphere
#   distance_matrix()     distances between all pairs of two sets of points


#' Great circle distance on the WGS84 ellipsoid
#'
#' Formula of Meeus (1991, Astronomical Algorithms, chapter 10), also known as
#' the Andoyer-Lambert approximation: the distance on a sphere plus a
#' correction for the flattening of the earth. This is the formula used by
#' \code{sp::spDists(longlat = TRUE)} and gives the same distances (they
#' differ by less than a thousandth of a millimetre).
#'
#' @param lon1,lat1 first set of points (degrees)
#' @param lon2,lat2 second set of points (degrees), same length or length 1
#' @return distances in metres
#' @noRd
distance_ellipsoid <- function(lon1, lat1, lon2, lat2) {
  equatorial_radius <- 6378137            # WGS84, in metres
  flattening        <- 1 / 298.257223563  # WGS84
  rad               <- pi / 180

  mean_lat      <- (lat1 * rad + lat2 * rad) / 2
  half_lat_diff <- (lat1 * rad - lat2 * rad) / 2
  half_lon_diff <- (lon1 * rad - lon2 * rad) / 2

  # squared sines and cosines of these three angles
  # (cos^2 = 1 - sin^2 saves half of the trigonometric calculations)
  sin2_mean_lat <- sin(mean_lat)^2
  cos2_mean_lat <- 1 - sin2_mean_lat
  sin2_lat_diff <- sin(half_lat_diff)^2
  cos2_lat_diff <- 1 - sin2_lat_diff
  sin2_lon_diff <- sin(half_lon_diff)^2
  cos2_lon_diff <- 1 - sin2_lon_diff

  # s and c are sin^2 and cos^2 of half the angle between the two points
  s <- sin2_lat_diff * cos2_lon_diff + cos2_mean_lat * sin2_lon_diff
  c <- cos2_lat_diff * cos2_lon_diff + sin2_mean_lat * sin2_lon_diff

  half_angle <- atan(sqrt(s / c))
  r          <- sqrt(s * c) / half_angle

  # distance on a sphere, corrected for the flattening of the earth
  distance_on_sphere <- 2 * half_angle * equatorial_radius
  correction_1       <- (3 * r - 1) / (2 * c)
  correction_2       <- (3 * r + 1) / (2 * s)
  distance <- distance_on_sphere * (1 + flattening * correction_1 * sin2_mean_lat * cos2_lat_diff -
                                      flattening * correction_2 * cos2_mean_lat * sin2_lat_diff)

  # two identical points: the formula divides zero by zero, the distance is 0
  distance[which(s == 0)] <- 0

  distance
}


#' Great circle distance on a sphere
#'
#' Haversine formula on a sphere with a radius of 6371.01 km. This is the
#' radius used by the s2 library, so the distances are the same as those of
#' \code{sf::st_distance()} for longitude/latitude points.
#'
#' @inheritParams distance_ellipsoid
#' @return distances in metres
#' @noRd
distance_sphere <- function(lon1, lat1, lon2, lat2) {
  earth_radius <- 6371010  # metres
  rad          <- pi / 180

  half_lat_diff <- (lat2 - lat1) / 2 * rad
  half_lon_diff <- (lon2 - lon1) / 2 * rad

  # h is sin^2 of half the angle between the two points
  h <- sin(half_lat_diff)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(half_lon_diff)^2

  2 * earth_radius * asin(pmin(1, sqrt(h)))
}


#' Distances between all pairs of two sets of points
#'
#' @param lon_from,lat_from first set of points (degrees)
#' @param lon_to,lat_to second set of points (degrees)
#' @param method "ellipsoid" or "spherical"
#' @return A matrix of distances in metres with one row for each 'from' point
#'   and one column for each 'to' point.
#' @noRd
distance_matrix <- function(lon_from, lat_from, lon_to, lat_to, method = "ellipsoid") {
  n_from <- length(lon_from)
  n_to   <- length(lon_to)

  distance_function <- switch(method,
                              ellipsoid = distance_ellipsoid,
                              spherical = distance_sphere,
                              stop("distance.method must be 'ellipsoid' or 'spherical'", call. = FALSE))

  # line up every 'from' point with every 'to' point and calculate all
  # distances in one go
  distances <- distance_function(rep(lon_from, times = n_to), rep(lat_from, times = n_to),
                                 rep(lon_to,   each  = n_from), rep(lat_to,   each  = n_from))

  matrix(distances, nrow = n_from, ncol = n_to)
}
