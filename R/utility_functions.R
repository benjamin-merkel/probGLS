# Internal helper functions of prob_algorithm ---------------------------------
#
#   weight_speed()   weight of a particle given the speed needed to reach it
#   weight_sst()     weight of a particle given satellite SST and tag temperature
#   weight_ice()     weight of a particle given sea ice concentration
#   prepare_wet_dry(), proportion_dry()   proportion of time the logger was dry


#' Internal function to calculate the weight of each particle given the animals speed
#'
#' The weight is 1 up to the optimal speed, decreases with the shape of a normal
#' distribution above the optimal speed and is 0 above the maximum speed.
#' Optimal speed, its standard deviation and maximum speed are a mix of the
#' values for a dry and for a wet logger, depending on the proportion of time
#' the logger was dry.
#' @param speed matrix of speeds in m/s with one row for each particle and one column for each iteration
#' @param prob.dry proportion of time dry, one value for each iteration (column of \code{speed})
#' @param speed.dry speed.dry given to prob_algorithm
#' @param speed.wet speed.wet given to prob_algorithm
#' @return A matrix of weights between 0 and 1 with the same dimensions as \code{speed}
#' @noRd


weight_speed <- function(speed, prob.dry, speed.dry, speed.wet) {
  
  # one value for each iteration: mix of the dry and the wet speed settings
  optimal.speed <- speed.dry[1] * prob.dry + speed.wet[1] * (1 - prob.dry)
  speed.sd      <- speed.dry[2] * prob.dry + speed.wet[2] * (1 - prob.dry)
  max.speed     <- speed.dry[3] * prob.dry + speed.wet[3] * (1 - prob.dry)
  highest       <- dnorm(optimal.speed, mean = optimal.speed, sd = speed.sd)
  
  # repeat them for each particle so that they line up with the speed matrix
  n.particles   <- nrow(speed)
  optimal.speed <- rep(optimal.speed, each = n.particles)
  speed.sd      <- rep(speed.sd,      each = n.particles)
  max.speed     <- rep(max.speed,     each = n.particles)
  highest       <- rep(highest,       each = n.particles)
  
  # normal distribution scaled to 1 at the optimal speed
  w <- dnorm(speed, mean = optimal.speed, sd = speed.sd) / highest
  
  w[speed <= optimal.speed] <- 1
  w[speed >  max.speed]     <- 0
  w[speed <  0]             <- 0
  
  return(w)
}


#' Internal function to calculate the weight of each particle given SST and tag temperature
#'
#' The weight follows a normal distribution around a difference of 0 between
#' satellite SST and tag temperature. Its standard deviation is sst.sd plus the
#' error of the satellite SST at the particle. Weights are scaled so that 1 is
#' the highest weight possible in this particle cloud.
#' @param sst.diff satellite SST minus tag temperature, one value for each particle
#' @param sat.sst.err error of the satellite SST, one value for each particle
#' @param sst.sd sst.sd given to prob_algorithm
#' @param max.sst.diff max.sst.diff given to prob_algorithm
#' @return A vector of weights between 0 and 1 (NA if SST or tag temperature is missing)
#' @noRd


weight_sst <- function(sst.diff, sat.sst.err, sst.sd, max.sst.diff) {

  if(length(sst.diff) == 0) return(numeric(0))

  total.sd <- sst.sd + sat.sst.err

  w <- dnorm(sst.diff, mean = 0, sd = total.sd) / max(dnorm(0, mean = 0, sd = total.sd), na.rm = TRUE)

  w[sst.diff >  max.sst.diff] <- 0
  w[sst.diff < -max.sst.diff] <- 0

  return(w)
}


#' Internal function to calculate the weight of each particle given sea ice concentration
#'
#' @param sat.ice sea ice concentration, one value for each particle
#' @param ice.conc.cutoff ice.conc.cutoff given to prob_algorithm
#' @return A vector of weights: 0 if there is more ice than the cutoff, otherwise 1
#' @noRd


weight_ice <- function(sat.ice, ice.conc.cutoff) {

  w <- rep(1, length(sat.ice))
  w[sat.ice > ice.conc.cutoff] <- 0

  return(w)
}


#' Internal function to prepare wet dry data for fast look up
#'
#' Sorts the wet dry data by time and adds up the wet counts cumulatively. The
#' sum of all wet counts in any time period is then just the difference between
#' two values of this running total (see \code{proportion_dry}).
#' @param act act data.frame given to prob_algorithm (columns dtime and wetdry), or NULL
#' @return NULL if \code{act} is NULL, otherwise a list with \code{time} (sorted, in seconds since 1970) and \code{wet.total} (running total of wetdry; its first value is 0, i.e. before the first record)
#' @noRd


prepare_wet_dry <- function(act) {

  if(is.null(act)) return(NULL)

  act <- data.frame(time = as.numeric(as.POSIXct(act$dtime, tz = "UTC")), wetdry = as.numeric(act$wetdry))
  act <- act[!is.na(act$time) & !is.na(act$wetdry),]
  act <- act[order(act$time),]

  list(time = act$time, wet.total = c(0, cumsum(act$wetdry)))
}


#' Internal function to calculate the proportion of time dry
#'
#' Proportion of time between two time points a logger was registered as being dry.
#' @param wet.dry output of \code{prepare_wet_dry}; NULL if no wet dry data is available (the logger is then assumed to be always dry)
#' @param time.from start of each period in seconds since 1970 (one value for each iteration)
#' @param time.to end of the period in seconds since 1970 (one value)
#' @param wetdry.resolution sampling rate of conductivity switch in sec as given to prob_algorithm
#' @return A vector with the proportion of time dry (between 0 and 1) for each period
#' @noRd


proportion_dry <- function(wet.dry, time.from, time.to, wetdry.resolution) {

  if(is.null(wet.dry)) return(rep(1, length(time.from)))

  # number of wet dry records before the start and up to the end of each period
  n.before.start <- findInterval(time.from, wet.dry$time, left.open = TRUE)
  n.until.end    <- findInterval(time.to,   wet.dry$time)

  # sum of all wet counts recorded within each period
  wet.count <- wet.dry$wet.total[n.until.end + 1] - wet.dry$wet.total[n.before.start + 1]
  wet.count[time.from > time.to] <- 0

  time.wet  <- wet.count * wetdry.resolution
  time.span <- abs(time.from - time.to)

  prob.dry  <- 1 - time.wet / time.span
  prob.dry  <- pmin(pmax(prob.dry, 0), 1)

  return(prob.dry)
}
