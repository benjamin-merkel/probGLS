# The five steps of prob_algorithm ----------------------------------------------
#
#   step 1  prepare_twilights()   select and correct the twilight pairs
#   step 2  simulate_particles()  cloud of possible locations for each twilight pair
#   step 3  add_land_mask()       classify particles as on land or at sea (land mask from get_land_mask())
#   step 4  build_tracks()        build tracks by picking one particle from each cloud
#   step 5  summarise_tracks()    geographic median of the picked particles
#
# Words used throughout:
#   twilight pair  two consecutive twilights (tFirst, tSecond), i.e. one day or one night
#   particle       one possible location of the animal for one twilight pair
#   cloud / step   all particles of one twilight pair; clouds are numbered in time order
#   iteration      one of the iteration.number tracks that are built side by side


# step 1 -------------------------------------------------------------------------

#' Internal function to select and correct twilight pairs
#'
#' Keeps the twilight pairs recorded between tagging and retrieval, removes
#' outliers with a loess filter (optional, see R/loess_filter.R) and compensates for
#' east west movement (optional).
#' @param trn trn data.frame given to prob_algorithm
#' @param tagging.time,retrieval.time start and end of the deployment in seconds since 1970-01-01 UTC
#' @param loess.quartile,east.west.comp as given to prob_algorithm
#' @return A data.frame with one row for each twilight pair and the columns tFirst, tSecond, type, dtime, doy, jday, year and month
#' @noRd


prepare_twilights <- function(trn, tagging.time, retrieval.time, loess.quartile, east.west.comp){

  trn$tFirst  <- as.POSIXct(trn$tFirst)
  trn$tSecond <- as.POSIXct(trn$tSecond)

  # date and time of a twilight pair is the middle between tFirst and tSecond
  trn$dtime   <- trn$tFirst + as.numeric(difftime(trn$tSecond, trn$tFirst, units = "secs")) / 2
  trn$doy     <- as.numeric(format(trn$dtime, "%j"))
  trn$month   <- as.numeric(format(trn$dtime, "%m"))
  trn$year    <- as.numeric(format(trn$dtime, "%Y"))
  trn$jday    <- as.numeric(julian(trn$dtime))   # days since 1970-01-01

  # from here on all times are shown in UTC
  attr(trn$tFirst,  "tzone") <- "UTC"
  attr(trn$tSecond, "tzone") <- "UTC"
  attr(trn$dtime,   "tzone") <- "UTC"

  # remove twilight pairs outside the deployment
  in.deployment <- as.numeric(trn$tFirst) >= tagging.time & as.numeric(trn$tSecond) <= retrieval.time
  trn           <- trn[which(in.deployment),]
  if(nrow(trn) == 0) stop('no data points in trn file between selected tagging and retrieval date', call. = FALSE)

  # remove all twilight outliers
  if(!is.null(loess.quartile)){
    no.outlier <- loess_filter(trn, k = loess.quartile, plot = TRUE)
    trn        <- trn[which(no.outlier),]
  }

  if(east.west.comp) trn <- compensate_east_west_movement(trn)

  trn[,c("tFirst", "tSecond", "type", "dtime", "doy", "jday", "year", "month")]
}


#' Internal function for the east west movement compensation
#'
#' Movement to the west makes a day (or night) longer than it is at a fixed
#' place and movement to the east makes it shorter, which biases the latitude
#' estimate. As a correction (Biotrack manual v11, page 31pp.) tFirst and
#' tSecond are moved towards each other (movement west) or apart (movement
#' east) by the time that corresponds to the change in longitude during half
#' this day or night. How fast longitude changes is taken from the previous and
#' this twilight pair.
#' @param trn data.frame of twilight pairs in time order
#' @return \code{trn} with corrected tFirst and tSecond
#' @noRd


compensate_east_west_movement <- function(trn){

  # longitude of each twilight pair (does not depend on the sun elevation angle)
  sunrise  <- ifelse(trn$type == 1, trn$tFirst, trn$tSecond)
  sunset   <- ifelse(trn$type == 1, trn$tSecond, trn$tFirst)
  lon      <- threshold_estimate(sunrise, sunset, zenith = 96)[,"lon"]

  # change in longitude (degrees to the west) and in time (sec) since the previous twilight pair
  previous    <- c(NA, seq_len(nrow(trn) - 1))
  lon.change  <- lon[previous] - lon
  time.change <- as.numeric(trn$dtime) - as.numeric(trn$dtime)[previous]

  # change in longitude during half this day or night, in hours (15 degrees = 1 hour)
  duration    <- abs(as.numeric(difftime(trn$tSecond, trn$tFirst, units = "secs")))
  shift.hours <- (lon.change / time.change) * (duration / 15) / 2

  # no correction for the first twilight pair, as there is no previous one
  shift.sec   <- shift.hours * 3600
  shift.sec[!is.finite(shift.sec)] <- 0

  trn$tFirst  <- trn$tFirst  + shift.sec
  trn$tSecond <- trn$tSecond - shift.sec

  return(trn)
}


# step 2 -------------------------------------------------------------------------

#' Internal function to calculate a cloud of particles for each twilight pair
#'
#' Each twilight pair is copied \code{particle.number} times. Each copy
#' (particle) gets its own random sun elevation angle and random twilight
#' errors, and from these a location with the threshold method. Particles
#' outside the boundary box are removed.
#' @param twilights output of \code{prepare_twilights}
#' @param particle.number,range.solar,sunrise.sd,sunset.sd,tol,boundary.box as given to prob_algorithm
#' @return A data.frame with one row for each particle. Columns added to those of \code{twilights}: step (number of the twilight pair in time order), solar.angle, tFirst.err, tSecond.err, lon and lat. tFirst and tSecond include the random errors.
#' @noRd


simulate_particles <- function(twilights, particle.number, range.solar, sunrise.sd, sunset.sd, tol, boundary.box){

  # number the twilight pairs in time order
  twilights      <- twilights[!duplicated(twilights[,c("tFirst", "tSecond", "type")]),]
  time.order     <- order(twilights$tFirst, twilights$tSecond, twilights$type)
  twilights$step[time.order] <- seq_len(nrow(twilights))

  # copy each twilight pair particle.number times
  particles      <- twilights[rep(seq_len(nrow(twilights)), times = particle.number),]
  rownames(particles) <- NULL
  n              <- nrow(particles)

  # random sun elevation angle for each particle
  solar.angle.steps     <- seq(range.solar[1], range.solar[2], 0.01)
  particles$solar.angle <- sample_values(solar.angle.steps, n)

  # random twilight error for each particle (in sec), drawn from the log-normal
  # distributions described by sunrise.sd and sunset.sd (see twilight_error_estimation):
  # sunrises are mostly moved to a later time and sunsets mostly to an earlier time.
  # type 1 = day (sunrise followed by sunset), type 2 = night (sunset followed by sunrise)
  sunrise.error <- function(n)  60 * (rlnorm(n, meanlog = sunrise.sd[1], sdlog = sunrise.sd[2]) + sunrise.sd[3])
  sunset.error  <- function(n) -60 * (rlnorm(n, meanlog = sunset.sd[1],  sdlog = sunset.sd[2])  + sunset.sd[3])
  day           <- which(particles$type == 1)
  night         <- which(particles$type == 2)

  particles$tFirst.err         <- NA_real_
  particles$tSecond.err        <- NA_real_
  particles$tFirst.err [day]   <- sunrise.error(length(day))
  particles$tSecond.err[day]   <- sunset.error (length(day))
  particles$tFirst.err [night] <- sunset.error (length(night))
  particles$tSecond.err[night] <- sunrise.error(length(night))

  particles$tFirst  <- particles$tFirst  + particles$tFirst.err
  particles$tSecond <- particles$tSecond + particles$tSecond.err

  # calculate coordinates out of twilight times and sun elevation angle
  position      <- threshold_estimate(sunrise = ifelse(particles$type == 1, particles$tFirst, particles$tSecond),
                                      sunset  = ifelse(particles$type == 1, particles$tSecond, particles$tFirst),
                                      zenith  = 90 - particles$solar.angle,
                                      tol     = tol)
  particles$lon <- position[,"lon"]
  particles$lat <- position[,"lat"]

  # around the equinoxes latitude cannot be estimated from light: these
  # particles get a random latitude inside the boundary box and no sun elevation angle
  no.latitude   <- which(is.na(particles$lat))
  particles$solar.angle[no.latitude] <- NA
  particles$lat[no.latitude]         <- sample_values(seq(boundary.box[3], boundary.box[4], by = 0.0001), length(no.latitude))

  # remove all particles outside the boundary box
  # (min lon > max lon means that the box crosses the 180th meridian)
  if(boundary.box[1] > boundary.box[2]){
    inside.lon <- particles$lon > boundary.box[1] | particles$lon < boundary.box[2]
  } else {
    inside.lon <- particles$lon > boundary.box[1] & particles$lon < boundary.box[2]
  }
  inside.lat   <- particles$lat > boundary.box[3] & particles$lat < boundary.box[4]
  particles    <- particles[which(inside.lon & inside.lat),]

  # remove all clouds with less than 1/5 of their particles left
  cloud.size   <- table(particles$step)
  large.clouds <- as.numeric(names(cloud.size)[cloud.size >= particle.number / 5])
  particles    <- particles[particles$step %in% large.clouds,]

  if(nrow(particles) == 0) stop("No data points inside boundary box. increase boundary box", call. = FALSE)

  return(particles)
}


#' Internal function to draw random values from a vector (with replacement)
#'
#' Same as \code{sample(x, size, replace = TRUE)}, but also works as expected if \code{x} has only one value.
#' @noRd


sample_values <- function(x, size) x[sample.int(length(x), size, replace = TRUE)]


# step 3 -------------------------------------------------------------------------

#' Internal function to classify particles as on land or at sea
#'
#' Adds the columns landmask (1 = sea, 0 = land, from the NOAA OISST V2 land
#' mask; enclosed seas can be classified as land) and weight_land (1 = particle
#' is in the habitat of the animal, 0 = it is not). The habitat is the sea if
#' \code{land.mask} is TRUE and the land if it is FALSE. A particle with a
#' weight_land of 0 cannot be chosen in \code{build_tracks}. Clouds with less
#' than 10 percent of all particles in the habitat are removed.
#' @param particles output of \code{simulate_particles}
#' @param land.mask,particle.number,med.sea,black.sea,baltic.sea,caspian.sea as given to prob_algorithm
#' @param landmask.file land mask file name with path, or the land mask in memory (output of \code{load_landmask_online})
#' @return \code{particles} with the additional columns landmask and weight_land
#' @noRd


add_land_mask <- function(particles, land.mask, landmask.file, particle.number,
                          med.sea, black.sea, baltic.sea, caspian.sea){

  # no land mask used
  if(is.null(land.mask)){
    particles$landmask    <- NA_real_
    particles$weight_land <- 1
    return(particles)
  }

  lon <- particles$lon
  lat <- particles$lat
  # land mask from the file, or from the grid in memory (NOAA.OI.online)
  if(is.list(landmask.file)) particles$landmask <- as.numeric(grid_values_at(landmask.file, lon, lat))
  else                       particles$landmask <- as.numeric(load_landmask(FILE_NAME = landmask.file, LONS = lon, LATS = lat))

  # classify enclosed seas as land
  if(baltic.sea)  particles$landmask[lon >  14 & lon <  33.5 & lat > 51.4 & lat < 66.2] <- 0
  if(med.sea){
    particles$landmask[lon >  -5 & lon <=  0 & lat > 30 & lat < 42] <- 0
    particles$landmask[lon >=  0 & lon <= 27 & lat > 30 & lat < 48] <- 0
    particles$landmask[lon >= 27 & lon <  40 & lat > 30 & lat < 40] <- 0
  }
  if(black.sea)   particles$landmask[lon >  27 & lon <  45 & lat > 40 & lat < 48] <- 0
  if(caspian.sea) particles$landmask[lon >  45 & lon <  62 & lat > 35 & lat < 48] <- 0

  # habitat of the animal: sea if land.mask is TRUE, land if land.mask is FALSE
  if(land.mask) in.habitat <- particles$landmask == 1 else in.habitat <- particles$landmask == 0

  # remove all clouds with less than 10 % of their particles in the habitat
  habitat.size <- table(particles$step[which(in.habitat)])
  large.clouds <- as.numeric(names(habitat.size)[habitat.size >= particle.number * 0.1])
  keep         <- particles$step %in% large.clouds

  particles             <- particles[keep,]
  particles$weight_land <- as.numeric(in.habitat[keep] %in% TRUE)

  return(particles)
}


#' Internal function to get the NOAA OISST V2 land mask from the chosen source
#'
#' The land mask can come from four places:
#' \enumerate{
#'   \item it is not needed (\code{land.mask = NULL})
#'   \item "online":  it is read from the NOAA server into memory, as the other NOAA data with \code{NOAA.OI.online}
#'   \item "folder":  it is a file in the folder with the NOAA data, downloaded from NOAA if it is not there yet
#'   \item "package": it is the file that comes with probGLS
#' }
#' @param land.mask,NOAA.OI.location as given to prob_algorithm
#' @param land.mask.source "online", "folder" or "package"
#' @return NULL (no land mask), the land mask file name with path, or the land mask in memory ("online");
#'   \code{add_land_mask} takes all three
#' @noRd


get_land_mask <- function(land.mask, land.mask.source, NOAA.OI.location){

  # 1. no land mask used
  if(is.null(land.mask)) return(NULL)

  # 4. the file that comes with probGLS
  if(land.mask.source == "package"){
    message("land mask: the file that comes with probGLS is used (it is not updated when NOAA changes its data)")
    return(find_packaged_landmask())
  }

  # 2. and 3. need the NOAA server or the folder: if they fail, say what can be done instead
  tryCatch({
    if(land.mask.source == "online") load_landmask_online()                  # 2. read into memory
    else                             find_landmask_file(NOAA.OI.location)    # 3. file in the folder
  }, error = function(e){
    stop(conditionMessage(e), "\nThe land mask that comes with probGLS can be used instead: land.mask.source = \"package\"", call. = FALSE)
  })
}


#' Internal function to find the NOAA OISST V2 land mask file in the folder with the NOAA data
#'
#' Looks for 'lsmask.oisst.nc' (or the older name 'lsmask.oisst.v2.nc') in the
#' folder with the environmental data and its subfolders. If there is none the
#' file is downloaded from NOAA into this folder.
#' @param NOAA.OI.location as given to prob_algorithm
#' @return land mask file name with path
#' @noRd


find_landmask_file <- function(NOAA.OI.location){

  found <- list.files(path = NOAA.OI.location, pattern = "lsmask\\.oisst(\\.v2)?\\.nc", recursive = TRUE, full.names = TRUE)
  if(length(found) > 0) return(found[1])

  if(!dir.exists(NOAA.OI.location)) stop("the folder NOAA.OI.location does not exist: ", NOAA.OI.location, call. = FALSE)

  landmask.file <- file.path(NOAA.OI.location, "lsmask.oisst.nc")
  cat('\r', 'no land mask file found - file will be downloaded from noaa.gov')
  # a failed download must not leave a broken file behind: it would be found in the next run
  tryCatch(download_with_retry(paste0(NOAA_FILE_SERVER, "lsmask.oisst.nc"), landmask.file),
           error = function(e){ unlink(landmask.file); stop(e) })

  return(landmask.file)
}


#' Internal function to find the NOAA OISST V2 land mask file that comes with probGLS
#'
#' @return land mask file name with path
#' @noRd


find_packaged_landmask <- function(){

  # the file is in the folder 'data' of the package ('extdata' is also looked at)
  for(folder in c("data", "extdata")){
    landmask.file <- system.file(folder, "lsmask.oisst.nc", package = "probGLS")
    if(landmask.file != "") return(landmask.file)
  }
  stop("the land mask file 'lsmask.oisst.nc' was not found in the installed probGLS package. ",
       "Use land.mask.source = \"online\" or \"folder\" instead", call. = FALSE)
}


#' Internal function to build tracks through the particle clouds
#'
#' \code{iteration.number} tracks are built side by side. All tracks start at
#' the same place and time. The clouds are worked through in time order (or in
#' reverse order if \code{backward}). For each cloud and each track every
#' particle gets a weight: how likely is it that the animal moved from the last
#' position of this track to this particle (speed), and that it was at this
#' particle at all (SST, sea ice, land mask)? One particle is then picked at
#' random for each track, with the weights as probabilities, and becomes the
#' new last position of the track. If no particle is possible (all weights are
#' 0) the track stays where it is and waits for the next cloud.
#' @param particles data.frame of all particles, sorted by dtime
#' @param iteration.number number of tracks
#' @param start.lon,start.lat,start.time start of all tracks (time in seconds since 1970-01-01 UTC)
#' @param tagging.time time of tagging in seconds since 1970-01-01 UTC
#' @param backward,act,wetdry.resolution,sensor,speed.dry,speed.wet,sst.sd,max.sst.diff,ice.conc.cutoff,land.mask,distance.method,NOAA.OI.location,NOAA.OI.online as given to prob_algorithm
#' @return A data.frame with one row for each picked particle: all columns of \code{particles} plus the iteration (track) it belongs to and how it was weighted
#' @noRd


build_tracks <- function(particles, iteration.number, start.lon, start.lat, start.time, tagging.time,
                         backward, act, wetdry.resolution, sensor, speed.dry, speed.wet,
                         sst.sd, max.sst.diff, ice.conc.cutoff, land.mask, distance.method, NOAA.OI.location,
                         NOAA.OI.online = FALSE){

  # rows of 'particles' that belong to each cloud, in the order the clouds are worked through
  cloud.rows <- split(seq_len(nrow(particles)), particles$step)
  if(backward) cloud.rows <- rev(cloud.rows)

  # times as plain numbers (seconds since 1970-01-01 UTC) are faster to work with
  particle.time    <- as.numeric(particles$dtime)
  particle.tFirst  <- as.numeric(particles$tFirst)
  particle.tSecond <- as.numeric(particles$tSecond)

  wet.dry    <- prepare_wet_dry(act)
  sensor.day <- if(is.null(sensor)) NULL else as.numeric(julian(sensor$date))

  # last position of each track: all tracks start at the same place and time
  last.lon    <- rep(start.lon,    iteration.number)
  last.lat    <- rep(start.lat,    iteration.number)
  last.time   <- rep(start.time,   iteration.number)
  last.tFirst <- rep(tagging.time, iteration.number)

  picked       <- vector("list", length = length(cloud.rows))
  progress_bar <- txtProgressBar(min = 0, max = length(cloud.rows), style = 3, char = '=')


  # loop through each cloud ----
  for(i in seq_along(cloud.rows)){

    cloud <- cloud.rows[[i]]            # rows of 'particles' that belong to this cloud
    day   <- particles$date[cloud[1]]
    year  <- particles$year[cloud[1]]

    # load SST, SST error and ice data at each particle ----
    # from the yearly files on the computer, or from the NOAA server for the area of this cloud only
    lon <- particles$lon[cloud]
    lat <- particles$lat[cloud]
    if(NOAA.OI.online){
      sat.sst     <- load_NOAA_OISST_V2_online('sst.day.mean.',  'sst',  lon, lat, day)
      sat.ice     <- load_NOAA_OISST_V2_online('icec.day.mean.', 'icec', lon, lat, day)
      sat.sst.err <- load_NOAA_OISST_V2_online('sst.day.err.',   'err',  lon, lat, day)
    } else {
      sat.sst     <- load_NOAA_OISST_V2(find_NOAA_file(NOAA.OI.location, 'sst.day.mean.',  year), lon, lat, day, extract.value = 'sst')
      sat.ice     <- load_NOAA_OISST_V2(find_NOAA_file(NOAA.OI.location, 'icec.day.mean.', year), lon, lat, day, extract.value = 'icec')
      sat.sst.err <- load_NOAA_OISST_V2(find_NOAA_file(NOAA.OI.location, 'sst.day.err.',   year), lon, lat, day, extract.value = 'err')
    }
    sat.ice[is.na(sat.ice)] <- 0

    # remove sst values in pixels with more than ice.conc.cutoff
    # except for 2012-8-11 to 2012-8-16 as ice data is screwed up in this period
    if(day < as.Date("2012-08-11") | day > as.Date("2012-08-16")) sat.sst[sat.ice > ice.conc.cutoff] <- NA

    # temperature recorded by the tag on this day (NA if there is none) ----
    tag.sst  <- NA_real_
    if(!is.null(sensor)){
      same.day <- which(sensor.day == particles$jday2[cloud[1]])
      if(length(same.day) > 0) tag.sst <- sensor$SST[same.day[1]]
    }
    sst.diff <- sat.sst - tag.sst

    # proportion of time dry since the last position of each track ----
    prob.dry <- proportion_dry(wet.dry, time.from = last.tFirst, time.to = max(particle.tSecond[cloud]), wetdry.resolution)

    # particles that can be chosen (candidates) ----
    # an animal at sea can only be where there is SST data (not on land, not in dense ice)
    if(isTRUE(land.mask)) possible <- !is.na(sat.sst) else possible <- rep(TRUE, length(cloud))
    candidates  <- cloud[possible]      # rows of 'particles'
    n           <- length(candidates)
    sat.sst     <- sat.sst[possible]
    sat.ice     <- sat.ice[possible]
    sat.sst.err <- sat.sst.err[possible]
    sst.diff    <- sst.diff[possible]

    if(n > 0){

      # distance (m), time (sec) and speed (m/s) from the last position of each track to each candidate ----
      # these are matrices with one row for each candidate and one column for each track
      distance  <- distance_matrix(particles$lon[candidates], particles$lat[candidates], last.lon, last.lat, method = distance.method)
      time.diff <- abs(outer(particle.time[candidates], last.time, "-"))
      speed     <- distance / time.diff

      # weigh each candidate according to speed, SST, ice and land ----
      w.speed   <- weight_speed(speed, prob.dry, speed.dry, speed.wet)       # matrix: differs between tracks
      w.sst     <- weight_sst(sst.diff, sat.sst.err, sst.sd, max.sst.diff)   # vector: the same for all tracks
      w.ice     <- weight_ice(sat.ice, ice.conc.cutoff)                      # vector: the same for all tracks
      w.land    <- particles$weight_land[candidates]                         # vector: 1 inside, 0 outside the habitat

      # if no tag temperature is available only use speed, ice and land weighing
      if(is.na(tag.sst)) w.rel <- w.speed * (w.ice * w.land) else w.rel <- w.speed * (w.sst * w.ice * w.land)

      # choose one random candidate for each track based on the weights ----
      # if all weights of a track are 0 nothing is chosen and the track stays where it is
      choice <- rep(0L, iteration.number)
      for(track in seq_len(iteration.number)){
        w <- w.rel[,track]
        w[is.na(w)] <- 0
        if(max(w) > 0) choice[track] <- sample.int(n, size = 1, prob = w)
      }

      # save the chosen particles and make them the last position of their track ----
      moved <- which(choice > 0)
      if(length(moved) > 0){
        chosen <- choice[moved]          # chosen candidate of each track that moved
        cell   <- cbind(chosen, moved)   # its place in the candidate x track matrices

        picked[[i]] <- cbind(row          = candidates[chosen],
                             iteration    = moved,
                             prev.dtime   = last.time[moved],
                             dist_m       = distance[cell],
                             prob.dry     = prob.dry[moved],
                             time.diff    = time.diff[cell],
                             speed_ms     = speed[cell],
                             sat.sst      = sat.sst[chosen],
                             tag.sst      = tag.sst,
                             sst.diff     = sst.diff[chosen],
                             sat.sst.err  = sat.sst.err[chosen],
                             sat.ice      = sat.ice[chosen],
                             weight_speed = w.speed[cell],
                             weight_sst   = w.sst[chosen],
                             weight_ice   = w.ice[chosen],
                             rel_weight   = w.rel[cell])

        last.lon   [moved] <- particles$lon[candidates[chosen]]
        last.lat   [moved] <- particles$lat[candidates[chosen]]
        last.time  [moved] <- particle.time[candidates[chosen]]
        last.tFirst[moved] <- particle.tFirst[candidates[chosen]]
      }
    }

    setTxtProgressBar(progress_bar, value = i)
  }


  # one data.frame with all chosen particles ----
  picked <- do.call(rbind, picked)
  if(is.null(picked)) stop("no positions could be estimated: all particles have a weight of 0. check speed, SST and boundary box settings", call. = FALSE)

  tracks           <- cbind(particles[picked[,"row"],], picked[,-1, drop = FALSE])
  tracks$iteration <- as.integer(tracks$iteration)
  tracks$date      <- as.numeric(tracks$date)              # days since 1970-01-01
  tracks$jday2     <- as.numeric(tracks$dtime) / 86400     # days since 1970-01-01 including time of day
  tracks           <- tracks[order(tracks$step, tracks$iteration),]
  rownames(tracks) <- NULL

  return(tracks)
}


#' Internal function to find a NOAA OISST V2 data file of one year
#'
#' @param NOAA.OI.location as given to prob_algorithm
#' @param file.start start of the file name: 'sst.day.mean.', 'sst.day.err.' or 'icec.day.mean.'
#' @param year year of the data
#' @return file name with path
#' @noRd


find_NOAA_file <- function(NOAA.OI.location, file.start, year){

  files <- list.files(NOAA.OI.location)
  found <- files[grep(paste0(file.start, year), files)]

  if(length(found) == 0) stop(paste0("no file starting with '", file.start, year, "' found in folder ", NOAA.OI.location), call. = FALSE)

  file.path(NOAA.OI.location, found[1])
}


# step 5 -------------------------------------------------------------------------

#' Internal function to summarise all tracks into the most probable track
#'
#' For each cloud the geographic median of all picked particles is calculated,
#' together with averages of their times, temperatures and weights.
#' @param tracks output of \code{build_tracks}
#' @param distance.method as given to prob_algorithm
#' @return An sf object with one location for each cloud
#' @noRd


summarise_tracks <- function(tracks, distance.method){

  rows.of.step <- split(seq_len(nrow(tracks)), tracks$step)

  # geographic median for each particle cloud
  median.row   <- sapply(rows.of.step, function(rows) rows[geographic_median(tracks$lon[rows], tracks$lat[rows], distance.method)])

  # summaries of a column for each particle cloud
  step_mean    <- function(x) as.vector(tapply(x, tracks$step, mean))
  step_median  <- function(x) as.vector(tapply(x, tracks$step, median))
  as_time      <- function(x) as.POSIXct(x, origin = "1970-01-01", tz = "UTC")

  out                    <- data.frame(lon = tracks$lon[median.row], lat = tracks$lat[median.row])
  out                    <- st_as_sf(out, coords = c("lon", "lat"), crs = 4326)
  out$dtime              <- as_time(step_mean  (as.numeric(tracks$dtime)))
  out$tFirst             <- as_time(step_median(as.numeric(tracks$tFirst)))
  out$tSecond            <- as_time(step_median(as.numeric(tracks$tSecond)))
  out$type               <- step_median(tracks$type)
  out$tag.sst            <- step_mean  (tracks$tag.sst)
  out$mean.sat.sst       <- step_mean  (tracks$sat.sst)
  out$median.solar.angle <- step_median(tracks$solar.angle)
  out$wmean.solar.angle  <- sapply(rows.of.step, function(rows) weighted.mean(tracks$solar.angle[rows], tracks$rel_weight[rows]), USE.NAMES = FALSE)
  out$mean.weight_sst    <- step_mean  (tracks$weight_sst)
  out$mean.weight_speed  <- step_mean  (tracks$weight_speed)
  out$mean.rel_weight    <- step_mean  (tracks$rel_weight)

  return(out)
}


#' Internal function to find the geographic median of a set of points
#'
#' The geographic median is the point with the smallest sum of distances to all other points.
#' @param lon,lat coordinates of the points
#' @param distance.method "ellipsoid" or "spherical"
#' @return position of the geographic median in \code{lon} and \code{lat}
#' @noRd


geographic_median <- function(lon, lat, distance.method){

  distances <- distance_matrix(lon, lat, lon, lat, method = distance.method)

  which.min(colSums(distances))
}
