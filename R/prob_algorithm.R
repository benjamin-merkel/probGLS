#' probabilistic algorithm for geolocation data
#'
#' prob_algorithm is a simple probabilistic algorithm to be used with geolocation data.
#' @param particle.number number of particles for each location cloud used in the model
#' @param iteration.number number of iterations
#' @param loess.quartile if not NULL, twilight outliers are removed before the algorithm runs: sunrises and sunsets are each smoothed over time (loess) and twilights further than this number of interquartile ranges from the smooth line are removed, together with a plot of the result (same method as loessFilter in GeoLight). If NULL the filter is not used
#' @param tagging.location tagging location longitude and latitude
#' @param tagging.date deployment data as POSIXct or Date object
#' @param retrieval.date  retrieval date as POSIXct or Date object
#' @param sunrise.sd output vector from twilight_error_estimation
#' @param sunset.sd output vector from twilight_error_estimation
#' @param tol the tolerance on the sine of the solar declination. Close to the equinoxes latitude cannot be estimated from light: where the absolute sine of the solar declination is smaller than tol, particles get a random latitude inside the boundary box instead
#' @param range.solar min and max of solar angle range in degree
#' @param speed.dry optimal speed, speed standard deviation and max speed allowed if logger is dry in m/s
#' @param speed.wet optimal speed, speed standard deviation and max speed allowed if logger is wet in m/s
#' @param distance.method how distances between locations are calculated: "ellipsoid" (great circle distance on the WGS84 ellipsoid, same formula as sp::spDists) or "spherical" (great circle distance on a sphere, same result as sf::st_distance). Both are calculated inside probGLS and are about equally fast
#' @param sst.sd SST standard deviation in degree C
#' @param max.sst.diff max difference in SST allowed in degree C
#' @param ice.conc.cutoff max percentage of sea ice in which the animal is believed to be
#' @param boundary.box min lon, max lon, min lat and max lat of extrem boundary where you expect an animal to be
#' @param east.west.comp if T apply biotrack east west movement compensation (Biotrack manual v11 page 31pp.)
#' @param land.mask if T animal is only using ocean areas, if F animal is only using land areas, if NULL no land mask used. Particles outside these areas get a weight of 0 and cannot be chosen (output column weight_land). If F, SST is not used (tag temperature of an animal on land is not sea surface temperature)
#' @param land.mask.source where the land mask comes from (only used if land.mask is not NULL): "online" = read from the NOAA PSL data server into memory, nothing is kept on the computer; "folder" = the file 'lsmask.oisst.nc' in NOAA.OI.location, which is downloaded from NOAA into this folder if it is not there yet; "package" = the copy of the NOAA land mask that comes with probGLS, no internet connection or folder needed (this copy is not updated when NOAA changes its data); "auto" (default) = "online" if NOAA.OI.online is TRUE, otherwise "folder"
#' @param med.sea if T classifiy mediterranean sea as land (5 W to 40 E). With land.mask = T the animal can then not be located there; with land.mask = F it can. The same applies to the three arguments below
#' @param black.sea if T classifiy black sea as land
#' @param baltic.sea if T classifiy baltic sea as land
#' @param caspian.sea if T classifiy caspian sea as land
#' @param sensor data.frame with daily SST data deduced from tag temperature readings (sst_deduction ouput), NULL if no SST data is available (SST will not be used)
#' @param trn data.frame containing twilights and at least tFirst, tSecond and type (same as computed by trn_to_dataframe, ipe_to_dataframe or lotek_to_dataframe)
#' @param act data.frame containing wet dry data (e.g. .act file from Biotrack loggers or .deg file from migrate tech loggers), NULL if no wetdry data is available (algorithm will assume that the logger was always dry)
#' @param wetdry.resolution sampling rate of conductivity switch in sec (e.g. MK15 & MK3006 sample every 3 sec)
#' @param backward run algorithm from end to start
#' @param NOAA.OI.location directory location of NOAA OI V2 NCDF files (downloadable from http://www.esrl.noaa.gov/psd/data/gridded/data.noaa.oisst.v2.highres.html). With land.mask.source = "folder" the land mask file 'lsmask.oisst.nc' is also looked for (and saved) here
#' @param NOAA.OI.online if TRUE, SST, SST error and sea ice concentration (and with land.mask.source = "auto" also the land mask) are taken directly from the NOAA PSL data server (https://psl.noaa.gov) while the algorithm runs, instead of from files in NOAA.OI.location: for each particle cloud only the area of its particles on its day is requested. Needs an internet connection; no files are kept on the computer. Each particle cloud takes three requests to the server, so long tracks run considerably slower than with local files
#' @return A list with: [1] all positions, [2] geographic median positions, [3] all possible particles, [4] input parameters (the settings chosen for this run), [5] model run time. List items 1 to 3 are returned as sf objects (POINT geometry, WGS84 longitude and latitude).
#' @details Many weighting parameters can be used. Some others (which are not yet implemented) are: surface air temperature, air pressure, water salinity, and topography/ bathymetry.
#' @details The algorithm works in these steps (each one is a separate internal function, see R/prob_algorithm_steps.R):
#' \enumerate{
#'   \item \code{prepare_twilights}: twilight pairs outside the deployment are removed, twilight outliers are removed (optional) and east west movement is compensated for (optional).
#'   \item \code{simulate_particles}: for each twilight pair a cloud of \code{particle.number} possible locations (particles) is calculated with the threshold method, each with a random sun elevation angle and random twilight errors.
#'   \item \code{add_land_mask}: particles are classified as being on land or at sea. Particles outside the habitat of the animal (see \code{land.mask}) get a weight of 0.
#'   \item \code{build_tracks}: \code{iteration.number} tracks are built. Each track moves from one particle cloud to the next and randomly picks one particle of each cloud. How likely a particle is picked depends on its weight: the speed needed to reach it, sea ice, the match between satellite SST and tag temperature, and the land mask.
#'   \item \code{summarise_tracks}: the geographic median of the particles picked in each cloud gives the most probable track.
#' }
#' @import ncdf4
#' @import sf
#' @importFrom stats dnorm rlnorm median weighted.mean
#' @importFrom utils txtProgressBar setTxtProgressBar download.file
#' @examples
#'######################################
#'# example black browed albatross track
#'######################################
#'
#'# light data ----
#'# Twilight events are calculated with the package TwGeos, which is not installed
#'# with probGLS. Install it once from GitHub (it needs SGAT):
#'#   remotes::install_github("SWotherspoon/SGAT")
#'#   remotes::install_github("slisovski/TwGeos")
#'# Any data.frame with the columns tFirst, tSecond and type can be used instead.
#'\dontrun{
#'lightdata <- data.frame(Date = BBA_lux$dtime, Light = BBA_lux$lig)
#'threshold <- 2
#'
#'# find all twilights: every record darker than the threshold marks a night to search
#'twl <- TwGeos::findTwilights(lightdata, threshold = threshold,
#'                             include  = lightdata$Date[lightdata$Light < threshold],
#'                             dark.min = 0)
#'
#'# the logger records the maximum light of each 5 minute interval: move sunsets 5 minutes earlier
#'twl <- TwGeos::twilightAdjust(twl, interval = 5 * 60)
#'
#'# twilight pairs with the columns tFirst, tSecond and type
#'trn <- TwGeos::export2GeoLight(twl)
#'}
#'
#'# sst data ----
#'sen           <- sst_deduction(datetime = BBA_sst$dtime, temp = BBA_sst$temp, temp.range = c(-2,30))
#'
#'# wet dry data ----
#'act           <- BBA_deg[BBA_deg$wet.dry=="wet",]
#'act$wetdry    <- act$duration
#'
#'# twilight error distribution estimation ----
#'tw            <- twilight_error_estimation()
#'
#'# environmental data ----
#'# SST, SST error, sea ice concentration and the land mask are taken directly from the
#'# NOAA PSL data server while the algorithm runs (NOAA.OI.online = TRUE): no files have to
#'# be downloaded, but an internet connection is needed. To use yearly files on your computer
#'# instead, see the argument NOAA.OI.location.
#'
#'# run algorithm ----
#'\dontrun{
#'pr   <- prob_algorithm(trn                         = trn,
#'                       sensor                      = sen[sen$SST.remove==FALSE,],
#'                       act                         = act,
#'                       tagging.date                = min(trn$tFirst),
#'                       retrieval.date              = max(trn$tSecond),
#'                       loess.quartile              = NULL,
#'                       tagging.location            = c(-36.816,-54.316),
#'                       particle.number             = 2000,
#'                       iteration.number            = 100,
#'                       sunrise.sd                  = tw,
#'                       sunset.sd                   = tw,
#'                       range.solar                 = c(-7,-1),
#'                       boundary.box                = c(-120,40,-90,0),
#'                       speed.dry                   = c(12,6,45),
#'                       speed.wet                   = c(1,1.3,5),
#'                       sst.sd                      = 0.5,
#'                       max.sst.diff                = 3,
#'                       east.west.comp              = TRUE,
#'                       land.mask                   = TRUE,
#'                       ice.conc.cutoff             = 1,
#'                       tol                         = 0.08,
#'                       wetdry.resolution           = 1,
#'                       distance.method             = "ellipsoid",
#'                       NOAA.OI.online              = TRUE)
#'
#'# plot lat, lon, SST vs time ----
#'plot_timeline(pr, solar.angle = mean(pr[[2]]$median.solar.angle))
#'
#'# plot lon vs lat map ----
#'plot_map(pr, legend.position = "topright")
#'}
#' @export


prob_algorithm <- function(
    particle.number             = 100,
    iteration.number            = 10,
    loess.quartile              = NULL,
    trn,
    sensor,
    act,
    tagging.date,
    retrieval.date,
    tol                         = 0.08,
    tagging.location            = c(-36.816,-54.316),
    boundary.box                = c(-180,180,-90,90),
    sunrise.sd,
    sunset.sd,
    range.solar                 = c(-7,-1),
    speed.wet                   = c(20,0.2,25),
    speed.dry                   = c(20,0.2,25),
    sst.sd                      = 0.5,
    max.sst.diff                = 3,
    ice.conc.cutoff             = 1,
    wetdry.resolution           = 1,
    east.west.comp              = TRUE,
    land.mask                   = TRUE,
    land.mask.source            = "auto",
    med.sea                     = TRUE,
    black.sea                   = TRUE,
    baltic.sea                  = TRUE,
    caspian.sea                 = TRUE,
    backward                    = FALSE,
    distance.method             = "ellipsoid",
    NOAA.OI.location            = 'E:/environmental data/SST/NOAA OI SST V2',
    NOAA.OI.online              = FALSE){

  start.time      <- Sys.time()
  distance.method <- match.arg(distance.method, c("ellipsoid", "spherical"))

  # where the land mask comes from: "auto" = from the same place as the other NOAA data
  land.mask.source <- match.arg(land.mask.source, c("auto", "online", "folder", "package"))
  if(land.mask.source == "auto") land.mask.source <- if(NOAA.OI.online) "online" else "folder"

  # an animal on land: there is no sea surface temperature to compare the tag temperature with
  if(isFALSE(land.mask) & !is.null(sensor)){
    warning("land.mask = FALSE (animal on land): SST is not used", call. = FALSE)
    sensor <- NULL
  }

  # record of the chosen settings (also used by plot_map and plot_timeline) ----
  settings <- list(particle.number   = particle.number,   iteration.number = iteration.number,
                   loess.quartile    = loess.quartile,    tagging.location = tagging.location,
                   tagging.date      = tagging.date,      retrieval.date   = retrieval.date,
                   sunrise.sd        = sunrise.sd,        sunset.sd        = sunset.sd,
                   range.solar       = range.solar,       speed.wet        = speed.wet,
                   speed.dry         = speed.dry,         sst.sd           = sst.sd,
                   max.sst.diff      = max.sst.diff,      ice.conc.cutoff  = ice.conc.cutoff,
                   boundary.box      = boundary.box,      med.sea          = med.sea,
                   black.sea         = black.sea,         baltic.sea       = baltic.sea,
                   caspian.sea       = caspian.sea,       east.west.comp   = east.west.comp,
                   wetdry.resolution = wetdry.resolution, NOAA.OI.location = NOAA.OI.location,
                   backward          = backward,          sensor.data      = !is.null(sensor),
                   land.mask         = land.mask,         tol              = tol,
                   distance.method   = distance.method,   NOAA.OI.online   = NOAA.OI.online,
                   land.mask.source  = land.mask.source)
  model.input <- data.frame(parameter = names(settings),
                            chosen    = unname(sapply(settings, paste, collapse = " ")))

  # get the land mask from the chosen source ----
  # NULL (no land mask used), a file name, or the land mask in memory ("online")
  landmask.file <- get_land_mask(land.mask, land.mask.source, NOAA.OI.location)

  # tagging and retrieval as seconds since 1970-01-01 UTC ----
  tagging.time   <- as.numeric(as.POSIXct(tagging.date,   tz = "UTC"))
  retrieval.time <- as.numeric(as.POSIXct(retrieval.date, tz = "UTC"))


  # step 1: select and correct the twilight pairs ----
  twilights <- prepare_twilights(trn, tagging.time, retrieval.time, loess.quartile, east.west.comp)

  # step 2: calculate a cloud of possible locations (particles) for each twilight pair ----
  particles <- simulate_particles(twilights, particle.number, range.solar, sunrise.sd, sunset.sd, tol, boundary.box)

  # step 3: classify particles as on land or at sea ----
  particles <- add_land_mask(particles, land.mask, landmask.file, particle.number,
                             med.sea, black.sea, baltic.sea, caspian.sea)

  # date and time of each particle is the middle between its two twilights ----
  particles$dtime    <- particles$tFirst + as.numeric(difftime(particles$tSecond, particles$tFirst, units = "secs")) / 2
  particles$jday2    <- floor(particles$jday)
  particles$date     <- as.Date(particles$dtime, tz = "UTC")
  particles          <- particles[order(particles$dtime),]
  rownames(particles) <- NULL

  # step 4: build iteration.number tracks through the particle clouds ----
  # each track starts at the tagging location (at the retrieval date if run backward)
  tracks <- build_tracks(particles, iteration.number,
                         start.lon         = tagging.location[1],
                         start.lat         = tagging.location[2],
                         start.time        = if(backward) retrieval.time else tagging.time,
                         tagging.time      = tagging.time,
                         backward          = backward,
                         act               = act,
                         wetdry.resolution = wetdry.resolution,
                         sensor            = sensor,
                         speed.dry         = speed.dry,
                         speed.wet         = speed.wet,
                         sst.sd            = sst.sd,
                         max.sst.diff      = max.sst.diff,
                         ice.conc.cutoff   = ice.conc.cutoff,
                         land.mask         = land.mask,
                         distance.method   = distance.method,
                         NOAA.OI.location  = NOAA.OI.location,
                         NOAA.OI.online    = NOAA.OI.online)

  # step 5: geographic median of each particle cloud = most probable track ----
  median.track <- summarise_tracks(tracks, distance.method)


  # return everything as sf objects ----
  particle.columns <- c("tFirst", "tSecond", "type", "dtime", "doy", "jday", "year", "month", "step",
                        "solar.angle", "tFirst.err", "tSecond.err", "landmask", "weight_land", "jday2", "date",
                        "lon", "lat")
  all.particles    <- st_as_sf(particles[,particle.columns], coords = c("lon", "lat"), crs = 4326, remove = FALSE)

  track.columns    <- c("dtime", "date", "doy", "jday", "jday2", "year", "month", "type", "prev.dtime",
                        "tFirst", "tSecond", "tFirst.err", "tSecond.err", "solar.angle", "step", "iteration",
                        "landmask", "dist_m", "prob.dry", "speed_ms", "time.diff", "sat.ice", "sat.sst",
                        "sat.sst.err", "tag.sst", "sst.diff", "weight_land", "weight_ice", "weight_sst",
                        "weight_speed", "rel_weight", "lon", "lat")
  all.tracks       <- st_as_sf(tracks[,track.columns], coords = c("lon", "lat"), crs = 4326)

  time.taken <- abs(difftime(Sys.time(), start.time, units = "mins"))
  cat('\r',paste('algorithm run time:',round(as.numeric(time.taken),1),'min      ',sep=" "))

  list.all        <- list(all.tracks, median.track, all.particles, model.input, time.taken)
  names(list.all) <- c('all tracks','most probable track','all possible particles','input parameters','model run time')

  return(list.all)
}
