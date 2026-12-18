# Environmental data straight from the NOAA server -------------------------------
#
# With NOAA.OI.online = TRUE prob_algorithm does not need any NOAA files on the
# computer. For each particle cloud, SST, SST error and sea ice concentration
# are requested from the NOAA PSL data server for the area of this cloud and
# its day only, while the algorithm runs. The land mask is requested once.
#
# The server sends NetCDF data. ncdf4 can only read NetCDF from a file, so each
# answer is written to a temporary file, read into memory and the file is
# deleted straight away. Nothing is kept on the computer.
#
#   load_NOAA_OISST_V2_online()  values of one variable at the particles of one cloud
#   load_landmask_online()       the global land mask, read into memory
#   request_NOAA_grid()          one request to the server
#   cloud_longitude_pieces()     the longitudes of a cloud as one or two ranges from 0 to 360
#   grid_values_at()             values of a grid in memory at given points
#   download_with_retry()        download, trying again if the connection fails

NOAA_SUBSET_SERVER <- "https://psl.noaa.gov/thredds/ncss/grid/Datasets/noaa.oisst.v2.highres/"
NOAA_FILE_SERVER   <- "https://downloads.psl.noaa.gov/Datasets/noaa.oisst.v2.highres/"


#' Internal function to get NOAA OISST V2 values at the particles of one cloud from the server
#'
#' Requests the smallest area that contains all particles (plus a quarter of a
#' degree, the size of one grid cell) for one day, and gives each particle the
#' value of the closest grid cell, as \code{load_NOAA_OISST_V2} does with the
#' yearly files.
#' @param file.start start of the file name on the server: 'sst.day.mean.', 'sst.day.err.' or 'icec.day.mean.'
#' @param variable name of the variable in the file: 'sst', 'err' or 'icec'
#' @param lons,lats positions of the particles
#' @param day date of the cloud
#' @return A vector with one value for each particle
#' @noRd


load_NOAA_OISST_V2_online <- function(file.start, variable, lons, lats, day){

  if(length(lons) == 0) return(numeric(0))

  day       <- as.Date(day)
  file.name <- paste0(file.start, format(day, "%Y"), ".nc")
  margin    <- 0.25
  south     <- max(min(lats) - margin, -90)
  north     <- min(max(lats) + margin,  90)
  pieces    <- cloud_longitude_pieces(lons %% 360, margin)

  # request each longitude piece and join them into one grid
  grids <- lapply(seq_len(nrow(pieces)), function(p)
    request_NOAA_grid(file.name, variable, west = pieces$west[p], east = pieces$east[p],
                      south = south, north = north, day = day))
  grid  <- list(lon    = unlist(lapply(grids, function(g) g$lon)),
                lat    = grids[[1]]$lat,
                values = do.call(rbind, lapply(grids, function(g) g$values)))

  values <- grid_values_at(grid, lons, lats)

  # in old versions of the files missing data are stored as 32767
  values[which(values == 32767)] <- NA

  values
}


#' Internal function to read the global NOAA OISST V2 land mask into memory
#'
#' @return A list with lon, lat and values (matrix lon x lat, 1 = sea, 0 = land)
#' @noRd


load_landmask_online <- function(){

  temp.file <- tempfile(fileext = ".nc")
  on.exit(unlink(temp.file))
  download_with_retry(paste0(NOAA_FILE_SERVER, "lsmask.oisst.nc"), temp.file)

  nc <- nc_open(temp.file)
  on.exit(nc_close(nc), add = TRUE, after = FALSE)

  # the variable is called 'lsmask' in older and 'lsmask.oisst' in newer versions of the file
  nc_grid_layer(nc, "lsmask")
}


#' Internal function for one request to the NOAA subset service
#'
#' @param file.name yearly file on the server, e.g. 'sst.day.mean.2014.nc'
#' @param variable name of the variable
#' @param west,east,south,north area in degrees (longitudes from 0 to 360)
#' @param day date
#' @return A list with lon (0 to 360), lat and values (matrix lon x lat) of this day
#' @noRd


request_NOAA_grid <- function(file.name, variable, west, east, south, north, day){

  url <- paste0(NOAA_SUBSET_SERVER, file.name,
                "?var=",        variable,
                "&north=",      north,
                "&south=",      south,
                "&west=",       west,
                "&east=",       east,
                "&horizStride=1",
                "&time_start=", format(day, "%Y-%m-%d"), "T00:00:00Z",
                "&time_end=",   format(day, "%Y-%m-%d"), "T23:59:59Z",
                "&accept=netcdf")

  # the answer is a small NetCDF file: read it into memory and delete it
  temp.file <- tempfile(fileext = ".nc")
  on.exit(unlink(temp.file))
  download_with_retry(url, temp.file)

  nc <- nc_open(temp.file)
  on.exit(nc_close(nc), add = TRUE, after = FALSE)

  # the server can send more than one day (it rounds the end of the requested
  # period to the next time step): use the day closest to the requested day,
  # as load_NOAA_OISST_V2 does with the yearly files
  dates <- nc_dates(nc)
  if(length(dates) == 0) stop("NOAA server sent no data for ", day, ":\n  ", url, call. = FALSE)
  layer <- which.min(abs(dates - day))
  if(dates[layer] != day) warning("NOAA server has no data for ", day, ", the data of ", dates[layer], " is used", call. = FALSE)

  nc_grid_layer(nc, variable, layer)
}


#' Internal function to split the longitudes of a cloud into ranges from 0 to 360
#'
#' The NOAA grid runs from 0 to 360 degrees east. A cloud that crosses 0
#' degrees (e.g. from 358 to 2) is requested in two parts: 358 to 360 and 0 to 2.
#' A cloud is taken to cross 0 degrees if its particles lie on both sides of
#' 0 and there is a larger gap between them than across 0.
#' @param lon360 longitudes of the particles from 0 to 360
#' @param margin degrees added on both sides
#' @return A data.frame with the columns west and east, one row for each range.
#'   360 is written as 359.99, so that the server does not read it as 0.
#' @noRd


cloud_longitude_pieces <- function(lon360, margin = 0.25){

  lon360 <- sort(unique(lon360))

  # largest gap between neighbouring particles, and the gap across 0 degrees
  gaps         <- diff(lon360)
  gap.across.0 <- lon360[1] + 360 - lon360[length(lon360)]

  if(length(gaps) == 0 || gap.across.0 >= max(gaps)){
    # the cloud does not cross 0 degrees
    return(data.frame(west = max(lon360[1] - margin, 0), east = min(lon360[length(lon360)] + margin, 359.99)))
  }

  # the cloud crosses 0 degrees: it lies east of the largest gap and runs on across 0
  largest <- which.max(gaps)
  data.frame(west = c(lon360[largest + 1] - margin, 0),
             east = c(359.99, lon360[largest] + margin))
}


#' Internal function to look up values of a grid in memory at given points
#'
#' @param grid list with lon (0 to 360), lat and values (matrix lon x lat)
#' @param lons,lats positions of the points (-180 to 180 or 0 to 360)
#' @return A vector with the value of the closest grid cell for each point
#' @noRd


grid_values_at <- function(grid, lons, lats){

  # sort the grid by longitude and latitude
  lon.order <- order(grid$lon)
  lat.order <- order(grid$lat)

  lon.index <- nearest_grid_index(lons %% 360, grid$lon[lon.order])
  lat.index <- nearest_grid_index(lats,        grid$lat[lat.order])

  grid$values[cbind(lon.order[lon.index], lat.order[lat.index])]
}


#' Internal function to download a file, trying again if the connection fails
#'
#' @param url address
#' @param file where to save it
#' @param attempts how often to try
#' @noRd


download_with_retry <- function(url, file, attempts = 3){

  for(attempt in seq_len(attempts)){
    status <- try(download.file(url, file, mode = "wb", quiet = TRUE), silent = TRUE)
    if(!inherits(status, "try-error") && status == 0) return(invisible(file))
    if(attempt < attempts) Sys.sleep(5 * attempt)   # wait 5, then 10 seconds
  }

  message <- if(inherits(status, "try-error")) conditionMessage(attr(status, "condition")) else paste("status", status)
  stop("could not download from the NOAA server after ", attempts, " attempts:\n  ", url, "\n  ", message, call. = FALSE)
}
