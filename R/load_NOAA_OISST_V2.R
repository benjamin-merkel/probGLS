#' load NOAA OISST V2
#' 
#' This function extracts information from NOAA OISST V2 NetCDF files available at
#' ftp://ftp.cdc.noaa.gov/Datasets/noaa.oisst.v2.highres/ directory
#' @param FILE_NAME full path to NetCDF data file
#' @param LONS Point longitudes
#' @param LATS Point latitudes
#' @param DATE date considered (one date for all points)
#' @param extract.value which data to extract: "sst" - SST, "err" - SST error, "icec" - sea ice concentration
#' @return A vector of values for each lon lat pair given the extract.value
#' @return NetCDF files should be downloaded from the links on:
#' @return http://www.esrl.noaa.gov/psd/data/gridded/data.noaa.oisst.v2.highres.html
#' @return In addition to the temperature data files, also download a copy of the landmask file lsmask.oisst.v2.nc from the same page. Inside the NetCDF files, data are available on a 0.25 degree latitude x 0.25 degree longitude global grid (720x1440 cells) From -89.875N to 89.875N, 0.125E to 359.875E. Locations are at the CENTER of a grid cell.
#' @details Each point gets the value of the grid cell whose centre is closest to it, on the day in the file that is closest to \code{DATE}. All points are read from the file in one block, which is much faster than reading them one by one.
#' @import ncdf4
#' @export


load_NOAA_OISST_V2 <- function(FILE_NAME, LONS, LATS, DATE, extract.value = 'sst'){

  nc <- nc_open(FILE_NAME)
  on.exit(nc_close(nc))

  # find the day in the file that is closest to DATE
  file_dates <- nc_dates(nc)
  date_index <- which.min(abs(as.Date(DATE)[1] - file_dates))

  values <- extract_grid_values(nc, variable = extract.value, lons = LONS, lats = LATS, time_index = date_index)

  # in old versions of the files missing data are stored as 32767
  values[which(values == 32767)] <- NA

  return(values)
}


#' Internal function to extract on/off land mask from NOAA OISST V2
#'
#' This internal function determines if points are on land using the NOAA OISST V2 land mask file.
#' @param FILE_NAME landmask file name with path
#' @param LONS Point longitudes
#' @param LATS Point latitudes
#' @return A vector with one value for each lon lat pair: 1 = ocean, 0 = land
#' @noRd


load_landmask <- function(FILE_NAME, LONS, LATS){

  nc <- nc_open(FILE_NAME)
  on.exit(nc_close(nc))

  # the variable is called 'lsmask' in older and 'lsmask.oisst' in newer versions of the file
  extract_grid_values(nc, variable = "lsmask", lons = LONS, lats = LATS, time_index = 1)
}


#' Internal function to read the values of a gridded NetCDF variable at points
#'
#' Reads one rectangular block that covers all points with a single call and
#' then picks the grid cell of each point from this block. The variable has to
#' have a longitude and a latitude dimension and can have a time dimension,
#' in any order. Names of the coordinates and the variable can differ between
#' versions of the NOAA files (see \code{nc_coordinate} and \code{nc_variable}).
#' @param nc an open NetCDF connection (\code{ncdf4::nc_open})
#' @param variable name of the variable to read
#' @param lons Point longitudes (-180 to 180 or 0 to 360)
#' @param lats Point latitudes
#' @param time_index which time step of the file to read
#' @return A vector with the value of the nearest grid cell for each point
#' @noRd


extract_grid_values <- function(nc, variable, lons, lats, time_index){

  if(length(lons) == 0) return(numeric(0))

  variable <- nc_variable(nc, variable)
  lon_name <- nc_coordinate(nc, "lon")
  lat_name <- nc_coordinate(nc, "lat")
  grid_lon <- as.vector(ncvar_get(nc, lon_name))
  grid_lat <- as.vector(ncvar_get(nc, lat_name))

  # the grid runs from 0 to 360 degrees east
  lons <- ifelse(lons < 0, lons + 360, lons)

  # grid cell (column and row of the grid) closest to each point
  lon_index <- nearest_grid_index(lons, grid_lon)
  lat_index <- nearest_grid_index(lats, grid_lat)

  # smallest block of the grid that contains all points, for each dimension of the variable:
  # the longitudes and latitudes needed, one time step, the first value of any other dimension
  dims  <- sapply(nc$var[[variable]]$dim, function(d) d$name)
  start <- rep(1, length(dims))
  count <- rep(1, length(dims))
  is_lon  <- dims == lon_name
  is_lat  <- dims == lat_name
  is_time <- dims == nc_coordinate(nc, "time", required = FALSE)
  start[is_lon]  <- min(lon_index, na.rm = TRUE)
  count[is_lon]  <- max(lon_index, na.rm = TRUE) - start[is_lon] + 1
  start[is_lat]  <- min(lat_index, na.rm = TRUE)
  count[is_lat]  <- max(lat_index, na.rm = TRUE) - start[is_lat] + 1
  start[is_time] <- time_index

  block <- ncvar_get(nc, varid = variable, start = start, count = count, collapse_degen = FALSE)

  # pick the grid cell of each point out of the block
  cell <- matrix(1, nrow = length(lons), ncol = length(dims))
  cell[, is_lon] <- lon_index - start[is_lon] + 1
  cell[, is_lat] <- lat_index - start[is_lat] + 1

  as.vector(block[cell])
}


#' Internal function to find the name of a coordinate in a NetCDF file
#'
#' NOAA has used different names in different versions of its files, e.g.
#' 'lon' and 'lat' in older and 'longitude' and 'latitude' in newer versions
#' of the land mask.
#' @param nc an open NetCDF connection
#' @param coordinate "lon", "lat" or "time"
#' @param required if TRUE stop with an error if the coordinate is not found, otherwise return NA
#' @return the name used in the file
#' @noRd


nc_coordinate <- function(nc, coordinate, required = TRUE){

  candidates <- switch(coordinate,
                       lon  = c("lon", "longitude", "x"),
                       lat  = c("lat", "latitude", "y"),
                       time = c("time", "t"))
  found <- intersect(candidates, names(nc$dim))

  if(length(found) == 0){
    if(!required) return(NA_character_)
    stop("no ", coordinate, " dimension (", paste(candidates, collapse = ", "), ") in ", basename(nc$filename),
         "; dimensions in the file: ", paste(names(nc$dim), collapse = ", "), call. = FALSE)
  }

  found[1]
}


#' Internal function to find the name of a variable in a NetCDF file
#'
#' Uses the variable of this name, or else the one variable whose name starts
#' with it (e.g. 'lsmask.oisst' for 'lsmask').
#' @param nc an open NetCDF connection
#' @param variable name of the variable, e.g. "sst" or "lsmask"
#' @return the name used in the file
#' @noRd


nc_variable <- function(nc, variable){

  if(variable %in% names(nc$var)) return(variable)

  found <- names(nc$var)[startsWith(names(nc$var), variable)]
  if(length(found) == 1) return(found)

  stop("no variable '", variable, "' in ", basename(nc$filename),
       "; variables in the file: ", paste(names(nc$var), collapse = ", "), call. = FALSE)
}


#' Internal function to read the dates of the time axis of a NetCDF file
#'
#' Works with any time unit of the form "days since ...", "hours since ...",
#' "minutes since ..." or "seconds since ...".
#' @param nc an open NetCDF connection
#' @return Dates (UTC)
#' @noRd


nc_dates <- function(nc){

  time    <- nc_coordinate(nc, "time")
  units   <- ncatt_get(nc, time, "units")$value
  unit    <- sub(" since.*", "", units)
  origin  <- as.POSIXct(sub(".*since ", "", units), tz = "UTC",
                        tryFormats = c("%Y-%m-%d %H:%M:%OS", "%Y-%m-%dT%H:%M:%OSZ", "%Y-%m-%d %H:%M", "%Y-%m-%d"))
  seconds <- as.vector(ncvar_get(nc, time)) * c(days = 86400, hours = 3600, minutes = 60, seconds = 1)[[unit]]

  as.Date(origin + seconds, tz = "UTC")
}


#' Internal function to read one time step of a gridded NetCDF variable into memory
#'
#' @param nc an open NetCDF connection
#' @param variable name of the variable
#' @param layer which time step (ignored if the variable has no time dimension)
#' @return A list with lon (0 to 360), lat and values (matrix lon x lat)
#' @noRd


nc_grid_layer <- function(nc, variable, layer = 1){

  variable <- nc_variable(nc, variable)
  lon_name <- nc_coordinate(nc, "lon")
  lat_name <- nc_coordinate(nc, "lat")
  dims     <- sapply(nc$var[[variable]]$dim, function(d) d$name)

  # all values, with longitude first, latitude second and any other dimension after
  values <- ncvar_get(nc, variable, collapse_degen = FALSE)
  other  <- setdiff(seq_along(dims), match(c(lon_name, lat_name), dims))
  values <- aperm(values, c(match(c(lon_name, lat_name), dims), other))
  if(length(other) > 0) values <- array(values, dim = dim(values))[, , if(length(other) == 1) layer else 1, drop = FALSE]

  list(lon    = as.vector(ncvar_get(nc, lon_name)) %% 360,
       lat    = as.vector(ncvar_get(nc, lat_name)),
       values = matrix(values, nrow = dim(values)[1]))
}


#' Internal function to find the closest grid coordinate for each point
#'
#' Gives the same result as \code{which.min(abs(x - grid))} for each point, but
#' for all points at once. Points outside the grid get the first or last cell.
#' @param x point coordinates (longitudes or latitudes)
#' @param grid coordinates of the grid cell centres, sorted
#' @return A vector with the position in \code{grid} of the closest cell centre for each point
#' @noRd


nearest_grid_index <- function(x, grid){

  n <- length(grid)
  if(n == 1) return(rep(1L, length(x)))

  # grid sorted from high to low values (e.g. latitudes from north to south)
  if(grid[1] > grid[n]) return(n + 1L - nearest_grid_index(x, rev(grid)))

  # a point belongs to a cell if it lies between the two borders half way to
  # the neighbouring cell centres
  cell_borders <- (grid[-1] + grid[-n]) / 2

  findInterval(x, cell_borders, left.open = TRUE) + 1L
}
