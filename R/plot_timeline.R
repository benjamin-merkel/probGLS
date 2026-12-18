#' plot timeline of algorithm output
#' 
#' plot timeline of algorithm output
#' @param pr probGLS algorithm output
#' @param solar.angle solar angle to compare prob_algorithm output with the classical threshold method, if NULL no threshold positions are plotted
#' @param center.longitude around which longitude should the plot be centered? Only 0 and 180 implemented
#' @details Latitude, longitude and (if tag temperature data was used) SST are plotted against time, one below the other. 
#' @details The blue line is the most probable track and the blue shapes show the range of all tracks: the darker shape contains half of all tracks (25 to 75 \% quantile), the lighter shape 90 \% of all tracks (5 to 95 \% quantile). The orange line shows the positions of the classical threshold method with one fixed solar angle. In the SST panel the blue line is the mean satellite SST at the positions of all tracks and the green line the temperature recorded by the tag. Grey bands mark the times without latitude estimates from light (equinox).
#' @return The plot as ggplot object (invisibly). The plot is always drawn.
#' @import ggplot2
#' @importFrom stats quantile median
#' @export


plot_timeline <- function(pr, solar.angle = NULL, center.longitude = 0){
  
  tracks       <- pr[[1]]   # all tracks
  median.track <- pr[[2]]   # most probable track
  sst.used     <- as.character(pr[[4]]$chosen[pr[[4]]$parameter == "sensor.data"]) == "TRUE"
  
  tracks$lon        <- st_coordinates(tracks)[,1]
  tracks$lat        <- st_coordinates(tracks)[,2]
  median.track$lon  <- st_coordinates(median.track)[,1]
  median.track$lat  <- st_coordinates(median.track)[,2]
  
  # time of each particle cloud (step): the middle between its two twilights
  as_time      <- function(days) as.POSIXct(days * 86400, origin = "1970-01-01", tz = "UTC")
  tracks$time  <- as_time(tracks$jday)
  
  # positions of the classical threshold method with one fixed solar angle ----
  threshold <- NULL
  if(!is.null(solar.angle)){
    position  <- threshold_estimate(sunrise = ifelse(median.track$type == 1, median.track$tFirst, median.track$tSecond),
                                    sunset  = ifelse(median.track$type == 1, median.track$tSecond, median.track$tFirst),
                                    zenith  = 90 - solar.angle,
                                    tol     = 0.08)
    threshold <- data.frame(time = median.track$dtime, lon = position[,"lon"], lat = position[,"lat"])
  }
  
  # longitudes from 0 to 360 instead of -180 to 180 ----
  if(center.longitude == 180){
    to_360           <- function(lon) ifelse(lon < 0, lon + 360, lon)
    tracks$lon       <- to_360(tracks$lon)
    median.track$lon <- to_360(median.track$lon)
    if(!is.null(threshold)) threshold$lon <- to_360(threshold$lon)
  }
  
  # names of the panels and of the things shown ----
  panel.lat   <- "Latitude (\u00b0N)"
  panel.lon   <- if(center.longitude == 180) "Longitude (\u00b0E, 0 to 360)" else "Longitude (\u00b0E)"
  panel.sst   <- "SST (\u00b0C)"
  panels      <- c(panel.lat, panel.lon, if(sst.used) panel.sst)
  
  name.track     <- "Most probable track"
  name.threshold <- paste0("Threshold method (solar angle ", round(as.numeric(solar.angle), 1), "\u00b0)")
  name.tag       <- "Tag temperature"
  name.half      <- "50 % of all tracks"
  name.most      <- "90 % of all tracks"
  name.equinox   <- "No latitude from light (equinox)"
  
  # range of all tracks: quantiles of each particle cloud ----
  track_range <- function(values, panel, lower, upper, name){
    data.frame(panel = panel,
               time  = as_time(sort(unique(tracks$jday))),
               low   = as.vector(tapply(values, tracks$jday, quantile, probs = lower, na.rm = TRUE)),
               high  = as.vector(tapply(values, tracks$jday, quantile, probs = upper, na.rm = TRUE)),
               range = name)
  }
  ranges <- rbind(track_range(tracks$lat, panel.lat, 0.05, 0.95, name.most),
                  track_range(tracks$lat, panel.lat, 0.25, 0.75, name.half),
                  track_range(tracks$lon, panel.lon, 0.05, 0.95, name.most),
                  track_range(tracks$lon, panel.lon, 0.25, 0.75, name.half))
  if(sst.used) ranges <- rbind(ranges,
                               track_range(tracks$sat.sst, panel.sst, 0.05, 0.95, name.most),
                               track_range(tracks$sat.sst, panel.sst, 0.25, 0.75, name.half))
  
  # lines: most probable track, threshold method and tag temperature ----
  lines <- rbind(data.frame(panel = panel.lat, time = median.track$dtime, value = median.track$lat, series = name.track),
                 data.frame(panel = panel.lon, time = median.track$dtime, value = median.track$lon, series = name.track))
  if(!is.null(threshold)) lines <- rbind(lines,
                                         data.frame(panel = panel.lat, time = threshold$time, value = threshold$lat, series = name.threshold),
                                         data.frame(panel = panel.lon, time = threshold$time, value = threshold$lon, series = name.threshold))
  if(sst.used) lines <- rbind(lines,
                              data.frame(panel = panel.sst, time = median.track$dtime, value = median.track$mean.sat.sst, series = name.track),
                              data.frame(panel = panel.sst, time = median.track$dtime, value = median.track$tag.sst,      series = name.tag))
  
  # times without latitude from light: one band for each run of such particle clouds ----
  cloud.time <- as_time(sort(unique(tracks$jday)))
  no.lat     <- as.vector(tapply(is.na(tracks$solar.angle), tracks$jday, any))
  run        <- cumsum(c(TRUE, diff(no.lat) != 0))          # number of each run of equal values
  half.step  <- if(length(cloud.time) > 1) as.numeric(median(diff(as.numeric(cloud.time)))) / 2 else 0
  run.start  <- as.vector(tapply(as.numeric(cloud.time), run, min)) - half.step
  run.end    <- as.vector(tapply(as.numeric(cloud.time), run, max)) + half.step
  run.no.lat <- as.vector(tapply(no.lat, run, any))
  equinox    <- data.frame(panel = panel.lat,
                           start = as_time(run.start / 86400),
                           end   = as_time(run.end   / 86400),
                           range = name.equinox)[run.no.lat,]
  
  # same order of the panels in all layers
  ranges$panel  <- factor(ranges$panel,  levels = panels)
  lines$panel   <- factor(lines$panel,   levels = panels)
  equinox$panel <- factor(equinox$panel, levels = panels)
  lines$series  <- factor(lines$series,  levels = c(name.track, name.threshold, name.tag))
  
  # colours: blue for everything that belongs to the probGLS tracks
  line.colours <- c(PLOT_COLOURS[["blue"]], PLOT_COLOURS[["orange"]], PLOT_COLOURS[["aqua"]])
  names(line.colours) <- c(name.track, name.threshold, name.tag)
  fill.colours <- c("#9dc8f7", "#cce3fd", "#efefef")
  names(fill.colours) <- c(name.half, name.most, name.equinox)
  
  p <- ggplot()
  if(nrow(equinox) > 0) p <- p + geom_rect(data = equinox, aes(xmin = .data$start, xmax = .data$end, ymin = -Inf, ymax = Inf, fill = .data$range))
  
  p <- p +
    geom_ribbon(data = ranges[ranges$range == name.most,], aes(x = .data$time, ymin = .data$low, ymax = .data$high, fill = .data$range)) +
    geom_ribbon(data = ranges[ranges$range == name.half,], aes(x = .data$time, ymin = .data$low, ymax = .data$high, fill = .data$range)) +
    geom_line (data = lines, aes(x = .data$time, y = .data$value, colour = .data$series), linewidth = 0.6, na.rm = TRUE) +
    geom_point(data = lines, aes(x = .data$time, y = .data$value, colour = .data$series), size = 1.3, na.rm = TRUE) +
    facet_wrap(vars(.data$panel), ncol = 1, scales = "free_y", strip.position = "left", drop = FALSE) +
    scale_colour_manual(values = line.colours) +
    scale_fill_manual(values = fill.colours, breaks = names(fill.colours)) +
    scale_x_datetime(expand = expansion(mult = 0.01)) +
    labs(x = NULL, y = NULL, colour = NULL, fill = NULL) +
    guides(colour = guide_legend(order = 1), fill = guide_legend(order = 2)) +
    theme_probGLS() +
    theme(strip.placement = "outside", legend.box = "vertical", legend.box.just = "left", legend.spacing.y = unit(2, "pt"))
  
  print(p)
  invisible(p)
}
