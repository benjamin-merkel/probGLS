#' plot map of algorithm output
#' 
#' plot map of algorithm output
#' @param pr probGLS algorithm output
#' @param legend.position position of colour legend. Options are "topleft", "topright", "bottomleft", and "bottomright" (and "none" for a map without colour legend)
#' @details This function plots the most probable path constructed using prob_algorithm and associated uncertainty. 
#' @details The locations are colour coded by season with a circular colour scale (the colour legend shows the colour at the start of each month). Larger symbols are locations with a higher mean weight and locations without latitude estimates from light (equinox) are marked with a cross. First and last location are connected by dashed lines to the capture location (assuming that it is also the recapture location). Increasing grey-scaled shapes illustrate 95, 75, 50 and 25 \% minimum convex polygons (MCP) of all particles, the dotted line is the outline of the 95 \% MCPs.
#' @details The map is drawn in an azimuthal equidistant projection centred on the track.
#' @return The plot as ggplot object (invisibly). The plot is always drawn.
#' @import ggplot2
#' @importFrom stats median
#' @importFrom grDevices colorRampPalette
#' @export

plot_map <- function(pr, legend.position = "topleft"){
  
  tracks       <- pr[[1]]   # all tracks
  median.track <- pr[[2]]   # most probable track
  settings     <- pr[[4]]
  get_setting  <- function(name) as.numeric(unlist(strsplit(as.character(settings$chosen[settings$parameter == name]), ' ')))
  boundary     <- get_setting("boundary.box")
  colony       <- get_setting("tagging.location")
  colony       <- st_as_sf(data.frame(lon = colony[1], lat = colony[2]), coords = c('lon','lat'), crs = 4326)
  
  # map projection: distances in km from the centre of the track ----
  proj <- paste0("+proj=aeqd +lat_0=", median(st_coordinates(tracks)[,2]), 
                 " +lon_0=", median(st_coordinates(tracks)[,1]), " +units=km")
  
  # the calculations below are done on the flat map: switch off s2 while this function runs
  s2.before <- sf_use_s2()
  suppressMessages(sf_use_s2(FALSE))
  on.exit(suppressMessages(sf_use_s2(s2.before)))
  
  # land inside the boundary box ----
  land <- st_geometry(rnaturalearthdata::countries50)   # Natural Earth countries, scale 1:50 million
  if(boundary[1] < boundary[2]){
    box  <- st_bbox(c(xmin = boundary[1], xmax = boundary[2], ymin = boundary[3], ymax = boundary[4]), crs = 4326)
    land <- suppressWarnings(suppressMessages(st_crop(land, box)))
  }
  land         <- st_transform(land, proj)
  colony       <- st_transform(colony, proj)
  tracks       <- st_transform(tracks, proj)
  median.track <- st_transform(median.track, proj)
  
  # uncertainty: minimum convex polygons around 95, 75, 50 and 25 % of all tracks of each step ----
  # cut into rings, so that each place on the map belongs to one level only
  mcp_all_steps <- function(percent) st_union(calc_mcp(tracks[,"step"], percent = percent))
  mcp95 <- mcp_all_steps(95)
  mcp75 <- mcp_all_steps(75)
  mcp50 <- mcp_all_steps(50)
  mcp25 <- mcp_all_steps(25)
  level.names <- c("25 %", "50 %", "75 %", "95 %")
  uncertainty <- st_sf(level    = factor(level.names, levels = level.names),
                       geometry = c(mcp25, st_difference(mcp50, mcp25), st_difference(mcp75, mcp50), st_difference(mcp95, mcp75)))
  
  # circular colour scale for the season: one colour for each day of the year ----
  # (colours of the palette "Classic Cyclic" of Tableau; the first one belongs to 1 January)
  month.colours <- c("#1F83B4", "#12A2A8", "#2CA030", "#78A641", "#BCBD22", "#FFBF50", 
                     "#FFAA0E", "#FF7F0E", "#D63A3A", "#C7519C", "#BA43B4", "#8A60B0")
  doy.colours   <- colorRampPalette(month.colours[c(1:12, 1)])(366)
  median.track$colour <- doy.colours[as.numeric(format(median.track$dtime, "%j", tz = "UTC"))]
  
  # locations without latitude from light (equinox) ----
  equinox      <- median.track[is.na(median.track$median.solar.angle),]
  
  # lines: the track, and its connection to the capture location ----
  xy        <- st_coordinates(median.track)
  xy.colony <- st_coordinates(colony)
  path      <- st_sfc(st_linestring(xy), crs = proj)
  to.colony <- st_sfc(st_linestring(rbind(xy[1,], xy.colony)), st_linestring(rbind(xy[nrow(xy),], xy.colony)), crs = proj)
  
  # extent of the map: everything that is shown plus a margin ----
  extent   <- st_bbox(c(st_geometry(uncertainty), st_geometry(median.track), st_geometry(colony)))
  margin   <- 0.05 * max(extent[["xmax"]] - extent[["xmin"]], extent[["ymax"]] - extent[["ymin"]])
  xlim     <- c(extent[["xmin"]] - margin, extent[["xmax"]] + margin)
  ylim     <- c(extent[["ymin"]] - margin, extent[["ymax"]] + margin)
  
  # scale bar: a round number of km, about a fifth of the map width ----
  # (bottom left, or bottom right if the colour legend is at the bottom left)
  bar.km   <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
  bar.km   <- max(bar.km[bar.km <= diff(xlim) / 5], 1)
  bar.x    <- if(legend.position == "bottomleft") xlim[2] - margin - bar.km else xlim[1] + margin
  bar      <- data.frame(x = bar.x, xend = bar.x + bar.km, y = ylim[1] + margin)
  
  # smaller symbols for long tracks, so that they do not cover each other
  largest  <- min(4.5, max(2, 30 / sqrt(nrow(median.track))))
  
  p <- ggplot() +
    geom_sf(data = uncertainty, aes(alpha = .data$level), fill = "black", colour = NA) +
    geom_sf(data = mcp95, fill = NA, colour = PLOT_INK[["secondary"]], linewidth = 0.25, linetype = "dotted") +
    geom_sf(data = land, fill = "grey50", colour = "grey50", linewidth = 0.2) +
    geom_sf(data = to.colony, colour = PLOT_INK[["text"]], linewidth = 0.4, linetype = "dashed") +
    geom_sf(data = path, colour = PLOT_INK[["text"]], linewidth = 0.4) +
    geom_sf(data = median.track, aes(fill = .data$colour, size = .data$mean.rel_weight),
            shape = 21, colour = PLOT_INK[["text"]], stroke = 0.3) +
    geom_sf(data = equinox, aes(size = .data$mean.rel_weight), shape = 3, colour = PLOT_INK[["text"]], stroke = 0.4, show.legend = FALSE) +
    geom_sf(data = colony, shape = 23, size = 3.5, stroke = 0.9, fill = PLOT_INK[["white"]], colour = PLOT_INK[["text"]]) +
    geom_sf_text(data = colony, label = "Capture location", size = 3.2, colour = PLOT_INK[["text"]], 
                 nudge_x = 0.5 * margin, hjust = 0) +
    geom_segment(data = bar, aes(x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y), 
                 colour = PLOT_INK[["text"]], linewidth = 0.8) +
    geom_text(data = bar, aes(x = .data$x, y = .data$y, label = paste(bar.km, "km")), 
              size = 3.2, colour = PLOT_INK[["text"]], hjust = 0, vjust = -0.7) +
    scale_fill_identity() +
    scale_alpha_manual(values = c("25 %" = 0.26, "50 %" = 0.19, "75 %" = 0.12, "95 %" = 0.06)) +
    scale_size_continuous(range = c(0.5, 1) * largest, limits = c(0, 1), breaks = c(0.1, 0.5, 1)) +
    labs(x = NULL, y = NULL, size = "Mean weight", alpha = "Share of all tracks\n(MCP)") +
    guides(size  = guide_legend(order = 1, override.aes = list(shape = 21, fill = PLOT_INK[["secondary"]])),
           alpha = guide_legend(order = 2)) +
    theme_probGLS() +
    theme(legend.position = "right", legend.justification = "center")
  
  # colour legend: a wheel of the twelve months in one corner of the map ----
  if(legend.position != "none"){
    wheel.size <- 0.3 * min(diff(xlim), diff(ylim))
    wheel.x    <- if(legend.position %in% c("topleft", "bottomleft")) xlim[1] + c(0, wheel.size) else xlim[2] - c(wheel.size, 0)
    wheel.y    <- if(legend.position %in% c("topleft", "topright"))   ylim[2] - c(wheel.size, 0) else ylim[1] + c(0, wheel.size)
    p <- p + annotation_custom(ggplotGrob(month_wheel(month.colours)), 
                               xmin = wheel.x[1], xmax = wheel.x[2], ymin = wheel.y[1], ymax = wheel.y[2])
  }
  
  p <- p + coord_sf(crs = proj, xlim = xlim, ylim = ylim, expand = FALSE)
  
  print(p)
  invisible(p)
}


#' Internal function to draw the colour legend of plot_map
#' 
#' A wheel with one slice for each month, starting with January at the top and going clockwise.
#' @param month.colours twelve colours, January to December
#' @return A ggplot object
#' @noRd


month_wheel <- function(month.colours){
  
  slices <- data.frame(month = month.abb, start = 0:11, end = 1:12, colour = month.colours)
  
  ggplot(slices) +
    geom_rect(aes(xmin = 0, xmax = 1, ymin = .data$start, ymax = .data$end, fill = .data$colour)) +
    geom_text(aes(x = 1.32, y = (.data$start + .data$end) / 2, label = .data$month), size = 2.8, colour = PLOT_INK[["text"]]) +
    scale_fill_identity() +
    scale_x_continuous(limits = c(0, 1.6)) +
    coord_polar(theta = "y", start = 0, direction = 1) +
    theme_void()
}
