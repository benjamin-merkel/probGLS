# Filter for twilight outliers ---------------------------------------------------
#
# Sunrise and sunset times change smoothly from day to day. A twilight that lies
# far off the smooth line through its neighbours is most likely wrong, e.g.
# because the light sensor was shaded. This filter is the same as loessFilter()
# of the GeoLight package (S. Lisovski et al.) and gives the same result. It is
# kept inside probGLS so that GeoLight is no longer needed.
#
#   loess_filter()        which twilight pairs are free of outliers?
#   find_outliers()       residuals far outside the interquartile range
#   plot_loess_filter()   plot of the filter result


#' Internal function to find twilight pairs with outliers
#'
#' All sunrises (and all sunsets) are smoothed over time with a loess line.
#' Twilights whose distance to the line is more than \code{k} interquartile
#' ranges outside the middle half of all distances are outliers. This is done
#' in five rounds, from a very tolerant to the chosen limit, each time leaving
#' out the outliers found so far.
#' @param trn data.frame of twilight pairs with the columns tFirst, tSecond and type
#' @param k how many interquartile ranges a twilight may lie outside the middle half (loess.quartile given to prob_algorithm)
#' @param plot Logical. Plot the result if TRUE
#' @return A logical vector with one value for each twilight pair: TRUE if neither of its two twilights is an outlier
#' @importFrom stats loess predict residuals quantile
#' @noRd


loess_filter <- function(trn, k = 3, plot = TRUE){

  # every twilight once, in time order (tSecond of one pair is tFirst of the next)
  # type 1 = sunrise, type 2 = sunset
  twilights <- data.frame(datetime = as.numeric(c(trn$tFirst, trn$tSecond)),
                          type     = c(trn$type, ifelse(trn$type == 1, 2, 1)))
  twilights <- twilights[!duplicated(twilights$datetime),]
  twilights <- twilights[order(twilights$datetime),]

  # time of day (UTC) in hours, to the minute
  minute.of.day   <- (twilights$datetime %/% 60) %% 1440
  twilights$hours <- minute.of.day %/% 60 + (minute.of.day %% 60) / 60

  twilights$outlier <- FALSE
  twilights$smooth  <- NA_real_

  for(type in 1:2){
    this.type <- which(twilights$type == type)
    hours     <- twilights$hours[this.type]
    time      <- twilights$datetime[this.type]

    # shift the clock so that these twilights do not jump across midnight (24 -> 0):
    # choose the shift (in full hours) with the smallest jump between two twilights
    largest.jump <- sapply(0:23, function(shift) max(abs(diff((hours + shift) %% 24)), 0))
    best.shift   <- which.min(round(largest.jump, 2)) - 1
    hours        <- (hours + best.shift) %% 24

    # five rounds, from a very tolerant limit (30) to the chosen limit (k)
    outlier <- rep(FALSE, length(hours))
    for(limit in seq(30, k, length = 5)){
      distance.to.line <- as.vector(residuals(loess(hours[!outlier] ~ time[!outlier], span = 0.1)))
      new.outliers     <- find_outliers(distance.to.line, k = limit)
      outlier[!outlier][new.outliers] <- TRUE
    }

    twilights$hours  [this.type] <- hours
    twilights$outlier[this.type] <- outlier
    twilights$smooth [this.type][!outlier] <- predict(loess(hours[!outlier] ~ time[!outlier], span = 0.1))
  }

  if(plot) plot_loess_filter(twilights)

  # a twilight pair is kept if neither of its two twilights is an outlier
  outlier.times <- twilights$datetime[twilights$outlier]

  !(as.numeric(trn$tFirst) %in% outlier.times | as.numeric(trn$tSecond) %in% outlier.times)
}


#' Internal function to find outliers among residuals
#'
#' @param x vector of residuals
#' @param k how many interquartile ranges a value may lie below the first or above the third quartile
#' @return positions of the outliers in \code{x}
#' @noRd


find_outliers <- function(x, k = 3){

  quartiles <- quantile(x, probs = c(0.25, 0.75))
  iqr       <- quartiles[2] - quartiles[1]

  as.vector(which(x < quartiles[1] - k * iqr | x > quartiles[2] + k * iqr))
}


#' Internal function to plot the result of the twilight outlier filter
#'
#' @param twilights data.frame with one row for each twilight and the columns datetime (seconds since 1970), type (1 = sunrise, 2 = sunset), hours (time of day, shifted), smooth (loess line) and outlier
#' @return The ggplot object (invisibly)
#' @noRd


plot_loess_filter <- function(twilights){

  twilights$time   <- as.POSIXct(twilights$datetime, origin = "1970-01-01", tz = "UTC")
  twilights$panel  <- factor(ifelse(twilights$type == 1, "Sunrise", "Sunset"), levels = c("Sunrise", "Sunset"))
  twilights$status <- factor(ifelse(twilights$outlier, "Removed as outlier", "Kept"), levels = c("Kept", "Removed as outlier"))

  p <- ggplot(twilights, aes(x = .data$time)) +
    geom_point(aes(y = .data$hours, colour = .data$status, shape = .data$status, size = .data$status), stroke = 1) +
    geom_line(data = twilights[!twilights$outlier,], aes(y = .data$smooth, linetype = "Smooth line (loess)"),
              colour = PLOT_INK[["text"]], linewidth = 0.5) +
    facet_wrap(vars(.data$panel), ncol = 1, scales = "free_y", strip.position = "left") +
    scale_colour_manual(values = c("Kept" = PLOT_COLOURS[["blue"]], "Removed as outlier" = PLOT_COLOURS[["orange"]]), drop = FALSE) +
    scale_shape_manual (values = c("Kept" = 16, "Removed as outlier" = 4), drop = FALSE) +
    scale_size_manual  (values = c("Kept" = 1.2, "Removed as outlier" = 2.5), drop = FALSE) +
    scale_linetype_manual(values = c("Smooth line (loess)" = "solid")) +
    labs(x = NULL, y = "Time of day (hours, shifted to avoid a jump at midnight)",
         colour = NULL, shape = NULL, size = NULL, linetype = NULL) +
    theme_probGLS() +
    theme(strip.placement = "outside")

  print(p)
  invisible(p)
}
