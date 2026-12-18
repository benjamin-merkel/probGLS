#' Estimate the assumed error around a twilight event
#' 
#' This function is a visual aid to estimate the assumed error around a twilight event. The determined shape and scale parameters will be used as input for the prob_algorithm function. This function assumes that the error around a twilight event is log normal distributed. 
#' @param shape shape parameter of twilight error (in minutes)
#' @param scale scale parameter of twilight error (in minutes)
#' @param delay estimated delay of observed twilight event compared to true twilight event (in minutes)
#' @return A vector with the shape and scale parameters and three points of the error distribution (in minutes): the earliest possible error (x0) and the errors at which the probability has dropped to 50 \% (x0.5) and 10 \% (x0.1) of its maximum. The distribution is also plotted.
#' @details This function can be used to visualise the error distribution around each twilight event which will be used in the prob_algorithm function. The error is assumed to be log normal distributed. In the case of sunrises, only a small error before and a higher possible error with a long tail after the twilight event is assumed (this is reversed in the case of sunsets).
#' @import ggplot2
#' @importFrom stats dlnorm
#' @export


twilight_error_estimation <- function(shape = 2.49, scale = 0.94, delay = 0){
  
  # log normal distribution, scaled so that its highest point is 1 ----
  dat      <- data.frame(x = seq(0, 1440, 0.01))
  dat$dist <- dlnorm(dat$x, shape, scale)
  dist.max <- max(dat$dist, na.rm=T)
  x0       <- dat$x[dat$dist == dist.max][1] 
  dat$dist <- dat$dist/ dist.max
  
  # errors at which the probability has dropped to 50, 10 and 5 % ----
  x0.5     <- min(dat$x[dat$x > x0 & dat$dist > 0.495 & dat$dist < 0.505], na.rm = T)
  x0.1     <- min(dat$x[dat$x > x0 & dat$dist > 0.095 & dat$dist < 0.105], na.rm = T)
  x0.05    <- min(dat$x[dat$x > x0 & dat$dist > 0.045 & dat$dist < 0.055], na.rm = T)
  
  output   <- c(shape = shape, scale = scale, x0 = -x0 + delay, x0.5 = x0.5 - x0 + delay, x0.1 = x0.1 - x0 + delay)
  
  # plot: the highest point of the distribution is moved to the delay ----
  dat$error <- dat$x - x0 + delay
  shown     <- dat[dat$error <= x0.05 - x0 + delay + 5,]
  marks     <- data.frame(error = output[c("x0", "x0.5", "x0.1")],
                          dist  = c(0, 0.5, 0.1),
                          label = c(paste0("earliest:\n", round(output[["x0"]], 1), " min"),
                                    paste0("50 % of highest probability: ", round(output[["x0.5"]], 1), " min"),
                                    paste0("10 % of highest probability: ", round(output[["x0.1"]], 1), " min")),
                          hjust = c(1.15, -0.06, -0.06),
                          vjust = c(-0.3, 0.3, -0.6))
  
  p <- ggplot(shown, aes(x = .data$error, y = .data$dist)) +
    geom_area(fill = alpha(PLOT_COLOURS[["blue"]], 0.1)) +
    geom_vline(xintercept = 0, colour = PLOT_INK[["secondary"]], linewidth = 0.5, linetype = "dashed") +
    geom_line(colour = PLOT_COLOURS[["blue"]], linewidth = 0.8) +
    geom_point(data = marks, colour = PLOT_INK[["white"]], size = 3.6) +
    geom_point(data = marks, colour = PLOT_COLOURS[["blue"]], size = 2.4) +
    geom_text(data = marks, aes(label = .data$label, hjust = .data$hjust, vjust = .data$vjust), size = 3.4, colour = PLOT_INK[["text"]], lineheight = 0.95) +
    annotate("text", x = 0, y = 1.06, label = "no error", size = 3.4, colour = PLOT_INK[["secondary"]], hjust = -0.1) +
    scale_x_continuous(expand = expansion(mult = c(0.14, 0.02))) +
    scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.02))) +
    labs(x = "Twilight error in minutes (after a sunrise, before a sunset)", y = "Relative probability",
         subtitle = paste0("Assumed error of a twilight event: shape = ", shape, ", scale = ", scale, ", delay = ", delay, " min")) +
    theme_probGLS()
  
  print(p)
  
  return(output)
}
