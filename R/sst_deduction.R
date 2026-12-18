#' SST deduction
#' 
#' SST deduction from logger temperature reading
#' @param datetime date time object as POSIXct in UTC
#' @param temp temperature readings 
#' @param temp.range min and max of temperature range
#' @param plot Logical. Plot the results if TRUE
#' @details only works with temp data that are recorded while the logger is submerged in seawater
#' @examples
#'#################################################
#'# example black browed albatross temperature data 
#'#################################################
#' 
#'# sst data ----
#'sen           <- sst_deduction(datetime = BBA_sst$dtime, temp = BBA_sst$temp, temp.range = c(-2,30))
#'
#'summary(sen)
#' @return A data.frame with one row for each day: date, SST (median of all temperature readings inside temp.range) and SST.remove (TRUE if the SST of this day is a spike: the difference to the day before multiplied by the difference to the day after is larger than 12)
#' @import ggplot2
#' @importFrom stats median
#' @export



sst_deduction <- function(datetime, temp, temp.range = c(-2, 30), plot = T){
  
  #appease R CMD check
  SST <- SST.remove <- NULL
  
  data       <- data.frame(datetime,temp)
  
  if(nrow(data)==0){
    output <- NULL
  } else {
    data$dtime <- as.POSIXct(data$datetime, tz="UTC")
    data$date  <- as.Date(data$datetime)
    
    data$temp[data$temp > temp.range[2]]<-NA
    data$temp[data$temp < temp.range[1]]<-NA
    
    temp           <- data.frame(tapply(data$temp, data$date, median, na.rm=T))
    colnames(temp) <- "SST"
    temp           <- cbind(date=as.Date(rownames(temp)), temp)
    
    temp$sst.step.before  <- temp$SST - c(NA, temp$SST[1:(nrow(temp) - 1)])
    temp$sst.step.after   <- temp$SST - c(temp$SST[2:(nrow(temp))], NA)
    temp$sst.diff         <- temp$sst.step.before * temp$sst.step.after
    temp$sst.diff2        <- temp$sst.diff
    temp$SST.remove       <- F
    
    temp$SST.remove[temp$sst.diff2>12] <- T
    
    output <- subset(temp,select=c(date, SST, SST.remove))
    
    if(plot){
      readings <- data.frame(time = data$dtime, temp = data$temp, what = "Temperature readings")
      daily    <- data.frame(time = as.POSIXct(output$date), temp = output$SST,
                             what = ifelse(output$SST.remove, "Daily SST, marked for removal", "Daily SST (median)"))
      shown    <- c("Temperature readings", "Daily SST (median)", "Daily SST, marked for removal")
      colours  <- c(PLOT_INK[["axis"]], PLOT_COLOURS[["blue"]], PLOT_COLOURS[["orange"]])
      shapes   <- c(16, 16, 4)
      sizes    <- c(1.2, 2.4, 3)
      names(colours) <- names(shapes) <- names(sizes) <- shown
      
      p <- ggplot(mapping = aes(x = .data$time, y = .data$temp)) +
        geom_line (data = readings, colour = PLOT_INK[["axis"]], linewidth = 0.4, na.rm = TRUE) +
        geom_line (data = daily, colour = PLOT_COLOURS[["blue"]], linewidth = 0.6, na.rm = TRUE) +
        geom_point(data = rbind(readings, daily), aes(colour = .data$what, shape = .data$what, size = .data$what), stroke = 1.2, na.rm = TRUE) +
        scale_colour_manual(values = colours, breaks = shown) +
        scale_shape_manual (values = shapes,  breaks = shown) +
        scale_size_manual  (values = sizes,   breaks = shown) +
        labs(x = NULL, y = "Temperature (\u00b0C)", colour = NULL, shape = NULL, size = NULL) +
        theme_probGLS()
      
      print(p)
    }
    
  }
  return(output)
}