#rm(list = ls())

library("arrow")
library("tidyverse") # for example for purr
library("lubridate")
library("sf")
library("colorspace")
library("ggpubr")
library("lwgeom")
library("svglite")
library("units")
library("DeLuciatoR") # get_dims

# ptd       ... path to data
# ptp       ... path to plots
# leadtime  ... same as yearrng; leadtime for which the plots are created
# season    ... season which data should be aggregated over
# month     ... alternatively to season: month which data should be aggregated over
# yearrng      ... range of yearrngs which the function selects from the parquet-files under ptd/MERGED
# col       ... colorscale used in plots
# title     ... title used in plots infront of the timeperiod shown
# saveas    ... saveas options: "svgpng", "svg", "png", how the plots are saved under ptp

plot_map <- function(ptd, ptp, leadtime, season = NULL, month = NULL, yearrng = range(2019,2020),
                     year = yearrng,
                     col = c("#FFFFFF", rev(sequential_hcl(4, palette = "Purples 2"))), 
                     title = "Lightning", plottype = "both", saveas = "svgpng") { #, agg_by = NULL
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  
  eu <- file.path(ptd, "shp_files", "CNTR_RG_01M_2020_4326_no_FR", "CNTR_RG_01M_2020_4326-polygon.shp")
  eu <- st_read(eu, quiet = TRUE)
  eu <- st_geometry(eu)

  ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", yearrng[1], yearrng[2], leadtime))
  x <- read_parquet(ptm)
  x <- rename(x, ecmwf = litota6, aldis = flash)

  x <- subset(x, x$year == year)
  
  
  ## Aggregate over specified time period  
  if (any(season<=4 & season>=1)) {
    xx <- x %>%
      mutate(season = case_when(month <=2 | month == 12 ~ 1,
                                month >2 & month <= 5 ~ 2,
                                month >5 & month <= 8 ~ 3,
                                month >8 & month <= 11 ~ 4))
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + season, data = subset(xx, xx$season==season), FUN = mean)
    season_str <- c("DJF", "MAM", "JJA", "SON")
    title <- paste(title, season_str[season], sprintf("%d to %d %s +%02d h", yearrng[1], yearrng[2], season_str[season], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_+%02dh.svg", yearrng[1], yearrng[2], season_str[season], leadtime))
    
  } else if (any(month<=12 & month>=1)) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + month, data = subset(x, x$month==month), FUN = mean)
    month_str <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
    title <- paste(title, month_str[month], sprintf("%d to %d +%02d h", yearrng[1], yearrng[2], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_+%02dh.svg", yearrng[1], yearrng[2], month_str[month], leadtime))
    
  } else if (all(is.null(season), is.null(month))) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude, data = x, FUN = mean)
    title <- paste(title, sprintf("%d to %d +%02d h", yearrng[1], yearrng[2], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_+%02dh.svg", yearrng[1], yearrng[2], leadtime))
    
  } else {
    stop("Season 1 to 4 with 1 being Winter and 4 being fall. And months from 1 to 12.")
  }
  
  # Load in area file or calculate it
  #xx <- calc_area(xx) # 0.27 secs
  xx$area <- as.numeric(readRDS(file = file.path(ptd, "area.rds"))$area) # 0.0013 secs
  
  #ratio <- (max(x$latitude)-min(x$latitude))/(max(x$longitude)-min(x$longitude))
  
  
  ## Plot the aggregated data xx in specified plottypes
  if (plottype == "both") {
    A <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = aldis/area*4), colour = "grey50", size = 0.05) +
      scale_fill_stepsn(colours = col) + #, breaks = c(0,0.1,0.2)) +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    E <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = ecmwf), colour = "grey50", size = 0.05) +
      scale_fill_stepsn(colours = col) + #, breaks = c(0,1,2)
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    AE <- ggarrange(A, E, 
                    labels = c("ALDIS", "ECMWF"),
                    nrow = 1, ncol = 2) #, common.legend = TRUE,legend="bottom")
    AE <- annotate_figure(AE, top = text_grob(title, color = "black", face = "bold", size = 14))
    
  } else if (plottype == "diff") {
    #xx$diff <- (xx$ecmwf-xx$aldis)^2 # (ecmwf-aldis)^2
    AE <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = (ecmwf - aldis/area*4)^2), colour = "grey50", size = 0.05) +
      scale_fill_stepsn(colours = col) + #, breaks = c(0,0.1,0.2)) +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    #AE <- annotate_figure(AE, top = text_grob(title, color = "black", face = "bold", size = 14))
    
    ptp <- paste(substr(ptp, 1, nchar(ptp)-4), "_diff", ".svg", sep = "")
    
  } else {
    stop("plottype can be either string 'both' or 'diff'")
  }
  
  #asd <- data.frame(longitude = xx$longitude, latitude = xx$latitude)
  ##asd2 <- st_sf(asd)
  #asd2 <- st_as_sf(asd, coords = c("longitude", "latitude"), )
  #asd3 <- st_geod_area(asd2)
  
  
  width <- 20
  ratio <- .5
  bg <- "grey50"

  
  save_plot(AE, ptp, width, ratio, saveas = saveas, bg = "grey50")
  


  
  plot_list <- list(AE)#, time_load, time_if, time_plot, time_save)
  return(plot_list)
}




save_plot <- function(AE, ptp, width, ratio, saveas = "svgpng", bg = "grey50") {
  ## Save AE plot in various data types

  
  if (saveas=="svg") {
    #ggsave(substr(ptp, 26, nchar(ptp)), plot = AE, device = "svg", path = substr(ptp, 1, 25), bg = "grey50", width = 20, height = 10*ratio)#, scale = ratio)
    
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = bg, width = 20, height = 10*ratio)
    print(AE)
    dev.off()
    
    #svg(ptp, bg = "grey50", width = 20, height = 10*ratio)
    #print(AE)
    #dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, width = 20, height = 10*ratio, units = "in", res = 150)
    print(AE)
    dev.off()
    
  } else if (saveas=="svgpng") {
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = bg, width = 20, height = 10*0.5)
    print(AE)
    dev.off()
    
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, width = 20, height = 10*0.5, units = "in", res = 150)
    print(AE)
    dev.off()
    
  } else {
    stop("Only select svg or png or svgpng as string for saveas input.")
  }
  
}








calc_area <- function(data, delta = .1) {
  d2 <- delta / 2
  lst <- map2(data$longitude, data$latitude,
                     function(x, y) {
                       list(
                         cbind(
                           x + c(-d2, d2, d2, -d2, -d2),
                           y + c(-d2, -d2, d2, d2, -d2)
                         )
                       )
                     }
  )
  lst <- map(lst, st_polygon)
  lst <- st_sfc(lst, crs = st_crs(4326))
  data$area <- as.numeric(set_units(st_area(lst), km^2))
  return(data)
}




