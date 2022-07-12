#rm(list = ls())

library("arrow")
library("tidyverse")
library("lubridate")
library("sf")
library("colorspace")
library("ggpubr")
library("lwgeom")
library("svglite")

# ptd       ... path to data
# ptp       ... path to plots
# col       ... colorscale used in plots
# year      ... range of years which the function selects from the parquet-files under ptd/MERGED
# leadtime  ... same as year; leadtime for which the plots are created

plot_map <- function(ptd, ptp, leadtime, season = NULL, month = NULL, year = range(2019,2020),
                     col = c("#FFFFFF", rev(sequential_hcl(4, palette = "Purples 2"))), 
                     title = "Lightning", saveas = "svgpng") { #, agg_by = NULL
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select season Or month Or none of the them to aggregate by.")
  }
  
  eu <- file.path(ptd, "shp_files", "CNTR_RG_01M_2020_4326_no_FR", "CNTR_RG_01M_2020_4326-polygon.shp")
  eu <- st_read(eu, quiet = TRUE)
  eu <- st_geometry(eu)

  ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", year[1], year[2], leadtime))
  x <- read_parquet(ptm)
  x <- rename(x, ecmwf = litota6, aldis = flash)
  
  if (any(season<=4 & season>=1)) {
    xx <- x %>%
      mutate(season = case_when(month <=2 | month == 12 ~ 1,
                                month >2 & month <= 5 ~ 2,
                                month >5 & month <= 8 ~ 3,
                                month >8 & month <= 11 ~ 4))
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + season, data = xx[xx$season==season,], FUN = mean)
    season_str <- c("DJF", "MAM", "JJA", "SON")
    title <- paste(title, season_str[season], sprintf("%d to %d %s +%02d h", year[1], year[2], season_str[season], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_+%02dh.svg", year[1], year[2], season_str[season], leadtime))
    
  } else if (any(month<=12 & month>=1)) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + month, data = x[x$month==month,], FUN = mean)
    month_str <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
    title <- paste(title, month_str[month], sprintf("%d to %d %s +%02d h", year[1], year[2], month_str[month], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_+%02dh.svg", year[1], year[2], month_str[month], leadtime))
    
  } else if (all(is.null(season), is.null(month))) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude, data = x, FUN = mean)
    title <- paste(title, sprintf("%d to %d +%02d h", year[1], year[2], leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_+%02dh.svg", year[1], year[2], leadtime))
    
  } else {
    stop("Season 1 to 4 with 1 being Winter and 4 being fall. And months from 1 to 12.")
    
  }
  
  ratio <- (max(x$latitude)-min(x$latitude))/(max(x$longitude)-min(x$longitude))
  
  #asd <- data.frame(longitude = xx$longitude, latitude = xx$latitude)
  ##asd2 <- st_sf(asd)
  #asd2 <- st_as_sf(asd, coords = c("longitude", "latitude"), )
  #asd3 <- st_geod_area(asd2)
  
  A <- ggplot(data = xx) + # size = 3
    geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = aldis), colour = "grey50", size = 0.05) +
    scale_fill_stepsn(colours = col) + #, breaks = c(0,0.1,0.2)) +
    geom_sf(data = eu, fill = NA) +
    geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
    ggtitle(title) +
    theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
    xlim(min(x$longitude), max(x$longitude)) +
    ylim(min(x$latitude), max(x$latitude))
  
  E <- ggplot(data = xx) + # size = 3
    geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = ecmwf), colour = "grey50", size = 0.05) +
    scale_fill_stepsn(colours = col) + #, breaks = c(0,1,2)
    geom_sf(data = eu, fill = NA) +
    geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
    ggtitle(title) +
    theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
    xlim(min(x$longitude), max(x$longitude)) +
    ylim(min(x$latitude), max(x$latitude))
  
  AE <- ggarrange(A, E, 
                  labels = c("ALDIS", "ECMWF"),
                  nrow = 1, ncol = 2)
  
  
  if (saveas=="svg") {
    #ggsave(substr(ptp, 26, nchar(ptp)), plot = AE, device = "svg", path = substr(ptp, 1, 25), bg = "grey50", width = 20, height = 10*ratio)#, scale = ratio)
    
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = "grey50", width = 20, height = 10*ratio)
    print(AE)
    dev.off()
    
    #svg(ptp, bg = "grey50", width = 20, height = 10*ratio)
    #print(AE)
    #dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = "grey50", width = 20, height = 10*ratio, units = "in", res = 150)
    print(AE)
    dev.off()
    
  } else if (saveas=="svgpng") {
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = "grey50", width = 20, height = 10*ratio)
    print(AE)
    dev.off()
    
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = "grey50", width = 20, height = 10*ratio, units = "in", res = 150)
    print(AE)
    dev.off()
    
  } else {
    stop("Only select svg or png or svgpng as string for saveas input.")
  }
  
  

  

  
  plot_list <- list(AE)#, time_load, time_if, time_plot, time_save)
  return(plot_list)
}

