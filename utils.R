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
# yearrng   ... range of yearrngs which the function selects from the parquet-files under ptd/MERGED
# col       ... colorscale used in plots
# title     ... title used in plots infront of the timeperiod shown
# saveas    ... saveas options: "svgpng", "svg", "png", how the plots are saved under ptp

plot_map <- function(ptd, ptp, leadtime,
                     season = NULL,
                     month = NULL,
                     yearrng = range(2019,2020),
                     year = yearrng,
                     col = c("#FFFFFF", sequential_hcl(5, palette = "Purples 2", power = 0.6, rev = TRUE)[2:5]), 
                     quant = c(0, .3, .5, .7, .9, 1), # quant = c(0, .3, .5, .7, .9, 1) c(.3, .5, .7, .9)
                     title = "Lightning",
                     plottype = "both",
                     saveas = "svgpng") { #, agg_by = NULL
  
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  
  if ((length(col)-length(quant)+1)!=0) { # (length(col)-length(quant)+1)!=0  # (length(col)-length(quant)-1)!=0
    stop("Length of col must be the same length as quant.") # "Length of col must be the same length as quant." # Length of col must be one longer than length of quant.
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
    #title <- paste(title, season_str[season], sprintf("%d to %d %s +%02d h", yearrng[1], yearrng[2], season_str[season], leadtime))
    #ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_+%02dh.svg", yearrng[1], yearrng[2], season_str[season], leadtime))
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime, season_str = season_str)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else if (any(month<=12 & month>=1)) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + month, data = subset(x, x$month==month), FUN = mean)
    month_str <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
    #title <- paste(title, month_str[month], sprintf("%d to %d +%02d h", yearrng[1], yearrng[2], leadtime))
    #ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_+%02dh.svg", yearrng[1], yearrng[2], month_str[month], leadtime))
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime, month_str = month_str)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else if (all(is.null(season), is.null(month))) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude, data = x, FUN = mean)
    #title <- paste(title, sprintf("%d to %d +%02d h", yearrng[1], yearrng[2], leadtime))
    #ptp <- file.path(ptp, sprintf("A_E_%d_%d_+%02dh.svg", yearrng[1], yearrng[2], leadtime))
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else {
    stop("Season 1 to 4 with 1 being Winter and 4 being fall. And months from 1 to 12.")
  }
  
  
  
  
  # Load in area file or calculate it
  #xx <- calc_area(xx) # 0.27 secs
  xx$area <- as.numeric(readRDS(file = file.path(ptd, "area.rds"))$area) # 0.0013 secs
  
  #ratio <- (max(x$latitude)-min(x$latitude))/(max(x$longitude)-min(x$longitude))
  ratio1plt <- 10/7.10
  height <- 6
  
  conv <- 100 # convert to 100 km^-2
  sep <- .03 
  legend_title <- expression("Li "*"(10 km)"^-2*"day"^-1)
  
  # Conversion
  xx$aldis <- xx$aldis/xx$area*4*conv # *4
  xx$ecmwf <- xx$ecmwf*conv
  xx$diff <- (xx$ecmwf-xx$aldis)^2*conv # (ecmwf-aldis)^2
  
  #quant <- quant  # seq(0, 1, 0.25)
  Abreaks <- as.numeric(quantile(xx$aldis, probs = quant))#*conv
  Ebreaks <- as.numeric(quantile(xx$ecmwf, probs = quant))#*conv
  
  Dbreaks <- round(as.numeric(quantile(xx$diff, probs = quant)), 7)
  
  #Amax <- ceiling(max(xx$aldis*10))/10 # ceiling(max(xx$aldis*conv*10)/10)
  #Emax <- ceiling(max(xx$ecmwf*10))/10 # ceiling(max(xx$ecmwf*conv*10)/10)
  #Amin <- floor(min(xx$aldis*10))/10 # floor(min(xx$aldis*conv*10)/10)
  #Emin <- floor(min(xx$ecmwf*10))/10 # floor(min(xx$ecmwf*conv*10)/10)
  
  #cat( c( "max aldis",max(xx$aldis), "\n", "max ecmwf",  max(xx$ecmwf), "\n" ) )
  
  #Dmax <- ceiling(max(xx$diff)*10)/10
  #Dmin <- floor(min(xx$diff)*10)/10

  
  
  ## Plot the aggregated data xx in specified plottypes
  if (plottype == "both") {
    A <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = aldis), colour = "grey50", size = sep) + # /area*4*conv
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col,
                   breaks = Abreaks[-c(1,length(Abreaks))], # Abreaks[-c(1,length(Abreaks))]  # Abreaks
                   limits = c(floor(Abreaks[1]*10)/10, ceiling(Abreaks[length(Abreaks)]*10)/10), # c(floor(Abreaks[1]*10)/10, ceiling(Abreaks[1]*10)/10) # Abreaks[c(1,length(Abreaks))], # Abreaks[c(1,length(Abreaks))] # c(Amin, Amax)
                   show.limits = TRUE, 
                   guide = "colorsteps") +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    E <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = ecmwf), colour = "grey50", size = sep) + # *conv
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col,
                   breaks = Ebreaks[-c(1,length(Ebreaks))], # Ebreaks[-c(1,length(Ebreaks))] # Ebreaks
                   limits = c(floor(Ebreaks[1]*10)/10, ceiling(Ebreaks[length(Ebreaks)]*10)/10), #c(floor(Ebreaks[1]*10)/10, ceiling(Ebreaks[1]*10)/10)  # Ebreaks[c(1,length(Ebreaks))], # Ebreaks[c(1,length(Ebreaks))] # c(Emin, Emax)
                   show.limits = TRUE, 
                   guide = "colorsteps") +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    AE <- ggarrange(A, E, 
                    labels = c("ALDIS", "ECMWF"),
                    nrow = 1, ncol = 2) #, common.legend = TRUE,legend="bottom")
    AE <- annotate_figure(AE, top = text_grob(title, color = "black", face = "bold", size = 14))
    cat(c("Abreaks", Abreaks,"\n"))
    cat(c("Ebreaks", Ebreaks,"\n"))
    #ratio1plt <- 10/7.10
    ratio <- 2*ratio1plt
    width <- height*ratio
    
    
  } else if (plottype == "diff") {
    AE <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = diff), colour = "grey50", size = sep) +
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col,
                   breaks = Dbreaks[-c(1,length(Dbreaks))], # Dbreaks[-c(1,length(Dbreaks))] # Dbreaks
                   limits = c(floor(Dbreaks[1]*10)/10, ceiling(Dbreaks[length(Dbreaks)]*10)/10), #c(floor(Dbreaks[1]*10)/10, ceiling(Dbreaks[1]*10)/10) # Dbreaks[c(1,length(Dbreaks))], # Dbreaks[c(1,length(Dbreaks))] # c(Dmin, Dmax)
                   show.limits = TRUE, 
                   guide = "colorsteps") +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    AE <- annotate_figure(AE, top = text_grob(paste(title, "squared difference ALDIS ECMWF"), color = "black", face = "bold", size = 14))
    
    ptp <- paste(substr(ptp, 1, nchar(ptp)-4), "_diff", ".svg", sep = "")
    
    ratio <- 1*ratio1plt
    width <- height*ratio
    
  } else {
    stop("plottype can be either string 'both' or 'diff'")
  }
  
  #asd <- data.frame(longitude = xx$longitude, latitude = xx$latitude)
  ##asd2 <- st_sf(asd)
  #asd2 <- st_as_sf(asd, coords = c("longitude", "latitude"), )
  #asd3 <- st_geod_area(asd2)

  save_plot(AE, ptp, width, height, saveas = saveas, bg = "grey50")
  
  plot_list <- list(AE)#, time_load, time_if, time_plot, time_save)
  return(plot_list)
}




save_plot <- function(AE, ptp, width, height, saveas = "svgpng", bg = "grey50") {
  ## Save AE plot in various data types
  respng <- 150
  
  if (saveas=="svg") {
    #ggsave(substr(ptp, 26, nchar(ptp)), plot = AE, device = "svg", path = substr(ptp, 1, 25), bg = "grey50", width = 20, height = 10*ratio)#, scale = ratio)
    
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
    #svg(ptp, bg = "grey50", width = 20, height = 10*ratio)
    #print(AE)
    #dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else if (saveas=="svgpng") {
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else {
    stop("Only select svg or png or svgpng as string for saveas input.")
  }
  
}


ptp_title_maker <- function(ptp, title, year, leadtime, season_str = NULL, month_str = NULL) {
  if (length(year)>=2) {
    if (!is.null(season_str)) {
      title <- paste(title, season_str[season], sprintf("%d to %d %s +%02d h", year[1], year[2], season_str[season], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_+%02dh.svg", year[1], year[2], season_str[season], leadtime))
      
    } else if (!is.null(month_str)) {
      title <- paste(title, month_str[month], sprintf("%d to %d +%02d h", year[1], year[2], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_+%02dh.svg", year[1], year[2], month_str[month], leadtime))
      
    } else if (all(is.null(season_str), is.null(month_str))) {
      title <- paste(title, sprintf("%d to %d +%02d h", year[1], year[2], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_+%02dh.svg", year[1], year[2], leadtime))
      
    } else {
      stop("Something seems wrong in ptp_title_maker")
    }

  } else if (length(year)<=1) {
    if (!is.null(season_str)) {
      title <- paste(title, season_str[season], sprintf("%d %s +%02d h", year[1], season_str[season], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_s%s_+%02dh.svg", year[1], season_str[season], leadtime))
      
    } else if (!is.null(month_str)) {
      title <- paste(title, month_str[month], sprintf("%d +%02d h", year[1], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_m%s_+%02dh.svg", year[1], month_str[month], leadtime))
      
    } else if (all(is.null(season_str), is.null(month_str))) {
      title <- paste(title, sprintf("%d +%02d h", year[1], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_+%02dh.svg", year[1], leadtime))
      
    } else {
      stop("Something seems wrong in ptp_title_maker")
    }
    
  } else {
    stop("Something seems wrong in ptp_title_maker")
  }
  return(list(title, ptp))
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