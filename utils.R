#rm(list = ls())

library("arrow") # for read_parquet
library("tidyverse") # for example for purr
#library("lubridate")
library("sf") # st_area
library("colorspace") # hcl colors
library("ggpubr") # "annotate_figure" "ggarrange" "text_grob"
#library("lwgeom")
library("svglite") # saving plots in svg
library("units") # for calc_area
#library("DeLuciatoR") # get_dims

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
                     yearrng = range(2019,2021),
                     year = yearrng,
                     col = c("#FFFFFF", sequential_hcl(5, palette = "Purples 2", power = 0.6, rev = TRUE)[2:5]), 
                     col_diff = diverging_hcl(7, palette = "Tropic"), #c("#FFFFFF", sequential_hcl(5, palette = "Peach", power = 0.6, rev = TRUE)[2:5]), 
                     #breaks = c(0.15, 0.5, 0.7),
                     #breaks_diff = c(),
                     quant = c(0, .4, .6, .8, .9, 1), # quant = c(0, .3, .5, .7, .9, 1) c(.3, .5, .7, .9)
                     title = "Lightning",
                     plottype = NULL,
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
  #st_crs(eu) <- 4326

  ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", yearrng[1], yearrng[2], leadtime))
  x <- read_parquet(ptm)
  x <- rename(x, ecmwf = litota6, aldis = flash)

  
  ## Aggregate over specified time period  
  if (any(season<=4 & season>=1)) {
    x <- x %>%
      mutate(season = case_when(month <=2 | month == 12 ~ 1,
                                month >2 & month <= 5 ~ 2,
                                month >5 & month <= 8 ~ 3,
                                month >8 & month <= 11 ~ 4))
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + season, data = x[x$season %in% season, ], FUN = mean) # subset(xx, xx$season==season)
    
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime, season = season)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else if (any(month<=12 & month>=1)) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude + month, data = x[x$month %in% month, ], FUN = mean) # subset(x, x$month==month)
    
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime, month = month)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else if (all(is.null(season), is.null(month))) {
    xx <- aggregate(cbind(ecmwf, aldis) ~ latitude + longitude, data = x[x$year %in% year, ], FUN = mean)
    
    ptp_title <- ptp_title_maker(ptp, title, year, leadtime)
    title <- ptp_title[[1]]
    ptp <- ptp_title[[2]]
    
  } else {
    stop("For yearly plots season and month variable must be NULL. Season 1 to 4 with 1 being Winter and 4 being fall. And months from 1 to 12.")
  }
  
  color_bg <- "#FFFFFF" # "grey50"
  color_grid <- "grey50"
  
  
  # Load in area file or calculate it
  #xx$area <- calc_area(xx) # 0.27 secs
  xx$area <- as.numeric(readRDS(file = file.path(ptd, "area.rds"))$area) # 0.0013 secs
  
  #ratio <- (max(x$latitude)-min(x$latitude))/(max(x$longitude)-min(x$longitude))
  ratio1plt <- 10/7.10
  height <- 6
  
  conv <- 100 # convert to 100 km^-2
  sep <- .03 
  legend_title <- expression("Li "*"(10 km)"^-2*"day"^-1)
  
  # Conversion
  xx$aldis <- xx$aldis/xx$area*4*conv # *4 from "per 6 hours" to "per day"
  xx$ecmwf <- xx$ecmwf*conv
  xx$diff <- (xx$ecmwf-xx$aldis) #xx$diff <- (xx$ecmwf-xx$aldis)^2 # (xx$ecmwf-xx$aldis)^2*conv
  
  
  #quant <- quant  # seq(0, 1, 0.25)
  Abreaks <- as.numeric(quantile(xx$aldis, probs = quant))#*conv
  Ebreaks <- as.numeric(quantile(xx$ecmwf, probs = quant))#*conv
  
  AEbreaks <- as.numeric(quantile(c(xx$ecmwf,xx$aldis), probs = quant))
  Abreaks <- AEbreaks
  Ebreaks <- AEbreaks
  
  Diff_positives <- xx$diff[xx$diff >0]
  Diff_negatives <- xx$diff[xx$diff <0]
  
  #cat(length(Diff_positives), "\n")
  #cat(length(Diff_negatives), "\n")
  
  probs <- c(0.25, 0.5, 0.75, 1)
  #Dbreaks <- as.numeric(c(quantile(Diff_negatives, probs = probs), quantile(Diff_positives, probs = probs)))
  Dbreaks <- as.numeric(quantile(abs(xx$diff), probs = probs))
  Dbreaks <- c(-rev(Dbreaks), Dbreaks)
  #cat(Dbreaks, "\n")
  
  #Dbreaks <- round(as.numeric(quantile(xx$diff, probs = quant)), 7)
  
  #Amax <- ceiling(max(xx$aldis*10))/10 # ceiling(max(xx$aldis*conv*10)/10)
  #Emax <- ceiling(max(xx$ecmwf*10))/10 # ceiling(max(xx$ecmwf*conv*10)/10)
  #Amin <- floor(min(xx$aldis*10))/10 # floor(min(xx$aldis*conv*10)/10)
  #Emin <- floor(min(xx$ecmwf*10))/10 # floor(min(xx$ecmwf*conv*10)/10)
  
  #cat( c( "max aldis",max(xx$aldis), "\n", "max ecmwf",  max(xx$ecmwf), "\n" ) )
  
  #Dmax <- ceiling(max(xx$diff)*10)/10
  #Dmin <- floor(min(xx$diff)*10)/10

  #cat(c("Abreaks", Abreaks,"\n"))
  #cat(c("Ebreaks", Ebreaks,"\n"))
  #cat(c("Dbreaks", Dbreaks,"\n"))
  
  
  ## Plot the aggregated data xx in specified plottypes
  #if (plottype == "both") {
  #if (is.null(plottype)) {
  #if ( all( !grepl("ae", plttype), !grepl("diff", plttype)) ) {stop("Only 'ae', 'diff' or 'ae diff' for plttype")}
  #if (grepl("ae", plttype)) {} if (grepl("diff", plttype)) {}

  A <- ggplot(data = xx) + # size = 3
    geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = aldis), colour = "grey50", size = sep) + # /area*4*conv
    binned_scale(aesthetics = "fill",
                 scale_name = "stepsn", 
                 palette = function(x) col,
                 breaks = Abreaks[-c(1,length(Abreaks))], # Abreaks[-c(1,length(Abreaks))]  # Abreaks
                 limits = c(floor(Abreaks[1]*10)/10, ceiling(Abreaks[length(Abreaks)]*10)/10), # c(floor(Abreaks[1]*10)/10, ceiling(Abreaks[1]*10)/10), # Abreaks[c(1,length(Abreaks))] # c(Amin, Amax)
                 show.limits = TRUE, 
                 guide = "colorsteps",
                 labels = ~ round(.x, 3)) +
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
                 limits = c(floor(Ebreaks[1]*10)/10, ceiling(Ebreaks[length(Ebreaks)]*10)/10), #c(floor(Ebreaks[1]*10)/10, ceiling(Ebreaks[1]*10)/10), # Ebreaks[c(1,length(Ebreaks))] # c(Emin, Emax)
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
  
  #ratio1plt <- 10/7.10
  ratio <- 2*ratio1plt
  width <- height*ratio
  
  save_plot(AE, ptp, width, height, saveas = saveas, bg = color_bg)
  
  
  if (is.null(plottype)) {
    plot_list <- list(AE = AE)
  }
  
  else if (plottype == "+diff") {
    AE_diff <- ggplot(data = xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = diff), colour = "grey50", size = sep) +
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col_diff,
                   breaks = Dbreaks[-c(1,length(Dbreaks))], # Dbreaks[-c(1,length(Dbreaks))] # Dbreaks
                   limits = c(floor(Dbreaks[1]*10)/10, ceiling(Dbreaks[length(Dbreaks)]*10)/10), #c(floor(Dbreaks[1]*10)/10, ceiling(Dbreaks[1]*10)/10), # Dbreaks[c(1,length(Dbreaks))] # c(Dmin, Dmax)
                   show.limits = TRUE, 
                   guide = "colorsteps",
                   labels = ~ round(.x, 3)) +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(x$longitude), max(x$longitude), min(x$longitude), max(x$longitude)), y = c(min(x$latitude), max(x$latitude), max(x$latitude), min(x$latitude))), aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      #ggtitle(title) +
      #theme(aspect.ratio = ratio, plot.title = element_text(hjust = 0.5)) +
      xlim(min(x$longitude), max(x$longitude)) +
      ylim(min(x$latitude), max(x$latitude))
    
    AE_diff <- annotate_figure(AE_diff, top = text_grob(paste(title, "difference ECMWF - ALDIS"), color = "black", face = "bold", size = 14))
    
    ptp_diff <- paste(substr(ptp, 1, nchar(ptp)-4), "_diff", ".svg", sep = "")
    
    ratio_diff <- 1*ratio1plt
    width_diff <- height*ratio_diff
    
    save_plot(AE_diff, ptp_diff, width_diff, height, saveas = saveas, bg = color_bg)
    plot_list <- list(AE = AE, AE_diff = AE_diff)
    
  } else {
    stop("plottype can be either 'NULL' or '+diff'")
  }
  
  #asd <- data.frame(longitude = xx$longitude, latitude = xx$latitude)
  ##asd2 <- st_sf(asd)
  #asd2 <- st_as_sf(asd, coords = c("longitude", "latitude"), )
  #asd3 <- st_geod_area(asd2)
  
  #plot_list <- list(AE = AE, AE_diff = AE_diff)#, time_load, time_if, time_plot, time_save)
  return(plot_list)
}




save_plot <- function(AE, ptp, width, height, saveas = "svgpng", bg = color_bg) {
  ## Save AE plot in various data types
  respng <- 150
  
  if (saveas=="svg") {
    #ggsave(substr(ptp, 26, nchar(ptp)), plot = AE, device = "svg", path = substr(ptp, 1, 25), bg = color_bg, width = 20, height = 10*ratio)#, scale = ratio)
    
    #svglite not faster than svg but half the space for plots
    svglite(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
    #svg(ptp, bg = color_bg, width = 20, height = 10*ratio)
    #print(AE)
    #dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else if (saveas=="svgpng") {
    #svglite not faster than svg but half the space for plots
    #print(c("ptp",ptp))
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


ptp_title_maker <- function(ptp, title, year, leadtime, season = NULL, month = NULL) {
  season_str <- c("DJF", "MAM", "JJA", "SON")
  month_str <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  
  if (length(year)>=2) {
    if (!is.null(season)) {
      title <- paste(title, season_str[season], sprintf("from %d to %d +%02d h", year[1], year[2], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_+%02dh.svg", year[1], year[2], season_str[season], leadtime))
      
    } else if (!is.null(month)) {
      title <- paste(title, month_str[month], sprintf("%d to %d +%02d h", year[1], year[2], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_+%02dh.svg", year[1], year[2], month_str[month], leadtime))
      
    } else if (all(is.null(season), is.null(month))) {
      title <- paste(title, sprintf("%d to %d +%02d h", year[1], year[2], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_%d_+%02dh.svg", year[1], year[2], leadtime))
      
    } else {
      stop("Something seems wrong in ptp_title_maker")
    }

  } else if (length(year)<=1) {
    if (!is.null(season)) {
      title <- paste(title, season_str[season], sprintf("from %d +%02d h", year[1], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_s%s_+%02dh.svg", year[1], season_str[season], leadtime))
      
    } else if (!is.null(month)) {
      title <- paste(title, month_str[month], sprintf("%d +%02d h", year[1], leadtime))
      ptp <- file.path(ptp, sprintf("A_E_%d_m%s_+%02dh.svg", year[1], month_str[month], leadtime))
      
    } else if (all(is.null(season), is.null(month))) {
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