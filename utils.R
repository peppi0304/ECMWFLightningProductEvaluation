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
library("gridGraphics") # Load base R plot into ggarange
library("autoimage")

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
                     yearrng = range(2018,2022),
                     year = yearrng,
                     col = c("#FFFFFF", sequential_hcl(5, palette = "Purples 2", power = 0.6, rev = TRUE)[2:5],
                             sequential_hcl(3, palette = "Greens 2", power = 1, rev = TRUE)[2:3]), 
                     col_diff = divergingx_hcl(10, palette = "PiYG", rev = FALSE),# PiYG #c("#FFFFFF", sequential_hcl(5, palette = "Peach", power = 0.6, rev = TRUE)[2:5]), 
                     title = "Lightning",
                     saveas = "svgpng") { 
  
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  
  if (!any(leadtime == c(6, 12, 18, 24))) {
    stop("Leadtime can only be 6, 12, 18 or 24.")
  }
  
  eu <- file.path(ptd, "shp_files", "CNTR_RG_01M_2020_4326_no_FR", "CNTR_RG_01M_2020_4326-polygon.shp")
  eu <- st_read(eu, quiet = TRUE)
  eu <- st_geometry(eu)
  
  #eu[[13]][[1]][[1]] <- matrix(c(  12,14,14,12,12,   46,46,47,47,46),ncol = 2)+0.01
  
  area <- as.numeric(readRDS(file = file.path(ptd, "area.rds"))$area) # 0.0013 secs
  
  legend_title <- expression("Li "*"(10 km)"^-2*"day"^-1)
  
  #year <- yearrng
  cat(yearrng)
  cat(year)
  
  df <- readRDS(file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d.rds", yearrng[1], yearrng[2])))
  
  #df_agg <- aggregate_data(ptp, ptm, leadtime, season, month, year, title, col, col_diff, area, df)
  
  df <- df %>%
    mutate(season = case_when(month <=2 | month == 12 ~ 1,
                              month >2 & month <= 5 ~ 2,
                              month >5 & month <= 8 ~ 3,
                              month >8 & month <= 11 ~ 4))
  #season <-3
  sums <- c(
  sum(df[df$season %in% 1,7] + df[df$season %in% 1,7+4] + df[df$season %in% 1,7+8]),
  sum(df[df$season %in% 1,8] + df[df$season %in% 1,8+4] + df[df$season %in% 1,8+8]),
  sum(df[df$season %in% 1,9] + df[df$season %in% 1,9+4] + df[df$season %in% 1,9+8]),
  sum(df[df$season %in% 1,10] + df[df$season %in% 1,10+4] + df[df$season %in% 1,10+8]),
  
  sum(df[df$season %in% 2,7] + df[df$season %in% 2,7+4] + df[df$season %in% 2,7+8]),
  sum(df[df$season %in% 2,8] + df[df$season %in% 2,8+4] + df[df$season %in% 2,8+8]),
  sum(df[df$season %in% 2,9] + df[df$season %in% 2,9+4] + df[df$season %in% 2,9+8]),
  sum(df[df$season %in% 2,10] + df[df$season %in% 2,10+4] + df[df$season %in% 2,10+8]),
  
  sum(df[df$season %in% 3,7] + df[df$season %in% 3,7+4] + df[df$season %in% 3,7+8]),
  sum(df[df$season %in% 3,8] + df[df$season %in% 3,8+4] + df[df$season %in% 3,8+8]),
  sum(df[df$season %in% 3,9] + df[df$season %in% 3,9+4] + df[df$season %in% 3,9+8]),
  sum(df[df$season %in% 3,10] + df[df$season %in% 3,10+4] + df[df$season %in% 3,10+8]),
  
  sum(df[df$season %in% 4,7] + df[df$season %in% 4,7+4] + df[df$season %in% 4,7+8]),
  sum(df[df$season %in% 4,8] + df[df$season %in% 4,8+4] + df[df$season %in% 4,8+8]),
  sum(df[df$season %in% 4,9] + df[df$season %in% 4,9+4] + df[df$season %in% 4,9+8]),
  sum(df[df$season %in% 4,10] + df[df$season %in% 4,10+4] + df[df$season %in% 4,10+8])
  
  )
  
  quants_sums <- quantile(sums, probs = seq(0,1,0.1))
  
  col_hovm_seq <- sequential_hcl(10, "Grays", rev = TRUE)
  col_hovm <- rep(NA, 16)
   
  col_hovm[which(sums>=quants_sums[1] & sums<=quants_sums[2])]=col_hovm_seq[1]
  col_hovm[which(sums>quants_sums[2] & sums<=quants_sums[3])]=col_hovm_seq[2]
  col_hovm[which(sums>quants_sums[3] & sums<=quants_sums[4])]=col_hovm_seq[3]
  col_hovm[which(sums>quants_sums[4] & sums<=quants_sums[5])]=col_hovm_seq[4]
  col_hovm[which(sums>quants_sums[5] & sums<=quants_sums[6])]=col_hovm_seq[5]
  col_hovm[which(sums>quants_sums[6] & sums<=quants_sums[7])]=col_hovm_seq[6]
  col_hovm[which(sums>quants_sums[7] & sums<=quants_sums[8])]=col_hovm_seq[7]
  col_hovm[which(sums>quants_sums[8] & sums<=quants_sums[9])]=col_hovm_seq[8]
  col_hovm[which(sums>quants_sums[9] & sums<=quants_sums[10])]=col_hovm_seq[9]
  col_hovm[which(sums>quants_sums[10] & sums<=quants_sums[11])]=col_hovm_seq[10]
  
  xmin <- rep(c(0, 1, 2, 3), each = 4)
  xmax <- rep(c(1, 2, 3, 4), each = 4)
  ymin <- rep(c(0, 6, 12, 18), times = 4)
  ymax <- rep(c(6, 12, 18, 24), times = 4)
  
  plot(c(0, 4), c(0, 24), type= "n", xlab = "", ylab = "")
  rect(xmin, ymin, xmax, ymax, density = -1, col = col_hovm)# rep(sequential_hcl(4, "Grays"), 4)) "Green"
  
  
  #legend.scale( c(quants_sums[1],quants_sums[2]),
  #              breaks = quants_sums,
  #              axis.args = list( las = 2),
  #              # ,floor(max(vmat, na.rm = TRUE)*100)/100)
  #              col = col_hovm_seq, horizontal = FALSE)
  
  Hovm <- recordPlot()
  plot.new()
  

  
  
  xdata <- list()
  for (leadtim in seq(6,72,6)) { # seq(leadtime,72,24)
    ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", yearrng[1], yearrng[2], leadtim))
    
    xdata[[length(xdata)+1]] <- aggregate_data(ptp, ptm, leadtime, season, month, year, title, col, col_diff, area)
  }
  
  
  a <- c(sum(xdata[[1]]$xx$aldis), sum(xdata[[2]]$xx$aldis), sum(xdata[[3]]$xx$aldis), sum(xdata[[4]]$xx$aldis))
  e0 <- c(sum(xdata[[1]]$xx$ecmwf), sum(xdata[[2]]$xx$ecmwf), sum(xdata[[3]]$xx$ecmwf), sum(xdata[[4]]$xx$ecmwf))
  e1 <- c(sum(xdata[[5]]$xx$ecmwf), sum(xdata[[6]]$xx$ecmwf), sum(xdata[[7]]$xx$ecmwf), sum(xdata[[8]]$xx$ecmwf))
  e2 <- c(sum(xdata[[9]]$xx$ecmwf), sum(xdata[[10]]$xx$ecmwf), sum(xdata[[11]]$xx$ecmwf), sum(xdata[[12]]$xx$ecmwf))

  histo_df <- data.frame(x = rep(c("0 to 6","6 to 12","12 to 18","18 to 24"), 4), y = c(a, e0, e1, e2), y_lab = rep(c("a","e0","e1","e2"), each = 4))
  
  Histo <- ggplot(data = histo_df, aes(x = fct_inorder(x), y = y, group = y_lab)) +
    geom_point(aes(color = y_lab)) +
    geom_line(aes(color = y_lab)) #+
    #scale_color_manual(values = c("black", sequential_hcl(4, palette = "BluGrn", power = 0.6, rev = TRUE)[2:4]))
    #geom_blank() + 
    #geom_line() +
    #geom_point() +
    #geom_bar()
    
  
  sep <- .03
  rnd <- 2
  color_bg <- "#FFFFFF" # "grey50"
  color_grid <- "grey50"
  
  
  quants_diff <- quantile(c(xdata[[leadtime/6]]$xx$diff,
                            xdata[[leadtime/6 + 4]]$xx$diff,
                            xdata[[leadtime/6 + 8]]$xx$diff),
                          probs = seq(0,1,0.1))
  
  quants <- quantile(xdata[[1]]$xx$aldis, probs = c(0.25, 0.5, 0.75, 1))
  quants[5] <- quants[4]+(quants[4]-quants[3])
  #quants[6] <- quants[4]+2*(quants[4]-quants[3])
  
  breaks <- seq(-0.5, 6.5, 1)
  breaks_diff <- seq(-0.5, 9.5, 1)
  cat(quants_diff)
  xdata[[1]]$xx <- xdata[[1]]$xx %>%
    mutate(aldis_quant = case_when(aldis == 0 ~ 0,
                                   aldis > 0 & aldis <= quants[1] ~ 1,
                                   aldis > quants[1] & aldis <= quants[2] ~ 2,
                                   aldis > quants[2] & aldis <= quants[3] ~ 3,
                                   aldis > quants[3] & aldis <= quants[4] ~ 4,
                                   aldis > quants[4] & aldis <= quants[5] ~ 5,
                                   aldis > quants[5] ~ 6))
  
  
  A <- ggplot(data = xdata[[1]]$xx) + # size = 3
    geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = aldis_quant), colour = "grey50", size = sep) + # /area*4*conv
    binned_scale(aesthetics = "fill",
                 scale_name = "stepsn", 
                 palette = function(x) col,
                 breaks = breaks[-c(1,length(breaks))], # Abreaks[-c(1,length(Abreaks))]  # Abreaks
                 limits = c(breaks[1], breaks[length(breaks)]), # c(floor(Abreaks[1]*10)/10, ceiling(Abreaks[1]*10)/10), # Abreaks[c(1,length(Abreaks))] # c(Amin, Amax)
                 show.limits = FALSE, 
                 guide = "colorsteps",
                 labels = as.character(round(c(0,quants), rnd)) #c("1.33","2","3","4","5","6","7") #c("1","2","3","4","5")) + #as.character(c(0, 0, quants, max(xdata[[1]]$xx$ecmwf)))
                 ) + 
    geom_sf(data = eu, fill = NA) +
    geom_point(data = data.frame(x = c(min(xdata[[1]]$xx$longitude), max(xdata[[1]]$xx$longitude),
                                       min(xdata[[1]]$xx$longitude), max(xdata[[1]]$xx$longitude)),
                                 y = c(min(xdata[[1]]$xx$latitude), max(xdata[[1]]$xx$latitude),
                                       max(xdata[[1]]$xx$latitude), min(xdata[[1]]$xx$latitude))),
               aes(x = x, y = y), size = 1, shape = 4) +
    labs(fill = legend_title) +
    xlim(min(xdata[[1]]$xx$longitude), max(xdata[[1]]$xx$longitude)) +
    ylim(min(xdata[[1]]$xx$latitude), max(xdata[[1]]$xx$latitude))
  
  

  E_all <- list()
  
  for (i in seq(leadtime/6,72/6,24/6)) {
    
    xdata[[i]]$xx <- xdata[[i]]$xx %>%
      mutate(ecmwf_quant = case_when(ecmwf == 0 ~ 0,
                                     ecmwf > 0 & ecmwf <= quants[1] ~ 1,
                                     ecmwf > quants[1] & ecmwf <= quants[2] ~ 2,
                                     ecmwf > quants[2] & ecmwf <= quants[3] ~ 3,
                                     ecmwf > quants[3] & ecmwf <= quants[4] ~ 4,
                                     ecmwf > quants[4] ~ 5),
             ecmwf_aldis_diff_quant = case_when(diff > quants_diff[1] & diff <= quants_diff[2] ~ 0,
                                                diff > quants_diff[2] & diff <= quants_diff[3] ~ 1,
                                                diff > quants_diff[3] & diff <= quants_diff[4] ~ 2,
                                                diff > quants_diff[4] & diff <= quants_diff[5] ~ 3,
                                                diff > quants_diff[5] & diff <= quants_diff[6] ~ 4,
                                                diff > quants_diff[6] & diff <= quants_diff[7] ~ 5,
                                                diff > quants_diff[7] & diff <= quants_diff[8] ~ 6,
                                                diff > quants_diff[8] & diff <= quants_diff[9] ~ 7,
                                                diff > quants_diff[9] & diff <= quants_diff[10] ~ 8,
                                                diff > quants_diff[10] & diff <= quants_diff[11] ~ 9))
    
    E <- ggplot(data = xdata[[i]]$xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = ecmwf_quant), colour = "grey50", size = sep) + # *conv
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col,
                   breaks = breaks[-c(1,length(breaks))], # Ebreaks[-c(1,length(Ebreaks))] # Ebreaks
                   limits = c(breaks[1], breaks[length(breaks)]), #c(floor(Ebreaks[1]*10)/10, ceiling(Ebreaks[1]*10)/10), # Ebreaks[c(1,length(Ebreaks))] # c(Emin, Emax)
                   show.limits = FALSE, 
                   guide = "colorsteps",
                   labels = as.character(round(c(0,quants), digits = rnd))) +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude),
                                         min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude)),
                                   y = c(min(xdata[[i]]$xx$latitude), max(xdata[[i]]$xx$latitude),
                                         max(xdata[[i]]$xx$latitude), min(xdata[[i]]$xx$latitude))),
                 aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      xlim(min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude)) +
      ylim(min(xdata[[i]]$xx$latitude), max(xdata[[i]]$xx$latitude))
    
    E_diff <- ggplot(data = xdata[[i]]$xx) + # size = 3
      geom_tile(aes(x = longitude + 0.05, y = latitude + 0.05, fill = ecmwf_aldis_diff_quant), colour = "grey50", size = sep) +
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col_diff,
                   breaks = breaks_diff[-c(1,length(breaks_diff))], #xdata[[i]]$breaks$Dbreaks[-c(1,length(xdata[[i]]$breaks$Dbreaks))], # Dbreaks[-c(1,length(Dbreaks))] # Dbreaks
                   limits = c(breaks_diff[1], breaks_diff[length(breaks_diff)]), #c(xdata[[i]]$breaks$Dbreaks[1], xdata[[i]]$breaks$Dbreaks[length(xdata[[1]]$breaks$Dbreaks)]), #c(floor(Dbreaks[1]*10)/10, ceiling(Dbreaks[1]*10)/10), # Dbreaks[c(1,length(Dbreaks))] # c(Dmin, Dmax)
                   show.limits = FALSE, 
                   guide = "colorsteps",
                   labels = as.character(round(c(quants_diff[-c(1,length(quants_diff))]), digits = rnd))) +
      geom_sf(data = eu, fill = NA) +
      geom_point(data = data.frame(x = c(min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude),
                                         min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude)),
                                   y = c(min(xdata[[i]]$xx$latitude), max(xdata[[i]]$xx$latitude),
                                         max(xdata[[i]]$xx$latitude), min(xdata[[i]]$xx$latitude))),
                 aes(x = x, y = y), size = 1, shape = 4) +
      labs(fill = legend_title) +
      xlim(min(xdata[[i]]$xx$longitude), max(xdata[[i]]$xx$longitude)) +
      ylim(min(xdata[[i]]$xx$latitude), max(xdata[[i]]$xx$latitude))
    
    
    E_all[[length(E_all)+1]] <- list(E = E, E_diff = E_diff)
  }
  

  TR <- ggarrange(Histo, Hovm,
                 labels = c("Histo", "Hovmoeller"),
                 nrow = 1, ncol = 2)
  
  AE <- ggarrange(A, TR,
                  E_all[[1]]$E, E_all[[1]]$E_diff,
                  E_all[[2]]$E, E_all[[2]]$E_diff,
                  E_all[[3]]$E, E_all[[3]]$E_diff,
                  labels = c("ALDIS", "",
                             "ECMWF +0 day","ECMWF - ALDIS +0 day",
                             "ECMWF +1 day","ECMWF - ALDIS +1 day",
                             "ECMWF +2 day","ECMWF - ALDIS +2 day"),
                  nrow = 4, ncol = 2)
  
  
  title <- xdata[[1]]$title
  ptp <- xdata[[1]]$ptp
  
  AE <- annotate_figure(AE, top = text_grob(title, color = "black", face = "bold", size = 14))
  #AE_diff <- annotate_figure(AE_diff, top = text_grob(paste(title, "difference ECMWF - ALDIS"), color = "black", face = "bold", size = 14))
  
  ratio1plt <- 10/7.10
  height <- 6*4
  
  ratio <- 2/4*ratio1plt
  width <- height*ratio
  
  
  
  save_plot(AE, ptp, width, height, saveas = saveas, bg = color_bg)
  
  
  #save_plot(AE_diff, ptp_diff, width_diff, height, saveas = saveas, bg = color_bg)
  plot_list <- list(AE = AE)
  
  return(plot_list)
}






combine_leadtimes <- function(ptd, yearrng) {
  all_leadtimes <- seq(6, 72, 6)
  ptm <- c()
  x <- list()
  for (leadtim in all_leadtimes) {
    ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", yearrng[1], yearrng[2], leadtim))
    x[[length(x)+1]] <- read_parquet(ptm)
  }
  

  df <- data.frame(latitude = x[[1]]$latitude, 
                   time = x[[1]]$time, 
                   longitude = x[[1]]$longitude, 
                   aldis = x[[1]]$flash, 
                   month = x[[1]]$month, 
                   year = x[[1]]$year)
  
  for (i in all_leadtimes/6) {
    df[[length(df)+1]] <- x[[i]]$litota6
  }
  
  
  rm(x)
  gc()
  
  saveRDS(df, file = file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d.rds", yearrng[1], yearrng[2])))
  #name <- c(as.character(all_leadtimes))
  #datafr <- data.frame()
  #df <- append(df, x[[1]]$litota6)
}






aggregate_data <- function(ptp, ptm, leadtime, season, month, year, title, col, col_diff, area, df) {
  #ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", yearrng[1], yearrng[2], 6))
  x <- read_parquet(ptm)
  x <- rename(x, ecmwf = litota6, aldis = flash)
  
  #x <- df
  
  ## Aggregate over specified time period  
  if (any(season<=4 & season>=1)) {
    x <- x %>%
      mutate(season = case_when(month <=2 | month == 12 ~ 1,
                                month >2 & month <= 5 ~ 2,
                                month >5 & month <= 8 ~ 3,
                                month >8 & month <= 11 ~ 4))# aldis, V7, V8, V9, V10, V11, V12, V13, V14, V15, V16, V17, V18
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
  
  
  # New Conversion
  #conv <- 100 # convert to 100 km^-2
  #xx <- xx %>%  mutate(across(c(V7, V8, V9, V10, V11, V12, V13, V14, V15, V16, V17, V18), function(x) x*conv))
  
  #xx$aldis <- xx$aldis/area*4*conv # *4 from "per 6 hours" to "per day"
  
  #for (i in seq(4,15,1)) {
  #  xx[,i+12] <- xx[,i] - xx[,3]
  #}
  
  # Conversion
  conv <- 100 # convert to 100 km^-2
  
  xx$aldis <- xx$aldis/area*4*conv # *4 from "per 6 hours" to "per day"
  xx$ecmwf <- xx$ecmwf*conv
  xx$diff <- (xx$ecmwf-xx$aldis) #xx$diff <- (xx$ecmwf-xx$aldis)^2 # (xx$ecmwf-xx$aldis)^2*conv
  
  quant <- c(0.25, 0.5, 0.75, 1)
  AEbreaks <- as.numeric(quantile(xx$aldis, probs = quant))
  
  col_length <- length(col_diff)+1
  diff_break <- seq(max(abs(xx$diff))/(col_length/2), max(abs(xx$diff)), max(abs(xx$diff))/(col_length/2))
  
  breaks <- list(AEbreaks = seq(0, max(c(xx$ecmwf,xx$aldis)),
                                max(c(xx$ecmwf,xx$aldis))/length(col)),
                 Dbreaks = c(-rev(diff_break), diff_break))
  
  return(list(xx = xx, title = title, ptp = ptp, breaks = breaks))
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