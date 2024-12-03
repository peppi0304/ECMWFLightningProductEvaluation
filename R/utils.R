rm(list = ls())

library("conflicted")
library("arrow") # for read_parquet
library("tidyverse") # for example for purr
library("sf") # st_area
library("colorspace") # hcl colors
library("ggplot2")
library("ggpubr") # "annotate_figure" "ggarrange" "text_grob"
library("svglite") # saving plots in svg
library("units") # for calc_area
library("gridGraphics") # Load base R plot into ggarange
library("autoimage")
library("scales") # for scientific labels and hue_pal
library("formatdown")
library("gtable") # add empty gtable to plot_map
library("prettyR") # for decimal.align for the labels
library("metR") # geom_relief
library("raster") # getData
#library("evoper") # for Magnitude library("ivmte")
Sys.setenv("TZ" = "UTC")


#' Plot map
#'
#' Plots a 4x2 plot including ALDIS and ECMWF data and its difference + a
#' distribution of the ALDIS and ECMWF data
#'
#' @param ptd Path To Data: Path where atleast the parquet files or optionally
#' the combine_leadtime or aggregate_data files are stored
#' @param ptp Path To Plot: Path where the created plots are saved to
#' @param leadtime Time of the day which the data is displayed of: So leadtime 6 
#' means data from 0 to 6 UTC
#' @param season Optional variable which season. NULL for the whole year, 1 for 
#' winter DJF, 2 for spring MAM, 3 for summer JJA, 4 for fall SON
#' @param month Optional month which data should be displayed of in numbers 
#' starting with 1 for January
#' @param year Vector of length 1 or 2 of the time which data
#' should be displayed for
#' @param col Hex color vector of the ECMWF and ALDIS plots
#' @param col_diff Hex color vector for the difference plots ECMWF-ALDIS plots
#' @param title Title of the plot that gets added infront of the timeframe
#' @param saveas A string with what filetype the plot should be saved as.
#' Either "pdf", "png" or "pdfpng"
#'
#' @return Returns a list where the complete plot is saved
#' @export
#'
#' @examples
#' 
#' # Plots a map for data from 12 to 18 UTC of the default timeperiod
#' # 2019 to 2022,
#' # saves it to "E:/project/plots" as svg and png file
#' AE18 <- plot_map(file.path("E:", "Uni", "Masterarbeit", "data"),
#' file.path("E:", "Uni", "Masterarbeit", "plots"), 18)
#' 
#' 
#' # Plots a map for data from 18 to 24 UTC of the default timeperiod
#' # 2019 to 2022 for season 3 which is the summer season,
#' # saves it to "E:/project/plots" as svg and png file
#' AE24_s3 <- plot_map(file.path("E:", "Uni", "Masterarbeit", "data"),
#' file.path("E:", "Uni", "Masterarbeit", "plots"), 24, season = 3)
#' 
#' 
#' # Plots a map for data from 18 to 24 UTC of the default timeperiod
#' # 2019 to 2022 for month 7 which is July,
#' # saves it to "E:/project/plots" as svg and png file
#' AE24_m7 <- plot_map(file.path("E:", "Uni", "Masterarbeit", "data"),
#' file.path("E:", "Uni", "Masterarbeit", "plots"), 24, month = 7)
#' 
plot_map <- function(ptd, ptp, leadtime_ini = NULL,
                     season = NULL,
                     month = NULL,
                     year = c(2019,2022),
                     saveas = "pdfpng",
                     output = FALSE) { 
  
  # Check if only one of the two season or month
  # is selected for aggregating the data
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of them to aggregate by.")
  }
  # Check if valid leadtime was selected
  if (!any(leadtime_ini == c(6, 12, 18, 24)) & !is.null(leadtime_ini)) {
    stop("Leadtime can only be 6, 12, 18 or 24.")
  }
  # Check if the year range over which should be plotted over
  # is only one year or start to end period
  if (length(year)>2) {
    stop("Length of year vector can only be 1 or 2")
  }
  
  # Read in polygon shape of countries for better orientation
  eu <- file.path(ptd, "shp_files", "CNTR_RG_01M_2020_4326_no_FR",
                  "CNTR_RG_01M_2020_4326-polygon.shp")
  eu <- st_read(eu, quiet = TRUE)
  eu <- st_geometry(eu)
  sf_use_s2(FALSE)
  #st_crs(eu) <- 4326
  
  title <- "Lightning"
  
  
  if (is.null(leadtime_ini)) {
    leadtime <- c(6, 12, 18, 24)
    
    df <- list()
    
    for (i in seq(1, length(leadtime))) {
      # Get corresponding title and paths for reading the the aggregated data,
      # making a title and saving the plot
      tpm <- title_path_maker(ptd, ptp, leadtime[i], year, title, season, month)
      
      # Check if aggregated data exists and read it in, otherwise calculate it first
      if (file.exists(tpm$ptagg)) {
        df[[i]] <- readRDS(tpm$ptagg)
      } else if (!file.exists(tpm$ptagg)) {
        df[[i]] <- aggregate_data(ptd, ptp, leadtime[i], year, title, season, month,
                                  output = TRUE)
      }
    }
    
    #dais <- c(1, 2, 3)
    
    x <- data.frame(longitude = df[[1]]$longitude, latitude = df[[1]]$latitude)
    
    x$aldis <- (df[[1]]$aldis + df[[2]]$aldis + df[[3]]$aldis + df[[4]]$aldis)/4
    x["litota_06"] <- (df[[1]][sprintf("litota_%02d", leadtime[1])] + 
                         df[[2]][sprintf("litota_%02d", leadtime[2])] +
                         df[[3]][sprintf("litota_%02d", leadtime[3])] +
                         df[[4]][sprintf("litota_%02d", leadtime[4])])/4
    x["litota_30"] <- (df[[1]][sprintf("litota_%02d", leadtime[1] + 24)] + 
                         df[[2]][sprintf("litota_%02d", leadtime[2] + 24)] +
                         df[[3]][sprintf("litota_%02d", leadtime[3] + 24)] +
                         df[[4]][sprintf("litota_%02d", leadtime[4] + 24)])/4
    x["litota_54"] <- (df[[1]][sprintf("litota_%02d", leadtime[1] + 48)] + 
                         df[[2]][sprintf("litota_%02d", leadtime[2] + 48)] +
                         df[[3]][sprintf("litota_%02d", leadtime[3] + 48)] +
                         df[[4]][sprintf("litota_%02d", leadtime[4] + 48)])/4
    
    x["E_A_diff_06"] <- (df[[1]][sprintf("E_A_diff_%02d", leadtime[1])] + 
                           df[[2]][sprintf("E_A_diff_%02d", leadtime[2])] +
                           df[[3]][sprintf("E_A_diff_%02d", leadtime[3])] +
                           df[[4]][sprintf("E_A_diff_%02d", leadtime[4])])/4
    x["E_A_diff_30"] <- (df[[1]][sprintf("E_A_diff_%02d", leadtime[1] + 24)] +
                           df[[2]][sprintf("E_A_diff_%02d", leadtime[2] + 24)] +
                           df[[3]][sprintf("E_A_diff_%02d", leadtime[3] + 24)] +
                           df[[4]][sprintf("E_A_diff_%02d", leadtime[4] + 24)])/4
    x["E_A_diff_54"] <- (df[[1]][sprintf("E_A_diff_%02d", leadtime[1] + 48)] + 
                           df[[2]][sprintf("E_A_diff_%02d", leadtime[2] + 48)] +
                           df[[3]][sprintf("E_A_diff_%02d", leadtime[3] + 48)] +
                           df[[4]][sprintf("E_A_diff_%02d", leadtime[4] + 48)])/4
    rm(df)
    leadtime <- 6
    tpm$title <- substr(tpm$title, 1, nchar(tpm$title)-22)
    tpm$ptp <- paste0(substr(tpm$ptp, 1, nchar(tpm$ptp)-15), ".svg")
    
  } else {
    leadtime <- leadtime_ini
    # Get corresponding title and paths for reading the the aggregated data,
    # making a title and saving the plot
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title, season, month)
    
    # Check if aggregated data exists and read it in, otherwise calculate it first
    if (file.exists(tpm$ptagg)) {
      x <- readRDS(tpm$ptagg)
    } else if (!file.exists(tpm$ptagg)) {
      x <- aggregate_data(ptd, ptp, leadtime, year, title, season, month,
                          output = TRUE)
    }
  }
  
  
  
  
  
  
  

  # Make quantiles of ALDIS data
  quants <- quantile(x$aldis, probs = c(0.25, 0.5, 0.75, 1), names = FALSE, type = 5)
  #quants2 <- quantile(x$aldis[x$aldis>0], probs = c(0.25, 0.5, 0.75, 1), names = FALSE, type = 5)
  # Add two more "quantiles for when ECMWF data is outside of those quantiles
  # A above and below "125%-quantile"
  #quants <- c(0, 0, quants,
  #            quants[4] + (quants[4]-quants[3]),
  #            quants[4] + 2*(quants[4]-quants[3]))
  quants <- c(0, 0, quants,
              quants[4] + (quants[4]-quants[3]))
  
  #quants2 <- c(0, 0, quants2,
  #            quants2[4] + (quants2[4]-quants2[3]),
  #            quants2[4] + 2*(quants2[4]-quants2[3]))
  
  # All leadtimes for each day
  all_leadtimes <- seq(leadtime, 72, 24)
  # Create one vector of deciles for all leadtime differences
  # between ECMWF and ALDIS
  quants_diff <- quantile(c(x[[sprintf("E_A_diff_%02d", all_leadtimes[1])]], #[,1]
                            x[[sprintf("E_A_diff_%02d", all_leadtimes[2])]],
                            x[[sprintf("E_A_diff_%02d", all_leadtimes[3])]]),
                          probs = seq(0, 1, 0.1), names = FALSE, type = 5)
  
  col <- diverging_hcl(n = 9, h = c(245, 125), c = c(30, 80), l = c(30, 100), power = c(1.3, 1.3))
  col <- col[c(5:1, 7, 9)] # technically here would only need col[c(5:1, 7)] when quants is 7 long
  col_diff <- diverging_hcl(n = 19, h = c(340, 128), c = c(100, 120), l = c(30, 90), power = c(0.7, 1.3))
  
  #col_diff <- diverging_hcl(n = 19, h = c(359, 228), c = c(50, 68), l = c(30, 90), power = c(0.7, 1.3))
  #col_diff <- diverging_hcl(n = 19, h = c(359, 228), c = c(50, 100), l = c(30, 90), power = c(0.7, 1.3))
  
  half_length <- (length(col_diff)-1)/2
  mid <- half_length + 1
  
  #col_diff2 <- diverging_hcl(19, palette = "Cyan-Magenta", c = 110, l = c(40, 100), power = 1.3, rev = TRUE)
  #swatchplot(col, col_diff, col_diff2)
  
  
  quants_diff_neg <- rev(quants_diff[quants_diff<0])
  quants_diff_pos <- quants_diff[quants_diff>=0]
  
  col_diff_neg <- rev(col_diff[1:(mid-1)])
  col_neg_pos <- col_diff[mid] #"grey85" # "#C6C6C6"# "#A3A3A3"  #col_diff[mid]
  col_diff_pos <- col_diff[(mid+1):length(col_diff)]
  
  
  #swatchplot(col_diff, col_diff_neg, col_neg_pos, col_diff_pos)
  
  new_col <- c()
  for (i in seq(2, length(quants), 1)) {
    if (quants[i-1]==0 & quants[i]==0) {
      new_col[i-1] <- "#FFFFFF"
    } else if (quants[i-1]==quants[i]) {
      if (i>=7) {
        new_col[i-1] <- col[i-1]
      } else {
        new_col[i-1] <- new_col[i-2]
      }
    } else {
      new_col[i-1] <- col[i-1]
    }
  }
  
  col <- new_col
  
  new_col_diff_neg <- c()
  for (i in seq(2, length(quants_diff_neg), 1)) {
    if (i==2 & (quants_diff_neg[i-1]==quants_diff_neg[i])) {
      new_col_diff_neg[i-1] <- col_diff_neg[i]
    } else if (quants_diff_neg[i-1]==quants_diff_neg[i]) {
      new_col_diff_neg[i-1] <- new_col_diff_neg[i-2]
    } else {
      new_col_diff_neg[i-1] <- col_diff_neg[i]
    }
  }
  
  quants_diff_neg <- rev(quants_diff_neg)
  col_diff_neg <- rev(new_col_diff_neg)
  
  #i = 3
  new_col_diff_pos <- c()
  c0 <- 0
  for (i in seq(2, length(quants_diff_pos), 1)) {
    if (quants_diff_pos[i-1]==0 & quants_diff_pos[i]==0) {
      new_col_diff_pos[i-1] <- "#FFFFFF"
      c0 <- c0 + 1
    } else if (quants_diff_pos[i-1]==quants_diff_pos[i]) {
      new_col_diff_pos[i-1] <- new_col_diff_pos[i-2]
    } else {
      new_col_diff_pos[i-1] <- col_diff_pos[i-1-c0]
    }
  }
  
  col_diff_pos <- new_col_diff_pos
  
  
  col_diff <- c(col_diff_neg, col_neg_pos, col_diff_pos)
  
  uniq_quants <- unique(quants)
  uniq_lab_ind <- (match(uniq_quants, quants)-1)[-1]
  
  uniq_quants_diff <- unique(quants_diff)
  uniq_lab_diff <- match(uniq_quants_diff, quants_diff)-1
  
  
  # Create dummy breaks for the plots where the quantiles and deciles are put
  # into. This has to because there can not be a break exactly around 0.
  breaks <- seq(-0.5, length(quants)-1.5, 1)
  labels <- breaks[-length(breaks)] + 0.5
  
  breaks_diff <- seq(-0.5, length(quants_diff)-1.5, 1)
  labels_diff <- breaks_diff[-length(breaks_diff)] + 0.5
  
  
  x$aldis_quant <- as.numeric(as.character(
    cut(x$aldis,
        uniq_quants, labels = labels[uniq_lab_ind], #-1
        include.lowest = TRUE, right = TRUE)
  ))
  x$aldis_quant[x$aldis==quants[1]] <- labels[1]
  
  
  # Function for creating scale labels in the plots
  lab <- function(x, quants, breaks) {
    return(decimal.align(
      format(round(quants[match(x, breaks)], 2), nsmall = 2),
      nint = 3, #Magnitude(max(abs(quants))) + 1 + if(any(quants<0)) {+1} else {+0},
      ndec = 2 ))
    }
  
  
  # SRTM load
  if (file.exists(file.path(ptd, "srtm.rds"))) {
    r <- readRDS(file.path(ptd, "srtm.rds"))
    
  } else {
    countres <- c("DEU","CZE","AUT","HUN","SVK","SVN","HRV","ITA","LIE","CHE","BIH")
    
    # Manually for first country
    mb <- raster::getData("GADM", country = "FRA", level = 0, path = file.path(ptd, "topo")) %>%
      st_as_sf()
    
    getData("alt", country = "FRA", mask = TRUE, path = file.path(ptd, "topo"))
    m <- raster(file.path(ptd, "topo", sprintf("%s_msk_alt.grd", "FRA")))
    
    # Merge all other countries to first manual country raster
    for (i in countres) {
      cat(i,"\n")
      getData("alt", country = i, mask = TRUE, path = file.path(ptd, "topo"))
      m <- raster::merge(m, raster(file.path(ptd, "topo", sprintf("%s_msk_alt.grd", i))))
      
      mb2 <- raster::getData("GADM", country = i, level = 0, path = file.path(ptd, "topo")) %>%
        st_as_sf()
      mb <- rbind(mb, mb2)
    }
    
    # Crop to grid extent
    e <- as(extent(8.05, 16.95, 45.05, 49.95), 'SpatialPolygons')
    crs(e) <- "+proj=longlat +datum=WGS84 +no_defs"
    r <- crop(m, e)
    #mb <- crop(mb, e)
    
    r <- as.data.frame(r, xy = TRUE)
    r <- na.omit(r)
    
    r$layer[r$layer<0] <- 0
    #length(r[r$layer<0, "layer"])
    
    saveRDS(r, file.path(ptd, "srtm.rds"))
    
    rm(m, e, mb2)
  }
  
  
  # Title of the legend
  legend_title <- quote("flashes "*"(10 km)"^-2*" day"^-1)
  
  # Several settings for the plots
  #sep <- 0 # Thickness of gridline #0.03 #.03
  rnd_sum <- 0
  text_size <- 17 #15 17
  color_bg <- "#FFFFFF" #"transparent" # #  "#FFFFFF" # "gray50"
  #color_grid <- NA # Gridline color #"gray50" # The lower the number the darker
  color_border <- "black"#"gray70"
  color_border_diff <- "gray30"
  color_na_value <- "orange"
  color_grid_breaks <- "gray30"
  color_grid_breaks_diff <- "gray70"
  height_legend <- 15/(length(quants)-1)*7 # original used to be just 15 but then changed quants to just length 7 instead of 8
  width_border <- .5
  plot_margin_top <- 2
  plot_margin_right <- 4.5
  raster_hjust = 1/2 # d_long <- 0.05
  raster_vjust = 1/2 # d_lat <- -0.05
  #set_axis_title <- 0.77
  set_delta_x <- +0.9
  set_delta_y <- +.05
  set_yy <- c(49.75, 50.3) + set_delta_y
  set_sum_xxyy <- c(15.7, 15.7, set_yy) # xmin, xmax, ymin, ymax
  set_sum_unit <- quote("day"^-1)
  set_leadtime_xxyy1 <- c(10.3 + set_delta_x, 11.3 + set_delta_x, set_yy)
  set_leadtime_xxyy1_diff <- c(10.6 + set_delta_x, 11.6 + set_delta_x, set_yy)
  scale_breaks_x <- c(min(x$longitude), seq(9,16,1), max(x$longitude))
  scale_breaks_y <- c(min(x$latitude), seq(46,49,1), max(x$latitude))
  scale_limits_x <- c(min(x$longitude) - .05, max(x$longitude) + .05)
  scale_limits_y <- c(min(x$latitude) - .05 - 10^-12, max(x$latitude) + .05 + 10^-12) # - 10^-12
  
  eu <- st_crop(eu, c(xmin = scale_limits_x[1], xmax = scale_limits_x[2],
                      ymin = scale_limits_y[1], ymax = scale_limits_y[2]))
  # Test rectangle
  #eu[[10]][[1]][[2]] <- matrix(c(  12.5,14.5,14.5,12.5,12.5,
  #                                 45.5,45.5,47.5,47.5,45.5), ncol = 2) #+ 0.05
  
  sum_plots <- function(scale_limits_x, scale_limits_y,
                        a, c, rnd_sum, text_size,
                        set_sum_xxyy, leadtime, all_leadtimes,
                        set_leadtime_xxyy1, leadtime_ini,
                        b = " flashes ") { # " \U2607 " # quote(" \U000026A1 ")

    return(list(
      
      coord_sf(xlim = scale_limits_x, ylim = scale_limits_y,
               clip = 'off', expand = FALSE),
      
      annotation_custom(grob = text_grob(eval((substitute(
        expression(a * b * c), list(a = round(sum(a), rnd_sum),
                                    b = b,
                                    c = c)) )),
        size = text_size),
        xmin = set_sum_xxyy[1], xmax = set_sum_xxyy[2],
        ymin = set_sum_xxyy[3], ymax = set_sum_xxyy[4]),
      
      if(!is.null(leadtime_ini)) {
        annotation_custom(
          grob = text_grob(sprintf("%02d to %02d UTC (+%02d to +%02dh)",
                                   leadtime-6, leadtime, all_leadtimes-6, all_leadtimes),
                           size = text_size),
          xmin = set_leadtime_xxyy1[1], xmax = set_leadtime_xxyy1[2],
          ymin = set_leadtime_xxyy1[3], ymax = set_leadtime_xxyy1[4])
      }
      ))
    }
  
  
  set_scale <- list(scale_x_continuous(labels = ~ format(round(.x, 1)),
                                   name = "",
                                   breaks = scale_breaks_x,
                                   limits = scale_limits_x, expand = c(0, 0)),
                scale_y_continuous(labels = ~ format(round(.x, 1)),
                                   name = "",
                                   breaks = scale_breaks_y,
                                   limits = scale_limits_y, expand = c(0, 0)))
  
  set <- list(theme(legend.position = "right",
                    plot.margin = grid::unit(c(0, 0, 0, 0), "mm"),
                    text = element_text(size = text_size, color = "black"),
                    panel.background = element_rect(fill = "transparent",
                                                    color = NA_character_),
                    panel.ontop = TRUE,
                    
                    panel.grid.major = element_line(color = color_grid_breaks),
                    panel.border = element_rect(colour = color_grid_breaks,
                                                fill = NA, linewidth = 0.5),
                    #panel.border = element_rect(fill = "transparent",
                    #                            colour = NA_character_),
                    
                    panel.grid.minor = element_blank(), # get rid of minor grid
                    axis.text = element_text(color = "black"),
                    #axis.title.x = element_text(hjust = set_axis_title)
                    plot.background = element_rect(fill = "transparent",
                                                   colour = NA_character_), # necessary to avoid drawing plot outline
                    legend.background = element_rect(fill = "transparent",
                                                     colour = NA_character_),
                    legend.box.background = element_rect(fill = "transparent",
                                                         colour = NA_character_)
                    ))
  
  set_relief <- list(
    #geom_relief(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 180, shadow = TRUE, alpha = 0.3, interpolate = FALSE)
    
    #geom_relief(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 180, shadow = TRUE, alpha = 0.3)
    #geom_relief(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 180, shadow = FALSE, alpha = 0.3)
    #geom_shadow(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 180, alpha = 0.3, range = c(0, 1))
    
    #geom_relief(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 60, shadow = TRUE, alpha = 0.3)
    #geom_relief(data = r,
    #            aes(x = x, y = y, z = layer), sun.angle = 60, shadow = FALSE, alpha = 0.3)
    geom_shadow(data = r,
                aes(x = x, y = y, z = layer), sun.angle = 60, alpha = 0.3, range = c(0, 1))
                     )
  
  set_bin_sf <- list(binned_scale(aesthetics = "fill", scale_name = "stepsn",
                                  palette = function(x) col, name = "",
                                  breaks = breaks[-c(1,length(breaks))],
                                  limits = c(breaks[1], breaks[length(breaks)]),
                                  show.limits = TRUE, guide = "colorsteps",
                                  # labels function gets called two times because of show.limits = TRUE
                                  labels = ~ lab(.x, quants, breaks),
                                  na.value = color_na_value),
                       geom_sf(data = eu, fill = NA, color = color_border,
                               linewidth = width_border))
  
  set_sum_plots_A <- sum_plots(scale_limits_x, scale_limits_y,
                               x[["aldis"]], set_sum_unit, rnd_sum, text_size,
                               set_sum_xxyy, leadtime, all_leadtimes[1],
                               set_leadtime_xxyy1, leadtime_ini)
  
  # ALDIS plot A
  A <- ggplot(data = x) +
    geom_raster(aes(x = longitude, y = latitude, fill = aldis_quant),
                hjust = raster_hjust, vjust = raster_vjust) +
    #geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
    set_relief +
    set_bin_sf +
    set +
    set_scale +
    set_sum_plots_A
  
  # Create an empty list to save all 3 pairs of ECWMF and ECMWF-ALDIS plots
  E_all <- list()
  
  #labels_diff <- seq(0, 9, 1)
  
  # Loop over all leadtimes and make column where the quantiles lie between
  for (i in seq(1, length(all_leadtimes), 1)) {
    # i = 1
    colu_name <- sprintf("litota_%02d", all_leadtimes[i])
    
    #
    if (any( x[[colu_name]] > quants[length(quants)] )) {
      warning("ECMWF data is over the '150%'-quantile of the ALDIS data and will be plotted as NA value")}
    if (any( x[[colu_name]] < quants[1] )) {
      warning("ECMWF data is under the 0%-quantile of the ALDIS data and will be plotted as NA value")}
    
    
    x[[sprintf("ecmwf_quant_%02d", all_leadtimes[i])]] <- as.numeric(as.character(
      cut(x[[colu_name]],
          uniq_quants, labels = labels[uniq_lab_ind], #-1
          include.lowest = TRUE, right = TRUE)
    ))
    x[[sprintf("ecmwf_quant_%02d", all_leadtimes[i])]][x[[colu_name]]==quants[1]] <- labels[1]
    
    
    x[[sprintf("ecmwf_aldis_diff_quant_%02d", all_leadtimes[i])]] <- as.numeric(as.character(
      cut(x[[sprintf("E_A_diff_%02d", all_leadtimes[i])]],
            uniq_quants_diff, labels = labels_diff[uniq_lab_diff], #-1
          include.lowest = TRUE, right = TRUE)
    ))
    
    #sum(x[[sprintf("ecmwf_aldis_diff_quant_%02d", all_leadtimes[i])]]==2)
    #sum(x[[sprintf("ecmwf_aldis_diff_quant_%02d", all_leadtimes[i])]]==3)
    
    x[[sprintf("ecmwf_aldis_diff_quant_%02d", all_leadtimes[i])]][x[[sprintf("E_A_diff_%02d", all_leadtimes[i])]]==quants_diff_pos[1]] <- labels_diff[min(which(quants_diff>=0))]
    
    set_sum_plots_E <- sum_plots(scale_limits_x, scale_limits_y,
                                 x[[colu_name]],
                                 set_sum_unit, rnd_sum, text_size,
                                 set_sum_xxyy, leadtime, all_leadtimes[i],
                                 set_leadtime_xxyy1, leadtime_ini)
    
    set_sum_plots_E_diff <- sum_plots(scale_limits_x, scale_limits_y,
                                      x[[sprintf("E_A_diff_%02d",
                                                 all_leadtimes[i])]],
                                      set_sum_unit, rnd_sum, text_size,
                                      set_sum_xxyy, leadtime, all_leadtimes[i],
                                      set_leadtime_xxyy1_diff, leadtime_ini)
    
    # Make ECMWF plots with the quantiles of ALDIS
    E <- ggplot(
      data = data.frame(longitude = x$longitude, latitude = x$latitude,
                        fil = x[[sprintf("ecmwf_quant_%02d",
                                         all_leadtimes[i])]] )) +
      geom_raster(aes(x = longitude, y = latitude, fill = fil),
                  hjust = raster_hjust, vjust = raster_vjust) +
      #geom_tile(aes(x = longitude, y = latitude, fill = fil), colour = NA) + 
      set_relief +
      set_bin_sf +
      set +
      {if (i == 3) {list(
        scale_x_continuous(labels = ~ format(round(.x, 1)),
                           name = "Longitude (°E)",
                           breaks = scale_breaks_x,
                           limits = scale_limits_x, expand = c(0, 0)),
        scale_y_continuous(labels = ~ format(round(.x, 1)),
                           name = "Latitude (°N)",
                           breaks = scale_breaks_y,
                           limits = scale_limits_y, expand = c(0, 0))
                           )}
        else {set_scale}} +
      set_sum_plots_E +
      guides(fill = guide_bins(title.position = "bottom", reverse = TRUE,
                               axis = TRUE, axis.color = "black",
                               keyheight = unit(height_legend, "mm")))
    
    
    # Make ECMWF-ALDIS plots with the difference deciles
    E_diff <- ggplot(
      data = data.frame(longitude = x$longitude, latitude = x$latitude,
                        fil = x[[sprintf("ecmwf_aldis_diff_quant_%02d",
                                         all_leadtimes[i])]] )) +
      geom_raster(aes(x = longitude, y = latitude, fill = fil),
                  hjust = raster_hjust, vjust = raster_vjust) +
      #geom_tile(aes(x = longitude, y = latitude, fill = fil), colour = NA) + 
      set_relief +
      binned_scale(aesthetics = "fill", scale_name = "stepsn", 
                   palette = function(x) col_diff, name = "",
                   breaks = breaks_diff[-c(1,length(breaks_diff))],
                   limits = c(breaks_diff[1], breaks_diff[length(breaks_diff)]),
                   show.limits = TRUE, guide = "colorsteps",
                   labels = ~ lab(.x, quants_diff, breaks_diff),
                   na.value = color_na_value) +
      geom_sf(data = eu, fill = NA, color = color_border_diff,
              linewidth = width_border) +
      set +
      set_scale +
      set_sum_plots_E_diff +
      {if (i == 1) {list(annotation_custom(
        grob = text_grob(legend_title, size = text_size),
        ymin = 49.4 , ymax = 49.7,
        xmin = 5.9, xmax = 6.1))}} +
      guides(fill = guide_bins(title.position = "bottom", reverse = TRUE,
                               axis = TRUE, axis.color = "black",
                               keyheight = unit(height_legend/
                                                  (length(quants_diff)-1)*
                                                  (length(quants)-1), "mm"))) +
      theme(panel.grid.major = element_line(color = color_grid_breaks_diff),
            panel.border = element_rect(colour = color_grid_breaks_diff,
                                        fill = NA, linewidth = 0.5))
    
    
    if (i == 3) {
      E_leg <- get_legend(E)
      E_leg_diff <- get_legend(E_diff)}
    
    # Save both plots into a list that is saved into the E_all list
    E_all[[length(E_all)+1]] <- list(E = E, E_diff = E_diff)
    rm(E, E_diff)
    
  }
  
  empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))
  
  leg <- as_ggplot(cbind(E_leg, E_leg_diff))
  leg <- ggarrange(empty_plot, leg,
                   nrow = 1, ncol = 2,
                   widths = c(0.15, 1))
  
  
  pdf_plot <- plot_pdf(ptd, leadtime, year, season, month, text_size,
                       plot_margin_top, plot_margin_right)
  leg_pdf_plot <- get_legend(pdf_plot)
  #pdf_plot <- rectGrob(gp = gpar(col = NA))
  
 
  plot_heights <- c(0.042, 1, 1, 1, 1)
  plot_width <- 3.7 #4.9 3.4
  label_x_indent <- c(rep(c(0,0,-0.07),5)) #0.11 0.035 0.022
  label_y_indent <- 1.01
  
  AE <- ggarrange(empty_plot, empty_plot, empty_plot,
                  A, as_ggplot(leg_pdf_plot), pdf_plot, # as_ggplot(leg_pdf_plot), pdf_plot # empty_plot, empty_plot
                  E_all[[1]]$E, leg, E_all[[1]]$E_diff,
                  E_all[[2]]$E, empty_plot, E_all[[2]]$E_diff,
                  E_all[[3]]$E, empty_plot, E_all[[3]]$E_diff,
                  labels = c("", "", "",
                             "ALDIS", "", "Density plot",
                             "ECMWF +0 day", "", "ECMWF - ALDIS +0 day",
                             "ECMWF +1 day", "", "ECMWF - ALDIS +1 day",
                             "ECMWF +2 day", "", "ECMWF - ALDIS +2 day"),
                  font.label = list(size = text_size, color = "black",
                                    face = "bold", family = NULL),
                  nrow = 5, ncol = 3,
                  heights = plot_heights,
                  widths = c(plot_width, 1, plot_width+0.19), legend = "none",
                  label.x = label_x_indent, label.y = label_y_indent,
                  hjust = 0, vjust = 0#, font.label = list(size = text_size)
                  ) #+
    #theme(plot.margin = margin(0,0,0,0, "mm"))
  
  
  # Add title to figure
  AE <- annotate_figure(AE, top = text_grob(tpm$title, color = "black",
                                            face = "bold", size = text_size))
  
  # Get width and height for save_plot
  ratio1plt <- 10/7.10 # ratio of length over height of 1 plot
  height <- 6*4 # 4 rows of plots with the height 6
  
  ratio <- 2/4*ratio1plt # 2 columns over 4 rows of plots, width per height
  width <- height*ratio # Width of the plot: 6*4*2/4*10/7.10
  
  
  # Save the plot
  save_plot(AE, tpm$ptp, width, height, saveas = saveas, bg = color_bg)
  
  # Put plot the hole plot into a list AE and return it
  if (output) {
    plot_list <- list(AE = AE)
    return(plot_list)
  }
}



plot_pdf <- function(ptd, leadtime, year, season, month, text_size,
                     plot_margin_top, plot_margin_right) {
  
  #legend_title <- expression("\U000026A1 "*"(10 km)"^-2*"day"^-1)
  legend_title <- expression("flashes "*"(10 km)"^-2*" day"^-1)
  
  if (is.null(leadtime)) {
    leadtime <- c(6, 12, 18, 24)
    
    dfn <- list()
    
    for (i in seq(1, length(leadtime))) {
      fp <- file.path(ptd, "MERGED",
                      sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime[i] -6), leadtime[i]))
      if (file.exists(fp)) {
        dfn[[i]] <- readRDS(fp)
      } else if (!file.exists(fp)) {
        dfn[[i]] <- combine_leadtimes(ptd, leadtime[i], output = TRUE)
      }
    }
    
    df <- data.frame(longitude = dfn[[1]]$longitude, latitude = dfn[[1]]$latitude,
                     year = dfn[[1]]$year, season = dfn[[1]]$season,
                     month = dfn[[1]]$month, day = dfn[[1]]$day)
    
    df$aldis <-  c(dfn[[1]]$aldis, dfn[[2]]$aldis,
                   dfn[[3]]$aldis, dfn[[4]]$aldis)
    
    df["litota_06"] <- c(dfn[[1]][sprintf("litota_%02d", leadtime[1])],
                         dfn[[2]][sprintf("litota_%02d", leadtime[2])],
                         dfn[[3]][sprintf("litota_%02d", leadtime[3])],
                         dfn[[4]][sprintf("litota_%02d", leadtime[4])])
    
    df["litota_30"] <- c(dfn[[1]][sprintf("litota_%02d", leadtime[1] + 24)],
                         dfn[[2]][sprintf("litota_%02d", leadtime[2] + 24)],
                         dfn[[3]][sprintf("litota_%02d", leadtime[3] + 24)],
                         dfn[[4]][sprintf("litota_%02d", leadtime[4] + 24)])
    
    df["litota_54"] <- c(dfn[[1]][sprintf("litota_%02d", leadtime[1] + 48)],
                         dfn[[2]][sprintf("litota_%02d", leadtime[2] + 48)],
                         dfn[[3]][sprintf("litota_%02d", leadtime[3] + 48)],
                         dfn[[4]][sprintf("litota_%02d", leadtime[4] + 48)])
    
    
  } else {
    fp <- file.path(ptd, "MERGED",
                    sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime -6), leadtime))
    if (file.exists(fp)) {
      df <- readRDS(fp)
    } else if (!file.exists(fp)) {
      df <- combine_leadtimes(ptd, leadtime, output = TRUE)
    }
  }
  

  
  year_seq <- seq(year[1], year[2], 1)
  
  if (any(season<=4 & season>=1)) {
    df <-  df[df$season %in% season & df$year %in% year_seq, ]
  } else if (any(month<=12 & month>=1)) {
    df <- df[df$month %in% month & df$year %in% year_seq, ]
  } else if (all(is.null(season), is.null(month))) {
    df <- df[df$year %in% year_seq, ]
  } else {
    stop("For yearly plots season and month variable must be NULL.
         Season 1 to 4 with 1 being Winter and 4 being fall.
         And months from 1 to 12.")
  }
  
  # All leadtimes for each day
  all_leadtimes <- seq(leadtime[1], 72, 24)
  # 
  colu_name <- sprintf("litota_%02d", all_leadtimes)
  
  max <- 6
  ymin_delta <- 2 # 0
  
  q <- ceiling(quantile(c(df$aldis, df[[colu_name[1]]],
                          df[[colu_name[2]]], df[[colu_name[3]]]),
                        probs = c(1-1*10^-max))[[1]])
  
  breaks <- function(q) {
    s <- seq(0, q, 250)
    if (abs(s[length(s)]-q) < 150) {breaks <- c(s[-length(s)], q)}
    else {breaks <- c(s, q)}
    return(breaks)}
  
  a <- density(df$aldis, adjust = 1, bw = 100, from = 0)
  e0 <- density(df[[colu_name[1]]], adjust = 1, bw = 100, from = 0)
  e1 <- density(df[[colu_name[2]]], adjust = 1, bw = 100, from = 0)
  e2 <- density(df[[colu_name[3]]], adjust = 1, bw = 100, from = 0)
  
  lw <- 0.7
  al <- 1
  colr <- hue_pal()(4)
  
  pdf_plot <- ggplot() +
    geom_line(aes(x = a$x, y = a$y,
                  color = "ALDIS"), linewidth = lw, alpha = al) +
    geom_line(aes(x = e0$x, y = e0$y,
                  color = "ECMWF +0 day"), linewidth = lw, alpha = al) +
    geom_line(aes(x = e1$x, y = e1$y,
                  color = "ECMWF +1 day"), linewidth = lw, alpha = al) +
    geom_line(aes(x = e2$x, y = e2$y,
                  color = "ECMWF +2 day"), linewidth = lw, alpha = al) +
    scale_color_manual(name = "",
                       #breaks = c("ya", "y1", "y2", "y3"),
                       values = c("ALDIS" = colr[1],
                                  "ECMWF +0 day" = colr[2],
                                  "ECMWF +1 day" = colr[3],
                                  "ECMWF +2 day" = colr[4])) +
    #scale_color_discrete(name = "",
    #                     #values = c("red", "green", "blue", "orange"),
    #                     labels = c("ALDIS", "ECMWF +0 day",
    #                                "ECMWF +1 day", "ECMWF +2 day")) +
    scale_x_continuous(name = legend_title,
                       breaks = breaks(q),
                       limits = c(0, q),
                       expand = c(0, 0) ) +
    scale_y_continuous(name = "Density",
                       position = "right",
                       breaks = 10^seq(-max-ymin_delta, -2, 1 ),
                       limits = c(1*10^-max*10^-ymin_delta, 10^-2),
                       trans = "log10",
                       expand = c(0, 0) ) +
    theme(legend.position = "right",
          plot.margin = grid::unit(c(0,
                                     0, 6, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          #plot.background = element_rect(fill = "transparent",
          #                               colour = NA_character_),
          panel.background = element_rect(fill = "transparent",
                                          colour = NA_character_),
          axis.text = element_text(color = "black"),
          panel.border = element_rect(colour = "black",
                                      fill = NA, linewidth = 0.5),
          panel.grid.major = element_line(linewidth = 0.5, color = "gray90"))
  
  return(pdf_plot)
}



plot_hovm <- function(ptd, ptp) {
  
  leadtimes <- seq(6, 24, 6)
  
  df <- list()
  ea <- list()
  df_agg <- list()
  ea_agg <- list()
  aldis <- c()
  ec0 <- c()
  ec1 <- c()
  ec2 <- c()
  ea0 <- c()
  ea1 <- c()
  ea2 <- c()
  
  for (j in leadtimes) {
    df[[sprintf("%i", j)]] <- readRDS(file.path(ptd, "MERGED", sprintf("EC_ALD_%02ih_to_%02ih.rds", j - 6, j)))
    
    ea[[sprintf("%i", j)]] <- df[[sprintf("%i", j)]]
    
    ea[[sprintf("%i", j)]][,7:9] <- df[[sprintf("%i", j)]][,7:9] - df[[sprintf("%i", j)]][,4:6]
    ea[[sprintf("%i", j)]][,10:12] <- df[[sprintf("%i", j)]][,10:12] - df[[sprintf("%i", j)]][,4:6]
    ea[[sprintf("%i", j)]][,13:15] <- df[[sprintf("%i", j)]][,13:15] - df[[sprintf("%i", j)]][,4:6]
    
    
    
    df_agg[[sprintf("%i", j)]] <- aggregate(. ~ season,
                                            data = df[[sprintf("%i", j)]],
                                            FUN = sum)
    ea_agg[[sprintf("%i", j)]] <- aggregate(. ~ season,
                                            data = ea[[sprintf("%i", j)]],
                                            FUN = sum)
    
    aldis <- rbind(aldis, df_agg[[sprintf("%i", j)]][["aldis_abs"]])
    ec0 <- rbind(ec0, df_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j)]])
    ec1 <- rbind(ec1, df_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j + 24)]])
    ec2 <- rbind(ec2, df_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j + 48)]])
    
    ea0 <- rbind(ea0, ea_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j)]])
    ea1 <- rbind(ea1, ea_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j + 24)]])
    ea2 <- rbind(ea2, ea_agg[[sprintf("%i", j)]][[sprintf("litota_abs_%02i", j + 48)]])
    
    
  }
  
  rm(df, ea)
  gc()
  
  #dayec <- c(0, 1, 2)
  
  data <- list(aldis = aldis,
               ec0 = ec0, ec1 = ec1, ec2 = ec2,
               ea0 = ea0, ea1 = ea1, ea2 = ea2)
  
  titles <- c("ALDIS",
              "ECMWF +0 day", "ECMWF +1 day", "ECMWF +2 day",
              "ECMWF - ALDIS +0 day", "ECMWF - ALDIS +1 day", "ECMWF - ALDIS +2 day")
  
  season_str <- c("DJF", "MAM", "JJA", "SON")
  season_index <- c(1,2,3,4)
  

  col_grays <- sequential_hcl(10, "Grays", rev = TRUE)
  col_div <- diverging_hcl(n = 19, h = c(340, 128), c = c(100, 120), l = c(30, 90), power = c(0.7, 1.3))
  col <- col_grays
  
  digits <- 1
  scaling <- 1000
  text_size <- 12
  color_bg <- "#FFFFFF"
  
  for (j in seq(1, length(data))) {
    #i <- 5
    vari <- c(data[[j]])
    title <- titles[j]
    
    quants <- quantile(vari, probs = seq(0, 1, 0.1))
    
    if (j>=5) {
      rm(col)
      col_diff <- col_div
      quants_diff <- quants
      
      half_length <- (length(col_diff)-1)/2
      mid <- half_length + 1
      
      
      quants_diff_neg <- rev(quants_diff[quants_diff<0])
      quants_diff_pos <- quants_diff[quants_diff>=0]
      
      col_diff_neg <- rev(col_diff[1:(mid-1)])
      col_neg_pos <- col_diff[mid] #"grey85" # "#C6C6C6"# "#A3A3A3"  #col_diff[mid]
      col_diff_pos <- col_diff[(mid+1):length(col_diff)]
      
      
      new_col_diff_neg <- c()
      for (i in seq(2, length(quants_diff_neg), 1)) {
        if (i==2 & (quants_diff_neg[i-1]==quants_diff_neg[i])) {
          new_col_diff_neg[i-1] <- col_diff_neg[i]
        } else if (quants_diff_neg[i-1]==quants_diff_neg[i]) {
          new_col_diff_neg[i-1] <- new_col_diff_neg[i-2]
        } else {
          new_col_diff_neg[i-1] <- col_diff_neg[i]
        }
      }
      
      quants_diff_neg <- rev(quants_diff_neg)
      col_diff_neg <- rev(new_col_diff_neg)
      
      #i = 3
      new_col_diff_pos <- c()
      c0 <- 0
      for (i in seq(2, length(quants_diff_pos), 1)) {
        if (quants_diff_pos[i-1]==0 & quants_diff_pos[i]==0) {
          new_col_diff_pos[i-1] <- "#FFFFFF"
          c0 <- c0 + 1
        } else if (quants_diff_pos[i-1]==quants_diff_pos[i]) {
          new_col_diff_pos[i-1] <- new_col_diff_pos[i-2]
        } else {
          new_col_diff_pos[i-1] <- col_diff_pos[i-1-c0]
        }
      }
      
      col_diff_pos <- new_col_diff_pos
      
      
      col_diff <- c(col_diff_neg, col_neg_pos, col_diff_pos)
      
      
      uniq_quants_diff <- unique(quants_diff)
      uniq_lab_diff <- match(uniq_quants_diff, quants_diff)-1
      
      
      col <- col_diff
      rm(col_diff)
      quants <- quants_diff
      
    }
    
    
    labs <- format(vari/scaling, trim = TRUE, digits = digits, scientific = FALSE)
    
    #titles_path <- c("ALDIS",
    #                 "ECMWF_+0_day", "ECMWF_+1_day", "ECMWF_+2_day",
    #                 "ECMWF_-_ALDIS_+0 day", "ECMWF_-_ALDIS_+1_day", "ECMWF_-_ALDIS_+2_day")
    ptpi <- file.path(ptp, sprintf("Hovm_%s.svg", title))
    
    dat <- expand.grid(leadtimes = leadtimes, season = season_index)
    dat$vari <- vari
    
    Hovm <- ggplot(dat, aes(x = season, y = leadtimes , fill = vari)) +
      geom_raster(hjust = 0.5, vjust = 0) +
      binned_scale(aesthetics = "fill",
                   scale_name = "stepsn", 
                   palette = function(x) col,
                   breaks = quants[-c(1, length(quants))],
                   limits = quants[c(1, length(quants))],
                   show.limits = TRUE, 
                   guide = "colorsteps",
                   labels = ~ decimal.align( format(round(.x/scaling, 1), nsmall = 1), nint = 5, ndec = 1), #~ format(.x/scaling, digits = digits, scientific = FALSE), #label_scientific(digits = digits), # ~ format_power(.x, digits = 3, format = "engr"), #label_scientific(digits = digits),
                   name = "flashes" # quote(" \U000026A1 ")# ~ round(.x, 3)
      ) +
      scale_x_continuous(name = "Season", breaks = season_index, labels = season_str, limits = c(0.5, 4.5), expand = c(0, 0)) +
      scale_y_continuous(name = "Time of day UTC", breaks = c(0, leadtimes), limits = c(0, 24), expand = c(0, 0)) +
      geom_label(aes(x = season, y = leadtimes - 3, label = labs), colour = "black", size = 4, fill = "white") +
      theme(legend.text = element_text(hjust = 1), text = element_text(size = text_size), legend.key.height = unit(1, "cm"))
    
    
    title <- sprintf("Number of %s flashes in the region in %d", title, scaling)
    Hovm <- annotate_figure(Hovm, top = text_grob(title, color = "black",
                                                  face = "bold", size = text_size))
    
    # plot hovm in relative amount of the whole day instead of absolute numbers
    ##data[[j]][,1]/sum(data[[j]][,1])
    ## data[[1]]/colSums(data[[1]])
    #dat_rel <- t(t(data[[j]])/colSums(data[[j]]))
    #t6 <- dat_rel[[j]][1,]
    #Diu <- 
    
    
    save_plot(Hovm, ptpi, 6, 4.5,
              saveas = "pdfpng", bg = color_bg)
    rm(ptpi, dat, vari, quants)
    
  }
  
 
  
 
  
  
  }







# Plots Histogram and Hovmoeller plot for Ecmwf data
# Additionally plots Hovmoeller for aldis data
plot_histo_hovm <- function(ptd, ptp) {
  
  leadtimes <- seq(6, 24, 6)
  df_list <- list()
  for (i in leadtimes) {
    
    fp <- file.path(ptd, "MERGED", sprintf("EC_ALD_%02dh_to_%02dh.rds", (i -6), i))
    if (file.exists(fp)) {
      df_list[[sprintf("L%0d", i)]] <- readRDS(fp)
    } else if (!file.exists(fp)) {
      df_list[[sprintf("L%0d", i)]] <- combine_leadtimes(ptd, i, output = TRUE)
    }
    
  }
  
  season_str <- c("DJF", "MAM", "JJA", "SON")
  season_index <- c(1,2,3,4)
  
  
  
  #a <- df_list[["L6"]][c("E06","E30","E54")][df_list[["L6"]][["season"]] %in% 1,]
  
  #sum( readRDS("E:/Uni/Masterarbeit/data/MERGED/EC_ALD_agg_2019_2022_sDJF_00h_to_06h.rds")[c("E06", "E30", "E54")] )
  
  sums <- c(
    sum( df_list[["L6"]][c(8,9,10)][df_list[["L6"]][["season"]] %in% 1,] ),
    sum( df_list[["L12"]][c(8,9,10)][df_list[["L12"]][["season"]] %in% 1,] ),
    sum( df_list[["L18"]][c(8,9,10)][df_list[["L18"]][["season"]] %in% 1,] ),
    sum( df_list[["L24"]][c(8,9,10)][df_list[["L24"]][["season"]] %in% 1,] ),
    
    sum( df_list[["L6"]][c(8,9,10)][df_list[["L6"]][["season"]] %in% 2,] ),
    sum( df_list[["L12"]][c(8,9,10)][df_list[["L12"]][["season"]] %in% 2,] ),
    sum( df_list[["L18"]][c(8,9,10)][df_list[["L18"]][["season"]] %in% 2,] ),
    sum( df_list[["L24"]][c(8,9,10)][df_list[["L24"]][["season"]] %in% 2,] ),
    
    sum( df_list[["L6"]][c(8,9,10)][df_list[["L6"]][["season"]] %in% 3,] ),
    sum( df_list[["L12"]][c(8,9,10)][df_list[["L12"]][["season"]] %in% 3,] ),
    sum( df_list[["L18"]][c(8,9,10)][df_list[["L18"]][["season"]] %in% 3,] ),
    sum( df_list[["L24"]][c(8,9,10)][df_list[["L24"]][["season"]] %in% 3,] ),
    
    sum( df_list[["L6"]][c(8,9,10)][df_list[["L6"]][["season"]] %in% 4,] ),
    sum( df_list[["L12"]][c(8,9,10)][df_list[["L12"]][["season"]] %in% 4,] ),
    sum( df_list[["L18"]][c(8,9,10)][df_list[["L18"]][["season"]] %in% 4,] ),
    sum( df_list[["L24"]][c(8,9,10)][df_list[["L24"]][["season"]] %in% 4,] )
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
  
  
  length(unique(df_list$L18$longitude))
  length(unique(df_list$L18$latitude))
  length(unique(df_list$L18$year))
  
  sum(df_list$L18$season==1)/4361/4
  
  
  
  
  
  
  digits <- 2
  
  Hovm <- ggplot(NULL, aes(x = xmin + 1, y = ymin + 3, fill = sums)) +
    geom_tile(color = "grey50", size = .03) +
    binned_scale(aesthetics = "fill",
                 scale_name = "stepsn", 
                 palette = function(x) col_hovm_seq,
                 breaks = quants_sums[-c(1, length(quants_sums))],
                 limits = quants_sums[c(1, length(quants_sums))],
                 show.limits = TRUE, 
                 guide = "colorsteps",
                 labels = ~ format_power(.x, digits = 3, format = "engr"), #label_scientific(digits = digits),
                 name = "Li per?"# ~ round(.x, 3)
    ) +
    scale_x_continuous(name = "Season", breaks = c(1:4), labels = c("DJF", "MAM", "JJA", "SON"), limits = c(0.5, 4.5), expand = c(0, 0)) + 
    scale_y_continuous(name = "Time of day UTC", breaks = c(0, leadtimes), limits = c(0, 24), expand = c(0, 0)) + 
    
    geom_label(aes(label = format_power(sums, digits = 3, format = "engr") ), color = "black", size = 4, fill = "white")
    #geom_label(aes(label = label_number(scale = 1e-9, accuracy = 2) ), color = "black", size = 2, fill = "white")
    #geom_label(aes(fill = sums), label = label_number(scale = 1e-9, accuracy = 2), color = "black", size = 2, fill = "white")
  
    
    
    
    
  cat(paste0(substring(format_power(6370000), c(2, 13, 18), c(5, 14, 18) ), c("*", "^")), sep = "")
  
  theme_minimal() +
  scale_x_continuous(labels  = 
                       label_number(scale = 1e-9, prefix = "$", suffix = "b", accuracy = 1))
  
    geom_label(aes(label = label_number(scale = 1e-9, accuracy = 2), fill = sums), color = "black", size = 2, fill = "white")
  
    
    
    
    
  a <- c(sum(df_list[["L6"]]["aldis"]), sum(df_list[["L12"]]["aldis"]), sum(df_list[["L18"]]["aldis"]), sum(df_list[["L24"]]["aldis"]))
  e0 <- c(sum(df_list[["L6"]][8]), sum(df_list[["L12"]][8]), sum(df_list[["L18"]][8]), sum(df_list[["L24"]][8]))
  e1 <- c(sum(df_list[["L6"]][9]), sum(df_list[["L12"]][9]), sum(df_list[["L18"]][9]), sum(df_list[["L24"]][9]))
  e2 <- c(sum(df_list[["L6"]][10]), sum(df_list[["L12"]][10]), sum(df_list[["L18"]][10]), sum(df_list[["L24"]][10]))
  
  histo_df <- data.frame(x = rep(leadtimes, length(leadtimes)), y = c(a, e0, e1, e2), y_lab = rep(c("a","e0","e1","e2"), each = 4))
  
  Histo <- ggplot(data = histo_df, aes(x = x, y = y, group = y_lab)) +
    geom_point(aes(color = y_lab)) +
    geom_line(aes(color = y_lab)) +
    scale_color_discrete(name = "", labels = c("ALDIS", "ECMWF +0 day", "ECMWF +1 day", "ECMWF +2 day")) +
    scale_x_continuous(name = "Time of day UTC", breaks = c(leadtimes), labels = c("0 to 6", "6 to 12", "12 to 18", "18 to 24"), limits = c(5, 25), expand = c(0, 0)) +
    scale_y_continuous(name = "Ligthning", n.breaks = 5) # trans = "log10",

  
  
  Histo_Hovm <- ggarrange(NULL, NULL, Histo, Hovm,
                 labels = c("Sum of Lightning per time of day", "Lightning per season and time of day?", "", ""),
                 #label.x = 0.5,
                 hjust = c(0, 0),
                 heights = c(0.06, 1),
                 nrow = 2, ncol = 2)
  
  png(file.path(ptp, "Histo_Hovm.png"), bg = "#FFFFFF", 
      width = 10, height = 5, units = "in", res = 200)
  print(Histo_Hovm)
  dev.off()
  
}




number_of_days <- function(year, season = NULL, month = NULL) {
  # Check if only one of the two season or month
  # is selected for aggregating the data
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  
  dates <- seq( as.Date(sprintf("%d-01-01", year[1])),
                as.Date(sprintf("%d-12-31", year[2])), by = 1)
  x <- data.frame(dates = dates,
                  year = as.numeric(format(dates, format = "%Y")),
                  month = as.numeric(format(dates, format = "%m")),
                  day = as.numeric(format(dates, format = "%d")))
  
  year_seq <- seq(year[1], year[2], 1)
  
  x <- x %>%
    mutate(season = case_when(month <=2 | month == 12 ~ 1,
                              month >2 & month <= 5 ~ 2,
                              month >5 & month <= 8 ~ 3,
                              month >8 & month <= 11 ~ 4))

  if (any(season<=4 & season>=1)) {
    nod <- length(which(x$season %in% season & x$year %in% year_seq))
  } else if (any(month<=12 & month>=1)) {
    nod <- length(which(x$month %in% month & x$year %in% year_seq))
  } else if (all(is.null(season), is.null(month))) {
    nod <- length(which(x$year %in% year_seq))
  } else {
    stop("For yearly plots season and month variable must be NULL.
         Season 1 to 4 with 1 being Winter and 4 being fall.
         And months from 1 to 12.")}
  
  return(nod)
}






#' Aggregate data from combine_leadtimes
#' 
#' Select time period and optionally season OR month to
#' aggregate data.frame of combine_leadtimes
#'
#' @param ptd Path To Data: Where the combined leadtimes are stored
#' @param ptp Path To Plot: Only needed here because title_path_maker is build 
#' that way and creates the path and filename for the aggregated output data
#' @param leadtime The leadtime to be combined over. The data is the leadtime 
#' and the previous 6 hours before that leadtime.
#' @param year Vector of length 2 with the starting and ending year of the time 
#' period where the data should be aggregated over
#' @param title As ptp also only needed for title_path_makers functionality.
#' @param season Number of Season over which data should be aggregated over. 
#' NULL for the whole year,
#' 1 for winter DJF, 2 for spring MAM, 3 for summer JJA, 4 for fall SON.
#' @param month Month over which data should be aggregated over.
#' @param output 
#'
#' @return Return aggregated data of length 4361
#' (89 longitudes and 49 latitudes).
#' @export
#'
#' @examples
#' 
#' # aggregate data to E:/project/data for the 6 to 12 hour time of the day 
#' # from the for years from 2019 until 2022 included
#' aggregate_data("E:/project/data", "E:/project/plots", 12, c(2019,2022))
#' 
#' # aggregate data to E:/project/data for the 6 to 12 hour time of the day 
#' # from the for years from 2019 until 2022 included but only for the
#' # wintermonths DJF
#' aggregate_data("E:/project/data", "E:/project/plots", 12, c(2019,2022),
#' season = 1)
#' 
aggregate_data <- function(ptd, ptp, leadtime, year, title,
                           season = NULL, month = NULL, output = FALSE) {
  # Check if only one of the two season or month
  # is selected for aggregating the data
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  # Check if valid leadtime was selected
  if (!any(leadtime == c(6, 12, 18, 24))) {
    stop("Leadtime can only be 6, 12, 18 or 24.")
  }
  # Check if the year range over which should be aggregated over
  # is only one year or start to end period
  if (length(year)>2) {
    stop("Length of year vector can only be 1 or 2")
  }
  
  
  # Read in the corresponding combined_leadtimes merge_data.R data.frame file
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime -6), leadtime))
  x <- readRDS(fp)

  # Make sequence out of year vector so all years are subselected
  year_seq <- seq(year[1], year[2], 1)
  
  # Rename leadtime columns of ECMWF to E1, E2 and E3 for
  # generalized aggregating code
  all_leadtimes <- seq(leadtime, 72, 24)

  
  
  summariser <- function(x) {
    collogi <- colnames(x)[-which(colnames(x)=="longitude" | colnames(x)=="latitude")]
    # collogi[excl]
    # collogi[predic]
    # collogi[predic & !excl]
    # collogi[!predic & !excl]
    predic <- grepl("abs", collogi, fixed = TRUE) & !grepl("abs_bin", collogi, fixed = TRUE)
    excl <- collogi %in% c("time", "year", "season", "month", "day", "hour")
    
    dat1 <- x %>%
      group_by(longitude, latitude) %>%
      summarise_if(.predicate =  predic & !excl, .funs = sum)
    
    dat2 <- x %>%
      group_by(longitude, latitude) %>%
      summarise_if(.predicate =  !predic & !excl, .funs = mean)
    
    dat <- inner_join(dat1, dat2, by = c("longitude", "latitude"))
    dat <- dat[, c("longitude", "latitude", collogi[!excl])]
    dat <- arrange(dat, longitude, latitude)
    rm(dat1, dat2)
    return(dat)
  }
  
  # Aggregate over specified time period to grid area
  # Aggregate by season, by month, or just by year
  if (any(season<=4 & season>=1)) {
    dat <- summariser(x[x$season %in% season & x$year %in% year_seq, ])
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title, season = season)
    
  } else if (any(month<=12 & month>=1)) {
    dat <- summariser(x[x$month %in% month & x$year %in% year_seq, ])
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title, month = month)
    
  } else if (all(is.null(season), is.null(month))) {
    dat <- summariser(x[x$year %in% year_seq, ])
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title)
    
  } else {
    stop("For yearly plots season and month variable must be NULL.
         Season 1 to 4 with 1 being Winter and 4 being fall.
         And months from 1 to 12.")
  }
  
  
  # Calculated difference columns for plot_map for each leadtime
  for (i in all_leadtimes) {
    dat[[sprintf("E_A_diff_%02d", i)]] <-
      dat[[sprintf("litota_%02d", i)]] - dat$aldis
  }

  # Save with Path To AGGregated data
  saveRDS(dat, file = tpm$ptagg)
  
  # Return output or not
  if (output) {
    return(xx)
  }
}




#' Title path maker
#'
#' Will create strings for paths and titles needed for
#' making the plots and saving files
#'
#' @param ptd Path To Data: 
#' @param ptp Path To Plot:
#' @param leadtime 
#' @param year 
#' @param title 
#' @param season 
#' @param month 
#'
#' @return data.frame with title, ptagg (Path To Aggregated data)
#' and ptp (Path To Plot)
#'
title_path_maker <- function(ptd, ptp, leadtime, year, title,
                             season = NULL, month = NULL) {
  # Create strings for season and month that are used as names instead of just 
  # numbers of the month for easier readability of saved files and plots
  season_str <- c("DJF", "MAM", "JJA", "SON")
  month_str <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                 "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
  # If just one year is selected, the first and second element will be the same
  if (length(year)<=1) {
    year[2] <- year[1]
  } 
  
  # Make strings according to the input, subsets with season, month are getting 
  # named differently than just the whole year sequence.
  # With an "s" for season and "m" for month.
  if (!is.null(season)) {
    title <- paste(title, season_str[season], sprintf("from %d to %d between %02d and %02d UTC", year[1], year[2], (leadtime-6), leadtime))
    ptagg <- file.path(ptd, "MERGED", sprintf("EC_ALD_agg_%d_%d_s%s_%02dh_to_%02dh.rds", year[1], year[2], season_str[season], (leadtime-6), leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_s%s_%02dh_to_%02dh.svg", year[1], year[2], season_str[season], (leadtime-6), leadtime))
    
  } else if (!is.null(month)) {
    title <- paste(title, month_str[month], sprintf("from %d to %d between %02d and %02d UTC", year[1], year[2], (leadtime-6), leadtime))
    ptagg <- file.path(ptd, "MERGED", sprintf("EC_ALD_agg_%d_%d_m%s_%02dh_to_%02dh.rds", year[1], year[2], month_str[month], (leadtime-6), leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_m%s_%02dh_to_%02dh.svg", year[1], year[2], month_str[month], (leadtime-6), leadtime))
    
  } else if (all(is.null(season), is.null(month))) {
    title <- paste(title, sprintf("from %d to %d between %02d and %02d UTC", year[1], year[2], (leadtime-6), leadtime))
    ptagg <- file.path(ptd, "MERGED", sprintf("EC_ALD_agg_%d_%d_%02dh_to_%02dh.rds", year[1], year[2], (leadtime-6), leadtime))
    ptp <- file.path(ptp, sprintf("A_E_%d_%d_%02dh_to_%02dh.svg", year[1], year[2], (leadtime-6), leadtime))
    
  } else {
    stop("Something seems wrong in ptp_title_maker")
  }
  
  # Return data.frame with title, ptagg (Path To Aggregated data)
  # and ptp (Path To Plot)
  return(data.frame(title = title, ptagg = ptagg, ptp = ptp))
}




#' Save plot
#' 
#' Save the plot_map with its width and height under ptp 
#'
#' @param AE The ggaranged plot created by plot_map
#' @param ptp Path To Plot: Path where the plot is saved
#' created by title_path_maker
#' @param width Width of the plot calculated in plot_map
#' @param height Height of the plot calculated in plot_map 
#' @param saveas String which is either "svg", "png" or "svgpng"
#' which saves the plot in these datatypes
#' @param bg Background color
#'
#'
save_plot <- function(AE, ptp, width, height,
                      saveas = "pdfpng", bg = color_bg) {
  # Resolution for png files
  respng <- 150
  
  # Save AE plot in either svg, png or both file types
  if (saveas=="pdf") {
    
    svglite(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
    # pdf
    ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "pdf", sep = "")
    pdf(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else if (saveas=="pdfpng" | saveas == "pngpdf") {
    # svg
    svglite(ptp, bg = bg, width = width, height = height)
    #svg(ptp, bg = bg, width = width, height = height)
    #, pointsize = 200, scaling = 1)
    print(AE)
    dev.off()
    
    # pdf
    ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "pdf", sep = "")
    #cairo_pdf(ptp, bg = bg, width = width, height = height, symbolfamily = "symbol")
    #CairoPDF(ptp, bg = bg, width = width, height = height, family = "Segoe UI Emoji",)
    pdf(ptp, bg = bg, width = width, height = height) #, encoding = "latin1") #"bytes") #"UTF-8")  #"ISOLatin1.enc")# fonts = "Segoe UI Emoji") #, fonts = postscriptFonts("NotoEmoji-Regular")) #postscriptFonts( #, encoding = "CP1250.enc"
    print(AE)
    dev.off()
    
    # eps with cairo
    #ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "eps", sep = "")
    #cairo_ps(ptp, bg = bg, width = width, height = height, symbolfamily = "symbol")
    #CairoPS(ptp, bg = bg, width = width, height = height)
    #postscript(ptp, horizontal = FALSE, onefile = FALSE, paper = "special", height = height, width = width)
    #print(AE)
    #dev.off()
    
    # eps
    #ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "eps", sep = "")
    #ptp_new <- str_split(ptp, "/")[[1]]
    #ggsave(ptp_new[length(ptp_new)], plot = AE,
    #       path = paste(ptp_new[1:length(ptp_new)-1], collapse = "/"),
    #       width = width, height = height, units = "in")
    
    # png
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else {
    stop("Only select svg or png or svgpng as string for saveas input.")
  }
  
}




calc_area_time <- function(data) { #, ptd, savename = "area_df.rds"
  ulong <- unique(data$longitude)
  ulat <- unique(data$latitude)
  utime <- unique(data$time)
  
  df_area <- expand.grid(longitude = ulong, latitude = ulat)
  # Add column area to df_area
  df_area <- calc_area(df_area)
  
  df_area_time <- crossing(df_area, time = utime)
  
  data <- inner_join(data, df_area_time, by = c("time", "longitude", "latitude"))
  data <- arrange(data, time, longitude, latitude)
  data <- relocate(data, time, longitude, latitude)
  
  #data <- data %>%
  #  inner_join(df_area_time, by = c("time", "longitude", "latitude")) %>%
  #  arrange(time, longitude, latitude) %>%
  #  relocate(time, longitude, latitude)
  
  return(data)
}




#' Calculate area
#' 
#' for given longitude and latitude and its gridsize delta
#'
#' @param data data with two columns longitude and latitude
#' needed to calculate area
#' @param delta gridsize in degreees that the data is
#'
#' @return Area for each longitude and latitude pair
#' 
#' @author Thorsten Simon
#'
#' @examples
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
