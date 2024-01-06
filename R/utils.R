rm(list = ls())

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
#library("emojifont")
#library("emoji")
#library("Cairo")
#library("fontquiver")
#library("extrafont")
#library("utf8")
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
#' Either "svg", "png" or "svgpng"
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
plot_map <- function(ptd, ptp, leadtime,
                     season = NULL,
                     month = NULL,
                     year = c(2019,2022),
                     col = c("#FFFFFF",
                             sequential_hcl(5, palette = "Purples 2",
                                            power = 0.6, rev = TRUE)[2:5],
                             sequential_hcl(3, palette = "Greens 2",
                                            power = 1, rev = TRUE)[2:3]), 
                     col_diff = divergingx_hcl(17, palette = "PiYG",
                                               rev = FALSE),
                     title = "Lightning",
                     saveas = "svgpng",
                     output = FALSE) { 
  
  # Check if only one of the two season or month
  # is selected for aggregating the data
  if (all(!is.null(season), !is.null(month))) {
    stop("Only select 'season' Or 'month' Or none of the them to aggregate by.")
  }
  # Check if valid leadtime was selected
  if (!any(leadtime == c(6, 12, 18, 24))) {
    stop("Leadtime can only be 6, 12, 18 or 24.")
  }
  # Color vector for difference plots need to be an uneven number
  if (length(col_diff) %% 2 == 0) {
    stop("col_diff can only be of odd length")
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
  

  # Make quantiles of ALDIS data
  quants <- quantile(x$aldis, probs = c(0.25, 0.5, 0.75, 1), names = FALSE, type = 5)
  # Add two more "quantiles for when ECMWF data is outside of those quantiles
  # A above and below "125%-quantile"
  quants <- c(0, 0, quants,
              quants[4] + (quants[4]-quants[3]),
              quants[4] + 2*(quants[4]-quants[3]))
  
  # All leadtimes for each day
  all_leadtimes <- seq(leadtime, 72, 24)
  # Create one vector of deciles for all leadtime differences
  # between ECMWF and ALDIS
  quants_diff <- quantile(c(x[sprintf("E_A_diff_%02d", all_leadtimes[1])][,1],
                            x[sprintf("E_A_diff_%02d", all_leadtimes[2])][,1],
                            x[sprintf("E_A_diff_%02d", all_leadtimes[3])][,1]),
                          probs = seq(0, 1, 0.1), names = FALSE, type = 5)
  # Skip if the quantiles are the same
  if (sum(duplicated(quants))>1 | any(duplicated(quants_diff))) {
    cat("Skipped", "Year:", year, "Season:", season, "Month:", month, "Leadtime:", leadtime)
    return()
  }
  
  
  # Make the color vector, so that the decile around 0 is white and the rest 
  # of the input col_diff are centered around that
  # Find the middle index of the col_diff vector
  half_length <- (length(col_diff)-1)/2
  col_mid <- half_length+1
  # Replace that color in the middle with white
  col_diff[col_mid] <- "#FFFFFF"
  # Find the biggest decile smaller than 0, so the start of the white quantile
  mid <- max(which(quants_diff<0))
  # Replace the col_diff vector with a col_diff vector that is centered around 
  # the white, where the difference is of the data is around 0
  col_diff <- col_diff[seq( col_mid-mid+1, col_mid+half_length, 1)]
  
  
  # Create dummy breaks for the plots where the quantiles and deciles are put
  # into. This has to because there can not be a break exactly around 0.
  breaks <- seq(-0.5, 6.5, 1)
  breaks_diff <- seq(-0.5, 9.5, 1)
  
  # Function for creating scale labels in the plots
  lab <- function(x, quants, breaks, rnd) {
    return( format( round(quants[match(x, breaks)], rnd), nsmall = 2 ) )
  }
  
  # Create dummy quantiles inbetween the dummy breaks where the quantiles are
  # set into
  x <- x %>%
    mutate(aldis_quant = case_when(aldis == quants[2] ~ 0,
                                   aldis > quants[2] & aldis <= quants[3] ~ 1,
                                   aldis > quants[3] & aldis <= quants[4] ~ 2,
                                   aldis > quants[4] & aldis <= quants[5] ~ 3,
                                   aldis > quants[5] & aldis <= quants[6] ~ 4,
                                   aldis > quants[6] & aldis <= quants[7] ~ 5,
                                   aldis > quants[7] & aldis <= quants[8] ~ 6))
  
  # Title of the legend
  #li <- emoji("zap") 2607 2608 26A1
  #legend_title <- quote("\U00002607 "*"(10 km)"^-2*"day"^-1) #emoji("zap")#, quote("(10 km)"^-2*"day"^-1)) #emoji("zap") #"aaa" #emoji("zap") #quote("\U000026A1 "*"(10 km)"^-2*"day"^-1)
  #legend_title <- -as.hexmode("26A1")
  #legend_title <-  quote("e29aa1")
  #legend_title <-  emoji("zap")
  #legend_title <- expression("\U000026A1")
  #legend_title <- "\u26A1"
  #legend_title <- as_utf8(legend_title)
  legend_title <- quote("\U2607 "*"(10 km)"^-2*"day"^-1)
  
  #emoji <- "\U000026A1"
  #legend_title <- iconv(emoji,, "latin1", sub = "Unicode") # "<U+1F604>"
  
  #legend_title <- enc2utf8(enc2native(legend_title))
  #legend_title <- iconv(legend_title,"Unicode","UTF-8")
  
  # Several settings for the plots
  #sep <- 0 # Thickness of gridline #0.03 #.03
  rnd_legend <- 2
  rnd_sum <- 0
  text_size <- 15
  color_bg <- "#FFFFFF" #  "#FFFFFF" # "gray50"
  #color_grid <- NA # Gridline color #"gray50" # The lower the number the darker
  color_border <- "black"#"gray70"
  color_border_diff <- "gray30"
  color_na_value <- "black"
  color_grid_breaks <- "gray30"
  color_grid_breaks_diff <- "gray70"
  height_legend <- 6
  width_border <- .5
  plot_margin_top <- 2
  plot_margin_right <- 4.5
  raster_hjust = 1/2 # d_long <- 0.05
  raster_vjust = 1/2 # d_lat <- -0.05
  set_axis_title <- 0.77
  set_delta_x <- -.05
  set_delta_y <- +.05
  set_yy <- c(49.75, 50.3) + set_delta_y
  set_sum_xxyy <- c(16.2 + set_delta_x, 16.4 + set_delta_x, set_yy) # xmin, xmax, ymin, ymax
  set_sum_unit <- quote("day"^-1) # expression("\U000026A1 "*"(10 km)"^-2*"day"^-1)
  set_delta <- 1.1
  set_leadtime_xxyy1 <- c(9.7 + set_delta + set_delta_x,
                          10.7 + set_delta + set_delta_x, set_yy) # c(10.5, 11.5, set_yy)
  set_leadtime_xxyy2 <- c(11.4 + set_delta + set_delta_x,
                          12.4 + set_delta + set_delta_x, set_yy) # c(13.5, 14.5, set_yy)
  set_leadtime_xxyy1_diff <- c(11.9 + set_delta_x, 12.9 + set_delta_x, set_yy) # c(11.5, 12.5, set_yy)
  set_leadtime_xxyy2_diff <- c(13.6 + set_delta_x, 14.6 + set_delta_x, set_yy) # c(13.5, 14.5, set_yy)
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
                        set_sum_xxyy, leadtime,
                        set_leadtime_xxyy1, set_leadtime_xxyy2,
                        b =  " \U2607 " ) { # quote(" \U000026A1 ")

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
      
      annotation_custom(
        grob = text_grob(sprintf("%02d to %02d UTC", leadtime-6, leadtime),
                         size = text_size),
        xmin = set_leadtime_xxyy1[1], xmax = set_leadtime_xxyy1[2],
        ymin = set_leadtime_xxyy1[3], ymax = set_leadtime_xxyy1[4]),
      
      annotation_custom(
        grob = text_grob(sprintf("(+%02d to +%02dh)", leadtime-6, leadtime),
                         size = text_size),
        xmin = set_leadtime_xxyy2[1], xmax = set_leadtime_xxyy2[2],
        ymin = set_leadtime_xxyy2[3], ymax = set_leadtime_xxyy2[4])
      
    ))}
  
  
  set_A <- list(scale_x_continuous(name = "Longitude", breaks = scale_breaks_x,
                                   limits = scale_limits_x, expand = c(0, 0)),
                scale_y_continuous(name = "Latitude", breaks = scale_breaks_y,
                                   limits = scale_limits_y, expand = c(0, 0)))
  
  set_E <- list(scale_x_continuous(name = "", breaks = scale_breaks_x,
                                   limits = scale_limits_x, expand = c(0, 0)), # 10^-12
                scale_y_continuous(name = "", breaks = scale_breaks_y,
                                   limits = scale_limits_y, expand = c(0, 0)))
  
  set <- list(theme(legend.position = "right",
                    plot.margin = grid::unit(c(plot_margin_top,
                                               plot_margin_right, 0, 0), "mm"),
                    text = element_text(size = text_size, color = "black"),
                    panel.background = element_rect(fill = NA, color = NA),
                    panel.ontop = TRUE,
                    axis.text = element_text(color = "black"),
                    axis.title.x = element_text(hjust = set_axis_title)))
  
  set_sum_plots_A <- sum_plots(scale_limits_x, scale_limits_y,
                               x[["aldis"]], set_sum_unit, rnd_sum, text_size,
                               set_sum_xxyy, leadtime,
                               set_leadtime_xxyy1, set_leadtime_xxyy2)
  
  # ALDIS plot A
  A <- ggplot(data = x) +
    #geom_raster(aes(x = longitude, y = latitude, fill = aldis_quant),
    #            hjust = raster_hjust, vjust = raster_vjust) +
    geom_tile(aes(x = longitude, y = latitude, fill = aldis_quant), colour = NA) + #height = 1.01, width = 1.01 linewidth = 0
    binned_scale(aesthetics = "fill", scale_name = "stepsn",
                 palette = function(x) col, name = "",
                 breaks = breaks[-c(1,length(breaks))],
                 limits = c(breaks[1], breaks[length(breaks)]),
                 show.limits = TRUE, guide = "colorsteps",
                 # labels function gets called two times because of show.limits = TRUE
                 labels = ~ lab(.x, quants, breaks, rnd_legend),
                 na.value = color_na_value) + 
    geom_sf(data = eu, fill = NA, color = color_border,
            linewidth = width_border) +
    set +
    set_A +
    set_sum_plots_A +
    theme(panel.grid.major = element_line(color = color_grid_breaks),
          panel.border = element_rect(colour = color_grid_breaks,
                                      fill = NA, linewidth = 0.5))
  
  # Create an empty list to save all 3 pairs of ECWMF and ECMWF-ALDIS plots
  E_all <- list()
  
  labels_diff <- seq(0, 9, 1)
  
  # Loop over all leadtimes and make column where the quantiles lie between
  for (i in seq(1, length(all_leadtimes), 1)) {
    # 
    colu_name <- sprintf("E%02d", all_leadtimes[i])
    
    #
    if (any( x[[colu_name]] > quants[length(quants)] )) {
      warning("ECMWF data is over the '150%'-quantile of the ALDIS data and will be plotted as NA value")}
    
    if (any( x[[sprintf("E_A_diff_%02d" , all_leadtimes[i])]] > quants_diff[length(quants_diff)] )) {
      warning("ECMWF difference data is over the '150%'-quantile of the ALDIS data and will be plotted as NA value")}
    
    # Create extra column for the "quantile number"
    x[[sprintf("ecmwf_quant_%02d", all_leadtimes[i])]] <-
      case_when(x[[colu_name]] == quants[2] ~ 0,
                x[[colu_name]] > quants[2] & x[[colu_name]] <= quants[3] ~ 1,
                x[[colu_name]] > quants[3] & x[[colu_name]] <= quants[4] ~ 2,
                x[[colu_name]] > quants[4] & x[[colu_name]] <= quants[5] ~ 3,
                x[[colu_name]] > quants[5] & x[[colu_name]] <= quants[6] ~ 4,
                x[[colu_name]] > quants[6] & x[[colu_name]] <= quants[7] ~ 5,
                x[[colu_name]] > quants[7] & x[[colu_name]] <= quants[8] ~ 6)

    x[[sprintf("ecmwf_aldis_diff_quant_%02d", all_leadtimes[i])]] <-
      as.numeric(as.character(
        cut(x[[sprintf("E_A_diff_%02d", all_leadtimes[i])]],
            quants_diff, labels = labels_diff,
            include.lowest = TRUE, right = TRUE) ))
    

    set_sum_plots_E <- sum_plots(scale_limits_x, scale_limits_y,
                                 x[[colu_name]],
                                 set_sum_unit, rnd_sum, text_size,
                                 set_sum_xxyy, leadtime,
                                 set_leadtime_xxyy1, set_leadtime_xxyy2)
    
    set_sum_plots_E_diff <- sum_plots(scale_limits_x, scale_limits_y,
                                      x[[sprintf("E_A_diff_%02d",
                                                 all_leadtimes[i])]],
                                      set_sum_unit, rnd_sum, text_size,
                                      set_sum_xxyy, leadtime,
                                      set_leadtime_xxyy1_diff,
                                      set_leadtime_xxyy2_diff)
    
    if (i == 1) {
      set_legend_name <- list(annotation_custom(
        grob = text_grob(legend_title, size = text_size),
        ymin = 48.2 + set_delta_y, ymax = 48.5 + set_delta_y,
        xmin = 18.2 + set_delta_x, xmax = 18.5 + set_delta_x))
    } else {set_legend_name <- list()}
    
    # Make ECMWF plots with the quantiles of ALDIS
    E <- ggplot(
      data = data.frame(longitude = x$longitude, latitude = x$latitude,
                        fil = x[[sprintf("ecmwf_quant_%02d",
                                         all_leadtimes[i])]] )) +
      #geom_raster(aes(x = longitude, y = latitude, fill = fil),
      #            hjust = raster_hjust, vjust = raster_vjust) +
      geom_tile(aes(x = longitude, y = latitude, fill = fil), colour = NA) + 
      binned_scale(aesthetics = "fill", scale_name = "stepsn", 
                   palette = function(x) col, name = "",
                   breaks = breaks[-c(1,length(breaks))],
                   limits = c(breaks[1], breaks[length(breaks)]),
                   show.limits = TRUE, guide = "colorsteps",
                   labels = ~ lab(.x, quants, breaks, rnd_legend),
                   na.value = color_na_value) +
      geom_sf(data = eu, fill = NA, color = color_border,
              linewidth = width_border) +
      set +
      set_E +
      set_sum_plots_E +
      set_legend_name +
      guides(fill = guide_bins(title.position = "bottom", reverse = TRUE,
                               axis = TRUE, axis.color = "black",
                               keyheight = unit(height_legend, "mm"))) +
      theme(panel.grid.major = element_line(color = color_grid_breaks),
            panel.border = element_rect(colour = color_grid_breaks,
                                        fill = NA, linewidth = 0.5))
    
    
    # Make ECMWF-ALDIS plots with the difference deciles
    E_diff <- ggplot(
      data = data.frame(longitude = x$longitude, latitude = x$latitude,
                        fil = x[[sprintf("ecmwf_aldis_diff_quant_%02d",
                                         all_leadtimes[i])]] )) +
      #geom_raster(aes(x = longitude, y = latitude, fill = fil),
      #            hjust = raster_hjust, vjust = raster_vjust) +
      geom_tile(aes(x = longitude, y = latitude, fill = fil), colour = NA) + 
      binned_scale(aesthetics = "fill", scale_name = "stepsn", 
                   palette = function(x) col_diff, name = "",
                   breaks = breaks_diff[-c(1,length(breaks_diff))],
                   limits = c(breaks_diff[1], breaks_diff[length(breaks_diff)]),
                   show.limits = TRUE, guide = "colorsteps",
                   labels = ~ lab(.x, quants_diff, breaks_diff, rnd_legend),
                   na.value = color_na_value) +
      geom_sf(data = eu, fill = NA, color = color_border_diff,
              linewidth = width_border) +
      set +
      set_E +
      set_sum_plots_E_diff +
      guides(fill = guide_bins(title.position = "bottom", reverse = TRUE,
                               axis = TRUE, axis.color = "black",
                               keyheight = unit(height_legend/10*7, "mm"))) +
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
  
  #leg <- gtable_combine(E_leg, E_leg_diff)
  leg <- cbind(E_leg, E_leg_diff)
  #leg <- E_leg
  
  pdf_plot <- plot_pdf(ptd, leadtime, year, season, month, text_size,
                       plot_margin_top, plot_margin_right)
  leg_pdf_plot <- get_legend(pdf_plot)
  #pdf_plot <- rectGrob(gp = gpar(col = NA))
  
  empty_plot <- as_ggplot(gtable(unit(1,"mm"), unit(1,"mm")))
  plot_heights <- c(0.03, 1, 1, 1, 1)
  plot_width <- 4.9
  label_x_indent <- 0.11 #0.11

  AE <- ggarrange(empty_plot, empty_plot, empty_plot,
                  A, as_ggplot(leg_pdf_plot), pdf_plot, # as_ggplot(leg_pdf_plot), pdf_plot # empty_plot, empty_plot
                  E_all[[1]]$E, as_ggplot(leg), E_all[[1]]$E_diff,
                  E_all[[2]]$E, empty_plot, E_all[[2]]$E_diff,
                  E_all[[3]]$E, empty_plot, E_all[[3]]$E_diff,
                  labels = c("", "", "",
                             "ALDIS", "", "Density plot",
                             "ECMWF +0 day", "", "ECMWF - ALDIS +0 day",
                             "ECMWF +1 day", "", "ECMWF - ALDIS +1 day",
                             "ECMWF +2 day", "", "ECMWF - ALDIS +2 day"),
                  nrow = 5, ncol = 3,
                  heights = plot_heights,
                  widths = c(plot_width, 1, plot_width), legend = "none",
                  label.x = label_x_indent, hjust = 0,
                  vjust = 0, font.label = list(size = text_size))
  
  # Get title and path to plot from the title_path_maker variable
  title <- tpm$title
  ptp <- tpm$ptp
  # Add title to figure
  AE <- annotate_figure(AE, top = text_grob(title, color = "black",
                                            face = "bold", size = text_size))
  
  # Get width and height for save_plot
  ratio1plt <- 10/7.10 # ratio of length over height of 1 plot
  height <- 6*4 # 4 rows of plots with the height 6
  
  ratio <- 2/4*ratio1plt # 2 columns over 4 rows of plots, width per height
  width <- height*ratio # Width of the plot: 6*4*2/4*10/7.10
  
  
  # Save the plot
  save_plot(AE, ptp, width, height, saveas = saveas, bg = color_bg)
  
  # Put plot the hole plot into a list AE and return it
  if (output) {
    plot_list <- list(AE = AE)
    return(plot_list)
  }
}



plot_pdf <- function(ptd, leadtime, year, season, month, text_size,
                     plot_margin_top, plot_margin_right) {
  
  #legend_title <- expression("\U000026A1 "*"(10 km)"^-2*"day"^-1)
  legend_title <- expression("\U2607 "*"(10 km)"^-2*"day"^-1)
  
  
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime -6), leadtime))
  if (file.exists(fp)) {
    df <- readRDS(fp)
  } else if (!file.exists(fp)) {
    df <- combine_leadtimes(ptd, leadtime, output = TRUE)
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
  all_leadtimes <- seq(leadtime, 72, 24)
  # 
  colu_name <- sprintf("E%02d", all_leadtimes)
  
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
          plot.margin = grid::unit(c(plot_margin_top,
                                     plot_margin_right, 5, 0), "mm"),
          text = element_text(size = text_size, color = "black"),
          panel.background = element_rect(fill = NA, color = NA),
          axis.text = element_text(color = "black"),
          panel.grid.major = element_line(linewidth = 0.5, color = "black"))
  
  return(pdf_plot)
}



plot_hovm <- function(ptd, ptp, aldis = TRUE, ecday = NULL) {
  aldis <- TRUE
  leadtimes <- seq(6, 24, 6)
  ecday <- 0
  
  
  if (!is.null(ecday)) {
    leadtimes <- leadtimes + 24*ecday
  }

  
  
  
  df <- data.frame()
  for (i in leadtimes) {
    data <- readRDS(file.path(ptd, "MERGED", sprintf("E_A_2019_2022_%02d.rds", i)))
    df <- rbind(df, data)
    rm(data)
    gc()
  }
  
  
  
  
  
  if (aldis == TRUE) {
    df <- rename(df, vari = flash)
    titl <- "ALDIS"
    ptp <- file.path(ptp, "Hovm_ALDIS.svg")
  }
  
  if (!is.null(ecday)) {
    df <- rename(df, vari = litota)
    titl <- sprintf("ECMWF +%dday", ecday)
    ptp <- file.path(ptp, sprintf("Hovm_ECMWF_+%dday.svg", ecday))
  }
  
  
  
  leadtimes <- seq(6, 72, 6)
  
  df <- rename(df, vari = litota)
  titl <- "ECMWF"
  ptp <- file.path(ptp, "Hovm_ECMWF.svg")
  
  
  leadtimes <- seq(6, 72, 6)
  
  #df <- rename(df, vari = litota)
  df$vari <- df$litota - df$flash
  titl <- "ECMWF - ALDIS"
  ptp <- file.path(ptp, "Hovm_ECMWF-ALDIS.svg")
  col_hovm_seq <- divergingx_hcl(10, palette = "PiYG",
                                 rev = FALSE)
  
  
  
  sums <- aggregate(vari ~ hour + season,
                    data = df,
                    FUN = sum)
  sums$hour[sums$hour == 0] <- 24
  
  
  quants_sums <- quantile(sums$vari, probs = seq(0, 1, 0.1))
  
  col_hovm_seq <- sequential_hcl(10, "Grays", rev = TRUE)
  
  season_str <- c("DJF", "MAM", "JJA", "SON")
  season_index <- c(1,2,3,4)
  
  
  digits <- 1
  scaling <- 1000
  text_size <- 15
  color_bg <- "#FFFFFF"
  
  labs <- format(sums$vari/scaling, trim = TRUE, digits = digits, scientific = FALSE)

  
  # geom tile centers around value
  Hovm <- ggplot(sums, aes(x = season, y = hour , fill = vari)) +
    geom_raster(hjust = 0.5, vjust = 1) +
    binned_scale(aesthetics = "fill",
                 scale_name = "stepsn", 
                 palette = function(x) col_hovm_seq,
                 breaks = quants_sums[-c(1, length(quants_sums))],
                 limits = quants_sums[c(1, length(quants_sums))],
                 show.limits = TRUE, 
                 guide = "colorsteps",
                 labels = ~ format(.x/scaling, digits = digits, scientific = FALSE), #label_scientific(digits = digits), # ~ format_power(.x, digits = 3, format = "engr"), #label_scientific(digits = digits),
                 name = quote(" \U000026A1 ")# ~ round(.x, 3)
    ) +
    scale_x_continuous(name = "Season", breaks = season_index, labels = season_str, limits = c(0.5, 4.5), expand = c(0, 0)) +
    scale_y_continuous(name = "Time of day UTC", breaks = c(0, leadtimes), limits = c(0, 24), expand = c(0, 0)) +
    geom_label(aes(x = season, y = hour + 3, label = labs), colour = "black", size = 4, fill = "white") +
    theme(legend.text.align = 1, text = element_text(size = text_size), legend.key.height = unit(1, "cm"))
  
  
  title <- sprintf("Number of %s flashes in the region in %d", titl, scaling)
  Hovm <- annotate_figure(Hovm, top = text_grob(title, color = "black",
                                                face = "bold", size = text_size))
  
  
  save_plot(Hovm, ptp, 6, 4.5,
            saveas = "svgpng", bg = color_bg)
  
  
  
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




#' Combine Leadtimes
#' 
#' Takes the parquet-files merged by merge_data.py and combines the leadtimes
#' from each day of the same time of the day.
#'
#' @param ptd Path To Data: Within that folder there should be a MERGED folder
#' where the parquet-files are stored.
#' @param leadtime The leadtime to be combined over. The data is the leadtime
#' and the previous 6 hours before that leadtime.
#' @param output logical: When TRUE will return dataframe
#' with the combined leadtimes.
#'
#' @return See output variable
#' @export
#'
#' @examples
#' # Combine leadtimes in E:/project/data/MERGED of the 0 to 6th our of the day.
#' combine_leadtimes("E:/project/data", 6)
#' # Combine leadtimes of the afternoon hours 12 to 18
#' # and have the dataframe returned.
#' combine_leadtimes("E:/project/data", 18, output = TRUE)
combine_leadtimes <- function(ptd, leadtime, output = FALSE) {
  # Set system time to UTC
  Sys.setenv("TZ" = "UTC")
  # Yearrng should be 2018 to 2022 from the parquet-files
  # so one has 4 full years 
  # of data and data has no timesteps missing because leadtimes of
  # ECMWF data was in the year before, in that case 2018
  yearrng <- c(2018, 2022)
  # Check if valid leadtime was selected
  if (!any(leadtime == c(6, 12, 18, 24))) {
    stop("Leadtime can only be 6, 12, 18 or 24.")
  }
  
  # Preparation for reading in parquet-files
  all_leadtimes <- seq(leadtime, 72, 24)
  ptm <- c() # Why is this here?
  x <- list()
  
  # Read in parquet-files and add it each file to the list x
  for (leadtim in all_leadtimes) {
    ptm <- file.path(ptd, "MERGED",
                     sprintf("EC_ALD_%d_%d_+%02d.parquet",
                             yearrng[1], yearrng[2], leadtim))
    x[[length(x)+1]] <- read_parquet(ptm)
  }
  
  # Check time and flashes of ALDIS data for equality
  # between the first leadtime and all the others
  for (i in seq(2, length(all_leadtimes), 1) ) {
    if (sum(x[[1]]$time != x[[i]]$time) != 0 |
        sum(x[[1]]$flash != x[[i]]$flash) != 0) {
      stop(sprintf("Time or Aldis data doesn't match up
                   between the leadtime +6 and +%02d", i * 24))
    }
  }
  
  # Create a new data.frame where the leadtimes are combined into.
  # Time, coordinate and ALDIS columns are the same
  # for all leadtimes so only once needed.
  # Rename flash to ALDIS
  df <- data.frame(time = x[[1]]$time,
                   longitude = x[[1]]$longitude,
                   latitude = x[[1]]$latitude,
                   aldis = x[[1]]$flash,
                   year = x[[1]]$year,
                   month = x[[1]]$month)
  
  # Create season column
  df <- df %>%
    mutate(season = case_when(month <=2 | month == 12 ~ 1,
                              month >2 & month <= 5 ~ 2,
                              month >5 & month <= 8 ~ 3,
                              month >8 & month <= 11 ~ 4))

  # Conversion of ECMWF and ALDIS data to equivalent units
  # Conversion from per km^2 to per 100 km^2
  conv <- 100
  
  # Names for the columns of ECMWF leadtimes
  i_string <- paste0("E", sprintf("%02d", all_leadtimes))
  # Loop to insert the ECMWF leadtimes into the data.frame and convert unit
  for (i in seq(1, length(all_leadtimes), 1)) {
    df[[i_string[i]]] <- x[[i]]$litota6*conv
  }
  # Remove x list to save RAM and call gc() for RStudio to clean up
  rm(x)
  gc()
  
  
  # For conversion of ALDIS data area of each grid-rectangle is needed.
  if (file.exists(file.path(ptd, "area_df.rds"))) {
    area_df <- readRDS(file.path(ptd, "area_df.rds"))
  } else if (!file.exists(file.path(ptd, "area_df.rds"))) {
    print("Area needs to be calculated first")
    area_df <- calc_area_loop(df, ptd)
  }
  
  # Check if calc_area_loop and the data.frame's coordinates match up.
  # Otherwise a new area_df.rds must be calculated.
  if ((all(area_df$longitude == df$longitude) &
       all(area_df$latitude == df$latitude))) {
    area_loop <- area_df$area_loop
    
  } else if (!(all(area_df$longitude == df$longitude) &
               all(area_df$latitude == df$latitude))) {
    print("Area needs to be calculated first")
    area_df <- calc_area_loop(df, ptd)
    area_loop <- area_df$area_loop
  }

  # Convert ALDIS data to same unit as ECMWF data,
  # so Lightnings of each grid-rectangle within the 6 hour timeframe
  # upscaled to per day and per 100 km^2.
  df$aldis <- df$aldis/area_loop*4*conv # *4 from "per 6 hours" to "per day"
  
  # Save data.frame with all the combined leadtimes
  saveRDS(df,
          file = file.path(ptd, "MERGED", sprintf("EC_ALD_%02dh_to_%02dh.rds",
                                                  (leadtime -6), leadtime)))
  # In function aggregate_data data.frame will be passed on directly
  if (output) {
    return(df)
  }
  
}




#' Calculate area of grid rectangles for conversion of ALDIS data for the 
#' long data.frame of combine_leatimes.
#' 
#' This is a workaround for the calc_area function because the
#' calc_area function does not work on such a long timeseries
#' given in combine_leadtimes
#'
#' @param df data.frame from combine_leadtimes as input
#' @param ptd Path To Data: calculated area_df.rds file will also be stored
#' within that folder
#'
#' @return Returns data.frame with longitude, latitude and the corresponding
#' area caculated for a delta of .1
calc_area_loop <- function(df, ptd) {
  # Get the unique coordinated combinations by aggregating data and easy read in
  # for the calc_area function
  x_agg <- aggregate(cbind(aldis) ~ latitude + longitude, data = df, FUN = mean)
  area <- calc_area(x_agg)
  # Make an empty vector where all areas calculated will be set into for the
  # whole length of the data.frame in combine_leadtimes
  area_loop <- vector("numeric", length(df$longitude))
  
  
  # Length of the loop where the unique pairs of coordinates
  # are chosen from x_agg
  length_x_agg <- length(x_agg$latitude)
  # Loop to place the areas into the correct pair of coordinates of
  # the much longer data.frame df
  for (i in seq(1, length_x_agg, 1)) {
    index_loop <- which(x_agg$longitude[i] == df$longitude &
                        x_agg$latitude[i] == df$latitude)
    area_loop[index_loop] <- area[i]
    
    print(paste0(round(i/length_x_agg*100, 1), "% done subsetting area"))
    rm(index_loop)
  }
  
  # Check if any area was not replaced with a proper value
  if (any(area_loop==0)) {
    stop("Some area was not replaced with a proper area and is instead 0.")
  }
  
  
  # Make one data.frame of the coordinates and areas
  # corresponding to the data.frame given in combine_leadtimes
  area_df <- data.frame(longitude = df$longitude, latitude = df$latitude,
                        area_loop = area_loop)
  saveRDS(area_df, file = file.path(ptd, "area_df.rds"))
  
  return(area_df)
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
  
  
  # Read in the corresponding combined_leadtimes data.frame file
  fp <- file.path(ptd, "MERGED",
                  sprintf("EC_ALD_%02dh_to_%02dh.rds", (leadtime -6), leadtime))
  if (file.exists(fp)) {
    df <- readRDS(fp)
  } else if (!file.exists(fp)) {
    df <- combine_leadtimes(ptd, leadtime, output = TRUE)
  }
  
  x <- df
  # Make sequence out of year vector so all years are subselected
  year_seq <- seq(year[1], year[2], 1)
  
  # Rename leadtime columns of ECMWF to E1, E2 and E3 for
  # generalized aggregating code
  all_leadtimes <- seq(leadtime, 72, 24)
  i_string <- paste0("E", sprintf("%02d", all_leadtimes))
  # Rename columns
  for (i in seq(1, length(i_string), 1)) {
    colnames(x)[colnames(x) == i_string[i]] <- sprintf("E%d", i)
  }

  
  # Aggregate over specified time period to grid area
  # Aggregate by season, by month, or just by year
  if (any(season<=4 & season>=1)) {
    xx <- aggregate(cbind(aldis, E1, E2, E3) ~ latitude + longitude + season,
                    data = x[x$season %in% season & x$year %in% year_seq, ],
                    FUN = mean)
    
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title, season = season)
    
  } else if (any(month<=12 & month>=1)) {
    xx <- aggregate(cbind(aldis, E1, E2, E3) ~ latitude + longitude + month,
                    data = x[x$month %in% month & x$year %in% year_seq, ],
                    FUN = mean)
    
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title, month = month)
    
  } else if (all(is.null(season), is.null(month))) {
    xx <- aggregate(cbind(aldis, E1, E2, E3) ~ latitude + longitude,
                    data = x[x$year %in% year_seq, ],
                    FUN = mean)
    
    tpm <- title_path_maker(ptd, ptp, leadtime, year, title)
    
  } else {
    stop("For yearly plots season and month variable must be NULL.
         Season 1 to 4 with 1 being Winter and 4 being fall.
         And months from 1 to 12.")
  }
  
  # Calculated difference columns for plot_map for each leadtime
  for (i in seq(1, length(all_leadtimes), 1)) {
    xx[[sprintf("E_A_diff_%02d", all_leadtimes[i])]] <-
      xx[[sprintf("E%d", i)]] - xx$aldis
  }

  
  # Rename columns back
  for (i in seq(1, length(i_string), 1)) {
    colnames(xx)[colnames(xx) ==  sprintf("E%d", i)] <- i_string[i]
  }

  # Save with Path To AGGregated data
  saveRDS(xx, file = tpm$ptagg)
  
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
                      saveas = "svgpng", bg = color_bg) {
  # Resolution for png files
  respng <- 150
  
  # Save AE plot in either svg, png or both file types
  if (saveas=="svg") {
    
    svglite(ptp, bg = bg, width = width, height = height)
    print(AE)
    dev.off()
    
  } else if (saveas=="png") {
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else if (saveas=="svgpng" | saveas == "pngsvg") {
    svglite(ptp, bg = bg, width = width, height = height)
    #svg(ptp, bg = bg, width = width, height = height)
    #, pointsize = 200, scaling = 1)
    print(AE)
    dev.off()
    
    
    #ptp_new <- str_split(ptp, "/")[[1]]
    #ggsave(ptp_new[length(ptp_new)], plot = AE,
    #       path = paste(ptp_new[1:length(ptp_new)-1], collapse = "/"),
    #       width = width, height = height, units = "in")
    
    ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "pdf", sep = "")
    #cairo_pdf(ptp, bg = bg, width = width, height = height, symbolfamily = "symbol")
    #CairoPDF(ptp, bg = bg, width = width, height = height, family = "Segoe UI Emoji",)
    pdf(ptp, bg = bg, width = width, height = height) #, encoding = "latin1") #"bytes") #"UTF-8")  #"ISOLatin1.enc")# fonts = "Segoe UI Emoji") #, fonts = postscriptFonts("NotoEmoji-Regular")) #postscriptFonts( #, encoding = "CP1250.enc"
    print(AE)
    dev.off()
    
    #ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "eps", sep = "")
    #cairo_ps(ptp, bg = bg, width = width, height = height, symbolfamily = "symbol")
    #CairoPS(ptp, bg = bg, width = width, height = height)
    #postscript(ptp, horizontal = FALSE, onefile = FALSE, paper = "special", height = height, width = width)
    #print(AE)
    #dev.off()
    
    ptp <- paste(substr(ptp, 1, nchar(ptp)-3), "eps", sep = "")
    
    ptp_new <- str_split(ptp, "/")[[1]]
    ggsave(ptp_new[length(ptp_new)], plot = AE,
           path = paste(ptp_new[1:length(ptp_new)-1], collapse = "/"),
           width = width, height = height, units = "in")
    
    png(paste(substr(ptp, 1, nchar(ptp)-3), "png", sep = ""), bg = bg, 
        width = width, height = height, units = "in", res = respng)
    print(AE)
    dev.off()
    
  } else {
    stop("Only select svg or png or svgpng as string for saveas input.")
  }
  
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
  area <- as.numeric(set_units(st_area(lst), km^2))
  return(area)
}