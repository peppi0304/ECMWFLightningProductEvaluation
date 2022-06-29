rm(list = ls())

library("arrow")
library("tidyverse")
library("lubridate")
library("sf")
library("colorspace")

ptd <- file.path("E:", "Uni", "Masterarbeit", "data")
ptp <- file.path("E:", "Uni", "Masterarbeit", "plots")
col <- sequential_hcl(5, palette = "Purples 2")
col <- rev(col)
title <- "Lightning"
leadtime <- 6
year = range(2019,2020)

plot_map <- function(ptd, ptp, col, title, year = range(2019,2020), leadtime) {
  #aut <- readRDS("gadm36_AUT_0_sf.rds")
  
  aut <- file.path(ptd, "shp_files", "gadm40_AUT_shp", "gadm40_AUT_1.shp")
  aut <- st_read(aut)
  aut <- st_geometry(aut)
  
  #eu <- file.path(ptd, "shp_files", "CNTR_BN_01M_2020_3035.shp", "CNTR_BN_01M_2020_3035.shp")
  #eu <- st_read(eu)
  #eu <- st_geometry(eu)
  
  world <- file.path(ptd, "shp_files", "TM_WORLD_BORDERS_SIMPL-0.3", "TM_WORLD_BORDERS_SIMPL-0.3.shp")
  world <- st_read(world)
  world <- st_geometry(world)
  
  
  ptm <- file.path(ptd, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", year[1], year[2], leadtime))
  x <- read_parquet(ptm)
  
  xx <- x %>%
    mutate(xx, season = case_when(month <=2 | month == 12 ~ 1,
                                  month >2 & month <= 5 ~ 2,
                                  month >5 & month <= 8 ~ 3,
                                  month >8 & month <= 11 ~ 4))
    #mutate(year = year(time), month = month(time)) %>%
    group_by(year, month, latitude, longitude) %>%
    summarise(aldis = mean(flash), ecmwf = mean(litota6), .groups = 'drop')
  
  p <- ggplot(xx) +
    geom_raster(aes(x = longitude, y = latitude, fill = aldis)) +
    geom_sf(data = aut, fill = NA) +
    #facet_grid(rows = vars(year), cols = vars(month)) + 
    xlim(min(x$longitude), max(x$longitude)) +
    ylim(min(x$latitude), max(x$latitude))
}


