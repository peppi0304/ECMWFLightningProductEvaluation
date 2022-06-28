rm(list = ls())

library("arrow")
library("tidyverse")
library("lubridate")
library("sf")
library("colorspace")

ptf <- file.path("E:", "Uni", "Masterarbeit", "data")
col <- sequential_hcl(5, palette = "Purples 2")
col <- rev(col)
title <- "Lightning"
leadtime <- 6


plot_map <- function(ptf, col, title, year = range(2019,2020), leadtime) {
  #aut <- readRDS("gadm36_AUT_0_sf.rds")
  
  aut <- file.path(ptf, "shp_files", "gadm40_AUT_shp", "gadm40_AUT_1.shp")
  aut <- st_read(aut)
  aut <- st_geometry(aut)
  
  world <- file.path(ptf, "shp_files", "TM_WORLD_BORDERS_SIMPL-0.3", "TM_WORLD_BORDERS_SIMPL-0.3.shp")
  world <- st_read(world)
  world <- st_geometry(world)
  
  ptf <- file.path(ptf, "MERGED", sprintf("EC_ALD_%d_%d_+%02d.parquet", year[1], year[2], leadtime))
  x <- read_parquet(ptf)
  
  xx <- x %>%
    #mutate(year = year(time), month = month(time)) %>%
    group_by(year, month, latitude, longitude) %>%
    summarize(aldis = mean(flash), ecmwf = mean(litota6))
  
  p <- ggplot(xx) +
    geom_raster(aes(x = longitude, y = latitude, fill = aldis)) +
    geom_sf(data = aut, fill = NA) +
    facet_grid(rows = vars(year), cols = vars(month))
}


