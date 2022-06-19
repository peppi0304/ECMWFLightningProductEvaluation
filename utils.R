rm(list = ls())
library("raster")
library("arrow")
library("sf")
library("colorspace")

# pathtodata = file.path("E:","Uni","Masterarbeit")

# Example to test plot_map
#path = "E:\\Uni\\Masterarbeit\\data\\MERGED\\EC_ALD_2020_08_+06.parquet"
#path = "E:\\Uni\\Masterarbeit\\data\\MERGED\\test.parquet"
path = "E:\\Uni\\Masterarbeit\\data\\MERGED\\EC_ALD_2019_2020_+12.parquet"
df <- read_parquet(path)
df <- aggregate(litota6 ~ latitude + longitude, df, FUN = mean)

col <- sequential_hcl(5, palette = "Purples 2")
col <- rev(col)

title <- "Lightning"

plot_map <- function(df, col, title) {
  df <- df[, c(2, 1, 3)]
  r <- rasterFromXYZ(df)
  
  aut <- st_read("E:\\Uni\\Masterarbeit\\data\\shp_files\\gadm40_AUT_shp\\gadm40_AUT_1.shp")
  aut <- st_geometry(aut)
  #world <- st_read("E:\\Uni\\Masterarbeit\\data\\shp_files\\TM_WORLD_BORDERS_SIMPL-0.3\\TM_WORLD_BORDERS_SIMPL-0.3.shp")
  #world <- st_geometry(world)
  
  #world2 <- st_read("E:\\Downloads\\ref-countries-2020-01m.shp\\CNTR_BN_01M_2020_3035.shp\\CNTR_BN_01M_2020_3035.shp")
  #world2 <- st_geometry(world2)
  
  plot(r, col = col, main = title, 
       xlim = c(r@extent@xmin, r@extent@xmax), ylim = c(r@extent@ymin,r@extent@ymax),
       xaxs = "i", yaxs = "i")
  plot(aut, add = TRUE)
  
}

#plot_map <- function(path) {
#  d <- read_parquet(path)
#  d_agg_e <- aggregate(litota6 ~ latitude + longitude, d, FUN = mean)
#  d_agg_a <- aggregate(flash ~ latitude + longitude, d, FUN = mean)
#  
#  r_e <- rasterFromXYZ(d_agg_e)
#  r_a <- rasterFromXYZ(d_agg_a)
#  
#  plot(r_e)
#  plot(r_a)
#}


