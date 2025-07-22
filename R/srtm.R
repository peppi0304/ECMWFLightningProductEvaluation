#rm(list = ls())
library("raster")
library("geodata")
library("sf")

#ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")





srtm_map <- function(ptd) {
  # SRTM load ---------------------------------------------------------------
  if (file.exists(file.path(ptd, "srtm_map.rds"))) {
    r <- readRDS(file.path(ptd, "srtm_map.rds"))
    return(r)
    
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
    
    rm(m, e, mb2)
    saveRDS(r, file.path(ptd, "srtm.rds"))
    return(r)
  }
}





srtm_data <- function(ptd) {
  
  if (file.exists(file.path(ptd, "srtm_data.rds"))) {
    r <- readRDS(file.path(ptd, "srtm_data.rds"))
    return(r)
    
  } else {
    pttopo <- file.path(ptd, "topo")
    
    srtm <- elevation_3s(lon = 8, lat = 48, pttopo)
    srtm2 <- elevation_3s(lon = 12, lat = 48, pttopo)
    srtm3 <- elevation_3s(lon = 17, lat = 48, pttopo)
    
    #Mosaic/merge srtm tiles
    srtmmosaic <- merge(srtm, srtm2 , srtm3)
    
    # see which max min coordinates are available before crop
    #rtest <- as.data.frame(srtmmosaic, xy = TRUE)
    #summary(rtest)
    
    # Crop to grid extent
    e <- as(extent(8.05, 16.95, 45.05, 49.95), 'SpatialPolygons')
    crs(e) <- "+proj=longlat +datum=WGS84 +no_defs"
    r <- crop(srtmmosaic, e)
    
    r <- as.data.frame(r, xy = TRUE)
    
    #sum(is.na(r$srtm_38_03)) # 0
    #sum(r$srtm_38_03<0) # 295899
    #length(r$x) # 61549770
    
    #r <- na.omit(r)
    
    r$srtm_38_03[r$srtm_38_03<0] <- 0
    
    # 30 arcseconds and 3 arc seconds
    # 4.9*60*2*8.9*60*2
    # 4.9*60*20*8.9*60*20
    
    r$layer <- r$srtm_38_03
    r <- subset(r, select = -c(srtm_38_03))
    
    
    saveRDS(r, file.path(ptd, "srtm2.rds"))
    
    return(r)
  }
  
  
}

