rm(list = ls())

Sys.setenv("TZ" = "UTC")

library("ncdf4")
library("lubridate")
library("dplyr")
library("tidyverse")
#library("purrr")
library("sf")
library("units")

ptd <- file.path("E:", "Uni", "Masterarbeit", "data")


ald <- data.frame()

for (year in seq(2019, 2022, 1)) {
  for (month in seq(1, 12, 1)) {
    #year <- 2019; month <- 1
    ald_nc <- nc_open(file.path(ptd, "ALDIS", "ic_ctg",  sprintf("total_flashcounts_%d-%02d.nc", year, month)))
    #lon <- ncvar_get(ald_nc, "longitude")
    #lat <- ncvar_get(ald_nc, "latitude")
    #time <- ncvar_get(ald_nc, "time")
    data <- ncvar_get(ald_nc)
    
    #time <- ymd("1970-01-01") + hours(time)
    
    ald_nc_names <- c(ald_nc$dim[[1]]$name, ald_nc$dim[[2]]$name, ald_nc$dim[[3]]$name)
    
    ald_nc$dim[[which(ald_nc_names == "longitude")]]$vals <- round(ald_nc$dim[[which(ald_nc_names == "longitude")]]$vals, 1)
    ald_nc$dim[[which(ald_nc_names == "latitude")]]$vals <- round(ald_nc$dim[[which(ald_nc_names == "latitude")]]$vals, 1)
    ald_nc$dim[[which(ald_nc_names == "time")]]$vals <- ymd("1970-01-01") + hours(ald_nc$dim[[which(ald_nc_names == "time")]]$vals)
    
    ald_nc$dim[[which(ald_nc_names == "longitude")]]$name <- substr(ald_nc$dim[[which(ald_nc_names == "longitude")]]$name, 1, 3)
    ald_nc$dim[[which(ald_nc_names == "latitude")]]$name <- substr(ald_nc$dim[[which(ald_nc_names == "latitude")]]$name, 1, 3)
    
    indices <- expand.grid(ald_nc$dim[[1]]$vals,
                           ald_nc$dim[[2]]$vals,
                           ald_nc$dim[[3]]$vals)
    
    names(indices) <- c(ald_nc$dim[[1]]$name,
                        ald_nc$dim[[2]]$name,
                        ald_nc$dim[[3]]$name)
    
    
    #indices <- expand.grid(lon = lon, lat = lat, time = time)
    
    dat <- data.frame(cbind(indices, as.vector(data)))
    
    ald <- rbind(ald, dat)
    
    rm(ald_nc, data, ald_nc_names, indices, dat)
    gc()
  }
}

# Sort data by time then lon then lat
ald <- arrange(ald, time, lon, lat)
# Rearrange the different columns
ald <- ald[, c("time", "lon", "lat", "as.vector.data.")]
colnames(ald)[4] <- "flash"



# test expand grid
#data2 <- array(1:60, dim = c(lon = 3, lat = 5, time = 4))
#indices2 <- expand.grid(lon = 1:3, lat = 1:5, time = 1:4)
#dat2 <- data.frame(cbind(indices2, as.vector(data2)))



for (leadtime in seq(6, 72, 6)) {
  #leadtime <- 6; year <- 2019
  df <- data.frame()
  
  for (year in seq(2018, 2022, 1)) {
    
    if (year == 2018) {
      nc <- nc_open(file.path(ptd, "ECMWF", sprintf("lightning_litota6_%d_fromJune06_%d.nc", year, leadtime)))
    } else {
      nc <- nc_open(file.path(ptd, "ECMWF", sprintf("lightning_litota6_%d_%d.nc", year, leadtime)))
    }
    
    #lon <- round(ncvar_get(nc, "longitude"), 1)
    #lat <- round(ncvar_get(nc, "latitude"), 1)
    #time <- ncvar_get(nc, "time")
    #time <- ymd("1900-01-01") + hours(time)
    data <- ncvar_get(nc)
    
    nc_names <- c(nc$dim[[1]]$name, nc$dim[[2]]$name, nc$dim[[3]]$name)
    
    nc$dim[[which(nc_names == "longitude")]]$vals <- round(nc$dim[[which(nc_names == "longitude")]]$vals, 1)
    nc$dim[[which(nc_names == "latitude")]]$vals <- round(nc$dim[[which(nc_names == "latitude")]]$vals, 1)
    nc$dim[[which(nc_names == "time")]]$vals <- ymd("1900-01-01") + hours(nc$dim[[which(nc_names == "time")]]$vals)
    
    nc$dim[[which(nc_names == "longitude")]]$name <- substr(nc$dim[[which(nc_names == "longitude")]]$name, 1, 3)
    nc$dim[[which(nc_names == "latitude")]]$name <- substr(nc$dim[[which(nc_names == "latitude")]]$name, 1, 3)
    
    indices <- expand.grid(nc$dim[[1]]$vals,
                           nc$dim[[2]]$vals,
                           nc$dim[[3]]$vals)
    
    names(indices) <- c(nc$dim[[1]]$name,
                        nc$dim[[2]]$name,
                        nc$dim[[3]]$name)
    
    dat <- data.frame(cbind(indices, as.vector(data)))
    
    df <- rbind(df, dat)
    
    #rm(nc, lon, lat, time, data, indices, dat)
    rm(nc, data, nc_names, indices, dat)
    gc()
  }
  
  df <- arrange(df, time, lon, lat)
  df <- df[, c("time", "lon", "lat", "as.vector.data.")]
  colnames(df)[4] <- "litota"
  
  
  E_A <- inner_join(df, ald, by = c("time", "lon", "lat")) # , by = c("time", "lon", "lat")
  
  
  unilon <- unique(E_A$lon)
  unilat <- unique(E_A$lat)
  df_area <- expand.grid(longitude = unilon, latitude = unilat)
  df_area$area <- calc_area(df_area)
  
  area_long <- vector("numeric", length = length(E_A[,1]))
  for (o in unilon) {
    for (a in unilat) {
      pos <- which(E_A$lon == o & E_A$lat == a)
      area_long[pos] <- df_area$area[which(df_area$lon == o & df_area$lat == a)]
    }
  }
   
  
  #E_A$litota[which(E_A$lon == 9 & E_A$lat == 47)] <- df_area$area[which(df_area$lon == 9 & df_area$lat == 47)]
  
  for (o in unilon) {
    for (a in unilat) {
      pos <- which(E_A$lon == o & E_A$lat == a)
      E_A$litota[pos] <- E_A$litota[pos] *
        df_area$area[which(df_area$lon == o & df_area$lat == a)] / 4
    }
  }
  
  
  E_A <- E_A %>%
    mutate(litota_bin = case_when(litota >= 1 ~ 1,
                                  litota < 1 ~ 0),
           flash_bin = case_when(flash >= 1 ~ 1,
                                 flash < 1 ~ 0))
  
  E_A$year <- year(E_A$time)
  E_A$month <- month(E_A$time)
  E_A$day <- day(E_A$time)
  E_A$hour <- hour(E_A$time)
  
  E_A <- E_A %>%
    mutate(season = case_when(month <=2 | month == 12 ~ 1,
                              month >2 & month <= 5 ~ 2,
                              month >5 & month <= 8 ~ 3,
                              month >8 & month <= 11 ~ 4))
  
  
  saveRDS(E_A, file.path(ptd, "MERGED", sprintf("E_A_2019_2022_%02d.rds", leadtime)))
  rm(df, E_A)
  gc()
}




