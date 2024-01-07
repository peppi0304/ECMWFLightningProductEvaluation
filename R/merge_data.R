rm(list = ls())
Sys.setenv("TZ" = "UTC")

source("C:/ecmwflightningproductevaluation/R/utils.R")

library("ncdf4")
library("lubridate")
library("dplyr")
library("tidyverse")
#library("purrr")
library("sf")
library("units")

# Data path
ptd <- file.path("E:", "Uni", "Masterarbeit", "data")


# ALDIS -------------------------------------------------------------------

# Empty data frame for ALDIS data
ald <- data.frame()

# Loop to read in all ALDIS data
for (year in seq(2019, 2022, 1)) {
  for (month in seq(1, 12, 1)) {
    #year <- 2019; month <- 1
    # Open netcdf file
    ald_nc <- nc_open(file.path(ptd, "ALDIS", "ic_ctg",
                          sprintf("total_flashcounts_%d-%02d.nc", year, month)))
    #lon <- ncvar_get(ald_nc, "longitude")
    #lat <- ncvar_get(ald_nc, "latitude")
    #time <- ncvar_get(ald_nc, "time")
    # Get the actual data from the netcdf file
    data <- ncvar_get(ald_nc)
    
    #time <- ymd("1970-01-01") + hours(time)
    
    # Get names of the dimensions in order
    ald_nc_names <- c(ald_nc$dim[[1]]$name,
                      ald_nc$dim[[2]]$name,
                      ald_nc$dim[[3]]$name)
    # Round longitude and latitude and convert time
    ald_nc$dim[[which(ald_nc_names == "longitude")]]$vals <-round(ald_nc$dim[[which(ald_nc_names == "longitude")]]$vals, 1)
    ald_nc$dim[[which(ald_nc_names == "latitude")]]$vals <- round(ald_nc$dim[[which(ald_nc_names == "latitude")]]$vals, 1)
    ald_nc$dim[[which(ald_nc_names == "time")]]$vals <- ymd("1970-01-01") + hours(ald_nc$dim[[which(ald_nc_names == "time")]]$vals)
    # Rename to just lon and lat
    ald_nc$dim[[which(ald_nc_names == "longitude")]]$name <- substr(ald_nc$dim[[which(ald_nc_names == "longitude")]]$name, 1, 3)
    ald_nc$dim[[which(ald_nc_names == "latitude")]]$name <- substr(ald_nc$dim[[which(ald_nc_names == "latitude")]]$name, 1, 3)
    
    # Make all indices for the data frame
    indices <- expand.grid(ald_nc$dim[[1]]$vals,
                           ald_nc$dim[[2]]$vals,
                           ald_nc$dim[[3]]$vals)
    # Give the indices proper names
    names(indices) <- c(ald_nc$dim[[1]]$name,
                        ald_nc$dim[[2]]$name,
                        ald_nc$dim[[3]]$name)
    
    
    #indices <- expand.grid(lon = lon, lat = lat, time = time)
    # Put everything into a data frame, same name as in the loop for the
    # ECMWF to make it easier to copy
    dat <- data.frame(cbind(indices, as.vector(data)))
    # Put dat data frame into ald data frame
    ald <- rbind(ald, dat)
    # Remove objects and clear cache for less RAM usage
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




for (leadtime in seq(6, 72, 6)) { #seq(6, 72, 6)
  #leadtime <- 6; year <- 2019
  

  # ECMWF -------------------------------------------------------------------

  df <- data.frame()
  for (year in seq(2018, 2022, 1)) {
    # Open netcdf file
    if (year == 2018) {
      nc <- nc_open(file.path(ptd, "ECMWF",
              sprintf("lightning_litota6_%d_fromJune06_%d.nc", year, leadtime)))
    } else {
      nc <- nc_open(file.path(ptd, "ECMWF",
              sprintf("lightning_litota6_%d_%d.nc", year, leadtime)))
    }
    #lon <- round(ncvar_get(nc, "longitude"), 1)
    #lat <- round(ncvar_get(nc, "latitude"), 1)
    #time <- ncvar_get(nc, "time")
    #time <- ymd("1900-01-01") + hours(time)
    # Get the actual data from the netcdf file
    data <- ncvar_get(nc)
    
    # Get names of the dimensions in order
    nc_names <- c(nc$dim[[1]]$name, nc$dim[[2]]$name, nc$dim[[3]]$name)
    # Round longitude and latitude and convert time
    nc$dim[[which(nc_names == "longitude")]]$vals <- round(nc$dim[[which(nc_names == "longitude")]]$vals, 1)
    nc$dim[[which(nc_names == "latitude")]]$vals <- round(nc$dim[[which(nc_names == "latitude")]]$vals, 1)
    nc$dim[[which(nc_names == "time")]]$vals <- ymd("1900-01-01") + hours(nc$dim[[which(nc_names == "time")]]$vals)
    # Rename to just lon and lat
    nc$dim[[which(nc_names == "longitude")]]$name <- substr(nc$dim[[which(nc_names == "longitude")]]$name, 1, 3)
    nc$dim[[which(nc_names == "latitude")]]$name <- substr(nc$dim[[which(nc_names == "latitude")]]$name, 1, 3)
    
    # Make all indices for the data frame
    indices <- expand.grid(nc$dim[[1]]$vals,
                           nc$dim[[2]]$vals,
                           nc$dim[[3]]$vals)
    # Give the indices proper names
    names(indices) <- c(nc$dim[[1]]$name,
                        nc$dim[[2]]$name,
                        nc$dim[[3]]$name)
    
    # Put everything into a data frame, same name as in the loop for the
    # ECMWF to make it easier to copy
    dat <- data.frame(cbind(indices, as.vector(data)))
    # Put dat data frame into ald data frame
    df <- rbind(df, dat)
    # Remove objects and clear cache for less RAM usage
    #rm(nc, lon, lat, time, data, indices, dat)
    rm(nc, data, nc_names, indices, dat)
    gc()
  }
  
  # Sort data by time then lon then lat
  df <- arrange(df, time, lon, lat)
  # Rearrange the different columns
  df <- df[, c("time", "lon", "lat", "as.vector.data.")]
  colnames(df)[4] <- "litota"
  
  
  
  
  

  # Merge ALDIS and ECMWF data ----------------------------------------------
  
  # Inner join by time, longitude and latitude
  E_A <- inner_join(df, ald, by = c("time", "lon", "lat"))
  
  
  # For conversion of ALDIS data area of each grid-rectangle is needed.
  if (file.exists(file.path(ptd, "df_area.rds"))) {
    df_area <- readRDS(file.path(ptd, "df_area.rds"))
  } else if (!file.exists(file.path(ptd, "df_area.rds"))) {
    print("Area needs to be calculated first")
    df_area <- calc_area_loop(data.frame(aldis = E_A$flash,
                                         longitude = E_A$lon,
                                         latitude = E_A$lat),
                              ptd, savename = "df_area.rds")
  }
  
  # Check if calc_area_loop and the data.frame's coordinates match up.
  # Otherwise a new area_df.rds must be calculated.
  if (!(all(df_area$longitude == E_A$lon) &
        all(df_area$latitude == E_A$lat))) {
    print("Area needs to be calculated first")
    df_area <- calc_area_loop(data.frame(aldis = E_A$flash,
                                         longitude = E_A$lon,
                                         latitude = E_A$lat),
                              ptd, savename = "df_area.rds")
  }
  
  area_loop <- df_area$area_loop
  
  ################################
  #print("Area needs to be calculated first")
  # Find unique longitude and latitude so area only needs to be calculated once
  # Areas are also different with different longitudes
  #unilon <- unique(E_A$lon)
  #unilat <- unique(E_A$lat)
  #gr_area <- expand.grid(longitude = unilon, latitude = unilat)
  #gr_area$area <- calc_area(gr_area)
  
  # Insert correct area into litota conversion
  #area_long <- vector("numeric", length = length(E_A[,1]))
  #for (o in unilon) {
  #  for (a in unilat) {
  #    pos <- which(E_A$lon == o & E_A$lat == a)
  #    area_long[pos] <- gr_area$area[which(gr_area$lon == o & gr_area$lat == a)]
  #  }
  #  cat(o, " ")
  #}
  
  #df_area <- data.frame(lon = E_A$lon, lat = E_A$lat, area = area_long)
  
  #saveRDS(df_area, file.path(ptd, "df_area.rds"))
  ################################
  

  
  # Insert correct area into litota conversion
  E_A$litota <- E_A$litota * area_loop / 4
  
  
  
  # Add binary lightning data with at least one lightning per grid cell and time
  E_A <- E_A %>%
    mutate(litota_bin = case_when(litota >= 1 ~ 1L,
                                  litota < 1 ~ 0L),
           flash_bin = case_when(flash >= 1 ~ 1L,
                                 flash < 1 ~ 0L))
  
  #E_A$litota_bin <- as.integer(E_A$litota_bin)
  
  # Add year, month, day, hour and season as seperate columns for easier
  # calculations later
  E_A$year <- as.integer(year(E_A$time))
  E_A$month <- as.integer(month(E_A$time))
  E_A$day <- as.integer(day(E_A$time))
  E_A$hour <- as.integer(hour(E_A$time))
  
  # Create season column
  # Winter 1, Spring 2, Summer 3, Fall 4
  E_A <- E_A %>%
    mutate(season = case_when(month <=2 | month == 12 ~ 1L,
                              month >2 & month <= 5 ~ 2L,
                              month >5 & month <= 8 ~ 3L,
                              month >8 & month <= 11 ~ 4L))
  
  # Save as rds files for each leadtime
  saveRDS(E_A, file.path(ptd, "MERGED", sprintf("E_A_2019_2022_%02d.rds", leadtime)))
  # Remove objects and clear cache for less RAM usage
  rm(df, E_A, df_area, area_loop)
  gc()
}




