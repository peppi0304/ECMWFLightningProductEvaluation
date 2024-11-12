rm(list = ls())
Sys.setenv("TZ" = "UTC")

source("C:/ecmwflightningproductevaluation/R/utils.R")

library("ncdf4")
#library("lubridate") # if tidyverse then not needed
library("dplyr")
library("tidyverse")
#library("purrr")
library("sf")
library("units")

# Data path
ptd <- file.path("C:", "Data", "Uni", "Masterarbeit", "data")
ptpg <- file.path("C:", "Data", "Uni", "Masterarbeit", "programs")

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
ald <- arrange(ald, time, longitude, latitude)
# Rearrange the different columns
ald <- ald[, c("time", "longitude", "latitude", "as.vector.data.")]
colnames(ald)[which(colnames(ald)=="as.vector.data.")] <- "aldis_abs"



# test expand grid
#data2 <- array(1:60, dim = c(lon = 3, lat = 5, time = 4))
#indices2 <- expand.grid(lon = 1:3, lat = 1:5, time = 1:4)
#dat2 <- data.frame(cbind(indices2, as.vector(data2)))




for (leadtime in seq(6, 24, 6)) { #seq(6, 72, 6)
  #leadtime <- 6; #year <- 2019
  triplet <- seq(leadtime, 72, 24)
  

  
  for (tri in triplet) {
    # tri <- triplet[1]
    # tri <- triplet[2]
    # tri <- triplet[3]
    # ECMWF -------------------------------------------------------------------
    
    
    df <- data.frame()
    for (year in seq(2018, 2022, 1)) {
      # Open netcdf file
      if (year == 2018) {
        nc <- nc_open(file.path(ptd, "ECMWF",
                                sprintf("lightning_litota6_%d_fromJune06_%d.nc", year, tri)))
      } else {
        nc <- nc_open(file.path(ptd, "ECMWF",
                                sprintf("lightning_litota6_%d_%d.nc", year, tri)))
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
    df <- arrange(df, time, longitude, latitude)
    # Rearrange the different columns
    df <- df[, c("time", "longitude", "latitude", "as.vector.data.")]
    colnames(df)[which(colnames(df)=="as.vector.data.")] <- "litota"
    
    
    df <- inner_join(df, ald, by = c("time", "longitude", "latitude"))
    #df <- calc_area_time(df)
   
    if (tri == triplet[1]) {
      dftri <- df
      dftri <- calc_area_time(dftri)
    }
    
    if (tri != triplet[1]) {
      dftri <- inner_join(df, dftri, by = c("time", "longitude", "latitude"))
    }
    
    
    #
    dftri$litota[dftri$litota<10^-8] <- 0
    # Insert correct area into litota conversion
    dftri$litota_abs <- dftri$litota * dftri$area / 4
    
    
    # Add binary lightning data with at least one lightning per grid cell and time
    dftri <- dftri %>%
      mutate(litota_abs_bin = case_when(litota_abs >= 1 ~ 1L,
                                        litota_abs < 1 ~ 0L))
    
    colnames(dftri)[which(colnames(dftri)=="litota")] <- sprintf("litota_%02d", tri)
    colnames(dftri)[which(colnames(dftri)=="litota_abs")] <- sprintf("litota_abs_%02d", tri)
    colnames(dftri)[which(colnames(dftri)=="litota_abs_bin")] <- sprintf("litota_abs_bin_%02d", tri)
    

    rm(df)
    
  }


  E_A <- subset(dftri, select = -c(aldis_abs.x, aldis_abs.y))
  #colnames(E_A)[which(colnames(E_A)=="flash_abs.x")] <- "flash_abs"
  
  
  rm(dftri)
  E_A$aldis <- E_A$aldis_abs / E_A$area * 4
  

  # Add binary lightning data with at least one lightning per grid cell and time
  E_A <- E_A %>%
    mutate(aldis_abs_bin = case_when(aldis_abs >= 1 ~ 1L,
                                     aldis_abs < 1 ~ 0L))
  
  conv <- 100
  E_A[, c("aldis",
          sprintf("litota_%02d", triplet[1]),
          sprintf("litota_%02d", triplet[2]),
          sprintf("litota_%02d", triplet[3]))] <-  E_A[, c("aldis",
                                                           sprintf("litota_%02d", triplet[1]),
                                                           sprintf("litota_%02d", triplet[2]),
                                                           sprintf("litota_%02d", triplet[3]))]*conv
  
  #E_A$litota_bin <- as.integer(E_A$litota_bin)
  
  # Add topoheight from ECMWF to it
  if (file.exists(file.path(ptd, "topo.rds"))) {
    ec <- readRDS(file.path(ptd, "topo.rds"))
  } else {
    source(file.path(ptpg, "topo.r"))
  }
  
  df_ec <- crossing(ec, time = unique(E_A$time))
  E_A <- inner_join(E_A, df_ec, by = c("time", "longitude", "latitude"))
  
  # Could decrease file size by 60%
  #E_A$height <- as.integer(round(E_A$height*1000))
  #E_A$area <- as.integer(round(E_A$area))
  
  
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
  
  E_A <- E_A[ ,c("time", "longitude", "latitude",
                 "aldis",
                 "aldis_abs",
                 "aldis_abs_bin",
                 sprintf("litota_%02d", triplet[1]),
                 sprintf("litota_abs_%02d", triplet[1]),
                 sprintf("litota_abs_bin_%02d", triplet[1]),
                 sprintf("litota_%02d", triplet[2]),
                 sprintf("litota_abs_%02d", triplet[2]),
                 sprintf("litota_abs_bin_%02d", triplet[2]),
                 sprintf("litota_%02d", triplet[3]),
                 sprintf("litota_abs_%02d", triplet[3]),
                 sprintf("litota_abs_bin_%02d", triplet[3]),
                 "year", "season", "month", "day", "hour", "area", "height")
              ]
  
  E_A <- arrange(E_A, time, longitude, latitude)
  
  # Save as rds files for each leadtime
  saveRDS(E_A, file.path(ptd, "MERGED", sprintf("EC_ALD_%02dh_to_%02dh.rds", leadtime-6, leadtime)))
  # Remove objects and clear cache for less RAM usage
  rm(E_A)
  gc()
}




