#!/usr/bin/Rscript
#SBATCH --job-name=flashcount
#SBATCH --mail-type=NONE
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --output=outfiles/__flashcount_%j.log
message("-------------------------")
message("Machine:   ", Sys.info()[["nodename"]])
message("Directory: ", getwd())
message("R:         ", R.version.string)
message("Time:      ", Sys.time())
message("-------------------------")

# TODO: Check if the correct ALDIS-sqlite file loaded.

library("optparse")
library("EWL")
library("sf")
library("ncdf4")
library("lubridate")

## parse options
option_list <- list(
    make_option(c("-y", "--year"),
        type = "integer",
        default = 2020
    ),
    make_option(c("-m", "--month"),
        type = "integer",
        default = 12
    )
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

opath <- "/media/data/winter_lightning/ALDIS/subsets"
ofile_nc <- sprintf("%s/total_flashcounts_%4d-%02d.nc",
                    opath, opt$year, opt$month)
ofile_rds <- sprintf("%s/total_flashcounts_%4d-%02d.rds",
                     opath, opt$year, opt$month)
message("\nOutfiles are defined.")

## Specify grid (equivalent to ERA5)
xmin <- 8.1 - .1/2
xmax <- 16.9 + .1/2
ymin <- 45.1 - .1/2
ymax <- 49.9 + .1/2

bb <- st_as_sfc(st_bbox(c(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), crs = 4326))
grd <- st_make_grid(bb, cellsize = .1)

message("\nSpecify grid:")
print(grd)

## Load ALDIS data
aldis <- load_aldis("/media/data/winter_lightning/ALDIS/aldis2000_2022.sqlite",
    region = "austria",
    years = opt$year,
    months = opt$month,
    sf = TRUE,
    all_flashes = TRUE
)
aldis$time <- as.POSIXct(aldis$time, tz = "UTC")   ## Why do I need this?? Why it time not POSIX ??

message("\nLoaded ALDIS:")
print(head(aldis))

## Set times vector
cur_month <- as.POSIXct(sprintf("%d-%02d-01 00:00:00", opt$year, opt$month))
next_month <- cur_month %m+% months(1)
tms <- seq(cur_month, next_month, by = 6*3600)

# tms <- seq(
#     from = as.POSIXct(sprintf("%d-%02d-01 00:00:00", opt$year, opt$month)),
#     # to = as.POSIXct(sprintf("%d-%02d-%02d 23:59:59", opt$year, opt$month,
#     #                         lubridate::days_in_month(opt$month))), 
#     to = as.POSIXct(sprintf("%d-%02d-01 00:00:00", opt$year, opt$month + 1L)),
#     by = 6 * 3600
# )

message("\nSpecify time vector:")
# print(tms)
print(head(tms))
message("...")
print(tail(tms))

## Count flashes
flash <- count_flash(aldis, grd, tms)
## saveRDS(flash, file = sprintf("test_%4d-%02d.rds", opt$year, opt$month))

## Covert data to array and define dimension values
dlon <- length(unique(round(flash$longitude, 1)))
dlat <- length(unique(round(flash$latitude, 1)))
dt   <- length(unique(flash$time))

lat_arr <- array(round(flash$latitude, 1), dim = c(dlon, dlat, dt))
lat <- apply(lat_arr, 2, mean)
stopifnot(identical(sort(unique(round(flash$latitude, 1))), lat))

lon_arr <- array(round(flash$longitude, 1), dim = c(dlon, dlat, dt))
lon <- apply(lon_arr, 1, mean)
stopifnot(identical(sort(unique(round(flash$longitude, 1))), lon))

tm_arr <- array(flash$time, dim = c(dlon, dlat, dt))
tm <- apply(tm_arr, 3, mean)
tim <- as.POSIXct(tm, origin = "1970-01-01")
stopifnot(identical(sort(unique(flash$time)), tim))
tm <- tm / 3600

flash_dat <- array(flash$counts, dim = c(dlon, dlat, dt))

###########################################################################
### save as rds
###########################################################################
message("  * write rds")

flash_dat_rds <- flash_dat
dimnames(flash_dat_rds) <- list(lon, lat, as.character(tim))
saveRDS(flash_dat_rds, file = ofile_rds)

###########################################################################
### make ncdf
###########################################################################

message("  * write netcdf")

## dimensions
londim <- ncdim_def("longitude", "degrees_east", as.double(lon))
latdim <- ncdim_def("latitude", "degrees_north", as.double(lat))
timedim <- ncdim_def("time",
	units = "hours since 1970-01-01",
	vals = as.double(tm)
)

## variable
var_def <- ncvar_def(
	name     = "flash",
	units    = "counts",
	dim      = list(londim, latdim, timedim),
	missval  = -32767,
	longname = "counts_of_total_flashes",
	prec     = "short",
	compression = 1L
)

var_nc <- nc_create(filename = ofile_nc, var_def)
ncvar_put(nc = var_nc, varid = var_def, vals = flash_dat)
nc_close(var_nc)

message("-------------------------")
message("Machine:   ", Sys.info()[["nodename"]])
message("Directory: ", getwd())
message("R:         ", R.version.string)
message("Time:      ", Sys.time())
message("\n   DONE.")
message("-------------------------")
###########################################################################
