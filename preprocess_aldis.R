#!/usr/bin/Rscript
#SBATCH --job-name=flashcount
#SBATCH --mail-type=NONE
#SBATCH --mail-user=Thorsten.Simon@uibk.ac.at
#SBATCH --ntasks=1
#SBATCH --mem=8gb
#SBATCH --time=01:00:00
#SBATCH --output=__flashcount_%j.log
message("-------------------------")
message("Machine:   ", Sys.info()[["nodename"]])
message("Directory: ", getwd())
message("R:         ", R.version.string)
message("Time:      ", Sys.time())
message("-------------------------")

library("optparse")
library("EWL")
library("sf")
library("ncdf4")

## parse options
option_list <- list(
    make_option(c("-y", "--year"),
        type = "integer",
        default = 2020
    ),
    make_option(c("-m", "--month"),
        type = "integer",
        default = 8
    )
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

ofile <- sprintf("data/ALDIS/flashcounts_%4d-%02d.nc", opt$year, opt$month)

message("Prepare file: ", ofile)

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
aldis <- load_aldis("/mnt/storage/winter_lightning/ALDIS/aldis2000_2021.sqlite",
    region = "austria",
    years = opt$year,
    months = opt$month,
    sf = TRUE
)
aldis$time <- as.POSIXct(aldis$time, tz = "UTC")   ## Why do I need this?? Why it time not POSIX ??

message("\nLoaded ALDIS:")
print(head(aldis))

## Set times vector
tms <- seq(
    from = as.POSIXct(sprintf("%d-%02d-01 00:00:00", opt$year, opt$month)),
    to = as.POSIXct(sprintf("%d-%02d-01 00:00:00", opt$year, opt$month + 1L)),
    by = 6 * 3600
)

message("\nSpecify time vector:")
print(head(tms))
message("...")
print(tail(tms))

## Count flashes
flash <- count_flash(aldis, grd, tms)
## saveRDS(flash, file = sprintf("test_%4d-%02d.rds", opt$year, opt$month))

## Covert data to array and define dimension values
dlon <- length(unique(round(flash$longitude, 1)))
dlat <- length(unique(round(flash$latitude, 1)))
dt <- length(unique(flash$time))

lat_arr <- array(round(flash$latitude, 1), dim = c(dlon, dlat, dt))
lat <- apply(lat_arr, 2, mean)
stopifnot(identical(sort(unique(round(flash$latitude, 1))), lat))

lon_arr <- array(round(flash$longitude, 1), dim = c(dlon, dlat, dt))
lon <- apply(lon_arr, 1, mean)
stopifnot(identical(sort(unique(round(flash$longitude, 1))), lon))

tm_arr <- array(flash$time, dim = c(dlon, dlat, dt))
tm <- apply(tm_arr, 3, mean)
stopifnot(identical(sort(unique(flash$time)), as.POSIXct(tm, origin = "1970-01-01")))
tm <- tm / 3600

x <- array(flash$counts, dim = c(dlon, dlat, dt))

###########################################################################
### make ncdf
###########################################################################

message("  * write netcdf")
library(ncdf4)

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
	longname = "counts_of_cloud_to_ground_flashes",
	prec     = "short",
	compression = 1L
)

var_nc <- nc_create(filename = ofile, var_def)
ncvar_put(var_nc, var_def, x)
nc_close(var_nc)

message("-------------------------")
message("Machine:   ", Sys.info()[["nodename"]])
message("Directory: ", getwd())
message("R:         ", R.version.string)
message("Time:      ", Sys.time())
message("\n   DONE.")
message("-------------------------")
###########################################################################
