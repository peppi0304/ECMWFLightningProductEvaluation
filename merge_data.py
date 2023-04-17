"""
@author: Sebastian Dobesberger and Thorsten Simon"""

import numpy as np
import pandas as pd
import xarray as xr
import os
import argparse
import warnings

# Setup for Argument Parser
parser = argparse.ArgumentParser(description='')

parser.add_argument('filepath', type=str, help='Filepath to the data folder', metavar='filepath')
parser.add_argument('yearstart', type=int, help='Which starting year of data should be chosen.', metavar='yearstart')
parser.add_argument('yearend', type=int, help='Which ending year of data should be chosen.', metavar='yearend')
#parser.add_argument('month', type=int, help='Which month of data should be chosen', metavar='month')
parser.add_argument('leadtimestart', type=int, help='How many hours of leadtime of the ECMWF forecast in 6 hour steps from 06 to 72', metavar='leadtimestart')
parser.add_argument('leadtimeend', type=int, help='How many hours of leadtime of the ECMWF forecast in 6 hour steps from 06 to 72', metavar='leadtimeend')
#parser.add_argument('outputname', type=str, help='Outputfiles will be stored into merge_data within the data folder', metavar='outputname in data\\merge_data')

args = parser.parse_args()

leadtimes = range(args.leadtimestart, args.leadtimeend+6, 6)

for l in leadtimes:
  # Create filepaths
  # Pythons range stops one before the stop variable so +1 is required
  rng = range(args.yearstart, args.yearend+1)
  EF = []

  for i in rng:
    if i == 2018:
      warnings.warn("2018 only has ECMWF lightning data from June on.")
      EF.append(os.path.join(args.filepath, 'data', 'ECMWF', 'lightning_litota6_{}_fromJune06_{}.nc'.format(i,l)))
    else:
      EF.append(os.path.join(args.filepath, 'data', 'ECMWF', 'lightning_litota6_{}_{}.nc'.format(i,l)))

  AF = os.path.join(args.filepath, 'data', 'ALDIS', 'ic_ctg', '*.nc')
  
  OF = os.path.join(args.filepath,'data', 'MERGED', 'EC_ALD_{}_{}_+{:02d}.parquet'.format(args.yearstart, args.yearend, l))

  # Open datasets
  e = xr.open_mfdataset(EF)
  a = xr.open_mfdataset(AF)

  # Make coordinates of both datasets to same type and round to 1 decimal
  e.coords['longitude'] = e.coords['longitude'].astype(np.float64()).round(1)
  e.coords['latitude'] = e.coords['latitude'].astype(np.float64()).round(1)

  a.coords['longitude'] = a.coords['longitude'].astype(np.float64()).round(1)
  a.coords['latitude'] = a.coords['latitude'].astype(np.float64()).round(1)

  # Combine both datasets with xarray
  ds = xr.combine_by_coords([a, e], join='inner')
  # Make a dataframe out of it
  df = ds.to_dataframe()
  # Save dataframe to a parquet file to the OF path
  df.reset_index(inplace=True)
  df = df.assign(month=df.time.dt.month)
  df = df.assign(year=df.time.dt.year)
  #df.year = df.time.dt.year
  df.to_parquet(OF) # , partition_cols=['time']
  del rng, EF, AF, OF, e, a, ds, df
