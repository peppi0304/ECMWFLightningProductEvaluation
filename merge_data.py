import numpy as np
import pandas as pd
import xarray as xr
import os
import argparse

# Setup for Argument Parser
parser = argparse.ArgumentParser(description='')

parser.add_argument('filepath', type=str, help='Filepath to the data folder', metavar='filepath')
parser.add_argument('year', type=int, help='Which year of data should be chosen.', metavar='year(s)')
parser.add_argument('month', type=int, help='Which month of data should be chosen', metavar='month')
parser.add_argument('leadtime', type=int, help='How many hours of leadtime of the ECMWF forecast in 6 hour steps from 06 to 72', metavar='leadtime')
#parser.add_argument('outputname', type=str, help='Outputfiles will be stored into merge_data within the data folder', metavar='outputname in data\\merge_data')

args = parser.parse_args()

# Create filepaths
EF = os.path.join(args.filepath, 'data', 'ECMWF', 'lightning_{:02d}.nc'.format(args.leadtime))
AF = os.path.join(args.filepath, 'data', 'ALDIS', 'flashcounts_{}-{:02d}.nc'.format(args.year, args.month))
OF = os.path.join(args.filepath,'data', 'MERGED', 'EC_ALD_{}_{:02d}_+{:02d}.parquet'.format(args.year, args.month, args.leadtime))

e = xr.open_dataset(EF)
a = xr.open_dataset(AF)

#Changes the "wrong" coordinates. I think e.longitude and e.latitude are used for xr.combine_by_coords
#e.coords['longitude'] = e.coords['longitude'].round(1).astype(np.float32())
#e.coords['latitude'] = e.coords['latitude'].round(1).astype(np.float32())

#a.coords['longitude'] = a.coords['longitude'].round(1).astype(np.float32())
#a.coords['latitude'] = a.coords['latitude'].round(1).astype(np.float32())

# provisional fix until aldis_prepocess fixed
a.latitude.attrs['units'] = 'degrees_north'

ds = xr.combine_by_coords([a, e], join='inner')
df = ds.to_dataframe()
df.to_parquet(OF)

#os.makedirs(os.path.join(args.filepath,'data', 'MERGED'), exist_ok=True)
#df.to_csv(os.path.join(args.filepath,'data', 'MERGED', 'EC_ALD_{}_{:02d}_+{:02d}.csv'.format(args.year, args.month, args.leadtime)))




