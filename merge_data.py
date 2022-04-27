import pandas as pd
import xarray as xr
import os

LF = os.path.join("data", "ECMWF", "lightning_30.nc")
AF = os.path.join("data", "ALDIS", "flashcounts_2020-08.nc")
OF = os.path.join("data", "FRAME", "test.parquet")

ds = xarray.open_mfdataset([LF, AF], combine='by_coords')
df = ds.to_dataframe()
df.to_parquet(OF)


