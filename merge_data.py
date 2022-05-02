import numpy as np
import pandas as pd
import xarray as xr
import os

EF = os.path.join("data", "ECMWF", "lightning_30.nc")
AF = os.path.join("data", "ALDIS", "flashcounts_2020-08.nc")
OF = os.path.join("data", "FRAME", "test.parquet")

e = xr.open_dataset(EF)
a = xr.open_dataset(AF)

e.coords['longitude'] = e.coords['longitude'].round(1).astype(np.float32())
e.coords['latitude'] = e.coords['latitude'].round(1).astype(np.float32())

a.coords['longitude'] = a.coords['longitude'].round(1).astype(np.float32())
a.coords['latitude'] = a.coords['latitude'].round(1).astype(np.float32())

ds = xr.combine_by_coords([a, e], join='inner')
df = ds.to_dataframe()
df.to_parquet(OF)



