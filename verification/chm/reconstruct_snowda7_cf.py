"""Local reconstruction of SnowDA7's CF forcing for July 2020 with SnowDA7's own convertir()
(imported read-only); NOT the file CHM 1.5.4 read."""
import sys
sys.path.insert(0, sys.argv[3])   # SnowDA7/tools/forzante, read only
import xarray as xr
from preparar_forzante_cf import convertir
src, out = sys.argv[1], sys.argv[2]   # usage: ORIGINAL OUT SNOWDA7_TOOLS_FORZANTE
with xr.open_dataset(src) as ds:
    sub = ds.sel(datetime=slice("2020-06-30T00:00", "2020-08-02T00:00")).load()
cf = convertir(sub)
cf.to_netcdf(out, unlimited_dims=["time"], encoding={v: {"zlib": True, "complevel": 4} for v in cf.data_vars})
print("written", out)
