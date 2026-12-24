"""Figures of the README (docs/img/), from real data. Run from the repository root::

    python docs/img/make_figures.py . SCRATCH docs/img

Inputs (not in git): ../SnowDA7/data/insumos/cuenca_yeso.gpkg (El Yeso basin);
outputs/era5_D011_2020-07.nc (ERA5 from the CDS, July 2020, D011 box, levels 700/600/500);
the app job outputs/app/jobs/20261223-143155_el_yeso_era5_arco_cf45 (ARCO, basin + 5 km);
SCRATCH/dem/yeso_cop30.tif (dem.fetch of the basin + 2 km, cop30), and
SCRATCH/readme/{scaled_mean,target}.nc: the July mean of downscale() at 200 m on D011 and its
target (computed, with the DEM, if missing).
"""
import sys, warnings
warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, xarray as xr, geopandas as gpd, rasterio
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, LightSource
from shapely.geometry import box

REPO = Path(sys.argv[1]).resolve(); S = Path(sys.argv[2]).resolve(); OUT = Path(sys.argv[3]).resolve(); OUT.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(REPO / "src"))
from forkairos import Domain, dem
from forkairos.app import core

INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE = "#257de0", "#f47230"
BLUE_RAMP = ["#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]
seq_blue = LinearSegmentedColormap.from_list("b", BLUE_RAMP)
seq_orange = LinearSegmentedColormap.from_list("o", ["#fde7da", "#f9b58f", ORANGE, "#c4531c", "#7a2e0b"])
seq_gray = LinearSegmentedColormap.from_list("g", ["#f4f4f4", "#bdbdbd", "#7a7a7a", "#3d3d3d"])
plt.rcParams.update({"font.family": ["Segoe UI", "DejaVu Sans"], "font.size": 9.5, "text.color": INK,
                     "axes.labelcolor": INK2, "axes.edgecolor": AXIS, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.titlesize": 10.5, "axes.titleweight": "semibold", "axes.titlecolor": INK,
                     "axes.titlelocation": "left", "figure.dpi": 150, "savefig.dpi": 150,
                     "axes.spines.top": False, "axes.spines.right": False})
UTM = "EPSG:32719"
basin = gpd.read_file(REPO.parent / "SnowDA7/data/insumos/cuenca_yeso.gpkg").to_crs(UTM)
km = lambda ax: (ax.xaxis.set_major_formatter(lambda v, p: f"{v/1000:.0f}"),
                 ax.yaxis.set_major_formatter(lambda v, p: f"{v/1000:.0f}"))

# ---------------------------------------------------------------- 1. domain and cells
domain = Domain(gdf=basin, buffer_km=5, name="El Yeso")
cells = core.planned_cells(core.providers()["era5_arco"], domain)
ext = cells.total_bounds
wide = dem.fetch(Domain.from_bbox(tuple(ext), name="wide"), "cop90", out=S / "wide_cop90.tif", margin_m=0)
with rasterio.open(wide.path) as f:
    z = f.read(1); b = f.bounds
era = xr.open_dataset(REPO / "outputs/app/jobs/20261223-143155_el_yeso_era5_arco_cf45/result.nc")
orog = era["orog"]
cells["orog"] = [float(orog.sel(lat=a, lon=o, method="nearest")) for a, o in zip(cells.lat, cells.lon)]
cu = cells.to_crs(UTM)
fig, ax = plt.subplots(figsize=(7.2, 6.2))
hs = LightSource(azdeg=315, altdeg=40).hillshade(z, vert_exag=1.5, dx=90, dy=90)
ax.imshow(hs, cmap="gray", vmin=0, vmax=1.15, extent=(b.left, b.right, b.bottom, b.top), alpha=0.9)
cu.boundary.plot(ax=ax, color=BLUE, linewidth=1.3)
for _, r in cu.iterrows():
    c = r.geometry.centroid
    ax.text(c.x, c.y, f"{r.orog:,.0f} m", ha="center", va="center", fontsize=9, color=INK,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
gpd.GeoSeries([box(*core.domain_box(domain).to_crs(UTM).total_bounds)], crs=UTM).boundary.plot(
    ax=ax, color=ORANGE, linewidth=1.6, linestyle=(0, (5, 3)))
basin.boundary.plot(ax=ax, color=INK, linewidth=2)
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], color=INK, lw=2, label="El Yeso basin"),
                   Line2D([], [], color=ORANGE, lw=1.6, ls=(0, (5, 3)), label="Domain (basin + 5 km)"),
                   Line2D([], [], color=BLUE, lw=1.3, label="ERA5 0.25° cells (model altitude)")],
          loc="upper left", frameon=True, facecolor="white", edgecolor="none", framealpha=0.9, fontsize=8.5)
ax.set_xlim(*cu.total_bounds[[0, 2]]); ax.set_ylim(*cu.total_bounds[[1, 3]]); ax.set_aspect("equal")
km(ax); ax.set_xlabel("Easting, UTM 19S [km]"); ax.set_ylabel("Northing [km]")
ax.set_title("What a download brings: the product cells and their altitude")
fig.text(0.01, 0.005, "Relief: Copernicus DEM GLO-90 (forkairos.dem). Altitudes: ERA5 orog.", fontsize=7.5, color=INK2)
fig.tight_layout(); fig.savefig(OUT / "domain_cells.png", dpi=120); plt.close(fig)

# ---------------------------------------------------------------- 2. series
ds = xr.open_dataset(REPO / "outputs/era5_D011_2020-07.nc")
m = ds[["tas", "pr", "rsds"]].mean(("lat", "lon"))
t_d = (m.tas - 273.15).resample(time="D")
tmean, tmin, tmax = t_d.mean(), t_d.min(), t_d.max()
pr_d = (m.pr * 3600).resample(time="D").sum()
sw_d = m.rsds.resample(time="D").mean()
fig, axs = plt.subplots(3, 1, figsize=(7.2, 6.0), sharex=True, gridspec_kw={"hspace": 0.38})
x = tmean.time.values
axs[0].fill_between(x, tmin, tmax, color="#cce3fd", lw=0)
axs[0].plot(x, tmean, color=BLUE, lw=1.8)
axs[0].set_title("2 m temperature [°C]: daily mean and hourly min–max")
axs[1].bar(x, pr_d, width=0.8, color=BLUE)
axs[1].set_title(f"Precipitation [mm/day] · month total {float(pr_d.sum()):.0f} mm")
axs[2].plot(x, sw_d, color=BLUE, lw=1.8)
axs[2].set_title("Incoming shortwave radiation [W m⁻²], daily mean")
for a in axs:
    a.grid(axis="y", color=GRID, lw=0.8); a.set_axisbelow(True); a.tick_params(length=0)
axs[1].set_ylim(0, None); axs[2].set_ylim(0, None)
import matplotlib.dates as mdates
axs[2].xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
fig.suptitle("ERA5 hourly, July 2020, El Yeso headwaters (mean of 4 cells)", x=0.01, ha="left",
             fontsize=11, fontweight="semibold")
fig.text(0.01, 0.005, "forkairos intermediate format: interval-mean fluxes in SI units, shown here in reading units.",
         fontsize=7.5, color=INK2)
fig.subplots_adjust(left=0.08, right=0.98, top=0.9, bottom=0.08)
fig.savefig(OUT / "series_era5.png"); plt.close(fig)

# ---------------------------------------------------------------- 3. scaled fields
if not (S / "readme/scaled_mean.nc").exists():
    from forkairos.scaling import Target, ScalingOptions, downscale
    from forkairos.provenance import Provenance
    if not (S / "dem/yeso_cop30.tif").exists():
        dem.fetch(Domain(gdf=basin, buffer_km=2, name="yeso"), "cop30", out=S / "dem/yeso_cop30.tif")
    target = Target.from_dem(str(S / "dem/yeso_cop30.tif"), (410000, 6281000, 420000, 6291000), 200)
    out, _ = downscale(ds.load(), target, ScalingOptions(), provenance=Provenance(product=ds.attrs["product"]))
    (S / "readme").mkdir(parents=True, exist_ok=True)
    out.mean("time").to_netcdf(S / "readme/scaled_mean.nc")
    target.ds[["elevation", "svf"]].to_netcdf(S / "readme/target.nc")
sc = xr.open_dataset(S / "readme/scaled_mean.nc"); tg = xr.open_dataset(S / "readme/target.nc")
xs, ys = sc.x.values, sc.y.values
ext3 = (xs[0] - 100, xs[-1] + 100, ys[-1] - 100, ys[0] + 100)
nat_t = float((ds.tas.mean() - 273.15)); nat_z = float(ds.orog.mean())
fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.9))
panels = [(tg.elevation.values, seq_gray, "Terrain altitude [m]", "{:,.0f}"),
          (sc.tas.values - 273.15, seq_blue, "Mean 2 m temperature [°C]", "{:.0f}"),
          (sc.rsds.values, seq_orange, "Mean incoming shortwave [W m⁻²]", "{:.0f}")]
for a, (v, cm, title, fmt) in zip(axs, panels):
    im = a.imshow(v, cmap=cm, extent=ext3, interpolation="nearest")
    basin.boundary.plot(ax=a, color=INK, lw=1.2)
    a.set_xlim(ext3[0], ext3[1]); a.set_ylim(ext3[2], ext3[3]); a.set_aspect("equal")
    a.set_xticks([]); a.set_yticks([])
    for s in a.spines.values(): s.set_visible(False)
    a.set_title(title, fontsize=9.5)
    cb = fig.colorbar(im, ax=a, orientation="horizontal", fraction=0.05, pad=0.04)
    cb.outline.set_visible(False); cb.ax.tick_params(length=0, labelsize=8)
fig.suptitle("Scaled to 200 m: TopoSCALE from pressure levels, terrain shading (July 2020, 10 × 10 km box)",
             x=0.01, ha="left", fontsize=11, fontweight="semibold")
fig.text(0.01, 0.01, f"Unscaled, ERA5 gives {nat_t:.1f} °C over the whole box, at the altitude of its cells "
         f"({nat_z:,.0f} m). DEM: Copernicus GLO-30. Black line: El Yeso basin.",
         fontsize=7.5, color=INK2)
fig.subplots_adjust(left=0.01, right=0.99, top=0.86, bottom=0.08, wspace=0.06)
fig.savefig(OUT / "scaled_200m.png"); plt.close(fig)
print("ok", sorted(p.name for p in OUT.iterdir()))
