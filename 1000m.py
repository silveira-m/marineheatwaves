"""
Marine heatwaves on the Portuguese shelf zones (1000 m isobath) — MUR SST

Data: JPL MUR L4 v4.1, 0.01°, daily, 2002-06-01 → 2026-11-30, box 35.8–43.8 °N, 11–5.5 °W (≈47 GB).

Method (Hobday et al. 2016)
- Climatology and 90th-percentile threshold for each day of the year, pooled over a ±5-day window across the baseline years, then smoothed with a 31-day moving average that wraps around 31 Dec / 1 Jan.
- Leap years handled with a 366-day calendar (29 Feb = day 60).
- Events last ≥ 5 days; events separated by ≤ 2 days are joined. Gap days count as MHW days.

Handling a 47 GB file
- Only `analysed_sst` is read, one year at a time, and only the cells inside the shelf polygons are kept → a `(time, point)` array.
- That array is cached to disk, so later runs skip the slow read (section 2).
- Detection is vectorised with numpy, with no per-cell Python loops.

Outputs. These use the same parameter names as the OISST version, so `analysis.r` still works.
- `DATA/OUTPUT/MHW_summary_table_{long,wide}_mur.*.csv`: monthly
- `DATA/OUTPUT/MHW_annual_summary_{long,wide}_mur.*.csv`: annual
- `DATA/OUTPUT/MHWevents_mur.*.<zone>.csv.gz`: one row per cell-event
- `PLOT/*.png`
"""

import time
start_time_script = time.time()

import os, math, shutil, warnings
warnings.filterwarnings("ignore", message="All-NaN slice encountered")
warnings.filterwarnings("ignore", message="Mean of empty slice")

import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
import regionmask
import matplotlib
matplotlib.use("Agg")   # save figures to files, no windows
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

def elapsed():
    return f"[{(time.time() - start_time_script) / 60:.1f} min]"

# ============================================================
# Options
# ============================================================

sst_file = "/Users/miguelsilveira/Documents/GitHub/marineheatwaves/L_sst_20020601_20261130.nc"  # <- change this
sst_var  = "analysed_sst"
depth = 1000                                    # isobath of the shapefile (m)
shp_path = f"/Users/miguelsilveira/Documents/GitHub/marineheatwaves/801_1000m/801_1000m.shp"             # <- change this if your shapefile is elsewhere

pathdata = "DATA"
outdir = f"{pathdata}/OUTPUT"
pathoutputfig = "PLOT"

model  = "mur"
region = f"Portugal_{depth}m_bathymetry"

# Years reported in the tables and plots: COMPLETE years only
# (file starts 2002-06-01 and ends 2026-11-30). Detection uses the whole record.
yearbeg, yearend = 2003, 2025

# Baseline for climatology AND threshold (same period for both).
# MUR has only 23 complete years; Hobday et al. recommend >= 30, so say so in the methods.
clim_start_year, clim_end_year = 2003, 2025

percentile       = 0.9
half_window      = 5     # +/- days pooled around each day-of-year
smooth_width     = 31    # days, moving average of clim and threshold
min_duration_mhw = 5     # days
max_gap_mhw      = 2     # gaps of <= this many days are joined
detrend          = 0     # 1 = remove a linear trend per cell before detection

use_cache = True         # reuse the extracted shelf time series if present
cache_dir = outdir       # put this on another disk if your main disk is full
coast_scale = "10m"      # Natural Earth coastline resolution for maps ("10m", "50m", "110m")

# If the automatic north->south ordering mislabels a zone, set this to a list
# matching the RAW shapefile row order printed below, e.g. ["NW", "S", "SW"].
ZONE_LABELS_OVERRIDE = None

size_fonte = 14
dpi_value = 150

os.makedirs(outdir, exist_ok=True)
os.makedirs(pathoutputfig, exist_ok=True)
year_range = np.arange(yearbeg, yearend + 1)
tag = f"{model}.{yearbeg}{yearend}.{region}"

# ============================================================
# 1. Grid, ocean mask and zones
# ============================================================

if not os.path.isfile(sst_file):
    raise FileNotFoundError(f"SST file not found: {sst_file}\n-> set sst_file (line 48) to the full path of your MUR .nc file")
ds = xr.open_dataset(sst_file, engine="netcdf4")          # lazy: nothing is read yet
lat = ds["lat"].values.astype(np.float64)
lon = ds["lon"].values.astype(np.float64)
print(ds[sst_var])

# Ocean = MUR mask flag 1 (open sea) and a valid SST on the first day
ocean = np.isfinite(ds[sst_var].isel(time=0).values)
if "mask" in ds:
    ocean &= (ds["mask"].isel(time=0).values == 1)

gdf = gpd.read_file(shp_path)
if gdf.crs is None:
    gdf = gdf.set_crs(epsg=4326)
elif gdf.crs.to_epsg() != 4326:
    gdf = gdf.to_crs(epsg=4326)
cent = gdf.to_crs(epsg=3763).geometry.centroid.to_crs(epsg=4326)   # centroid in PT-TM06 metres
gdf["centroid_lat"], gdf["centroid_lon"] = cent.y.values, cent.x.values
print("Raw shapefile zones (original row order):")
print(gdf[["centroid_lat", "centroid_lon"]])

if ZONE_LABELS_OVERRIDE is not None and len(ZONE_LABELS_OVERRIDE) == len(gdf):
    gdf["zone_label"] = ZONE_LABELS_OVERRIDE
    gdf_sorted = gdf.reset_index(drop=True)
else:
    gdf_sorted = gdf.sort_values("centroid_lat", ascending=False).reset_index(drop=True)
    gdf_sorted["zone_label"] = (["NW", "SW", "S"] if len(gdf_sorted) == 3
                                else [f"zone_{i+1}" for i in range(len(gdf_sorted))])
print("Assigned zone labels (check them!):")
print(gdf_sorted[["zone_label", "centroid_lat", "centroid_lon"]])

regions = regionmask.from_geopandas(gdf_sorted, names="zone_label", overlap=True)
zone_labels = gdf_sorted["zone_label"].tolist()

# 3D mask (region, lat, lon) handles polygons that overlap or share a border.
mask3d = regions.mask_3D(ds["lon"], ds["lat"], drop=False).transpose("region", "lat", "lon").values
n_hits = mask3d.sum(axis=0)
print(f"Cells inside >1 zone: {int((n_hits > 1).sum())}")
for a_ in range(len(zone_labels)):
    for b_ in range(a_ + 1, len(zone_labels)):
        n_ab = int((mask3d[a_] & mask3d[b_]).sum())
        if n_ab:
            print(f"  {zone_labels[a_]} & {zone_labels[b_]}: {n_ab} shared cells")
# Each cell goes to ONE zone only: the first zone (north -> south order) it falls in.
zone_mask_2d = np.where(n_hits > 0, mask3d.argmax(axis=0), np.nan)   # (lat, lon)
del mask3d

# Shelf points = inside a zone AND ocean
sel = np.isfinite(zone_mask_2d) & ocean
pt_iy, pt_ix = np.nonzero(sel)
pt_zone = zone_mask_2d[pt_iy, pt_ix].astype(int)
pt_lat, pt_lon = lat[pt_iy], lon[pt_ix]
P = pt_iy.size
for z, lab in enumerate(zone_labels):
    print(f"  zone {lab}: {np.sum(pt_zone == z)} ocean cells")
if P == 0:
    raise RuntimeError("No ocean cells inside the shapefile polygons - check CRS / longitudes.")

# Cell area (km2), regular lat/lon grid
R = 6371.0088
dlat = np.deg2rad(abs(np.median(np.diff(lat))))
dlon = np.deg2rad(abs(np.median(np.diff(lon))))
pt_area = R**2 * dlat * dlon * np.cos(np.deg2rad(pt_lat))

# Quick check that the zones sit on the shelf
fig, ax = plt.subplots(figsize=(5, 7), subplot_kw={"projection": ccrs.PlateCarree()})
ax.set_extent([lon.min(), lon.max(), lat.min(), lat.max()])
ax.add_feature(cfeature.LAND.with_scale(coast_scale), facecolor="0.85")
ax.add_feature(cfeature.COASTLINE.with_scale(coast_scale), lw=0.5)
for z, lab in enumerate(zone_labels):
    k = pt_zone == z
    ax.scatter(pt_lon[k], pt_lat[k], s=0.2, label=lab, transform=ccrs.PlateCarree())
ax.legend(markerscale=20)
ax.set_title("Shelf cells per zone")
fig.savefig(f"{pathoutputfig}/zones_{tag}.png", dpi=dpi_value)
plt.close(fig)

# ============================================================
# 2. Extract the shelf time series
#
# The first run reads `analysed_sst` year by year and is slow (it scans 16 GB). Later runs load the cache in seconds. Delete the cache file if you change the zones.
# ============================================================

cache = f"{cache_dir}/cache_shelf_points_{model}.{region}.npz"
times_raw = pd.DatetimeIndex(ds["time"].values).normalize()   # 09:00 -> date

# Cache is stored as int16 in 0.001 degC steps (same precision as MUR itself): half the size of float32.
CACHE_SCALE, CACHE_FILL = 0.001, -32768
need_gb = times_raw.size * P * 2 / 1e9
free_gb = shutil.disk_usage(cache_dir).free / 1e9
print(f"Shelf cells: {P} | cache needs ~{need_gb:.2f} GB | free disk in {cache_dir}: {free_gb:.1f} GB")

sst_pts = None
if use_cache and os.path.exists(cache):
    try:
        print("LOAD CACHE", cache, elapsed())
        c = np.load(cache)
        if not (np.array_equal(c["iy"], pt_iy) and np.array_equal(c["ix"], pt_ix)):
            raise ValueError("cache built with different zones")
        q = c["sst"]
        sst_pts = np.where(q == CACHE_FILL, np.nan, q * np.float32(CACHE_SCALE)).astype(np.float32)
        times = pd.DatetimeIndex(c["time"])
        del q
    except Exception as err:
        print(f"  cache unusable ({err}) -> deleting it and reading the file again")
        os.remove(cache)
        sst_pts = None

if sst_pts is None:
    print("READ SST (shelf cells only)", elapsed())
    y0, y1 = pt_iy.min(), pt_iy.max() + 1       # bounding box of all zones
    x0, x1 = pt_ix.min(), pt_ix.max() + 1
    sst_pts = np.full((times_raw.size, P), np.nan, dtype=np.float32)
    for yr in np.unique(times_raw.year):
        it = np.nonzero(times_raw.year == yr)[0]
        block = ds[sst_var].isel(time=slice(it[0], it[-1] + 1),
                                 lat=slice(y0, y1), lon=slice(x0, x1)).values
        sst_pts[it[0]:it[-1] + 1] = block[:, pt_iy - y0, pt_ix - x0]
        print(f"  {yr}: {it.size} days {elapsed()}")
    times = times_raw

    # Units: MUR is distributed in Kelvin; the header says degC, but check anyway
    if np.nanmean(sst_pts[:50]) > 100:
        print("SST looks like Kelvin -> converting to degC")
        sst_pts -= 273.15

    # Round to 0.001 degC (MUR's own precision) so first and cached runs give identical results
    q = np.where(np.isnan(sst_pts), CACHE_FILL, np.round(sst_pts / CACHE_SCALE)).astype(np.int16)
    sst_pts = np.where(q == CACHE_FILL, np.nan, q * np.float32(CACHE_SCALE)).astype(np.float32)

    if use_cache:
        if free_gb < need_gb * 1.2 + 1:
            print(f"  NOT saving cache: only {free_gb:.1f} GB free (need ~{need_gb:.2f} GB). "
                  "Free some space or set cache_dir to another disk.")
        else:
            try:
                np.savez(cache, sst=q, time=times.values, iy=pt_iy, ix=pt_ix)
                print("  cache saved:", cache)
            except OSError as err:
                print(f"  could not save cache ({err}); continuing without it")
                if os.path.exists(cache):
                    os.remove(cache)
    del q
ds.close()

# Complete daily calendar: drop duplicate dates, fill short gaps (<= 3 days)
if times.has_duplicates:
    keep = ~times.duplicated()
    sst_pts, times = sst_pts[keep], times[keep]
full_days = pd.date_range(times[0], times[-1], freq="D")
n_missing = full_days.size - times.size
print(f"Record {times[0].date()} -> {times[-1].date()}: {times.size} days, {n_missing} missing")
if n_missing > 0:
    df = pd.DataFrame(sst_pts, index=times).reindex(full_days)
    df = df.interpolate(limit=3, limit_area="inside")
    sst_pts, times = df.values.astype(np.float32), full_days
    del df
print("NaN fraction:", float(np.isnan(sst_pts).mean()), "| array", sst_pts.shape, f"{sst_pts.nbytes/1e9:.2f} GB")
T = times.size

# ============================================================
# 3. Detection functions
# ============================================================

def doy366(t):
    # Day of year on a 366-day calendar: 29 Feb = 60; in non-leap years days from 1 Mar are shifted +1
    d = t.dayofyear.values.copy()
    d[(~t.is_leap_year) & (d >= 60)] += 1
    return d


def circular_smooth(a, width):
    # Moving average along axis 0 that wraps around the year
    h = width // 2
    pad = np.concatenate([a[-h:], a, a[:h]], axis=0).astype(np.float64)
    z = np.zeros((1,) + a.shape[1:])
    cs = np.vstack([z, np.cumsum(np.nan_to_num(pad), axis=0)])
    cn = np.vstack([z, np.cumsum(np.isfinite(pad), axis=0)])
    with np.errstate(invalid="ignore", divide="ignore"):
        return ((cs[width:] - cs[:-width]) / (cn[width:] - cn[:-width])).astype(np.float32)


def climatology_threshold(sst, doy, in_base):
    # Hobday climatology and percentile threshold, shape (366, P)
    sb, db = sst[in_base], doy[in_base]
    clim = np.empty((366, sst.shape[1]), np.float32)
    thr = np.empty_like(clim)
    has_nan = np.isnan(sb).any()
    for d in range(1, 367):
        dist = np.abs(db - d)
        dist = np.minimum(dist, 366 - dist)          # wrap 31 Dec <-> 1 Jan
        s = sb[dist <= half_window]
        if has_nan:
            clim[d - 1] = np.nanmean(s, axis=0)
            thr[d - 1] = np.nanquantile(s, percentile, axis=0)
        else:
            clim[d - 1] = s.mean(axis=0)
            thr[d - 1] = np.quantile(s, percentile, axis=0)
    return circular_smooth(clim, smooth_width), circular_smooth(thr, smooth_width)


def find_runs(m):
    # Runs of True along time in a (T, P) bool array -> (point, start, end), end INCLUSIVE
    Tn, Pn = m.shape
    pad = np.zeros((Pn, Tn + 2), np.int8)
    pad[:, 1:-1] = m.T
    d = np.diff(pad, axis=1)
    p, s = np.nonzero(d == 1)
    _, e = np.nonzero(d == -1)
    return p, s, e - 1


def detect_events(exceed):
    # Minimum duration, then gap joining. Returns events and the (T, P) MHW-day mask
    p, s, e = find_runs(exceed)
    ok = (e - s + 1) >= min_duration_mhw
    p, s, e = p[ok], s[ok], e[ok]
    if p.size == 0:
        return p, s, e, np.zeros_like(exceed)
    new = np.ones(p.size, bool)
    new[1:] = ~((p[1:] == p[:-1]) & ((s[1:] - e[:-1] - 1) <= max_gap_mhw))
    first = np.flatnonzero(new)
    last = np.r_[first[1:] - 1, p.size - 1]
    ev_p, ev_s, ev_e = p[first], s[first], e[last]
    diff = np.zeros((exceed.shape[0] + 1, exceed.shape[1]), np.int8)
    np.add.at(diff, (ev_s, ev_p), 1)
    np.add.at(diff, (ev_e + 1, ev_p), -1)
    in_mhw = np.cumsum(diff, axis=0, dtype=np.int8)[:-1] > 0
    return ev_p, ev_s, ev_e, in_mhw


def event_intensities(anom, in_mhw, ev_p, ev_s, ev_e):
    # Mean, max and cumulative anomaly (degC, degC, degC.day) of each event
    Tn = anom.shape[0]
    a = np.append(np.where(in_mhw, anom, np.nan).T.ravel().astype(np.float64), np.nan)
    idx = np.empty(2 * ev_p.size, np.int64)
    idx[0::2] = ev_p * Tn + ev_s
    idx[1::2] = ev_p * Tn + ev_e + 1
    cum = np.add.reduceat(np.nan_to_num(a), idx)[0::2]
    amax = np.fmax.reduceat(a, idx)[0::2]
    return cum / (ev_e - ev_s + 1), amax, cum


doy = doy366(times)
in_base = np.asarray((times.year >= clim_start_year) & (times.year <= clim_end_year))
report = np.asarray((times.year >= yearbeg) & (times.year <= yearend))
t_rep = times[report]

# ============================================================
# 4. Plot and table helpers
# ============================================================

def make_map_grid(nrows, ncols, extent):
    fig, axes = plt.subplots(nrows, ncols, figsize=(ncols * 2.6, nrows * 3.0),
                             subplot_kw={"projection": ccrs.PlateCarree()})
    axes = np.atleast_1d(axes).ravel()
    for ax in axes:
        ax.set_extent(extent, crs=ccrs.PlateCarree())
        ax.add_feature(cfeature.LAND.with_scale(coast_scale), facecolor="0.85", zorder=2)
        ax.add_feature(cfeature.COASTLINE.with_scale(coast_scale), linewidth=0.5, zorder=3)
    return fig, axes


def to_grid(values, iy, ix):
    # Put per-point values back on the zone's 2D bounding box
    y0, x0 = iy.min(), ix.min()
    g = np.full((iy.max() - y0 + 1, ix.max() - x0 + 1), np.nan)
    g[iy - y0, ix - x0] = values
    return lon[x0:ix.max() + 1], lat[y0:iy.max() + 1], g


def line_plot(x, ys, ylabel, title, fname, labels=None):
    plt.figure(figsize=(7, 4))
    for k, y in enumerate(ys):
        plt.plot(x, y, marker="o" if k == 0 else "s", ls="-" if k == 0 else "--",
                 c="red" if k == 0 else "darkred", label=None if labels is None else labels[k])
    plt.ylabel(ylabel, fontsize=size_fonte)
    plt.title(title, fontsize=size_fonte)
    plt.grid(True)
    if labels:
        plt.legend()
    plt.tight_layout()
    plt.savefig(f"{pathoutputfig}/{fname}", dpi=dpi_value)
    plt.close()


def summarise(keys_daily, keys_events, index, daily_int, daily_ext, zone_area, ev, n_cells, zone_label, cols):
    # Long-format rows, same parameter names as the OISST script
    s_int = pd.Series(daily_int).groupby(keys_daily).mean().reindex(index)
    ext = pd.Series(daily_ext)
    ext_mean = ext.groupby(keys_daily).mean().reindex(index, fill_value=0)
    ext_max = ext.groupby(keys_daily).max().reindex(index, fill_value=0)
    g = ev.groupby(keys_events)
    n_ev = g.size().reindex(index, fill_value=0)
    dur = g["duration"].mean().reindex(index)          # NaN when no events
    params = [
        ("mean_intensity_degC", s_int),
        ("number_of_events", n_ev),
        ("mean_n_events", n_ev / n_cells),
        ("mean_duration_days", dur),
        ("mean_extent_km2", ext_mean),
        ("max_extent_km2", ext_max),
        ("mean_extent_frac", ext_mean / zone_area),
        ("max_extent_frac", ext_max / zone_area),
    ]
    rows = []
    for name, ser in params:
        for key, val in ser.items():
            key = key if isinstance(key, tuple) else (key,)
            r = {c: int(k) for c, k in zip(cols, key)}
            r.update({"Zone": zone_label, "Parameter": name, "Value": val})
            rows.append(r)
    return pd.DataFrame(rows)

# ============================================================
# 5. Run per zone
#
# For each zone, this computes the threshold, events, the event table, monthly and annual summaries, line plots, and per-year maps (MHW days and mean duration).
# ============================================================

all_month, all_year = [], []

for z, zone_label in enumerate(zone_labels):
    print("=" * 60)
    print(f"ZONE {z}: {zone_label}", elapsed())
    cols_z = np.nonzero(pt_zone == z)[0]
    n_cells = cols_z.size
    if n_cells == 0:
        print("  no cells, skipped")
        continue
    sst = sst_pts[:, cols_z].copy()
    area = pt_area[cols_z]
    zone_area = area.sum()
    iy, ix = pt_iy[cols_z], pt_ix[cols_z]
    zlat, zlon = pt_lat[cols_z], pt_lon[cols_z]
    print(f"  {n_cells} cells, {zone_area:.0f} km2")

    if detrend == 1:
        tt = np.arange(T, dtype=np.float32); tt -= tt.mean()
        ym = np.nanmean(sst, axis=0)
        slope = np.nansum(tt[:, None] * (sst - ym), axis=0) / np.sum(tt**2)
        sst -= tt[:, None] * slope

    # --- climatology, threshold, anomalies ---
    clim, thr = climatology_threshold(sst, doy, in_base)
    anom = sst - clim[doy - 1]
    exceed = sst > thr[doy - 1]                          # NaN -> False
    del clim, thr, sst

    # --- events ---
    ev_p, ev_s, ev_e, in_mhw = detect_events(exceed)
    del exceed
    i_mean, i_max, i_cum = event_intensities(anom, in_mhw, ev_p, ev_s, ev_e)
    ev = pd.DataFrame({
        "p": ev_p, "lat": zlat[ev_p], "lon": zlon[ev_p],
        "start_time": times[ev_s], "end_time": times[ev_e],     # end_time = last MHW day
        "duration": ev_e - ev_s + 1,
        "intensity_mean": i_mean, "intensity_max": i_max, "intensity_cumulative": i_cum,
        "area_km2": area[ev_p],
    })
    ev["year"] = ev["start_time"].dt.year
    ev["month"] = ev["start_time"].dt.month
    ev.drop(columns="p").to_csv(f"{outdir}/MHWevents_{tag}.{zone_label}.csv.gz",
                                index=False, compression="gzip")
    print(f"  {len(ev)} cell-events", elapsed())

    # --- daily zone series, reported years only ---
    m, a = in_mhw[report], anom[report]
    cnt = m.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        daily_int = np.where(m, a, 0).sum(axis=1) / np.where(cnt > 0, cnt, np.nan)  # mean anomaly of MHW cells
    daily_ext = m.astype(np.float32) @ area.astype(np.float32)                     # km2 in MHW
    ev_r = ev[(ev["year"] >= yearbeg) & (ev["year"] <= yearend)]

    months = pd.MultiIndex.from_arrays([t_rep.year, t_rep.month], names=["Year", "Month"]).unique()
    all_month.append(summarise([t_rep.year, t_rep.month], ["year", "month"], months, daily_int,
                               daily_ext, zone_area, ev_r, n_cells, zone_label, ["Year", "Month"]))
    s_year = summarise(t_rep.year, "year", pd.Index(year_range, name="Year"), daily_int,
                       daily_ext, zone_area, ev_r, n_cells, zone_label, ["Year"])
    all_year.append(s_year)

    # --- annual line plots ---
    yv = s_year.pivot(index="Year", columns="Parameter", values="Value")
    title = f"Zone {zone_label} (MUR)"
    line_plot(year_range, [yv["mean_intensity_degC"]], "Mean intensity (°C)", title, f"MHW_intensity_{tag}.{zone_label}.png")
    line_plot(year_range, [yv["mean_n_events"]], "Events per grid cell (yr⁻¹)", title, f"MHW_events_{tag}.{zone_label}.png")
    line_plot(year_range, [yv["mean_duration_days"]], "Mean duration (days)", title, f"MHW_duration_{tag}.{zone_label}.png")
    line_plot(year_range, [yv["mean_extent_frac"] * 100, yv["max_extent_frac"] * 100],
              "MHW spatial extent (% of zone)", title, f"MHW_extent_{tag}.{zone_label}.png",
              labels=["Annual mean", "Annual max"])

    # --- maps per year ---
    pad = 0.3
    extent = [zlon.min() - pad, zlon.max() + pad, zlat.min() - pad, zlat.max() + pad]
    ncols = 6
    nrows = math.ceil(len(year_range) / ncols)
    yr_of_day = t_rep.year.values
    days_yr = np.stack([m[yr_of_day == yr].sum(axis=0) for yr in year_range]).astype(float)
    dur_yr = np.full((len(year_range), n_cells), np.nan)
    d = ev_r.groupby(["year", "p"])["duration"].mean()
    dur_yr[d.index.get_level_values(0).values - yearbeg, d.index.get_level_values(1).values] = d.values

    for kind, arr, vmax, label in [("days", days_yr, max(np.nanmax(days_yr), 1), "Number of MHW days"),
                                   ("duration", dur_yr, 60, "Mean event duration (days)")]:
        fig, axes = make_map_grid(nrows, ncols, extent)
        for k, yr in enumerate(year_range):
            gx, gy, g = to_grid(arr[k], iy, ix)
            im = axes[k].pcolormesh(gx, gy, g, transform=ccrs.PlateCarree(), cmap="Reds",
                                    vmin=0, vmax=vmax, shading="nearest", zorder=1)
            axes[k].set_title(str(yr), fontsize=11)
        for j in range(len(year_range), len(axes)):
            axes[j].axis("off")
        cb = fig.colorbar(im, ax=axes.tolist(), orientation="horizontal", fraction=0.03, pad=0.04)
        cb.set_label(label)
        fig.suptitle(f"MHW {kind}, zone {zone_label}, {yearbeg}-{yearend}")
        fig.savefig(f"{pathoutputfig}/MHW_map_{kind}_{tag}.{zone_label}.png", dpi=dpi_value)
        plt.close(fig)

    del anom, in_mhw, m, a
print("ALL ZONES DONE", elapsed())

# ============================================================
# 6. Save summary tables
# ============================================================

def save_tables(summaries, index_cols, prefix):
    long = (pd.concat(summaries, ignore_index=True)
            .sort_values(index_cols + ["Parameter"]).reset_index(drop=True))
    long = long[index_cols + ["Parameter", "Value"]]
    long.to_csv(f"{outdir}/{prefix}_long_{tag}.csv", index=False)
    wide = long.pivot_table(index=index_cols, columns="Parameter", values="Value", dropna=False).reset_index()
    wide.to_csv(f"{outdir}/{prefix}_wide_{tag}.csv", index=False)
    print(f"Saved {prefix}: {outdir}/{prefix}_{{long,wide}}_{tag}.csv")
    return wide

wide_month = save_tables(all_month, ["Zone", "Year", "Month"], "MHW_summary_table")   # -> analysis.r
wide_year  = save_tables(all_year,  ["Zone", "Year"],          "MHW_annual_summary")  # -> bar plots

# ============================================================
# 7. Zones compared (annual)
# ============================================================

params = [("mean_intensity_degC", "Mean intensity (°C)"),
          ("mean_n_events", "Events per cell (yr⁻¹)"),
          ("mean_duration_days", "Mean duration (days)"),
          ("mean_extent_frac", "Mean extent (fraction of zone)")]
fig, axes = plt.subplots(2, 2, figsize=(12, 7), sharex=True)
for ax, (p, lab) in zip(axes.ravel(), params):
    for zl, g in wide_year.groupby("Zone"):
        ax.plot(g["Year"], g[p], marker="o", ms=3, label=zl)
    ax.set_ylabel(lab); ax.grid(True)
axes[0, 0].legend()
fig.suptitle(f"MUR MHW metrics per zone, {yearbeg}-{yearend}")
fig.tight_layout()
fig.savefig(f"{pathoutputfig}/MHW_zones_compared_{tag}.png", dpi=dpi_value)
plt.close(fig)
print("DONE", elapsed())
