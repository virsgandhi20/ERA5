"""
Shared analysis and plotting helpers for the ERA5 sea level pressure work.

Same machinery as the GiOCEAN and MERRA-21C repositories, adapted for a
single-level field: mean sea level pressure has no vertical coordinate, the
units arrive in pascals (converted to hPa on read), and the ERA5 grid stores
longitude 0-360, which is shifted to -180..180 so an Atlantic box that crosses
the Greenwich meridian can be selected.

The eofs package does not rotate, so the rotation is done by hand (see rotate
and find_patterns). Rotation is optional here: the reference figure on Simon
Lee's blog is the plain leading EOF, so the main script can turn it off.
"""

import os
import re
import glob

import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")          # no screen on the compute nodes, just save images
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import cartopy.crs as ccrs
from eofs.xarray import Eof

# monthly files end in .monthly.YYYYMM.nc4 ; this pulls the year and month out
_DATE_IN_NAME = re.compile(r"\.monthly\.(\d{4})(\d{2})\.nc4$")


# ---------------------------------------------------------------------------
# reading the data
# ---------------------------------------------------------------------------
def find_monthly_files(root, year_start, year_end, months,
                       collection="era5_sl_atm"):
    """Return the monthly files for the chosen years and months. The archive
    holds several file families side by side (pressure-level, single-level),
    so the collection prefix is part of the match; one file per month sits
    under a year directory (<root>/<year>/era5_sl_atm.monthly.YYYYMM.nc4)."""
    by_month = {}
    for pattern in (os.path.join(root, "*", f"{collection}.monthly.*.nc4"),
                    os.path.join(root, f"{collection}.monthly.*.nc4")):
        for path in glob.glob(pattern):
            match = _DATE_IN_NAME.search(os.path.basename(path))
            if not match:
                continue
            year, month = int(match.group(1)), int(match.group(2))
            if year_start <= year <= year_end and month in months:
                by_month.setdefault((year, month), path)
    if not by_month:
        raise SystemExit(f"No files matched under {root}. Check the data root.")
    return [by_month[key] for key in sorted(by_month)]


def read_anomalies(files, variable, lat_min, lat_max, lon_min, lon_max,
                   standardize=False, stride=1):
    """Read the field over a lat/lon box and return its monthly anomalies
    (each calendar month's long-term average removed), in hPa.

    Returns (raw, analysed). `raw` is the anomaly in hPa; `analysed` is what
    the modes are found from, which is `raw` divided by each month's standard
    deviation when `standardize` is set, or just `raw` otherwise.
    `stride` > 1 thins the grid (every Nth point) to save memory."""
    def _trim(dataset):
        name = variable if variable in dataset else variable.upper()
        field = dataset[name] / 100.0          # Pa -> hPa
        if float(field.lon.max()) > 180.0:
            field = field.assign_coords(
                lon=(((field.lon + 180.0) % 360.0) - 180.0))
        field = field.sortby("lat").sortby("lon")
        field = field.sel(lat=slice(lat_min, lat_max),
                          lon=slice(lon_min, lon_max))
        if stride > 1:
            field = field.isel(lat=slice(None, None, stride),
                               lon=slice(None, None, stride))
        return field.to_dataset(name=variable)

    data = xr.open_mfdataset(files, combine="by_coords", preprocess=_trim,
                             chunks={})
    field = data[variable].load()

    climatology = field.groupby("time.month").mean("time")
    raw = field.groupby("time.month") - climatology
    if standardize:
        spread = field.groupby("time.month").std("time")
        spread = spread.where(spread > 0)
        analysed = raw.groupby("time.month") / spread
    else:
        analysed = raw
    return raw, analysed


def _area_weights(anomalies):
    """Weight each grid cell by sqrt(cos(latitude)) so cells near the pole
    do not count for more than their share of area."""
    coslat = np.cos(np.deg2rad(anomalies.lat.values)).clip(0.0, 1.0)
    weights = np.sqrt(coslat)[np.newaxis, :, np.newaxis]
    return anomalies * weights


# ---------------------------------------------------------------------------
# the rotation
# ---------------------------------------------------------------------------
def rotate(loadings, max_iter=200, tol=1e-8):
    """Rotate a set of loadings so each one lines up with a single region
    (the varimax criterion). Returns the rotated loadings and the rotation
    matrix, which comes out orthogonal so no variance is gained or lost."""
    n_points, n_modes = loadings.shape
    rotation = np.eye(n_modes)
    last = 0.0
    for _ in range(max_iter):
        turned = loadings @ rotation
        step = loadings.T @ (turned ** 3
                             - (1.0 / n_points) * turned
                             @ np.diag(np.diag(turned.T @ turned)))
        u, s, vt = np.linalg.svd(step)
        rotation = u @ vt
        total = float(np.sum(s))
        if last != 0.0 and abs(total - last) < tol * last:
            break
        last = total
    return loadings @ rotation, rotation


def find_patterns(raw, analysed, n_modes, display="correlation",
                  rotate_modes=True, map_raw=None, map_analysed=None):
    """Find the leading patterns of variability, rotated or plain.

    Finds the modes from `analysed`, rotates them when `rotate_modes` is set
    (plain EOFs otherwise), and returns:
      maps       - the patterns, drawn either as correlation with the index or
                   as covariance (hPa), chosen by `display`
      series     - the index for each mode over time (unit variance)
      fraction   - the fraction of variance each mode explains
      spectrum   - the unrotated variance fractions, for the variance plot
      n_time     - number of months in the analysis

    The modes are found from `analysed` (the analysis box), but the maps can
    be drawn from a wider field: pass `map_raw` / `map_analysed` (the same
    anomalies over a larger region) and each point of that region is
    correlated or regressed against the index. Inside the box this reproduces
    the pattern; outside it shows how the mode extends, fading naturally
    instead of cutting off at the box edge."""
    if map_raw is None:
        map_raw = raw
    if map_analysed is None:
        map_analysed = analysed
    solver = Eof(_area_weights(analysed))
    base_patterns = solver.eofs(eofscaling=0, neofs=n_modes)
    eigenvalues = solver.eigenvalues(neigs=n_modes).values
    index = solver.pcs(pcscaling=1, npcs=n_modes).values
    total_variance = float(solver.totalAnomalyVariance())
    full_spectrum = solver.varianceFraction(neigs=max(n_modes, 10))

    n_lat, n_lon = base_patterns.sizes["lat"], base_patterns.sizes["lon"]
    loadings = (base_patterns.values.reshape(n_modes, n_lat * n_lon).T
                * np.sqrt(eigenvalues)[np.newaxis, :])

    valid = np.all(np.isfinite(loadings), axis=1)
    rotated = np.full_like(loadings, np.nan)
    if rotate_modes:
        rotated[valid], rotation = rotate(loadings[valid])
    else:
        rotated[valid] = loadings[valid]
        rotation = np.eye(n_modes)
    rotated_index = index @ rotation

    strength = np.nansum(rotated ** 2, axis=0)
    order = np.argsort(strength)[::-1]
    strength = strength[order]
    rotated = rotated[:, order]
    rotated_index = rotated_index[:, order]
    fraction = strength / total_variance

    ana_std = map_analysed.std("time").values
    ana_std[ana_std == 0] = np.nan
    map_lat, map_lon = map_raw.sizes["lat"], map_raw.sizes["lon"]
    maps = np.empty((n_modes, map_lat, map_lon))
    for j in range(n_modes):
        idx = xr.DataArray(rotated_index[:, j],
                           coords={"time": raw.time}, dims="time")
        if display == "correlation":
            maps[j] = (map_analysed * idx).mean("time").values / ana_std
        else:  # "covariance" or "regression": hPa per +1 sigma of the index
            maps[j] = (map_raw * idx).mean("time").values

    coords = {"mode": np.arange(n_modes), "lat": map_raw.lat,
              "lon": map_raw.lon}
    return {
        "maps":     xr.DataArray(maps, dims=("mode", "lat", "lon"),
                                 coords=coords),
        "series":   xr.DataArray(rotated_index, dims=("time", "mode"),
                                 coords={"time": raw.time,
                                         "mode": np.arange(n_modes)}),
        "fraction": xr.DataArray(fraction, dims="mode",
                                 coords={"mode": np.arange(n_modes)}),
        "spectrum": full_spectrum,
        "n_time":   int(raw.sizes["time"]),
    }


def sampling_error(fraction, n_samples):
    """Rough uncertainty on each variance fraction, f * sqrt(2 / N). Where two
    neighbouring bars overlap, those modes are too close to tell apart."""
    return np.asarray(fraction) * np.sqrt(2.0 / float(n_samples))


# ---------------------------------------------------------------------------
# plotting
# ---------------------------------------------------------------------------
def _symmetric_limit(field):
    """A tidy symmetric colour limit (hPa) for a covariance map."""
    top = np.nanpercentile(np.abs(np.asarray(field)), 99)
    step = 2.0 if top > 6 else 1.0
    return max(step, np.ceil(top / step) * step)


def color_limit(maps, display):
    """Colour limit for a set of maps: 1 for correlation, symmetric hPa for
    covariance (shared across the modes so the maps are comparable)."""
    return 1.0 if display == "correlation" else _symmetric_limit(maps.values)


def _white_centre(levels):
    """RdBu_r with the two bins either side of zero forced to white, so the
    band from -0.1 to 0.1 of the colour range reads as no signal."""
    n_bins = len(levels) - 1
    base = plt.get_cmap("RdBu_r")
    shades = list(base(np.linspace(0.0, 1.0, n_bins)))
    shades[n_bins // 2 - 1] = shades[n_bins // 2] = (1.0, 1.0, 1.0, 1.0)
    return mcolors.ListedColormap(shades)


def plot_mode(pattern, series, heading, lat_min, lat_max, lon_min, lon_max,
              limit, out_png, view_lat=50, view_lon=-25):
    """One mode per figure: the map on a globe (orthographic projection, the
    layout of the reference figure) with a vertical colour bar, and the index
    underneath as red (positive) / blue (negative) bars. The map covers whatever
    region it was computed over (the global field in the default setup).
    The colour scale keeps white between -0.1 and 0.1 of the range so weak
    values read as no signal."""
    lon = pattern["lon"].values
    lat = pattern["lat"].values
    contour_levels = np.linspace(-limit, limit, 21)

    fig = plt.figure(figsize=(9, 11))
    grid = fig.add_gridspec(2, 1, height_ratios=[2.6, 1.0], hspace=0.25)

    ax = fig.add_subplot(grid[0], projection=ccrs.Orthographic(
        central_longitude=view_lon, central_latitude=view_lat))
    ax.set_global()
    shaded = ax.contourf(lon, lat, pattern.values, levels=contour_levels,
                         cmap=_white_centre(contour_levels),
                         transform=ccrs.PlateCarree(), extend="both")
    ax.coastlines(linewidth=0.6)
    ax.gridlines(linewidth=0.3, alpha=0.4)
    fig.colorbar(shaded, ax=ax, orientation="vertical", shrink=0.7, pad=0.05)
    ax.set_title(heading)

    below = fig.add_subplot(grid[1])
    times = series["time"].values
    values = series.values
    colors = np.where(values >= 0, "firebrick", "royalblue")
    below.vlines(times, 0, values, colors=colors, linewidth=2.0)
    below.axhline(0, color="k", linewidth=0.5)
    below.set_ylabel("PC")
    below.set_xlabel("year")
    below.xaxis.set_major_locator(mdates.YearLocator(4))
    below.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    below.margins(x=0.01)
    _save(fig, out_png)


def plot_variance(spectrum, n_time, title, out_png, significance=True,
                  n_samples=None, color="steelblue"):
    """Variance explained per mode (bars) plus the running total (line), with
    optional sampling-error bars."""
    percent = np.asarray(spectrum) * 100.0
    modes = np.arange(1, len(percent) + 1)
    fig, ax = plt.subplots(figsize=(8, 5))
    if significance:
        n = n_time if n_samples is None else n_samples
        error = sampling_error(spectrum, n) * 100.0
        ax.bar(modes, percent, color=color, alpha=0.85, yerr=error, capsize=4,
               ecolor="black", label=f"per mode (+/- sampling error, N={n})")
    else:
        ax.bar(modes, percent, color=color, alpha=0.85, label="per mode")
    ax.set_xlabel("mode")
    ax.set_ylabel("variance explained (%)")
    ax.set_xticks(modes)
    running = ax.twinx()
    running.plot(modes, np.cumsum(percent), "o-", color="darkorange",
                 label="cumulative")
    running.set_ylabel("cumulative variance (%)")
    ax.set_title(title)
    handles = ax.get_legend_handles_labels()[0] + running.get_legend_handles_labels()[0]
    labels = ax.get_legend_handles_labels()[1] + running.get_legend_handles_labels()[1]
    ax.legend(handles, labels, loc="center right")
    _save(fig, out_png)


def save_indices(series, prefix, out_csv):
    """Write the indices (one column per mode) to CSV, so the time series can
    be used on their own."""
    import csv
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    times = np.datetime_as_string(series["time"].values, unit="D")
    values = series.values
    with open(out_csv, "w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["time"]
                        + [f"{prefix}{i+1}" for i in range(values.shape[1])])
        for stamp, row in zip(times, values):
            writer.writerow([stamp] + [f"{v:.5f}" for v in row])
    print("  saved:", out_csv)


def _save(fig, out_png):
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("  saved:", out_png)
