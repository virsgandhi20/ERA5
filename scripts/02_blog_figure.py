"""
The leading EOF drawn as a standalone map in the layout of the reference
figure on Simon Lee's blog: the globe (orthographic projection) with a
vertical colour bar on the right and no index panel. The analysis is
identical to 01_nao_modes.py, so the figure can sit next to the blog's for a
direct visual comparison.

Output:

    outputs/NDJFM/20N_80N_Atlantic/eof/correlation/EOF1_globe.png

To run (on Discover):
    module load python/GEOSpyD
    python scripts/02_blog_figure.py
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import analysis

# ===== settings (matching 01_nao_modes.py) =================================
VARIABLE    = "msl"
DATA_ROOT   = "/gpfsm/dnb07/projects/p10/gmao_ops/verification/ERA5_Monthly"
YEAR_START  = 1979
YEAR_END    = 2019
MONTHS      = [11, 12, 1, 2, 3]
SEASON      = "NDJFM"
LAT_MIN, LAT_MAX = 20, 80
LON_MIN, LON_MAX = -90, 40
DOMAIN      = "20N_80N_Atlantic"
STRIDE      = 2

# where the globe faces: roughly the middle of the box
VIEW_LAT    = 50
VIEW_LON    = -25
# ===========================================================================

script_dir = os.path.dirname(os.path.abspath(__file__))


def main():
    files = analysis.find_monthly_files(DATA_ROOT, YEAR_START, YEAR_END,
                                        MONTHS)
    print(f"{SEASON} {YEAR_START}-{YEAR_END}: {len(files)} files")
    raw, analysed = analysis.read_anomalies(
        files, VARIABLE, LAT_MIN, LAT_MAX, LON_MIN, LON_MAX, stride=STRIDE)
    map_raw, map_analysed = analysis.read_anomalies(
        files, VARIABLE, -90, 90, -180, 180, stride=STRIDE)
    result = analysis.find_patterns(raw, analysed, 1, "correlation",
                                    rotate_modes=False,
                                    map_raw=map_raw,
                                    map_analysed=map_analysed)
    pattern = result["maps"].isel(mode=0)
    fraction = float(result["fraction"].isel(mode=0)) * 100.0

    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(1, 1, 1, projection=ccrs.Orthographic(
        central_longitude=VIEW_LON, central_latitude=VIEW_LAT))
    ax.set_global()
    contour_levels = np.linspace(-1.0, 1.0, 21)
    shaded = ax.contourf(pattern["lon"].values, pattern["lat"].values,
                         pattern.values, levels=contour_levels,
                         cmap=analysis._white_centre(contour_levels),
                         transform=ccrs.PlateCarree(), extend="both")
    ax.coastlines(linewidth=0.6)
    ax.gridlines(linewidth=0.3, alpha=0.4)
    fig.colorbar(shaded, ax=ax, orientation="vertical", shrink=0.7,
                 pad=0.05, label="correlation")
    ax.set_title(f"ERA5 EOF1 MSLP {SEASON} {YEAR_START}-{YEAR_END} "
                 f"({LAT_MIN}N-{LAT_MAX}N, {abs(LON_MIN)}W-{LON_MAX}E; "
                 f"{fraction:.0f}% of variance)")

    out_png = os.path.normpath(os.path.join(
        script_dir, "..", "outputs", SEASON, DOMAIN, "eof", "correlation",
        "EOF1_globe.png"))
    os.makedirs(os.path.dirname(out_png), exist_ok=True)
    fig.savefig(out_png, dpi=600, bbox_inches="tight")
    plt.close(fig)
    print("  saved:", out_png)


if __name__ == "__main__":
    main()
