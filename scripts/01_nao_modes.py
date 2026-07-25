"""
NAO patterns from ERA5 mean sea level pressure.

Finds the leading modes of monthly MSLP anomalies over the North Atlantic in
extended winter (NDJFM), 1979-2019, matching the setup of the NAO figure on
Simon Lee's blog (the leading EOF over 20-80N, 90W-40E):

    https://simonleewx.com/2020/10/15/the-many-faces-of-the-nao/

The point of this repository is verification: the same analysis code used on
GiOCEAN and MERRA-21C, applied to an independent dataset with a published
reference figure. If EOF1 here reproduces the blog figure, the code is doing
what it should.

Both plain EOFs (the blog's method) and rotated EOFs run by default, each to
its own folder:

    outputs/NDJFM/20N_80N_Atlantic/eof/correlation/EOF1.png ...
    outputs/NDJFM/20N_80N_Atlantic/reof/correlation/REOF1.png ...

To run (on Discover):
    module load python/GEOSpyD
    python scripts/01_nao_modes.py
"""

import os
import analysis

# ===== settings ============================================================
VARIABLE    = "msl"            # mean sea level pressure (Pa in the files,
                               # converted to hPa on read)
DATA_ROOT   = "/gpfsm/dnb07/projects/p10/gmao_ops/verification/ERA5_Monthly"

YEAR_START  = 1979
YEAR_END    = 2019
MONTHS      = [11, 12, 1, 2, 3]      # extended winter
SEASON      = "NDJFM"

# the North Atlantic box from the blog figure (where the modes are found)
LAT_MIN, LAT_MAX = 20, 80
LON_MIN, LON_MAX = -90, 40
DOMAIN      = "20N_80N_Atlantic"

# the wider region the maps are drawn from: each point here is correlated or
# regressed against the index, so the pattern fades naturally instead of
# cutting off at the box edge
MAP_LAT_MIN, MAP_LAT_MAX = -90, 90
MAP_LON_MIN, MAP_LON_MAX = -180, 180

N_MODES     = 10

# plain EOFs ("eof", the blog's method) and/or varimax-rotated ("reof")
MODE_KINDS  = ["eof", "reof"]

# which map(s) to draw; each goes to its own folder. the blog figure is
# compared against the correlation display.
#   "correlation" - how strongly each point follows the index
#   "covariance"  - hPa per +1 sigma of the index
DISPLAYS    = ["correlation", "covariance"]

STANDARDIZE = False            # plain monthly anomalies by default
STRIDE      = 2                # thin the quarter-degree grid

# sampling-error bars on the variance plot (see analysis.sampling_error)
SIGNIFICANCE = True
N_SAMPLES    = None            # None = month count
# ===========================================================================

script_dir = os.path.dirname(os.path.abspath(__file__))


def case_dir(kind, display):
    return os.path.normpath(os.path.join(
        script_dir, "..", "outputs", SEASON, DOMAIN, kind, display))


def main():
    files = analysis.find_monthly_files(DATA_ROOT, YEAR_START, YEAR_END,
                                        MONTHS)
    print(f"{SEASON} {YEAR_START}-{YEAR_END}: {len(files)} files")
    raw, analysed = analysis.read_anomalies(
        files, VARIABLE, LAT_MIN, LAT_MAX, LON_MIN, LON_MAX,
        standardize=STANDARDIZE, stride=STRIDE)
    map_raw, map_analysed = analysis.read_anomalies(
        files, VARIABLE, MAP_LAT_MIN, MAP_LAT_MAX, MAP_LON_MIN, MAP_LON_MAX,
        standardize=STANDARDIZE, stride=STRIDE)
    years = f"{YEAR_START}-{YEAR_END}"

    for kind in MODE_KINDS:
        prefix = "EOF" if kind == "eof" else "REOF"
        for display in DISPLAYS:
            print(f"\n=== {kind} {display} ===")
            result = analysis.find_patterns(raw, analysed, N_MODES, display,
                                            rotate_modes=(kind == "reof"),
                                            map_raw=map_raw,
                                            map_analysed=map_analysed)
            out = case_dir(kind, display)
            limit = analysis.color_limit(result["maps"], display)
            for i in range(N_MODES):
                heading = (f"ERA5 {prefix}{i+1} MSLP {SEASON} {years} "
                           f"({LAT_MIN}N-{LAT_MAX}N, {abs(LON_MIN)}W-{LON_MAX}E, "
                           f"{display})")
                analysis.plot_mode(
                    result["maps"].isel(mode=i), result["series"].isel(mode=i),
                    heading, LAT_MIN, LAT_MAX, LON_MIN, LON_MAX, limit,
                    os.path.join(out, f"{prefix}{i+1}.png"))
            analysis.plot_variance(
                result["spectrum"].values, result["n_time"],
                f"ERA5 MSLP {SEASON} {DOMAIN} variance explained",
                os.path.join(out, "variance_explained.png"),
                significance=SIGNIFICANCE, n_samples=N_SAMPLES)
            analysis.save_indices(result["series"], prefix,
                                  os.path.join(out, "indices.csv"))
    print("\nDone.")


if __name__ == "__main__":
    main()
