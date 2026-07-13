"""
Look at one ERA5 monthly file before running anything else: which variables it
carries, the grid, the units, and the range of the sea level pressure field.

To run (on Discover):
    module load python/GEOSpyD
    python scripts/00_inspect_data.py
"""

import glob
import os

import xarray as xr

DATA_ROOT = "/gpfsm/dnb07/projects/p10/gmao_ops/verification/ERA5_Monthly"


def main():
    paths = (sorted(glob.glob(os.path.join(
                 DATA_ROOT, "*", "era5_sl_atm.monthly.*.nc4")))
             or sorted(glob.glob(os.path.join(
                 DATA_ROOT, "era5_sl_atm.monthly.*.nc4"))))
    if not paths:
        raise SystemExit(f"no monthly files found under {DATA_ROOT}")
    print(f"{len(paths)} monthly files; first and last:")
    print(" ", paths[0])
    print(" ", paths[-1])

    with xr.open_dataset(paths[0]) as data:
        print("\nvariables:")
        for name, var in data.data_vars.items():
            print(f"  {name:12s} {var.dims} "
                  f"units={var.attrs.get('units', '?')} "
                  f"long_name={var.attrs.get('long_name', '?')}")
        print("\ncoordinates:")
        for name in ("lat", "lon", "time"):
            if name in data:
                coord = data[name]
                print(f"  {name}: {coord.size} points, "
                      f"{float(coord.min()):.2f} to {float(coord.max()):.2f}")
        name = "msl" if "msl" in data else "MSL"
        field = data[name]
        print(f"\n{name} range: {float(field.min()):.0f} to "
              f"{float(field.max()):.0f} {field.attrs.get('units', '')}")


if __name__ == "__main__":
    main()
