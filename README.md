# ERA5 sea level pressure: code verification against a published NAO figure

The same analysis code used in the GiOCEAN and MERRA-21C repositories, applied
to an independent dataset with a published reference result. The target is the
NAO figure on Simon Lee's blog, the leading EOF of ERA5 monthly mean sea level
pressure anomalies in extended winter (NDJFM), 1979-2019, over the North
Atlantic (20-80N, 90W-40E):

https://simonleewx.com/2020/10/15/the-many-faces-of-the-nao/

If EOF1 from this repository reproduces that figure, the reading, anomaly,
weighting and EOF machinery shared by the three repositories is confirmed
against an external result, not just against internal checks.

## Layout

```
scripts/     the code
data/        empty (the data lives on Discover, see below)
outputs/
  NDJFM/20N_80N_Atlantic/eof/correlation/     EOF1.png ... EOF10.png + variance plot
  NDJFM/20N_80N_Atlantic/eof/covariance/      the same modes in hPa
  NDJFM/20N_80N_Atlantic/reof/...             the varimax-rotated versions
docs/        methodology notes
```

| Script | What it does |
|--------|--------------|
| `scripts/00_inspect_data.py` | Print what is inside one data file. Run first. |
| `scripts/01_nao_modes.py` | The analysis: one figure per mode, plus a variance plot. |
| `scripts/analysis.py` | Shared reading, rotation and plotting functions. |

## The data

ERA5 monthly single-level files on Discover, one per month under a year
directory:

```
/gpfsm/dnb07/projects/p10/gmao_ops/verification/ERA5_Monthly/<year>/
    era5_sl_atm.monthly.YYYYMM.nc4
```

The field used is `msl` (mean sea level pressure, pascals in the files,
converted to hPa on read) at quarter-degree resolution. Longitude is stored
0-360 and shifted to -180..180 on read, since the Atlantic box crosses the
Greenwich meridian.

## Running it

```bash
module load python/GEOSpyD
python scripts/00_inspect_data.py     # check the data first
python scripts/01_nao_modes.py        # the analysis
```

## What differs from the height repositories

- One level: MSLP has no vertical coordinate, so there is no level loop.
- Season: NDJFM (five months) rather than a three-month season, following the
  reference figure.
- Region: an Atlantic box rather than a polar cap.
- Rotation is optional (`MODE_KINDS`): the reference figure is a plain EOF,
  so both plain and rotated modes are produced; the comparison uses the plain
  EOF1 correlation map.
- The colour scale keeps a white band around zero (the central tenth of the
  range) so weak values read as no signal.
- The maps are drawn on a globe (orthographic projection) with a vertical
  colour bar, the layout of the reference figure. The modes are found from
  the Atlantic box alone, but each map is the global field correlated (or
  regressed) against the mode's index, so the pattern fades naturally
  outside the box instead of cutting off at its edge.

## Status

- [x] Repository scaffold
- [x] First run on Discover: EOF1 reproduces the blog figure (the Icelandic
      and Azores centres of action in place, nodal line near 55N) and
      explains 38% of the variance, in the expected range for winter Atlantic
      MSLP. The known NAO winters (strongly negative 2009/10 and 2010/11,
      the positive run around 1989-1995) appear correctly in the index.
