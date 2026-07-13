# Methodology

This repository exists to verify the analysis code shared by the GiOCEAN and
MERRA-21C repositories against a published result. The method is therefore the
same as in those repositories; this note records what the verification target
is, what was adapted for sea level pressure, and how to judge the comparison.

## The verification target

The reference is the NAO figure on Simon Lee's blog
(https://simonleewx.com/2020/10/15/the-many-faces-of-the-nao/): the leading
EOF of ERA5 monthly mean sea level pressure anomalies, November through March
(NDJFM), 1979-2019, over the North Atlantic box 20-80N, 90W-40E. The expected
pattern is the familiar NAO dipole, one centre of action near Iceland and one
of opposite sign near the Azores.

Reproducing a published figure from an independent dataset checks the whole
chain at once: file reading, anomaly construction, area weighting and the EOF
solver. The internal checks in the other repositories (variance conservation
under rotation, the least-squares identity for the indices) confirm the
algebra; this comparison confirms the inputs and conventions as well.

## The calculation

Implemented by `01_nao_modes.py` with the helpers in `analysis.py`:

1. **Read.** One monthly file per NDJFM month, 1979-2019. The `msl` field
   arrives in pascals and is converted to hPa. ERA5 stores longitude 0-360;
   it is shifted to -180..180 so the Atlantic box, which crosses the
   Greenwich meridian, can be selected as a single slice.
2. **Anomalies.** Each calendar month's long-term mean is removed, so the
   seasonal cycle within NDJFM does not enter the modes.
3. **Weighting.** Each grid cell is weighted by sqrt(cos(latitude)) before
   the solver, giving equal-area contributions to the variance.
4. **Modes.** The leading EOFs of the weighted anomalies. Varimax rotation is
   optional here (`MODE_KINDS`): the reference figure is a plain EOF, so the
   comparison uses the unrotated leading mode, while the rotated set is
   produced alongside for consistency with the other repositories.
5. **Display.** Each mode is drawn as the correlation between the field and
   the mode's index (the display the comparison uses) and as covariance in
   hPa per one standard deviation of the index. The map is computed from the
   global field, not just the analysis box: every grid point on Earth is
   correlated (or regressed) against the index, so inside the box the map
   reproduces the pattern and outside it shows how far the mode genuinely
   extends, fading smoothly rather than stopping at the box edge. The maps
   are drawn on a globe (orthographic projection) with a vertical colour
   bar, the layout of the reference figure, and the colour scale keeps a
   white band across the central tenth of the range, so values between -0.1
   and 0.1 on a correlation map read as no signal.

## Judging the comparison

The comparison is visual: the EOF1 correlation map should show the NAO dipole
with the centres of action in the same places and with comparable relative
strength as the blog figure. Two conventions can differ without indicating an
error:

- **Sign.** The sign of an EOF is arbitrary. A map with the Icelandic centre
  positive and the Azores centre negative is the same mode as its mirror
  image; the blog figure's convention need not match.
- **Amplitude scaling.** EOF maps can be presented in different scalings
  (correlation, covariance, normalized loadings). The correlation display
  bounds values in [-1, 1] and is the closest match to a dimensionless
  pattern; structure, not magnitude, is the thing to compare.

The variance fraction of EOF1 provides a second, quantitative check: the NAO
typically accounts for roughly a third of the winter MSLP variance in this
region, and a value far from that would point at a problem even if the map
looked plausible.

## Reproducing

```bash
module load python/GEOSpyD
python scripts/00_inspect_data.py     # survey the archive
python scripts/01_nao_modes.py        # the analysis
```

Settings (years, months, box, number of modes, displays, rotation) are at the
top of `01_nao_modes.py`.
