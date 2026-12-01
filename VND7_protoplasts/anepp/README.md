# Di-4-ANEPPDHQ protoplast pipeline (ImageJ macros)

Three Fiji/ImageJ macros measure the lipid order of the protoplast plasma membrane (PM) from
Di-4-ANEPPDHQ confocal z-stacks. Each macro writes into its own folder, and that folder is
the input of the next macro:

```
.lif file ──► 1_crop_GUVs.ijm ──► GUV_crops/ ──► 2_map_projection.ijm ──► GUV_maps/ ──► 3_GP_quantification.ijm ──► GUV_GPstats/
                (one crop per cell)               (equal-area surface map + GP map)          (GP statistics per cell)
```

The macros were first written for GUVs and later adapted to protoplasts. File and folder names
still contain "GUV", and **"GUV" means "protoplast" everywhere in this pipeline**. The GUV versions
are kept in `_GUV_originals/`.

**Channels** (fixed order in every stack):

| Channel | Emission | Meaning |
|---|---|---|
| C1 | 500–580 nm | ordered membrane, intensity **I1** |
| C2 | 620–750 nm | disordered membrane, intensity **I2**; also contains chloroplast autofluorescence |
| C3 | transmitted light | used only for picking cells in macro 1 |

**Generalised polarisation:** GP = (I1 − I2) / (I1 + I2). Higher GP means a more ordered membrane.

---

## Macro 1: `1_crop_GUVs.ijm`, crop single cells

*Interactive.*

1. Choose a `.lif` file and tick the series (images) to process.
2. The macro shows each series as a picking view: the max projection of C1 (green) overlaid on
   the middle transmitted-light slice (grey). C2 is not shown because chloroplasts are bright
   in C2.
3. Draw a selection (ellipse by default) **just outside one protoplast**.
4. The macro saves the bounding box of the selection plus a 15 px margin as a 16-bit hyperstack
   with all channels, all slices and the calibration kept. It also saves the selection as
   `<id>_outer.roi`. Macro 2 uses that `.roi` as the outer search limit for the membrane.
5. Choose another cell, the next series, or finish. Numbering continues from the existing
   crops, so nothing is overwritten.

**Output** (`GUV_crops/`):
- `<lif>_sSS_GUVNN.tif`: the crop.
- `_outer.roi`: the selection.
- `_sSS_overview.png`: all picked cells, numbered.
- `crop_log.csv`: one row per crop.

The composition or condition label is the file name up to the first `_`. For example,
`+DEX.lif` gives `+DEX`.

## Macro 2: `2_map_projection.ijm`, unwrap the PM into a map

*Batch over `GUV_crops/`, with an optional review step for each cell.*

For each crop the macro does the following.

1. **Find the membrane ring in every z-slice.** It casts rays from the cell centre in the
   smoothed C1 image and takes the outermost strong local maximum along each ray. It fits a
   circle to these points, rejecting outliers step by step (8, 5, 3, 3, 3 px), then refines
   the fit. A slice is used only if:
   - enough points lie on the circle;
   - the ring is clearly brighter than the area outside and the area inside it, which rejects
     solid blobs such as dye on the coverslip;
   - the ring is not too dim.

   The geometry uses **C1 only**, so chloroplasts, which are bright in C2, cannot pull the
   ring onto themselves.
2. **Fit a sphere through the rings:** r² + z² = (R² − zc²) + 2·zc·z, solved by linear least
   squares. Slices that disagree with the sphere are dropped from the fit.
3. **Measure the dye intensity of both channels.** For 360 angles × every used slice, it
   integrates the background-subtracted intensity over the membrane peak ± 2 px along the ray.
   The background comes from an annulus 1–2 µm outside the membrane.
4. **Build a Lambert cylindrical equal-area map.** Longitude (0–360°) runs along x and height z
   along y, with row 0 at the top. On a sphere a band of height h has area 2πRh, so with a
   constant row height every map pixel covers the same membrane area. The map is then
   interpolated vertically to roughly square pixels. GP is calculated per pixel from the
   integrated I1 and I2.
5. **Mask chloroplast autofluorescence.** Membrane dye is a thin line that is blurred equally
   in C1 and C2, while a chloroplast pressed against the PM is a thick object that is bright
   only in C2.
   - Rule 1 compares the signal 0.8–2 µm *inside* the membrane with the membrane signal itself,
     for each channel: AF_index = f2 − f1. Pixels with AF_index > 0.3 are masked. (The header
     text of the macro says the mask grows down to 0.15; the code uses 0.3 for both, so it does
     not grow.)
   - Rule 2 catches chloroplasts lying flat on the PM: it masks pixels with outlying I2/I1.
   - The mask is dilated by 1 px. Masked pixels become NaN in `_GP.tif` and grey in `_GP.png`.
     The unmasked map is kept as `_GP_raw.tif`.
6. **Review (interactive).** The macro shows a QC montage and a projection, then asks
   **Accept / Adjust / Skip**. Under *Adjust* you can draw a new outer limit, an inner
   exclusion shape (for example an enclosed vesicle), or exclude slices. The decisions are
   saved in `manual_geometry.csv` and reused on re-runs.

**Output** (`GUV_maps/`), per cell:

| File | Content |
|---|---|
| `_GP.tif` / `_GP.png` | interpolated GP map, autofluorescence masked (PNG: Fire LUT, −0.6 to 0.6) |
| `_GP_raw.tif` | the same map without the autofluorescence mask |
| `_intensity.tif` | I1, I2, sum, I1_inside, I2_inside, AF_index |
| `_AFmask.tif` | 255 = rule 1, 128 = rule 2, 0 = kept |
| `_rows.csv` | latitude and pixel area of every map row |
| `*_native.*` | the same maps with one row per measured z-slice (not interpolated) |
| `_QC.png` | ring points, fitted circles and sphere model for every slice |

There is also one row per cell in `maps_log.csv`, with centre, R, slices used, latitude range,
surface coverage, fit residual, flag (`OK` / `poor_fit` / `few_slices` / `failed_no_rings`) and
masked fraction.

## Macro 3: `3_GP_quantification.ijm`, GP statistics per cell

*Batch over `GUV_maps/`.*

All statistics use only the **latitude band |lat| ≤ 60°**. Near the poles the PM lies flat in
the optical section, and the bottom pole touches the coverslip. Pixels are weighted by their
membrane area. Whole-map values are also reported, in the `*_all` columns.

- **GP_int** is the primary value: (ΣI1 − ΣI2)/(ΣI1 + ΣI2) over the valid band pixels.
- **Pixel GP distribution:** mean, median, SD, IQR, 5th and 95th percentile, skewness and
  kurtosis. Per-cell histograms are saved as `_hist.csv`.
- **Spatial texture,** calculated on the *native* map, because the interpolated rows are not
  independent:
  - `acf_xi_um`: the distance at which the autocorrelation of the GP residuals along longitude
    drops below 1/e. The full curve is saved as `_acf.csv`.
  - Moran's I of 1 µm blocks, with z and p from 199 permutations. I > 0 with a high z means GP
    patches at least the size of one block.
- **High- and low-GP spots:** the GP map is smoothed (Gaussian, σ = 1 px). Pixels above or below
  median ± 2·MAD (per cell) are spot pixels, and connected pieces ≥ 0.2 µm² count as spots.
  Spots touching a masked pixel are marked `adjacent_to_af`, because low-GP spots next to
  chloroplasts may be a halo.

**Output** (`GUV_GPstats/`):
- `cell_summary.csv`: one row per cell. This is the file read by `protoplast_gp_maps.ipynb`.
- `spots.csv`: one row per spot.
- `_hist.csv`, `_acf.csv` and `_spots.png` per cell. In the PNG, high-GP spots have a cyan
  outline, low-GP spots a green outline, and the band edges are white lines.

---

## Validation with synthetic protoplasts (`macro_test/`)

`macro_test/make_test_spheres.py` (needs numpy and tifffile) generates three artificial z-stacks
with known GP. They use the calibration of the real crops: 0.284 µm pixels, 2 µm z-step,
30 slices, 16-bit, three channels. Each is a hollow sphere with R = 20 µm, blurred with a
Gaussian PSF (σ = 0.25 µm lateral, 0.8 µm axial).

| Test stack | What is in it | Expected result |
|---|---|---|
| `testGP0_s01_GUV01.tif` | C1 = C2 everywhere | GP = 0 everywhere |
| `testCross_s01_GUV01.tif` | C1 = 2 × C2 inside a cross (arms 16 × 5 µm) on the −x side; elsewhere C1 = C2 | GP = (2 − 1)/(2 + 1) = **1/3** in the cross at longitude 180°, latitude 0°; GP = 0 elsewhere |
| `testChloro_s01_GUV01.tif` | GP0 sphere plus three chloroplasts (4.5 µm balls) pressed against the inside of the PM, with C2 = 10 × C1 | the chloroplasts would give strongly negative GP and must be removed by the autofluorescence mask, leaving GP = 0 |

Preview of the test stacks (slices of C1, C2 and GP or transmitted light):

![testCross preview](macro_test/preview_testCross.png)
![testChloro preview](macro_test/preview_testChloro.png)

The three stacks were run through all three macros with default settings and no manual
adjustment. All outputs are in `macro_test/GUV_crops/`, `GUV_maps/` and `GUV_GPstats/`.

Because the test stacks were already named like crops, the crop IDs contain the tag twice
(`testGP0_s01_GUV01_s01_GUV01`).

### Results

**Geometry (macro 2).** For all three stacks the fitted radius is 20.00 µm (true value 20 µm),
and the centre matches the true centre to within 0.05 px, corrected for the crop offset. The
mean ring-fit residual is 0.05 px. 18 of 30 slices are used, which covers latitudes ±64° and
90 % of the surface. All three are flagged `OK`.

**GP maps (macro 2).**

| Test | GP in map (min / max) | Masked | Result |
|---|---|---|---|
| testGP0 | 0.000 / 0.000 | 0 % | correct |
| testCross | 0.000 / **0.333** | 0 % | correct: the cross has GP = 1/3 at the expected position |
| testChloro | raw map: **−0.433** / 0.000; masked map: 0.000 / 0.000 | 8.7 % | correct: all chloroplast pixels are masked, and no chloroplast signal leaks into the GP |

testCross GP map (Fire LUT, −0.6 to 0.6):

![testCross GP map](macro_test/GUV_maps/testCross_s01_GUV01_s01_GUV01_GP.png)

testChloro GP map (grey = autofluorescence mask):

![testChloro GP map](macro_test/GUV_maps/testChloro_s01_GUV01_s01_GUV01_GP.png)

**Statistics (macro 3).** From `macro_test/GUV_GPstats/cell_summary.csv`:

- testGP0 and testChloro: GP_int, mean, median and SD are all exactly 0. No spots are found.
  Moran's I is not defined because the map has no variance.
- testCross:
  - Moran's I = 0.83 (z = 63, p = 0.005, the smallest p possible with 199 permutations), so
    the patch is detected as strongly spatially organised.
  - Exactly one high-GP spot is found, centred at longitude 180.5°, latitude 0°, which is where
    the cross was placed.
  - GP_int over the band is 0.017, because the cross is only a small part of the membrane.

![testCross spots](macro_test/GUV_GPstats/testCross_s01_GUV01_s01_GUV01_spots.png)

### Limitations found with the test data

1. **The spot outline is larger than the cross.** The spot area is 612 µm², while the cross
   covers about 140 µm². The test map has no noise, so median = MAD = 0 and the threshold
   becomes "GP > 0". Every pixel touched by the blurred edge of the cross therefore counts.
   Real maps have noise (MAD > 0), so this case does not occur there. However, it shows that
   the spot *area* depends on the threshold, so compare spot numbers between conditions rather
   than interpreting absolute spot sizes.
2. **The autocorrelation curve (`_acf.csv`) is not reliable in its current form.** For the
   cross the curve jumps between 0 and values up to 2, which an autocorrelation should not do.
   This makes `acf_xi_um` (0.13 µm here) meaningless. There are two causes:
   - Each distance bin collects pairs only from the z-slices whose pixel arc length falls into
     that bin, but every bin is divided by the variance of the *whole* map.
   - The 0.05 µm bins are narrower than one map pixel (about 0.35 µm at the equator), which
     leaves gaps between bins.

   Until this is fixed, use Moran's I as the measure of spatial organisation, not `acf_xi_um`.
   A per-bin normalisation, i.e. a correlation coefficient computed from the same pairs, would
   fix it.

### Re-running the test

```
cd macro_test
python make_test_spheres.py                     # writes the three test stacks
```

Then run macro 1 on each test `.tif` (Bio-Formats also opens TIFFs) and draw an ellipse just
outside the sphere. After that, run macro 2 on `macro_test/GUV_crops/` and macro 3 on
`macro_test/GUV_maps/`.

Macros 2 and 3 also have a `TEST_MODE` (set `TEST_MODE = true` in the macro). In that mode they
run without dialogs, for example:

```
ImageJ-win64.exe -batch 2_map_projection.ijm "C:/.../macro_test/GUV_crops"
ImageJ-win64.exe -batch 3_GP_quantification.ijm "C:/.../macro_test/GUV_maps"
```

Do not use `--headless`, because Bio-Formats fails in that mode.
