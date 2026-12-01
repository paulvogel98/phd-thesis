# Di-4-ANEPPDHQ protoplast pipeline (ImageJ macros)

Three Fiji macros measure the plasma-membrane (PM) GP of protoplasts from confocal z-stacks:

```
.lif ──► 1_crop_GUVs.ijm ──► GUV_crops/ ──► 2_map_projection.ijm ──► GUV_maps/ ──► 3_GP_quantification.ijm ──► GUV_GPstats/
```

The macros were adapted from a GUV pipeline, so "GUV" in file and folder names means
"protoplast".

The channels are C1 = 500–580 nm (ordered, I1), C2 = 620–750 nm (disordered, I2) and
C3 = transmitted light.

**GP = (I1 − I2) / (I1 + I2)**

## The macros

**1 · Crop (interactive).** Draw a selection just outside one protoplast on a C1 max projection
over transmitted light. The macro saves that cell as a separate z-stack, plus the selection as
`_outer.roi`.

**2 · Map.** Works on all crops in a folder.
- The geometry uses C1 only, so chloroplasts (bright in C2) are ignored. The macro detects the
  membrane ring in every slice, then fits a sphere through the rings.
- It integrates the background-subtracted I1 and I2 across the membrane for 360 angles in every
  slice.
- It unwraps the result into an equal-area map: longitude × height, with every pixel covering
  the same membrane area. Then it computes GP for each pixel.
- **Chloroplast autofluorescence** (signal just inside the PM that is much stronger in C2 than
  in C1) is masked and excluded from GP.
- An interactive review step lets you accept the result, correct the outline, or exclude
  slices.

**3 · Quantify.** Calculates the GP statistics of each cell within the latitude band
|lat| ≤ 60°, which excludes the flattened poles and the coverslip contact. Pixels are weighted
by membrane area. The value used in the thesis is **`GP_mean`** in
`GUV_GPstats/cell_summary.csv`.

## Validation with synthetic protoplasts (`macro_test/`)

`make_test_spheres.py` generates three hollow spheres with R = 20 µm. They use the real
calibration (0.284 µm pixels, 2 µm z-step, 30 slices) and a blurred PSF. All three were run
through macros 1–3 with default settings. All outputs are in `macro_test/`.

| Test stack | Content | Expected | Result |
|---|---|---|---|
| `testGP0` | C1 = C2 everywhere | GP = 0 | GP = 0.000 everywhere; `GP_mean` = 0 |
| `testCross` | C1 = 2 × C2 in a cross-shaped domain | GP = 1/3 in the cross, 0 elsewhere | maximum GP = 0.333 at the cross position (longitude 180°, latitude 0°), 0 elsewhere |
| `testChloro` | GP0 sphere + 3 chloroplasts against the PM (C2 = 10 × C1) | chloroplasts masked, GP = 0 | unmasked GP down to −0.43; 8.7 % of the map masked; remaining GP = 0.000, `GP_mean` = 0 |

The sphere fit returned R = 20.00 µm (true value 20 µm) and the correct centre for all three
tests.

Maximum-intensity projections of the three test stacks
(made with `macro_test/make_max_projections.py`):
- The concentric rings are the individual 2 µm z-slices through the hollow sphere.
- The cross lies on the side of the sphere, so in this projection it appears edge-on, as the
  green sliver on the left.
- The chloroplasts are bright only in C2.

![Max projections of the test stacks](macro_test/max_projections.png)

testGP0 GP map (C1 = C2; longitude × height, Fire LUT −0.6 to 0.6):

![testGP0 GP map](macro_test/GUV_maps/testGP0_s01_GUV01_s01_GUV01_GP.png)

testCross GP map:

![testCross GP map](macro_test/GUV_maps/testCross_s01_GUV01_s01_GUV01_GP.png)

testChloro GP map (grey = masked autofluorescence):

![testChloro GP map](macro_test/GUV_maps/testChloro_s01_GUV01_s01_GUV01_GP.png)

**To re-run the test:** run `python make_test_spheres.py` in `macro_test/`. Then run macro 1 on
each test `.tif`, macro 2 on `macro_test/GUV_crops/` and macro 3 on `macro_test/GUV_maps/`.
