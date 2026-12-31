# MRO CTX SPICE/DEM-Projected and Radiometrically Calibrated T01-to-MOLA Alignment Audit

## 1. Research objective

Quantify whether replacing the coarse unwarped bounding-box mapping of
`T01_000883_2006_XI_20N281W` with authentic 8-kernel SPICE ray-to-MOLA-DEM
projection and `ctxcal.txt` radiometric calibration collapses the
multi-kilometer alignment residual (`~3.5-4.3` km) observed in the
unwarped diagnostic baseline.

Specifically, the audit:

- Evaluates a `13 x 9` (`117`-point) SPICE/DEM ray-intersection lattice
  across T01 (`line 0..7167`, `science_index 0..4999`, `modeled_center`,
  `abcorr="NONE"`) and validates bicubic `RectBivariateSpline` interpolation
  against 4 held-out interior SPICE/DEM ray intercepts.
- Applies `ctxcal.txt` radiometry to the verified `7,168 x 5,056` EDR
  payload (`ctxdec.txt` SQROOT decompanding, per-line even/odd dark
  subtraction excluding hot column `14`, and `ctxflat.txt` flat-field
  division), quantifying cross-track lens vignetting at each stage.
- Forward-bins anti-aliased `16 x 16` CTX sub-blocks onto the `101 x 79`
  MOLA MEG128 grid (`0.463` km/px) under both MOLA-DEM and smooth-ellipsoid
  projection, comparing each stage against physical `IAU_MARS` Lambertian
  shading, normalized-convolution `11 x 11` high-pass Lambertian, and
  Lambertian gradient magnitude across a `17 x 17` (`dy, dx in [-8, +8]`)
  shift grid with sub-pixel parabolic peak estimation.
- Re-verifies unrotated orientation against axis flips and 90-degree
  rotations on the projected calibrated raster.

## 2. Inputs, kernels, and validation parameters

- CTX observation: `T01_000883_2006_XI_20N281W`
  - Verified EDR payload (`36,246,464` bytes, PDS3 `CHECKSUM = 0x9FD7A4D6`),
    pinned attached label (`5,056` bytes), `ctxdec.txt`, and `ctxflat.txt`
  - Active science window `[38:5038)` with `16`-pixel cross-track edge trim
    (`448 x 310` anti-aliased `16 x 16` sub-blocks)
- SPICE kernels (`8`) and MOLA MEG128 DEM (`MEGR44N000HB`): Commit 34
  verified local kernel set and planetary-radius grid (`megr44n000hb.img`),
  with reverse-order `unload()` and `ktotal("ALL") == 0` restoration
- Projection validation tolerance: `MAX_SPLINE_ERROR_TOLERANCE_M = 25.0` m
- Illumination reference: Mars-to-Sun `IAU_MARS` unit vector via
  `spkpos("SUN", et_center, "IAU_MARS", "LT+S", "MARS")` dotted with local
  MOLA `surface_normal_iau(lat, lon)` (`slope_deg`: `0.017-29.212` deg,
  median `2.260` deg; Lambertian `0.3269-0.9438`)

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_warped_alignment_audit.py`
  - `CTXWarpedAlignmentAuditError`
  - `_masked_corr`, `_masked_shift_surface`, `_masked_highpass`,
    `_grad_mag_masked`, `_forward_bin_to_grid`
  - `_calibrate_edr_array`, `_load_verified_t01_radiometry`
  - `audit_ctx_warped_alignment`, `main`
- Offline regression suite:
  `tests/test_mro_spice_ctx_warped_alignment_audit.py` (`5` tests, `98%`
  branch-aware coverage, synthetic terrain and injectable stubs only)

## 4. Authentic local T01 results

### SPICE/DEM lattice and spline validation

- DEM corners `(east_lon_deg, lat_deg)`:
  - `L0_S0`: `(78.29161, 19.99984)`
  - `L0_S4999`: `(78.79408, 20.05869)`
  - `L7167_S0`: `(78.19716, 20.71460)`
  - `L7167_S4999`: `(78.70215, 20.77354)`
- Held-out interior SPICE/DEM spline error (`4` points):
  - `max_error_m = 8.957` m (`mean_error_m = 2.951` m, well under `25.0` m
    tolerance and `< 2%` of one `463` m MOLA cell)

### Cross-track optical vignetting profile (`[39:5037]`)

| Stage | Left third | Center third | Right third | Left edge (32 px) | Right edge (32 px) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `raw_sqroot` | `71.8390` | `81.0554` | `71.2722` | `63.9092` | `61.7640` |
| `decomp_dark_sub` | `366.9010` | `458.9831` | `362.6378` | `294.6598` | `276.7584` |
| `cal_full_flat` | `396.7446` | `397.1880` | `394.0410` | `400.6624` | `376.0222` |
| `ctxflat_divisor` | `0.9265` | `1.1557` | `0.9180` | `0.7351` | `0.7360` |

### Shift correlation and sub-pixel peak comparison

| Comparison | Valid cells | Zero corr | Best corr | Integer `(dy, dx)` | Sub-pixel `(dy, dx)` | Sub-pixel radial (m) |
| --- | ---: | ---: | ---: | :---: | :---: | ---: |
| `unwarped_raw_vs_lambert` | `7979` | `+0.33100` | `+0.38845` | `(-8, +3)` | `(-8.000, +3.004)` | `3956.5` |
| `spice_dem_raw_vs_lambert` | `6109` | `+0.44854` | `+0.45871` | `(-2, -1)` | `(-1.824, -1.238)` | `1020.6` |
| `spice_dem_decomp_dark_vs_lambert` | `6109` | `+0.44678` | `+0.45620` | `(-2, -1)` | `(-1.827, -1.194)` | `1010.4` |
| `spice_dem_cal_vs_lambert` | `6109` | `+0.29840` | `+0.29840` | `(0, 0)` | `(+0.118, +0.227)` | `118.4` |
| `spice_ellipsoid_cal_vs_lambert` | `6087` | `+0.28575` | `+0.29632` | `(+1, +1)` | `(+0.623, +1.248)` | `646.0` |
| `spice_dem_raw_hp_vs_lambert_hp` | `5477` | `+0.20802` | `+0.20802` | `(0, 0)` | `(+0.241, -0.291)` | `174.8` |
| `spice_dem_dark_hp_vs_lambert_hp` | `5477` | `+0.21015` | `+0.21015` | `(0, 0)` | `(+0.226, -0.230)` | `149.5` |
| `spice_dem_cal_hp_vs_lambert_hp` | `5477` | `+0.22023` | `+0.22023` | `(0, 0)` | `(+0.254, -0.146)` | `135.8` |
| `spice_ellipsoid_cal_hp_vs_lambert_hp` | `5458` | `+0.21358` | `+0.21358` | `(0, 0)` | `(+0.099, +0.191)` | `99.6` |
| `spice_dem_raw_grad_vs_lambert_grad` | `5798` | `+0.28501` | `+0.28501` | `(0, 0)` | `(+0.057, +0.112)` | `58.2` |
| `spice_dem_cal_grad_vs_lambert_grad` | `5798` | `+0.31201` | `+0.31201` | `(0, 0)` | `(+0.063, +0.084)` | `48.5` |

### Orientation sanity checks (`spice_dem_cal_vs_lambert`)

| Orientation | Zero corr | Best corr | Best `(dy, dx)` |
| --- | ---: | ---: | :---: |
| `unrotated` | `+0.29840` | `+0.29840` | `(0, 0)` |
| `flip_y` | `+0.06448` | `+0.14589` | `(-8, +2)` |
| `flip_x` | `-0.04934` | `-0.02621` | `(+8, -8)` |
| `rot90_ccw` | `-0.02224` | `+0.02836` | `(-8, -5)` |
| `rot90_cw` | `-0.13844` | `+0.07138` | `(-8, +8)` |

## 5. Diagnostic findings

- **Multi-kilometer unwarped drift collapses to zero integer shift:**
  Projecting T01 with 8-kernel SPICE/DEM geometry and applying `ctxcal.txt`
  flat-field calibration eliminates the `~3.5-4.3` km bounding-box skew
  residual, centering peak correlation at `(dy=0, dx=0)` across full
  Lambertian (`118.4` m sub-pixel), `11 x 11` high-pass Lambertian
  (`135.8` m), and Lambertian gradient magnitude (`48.5` m, roughly one
  tenth of a single `463` m MOLA pixel).
- **Unflattened lens vignetting biases uncalibrated correlation:**
  Raw/dark-subtracted CTX retains a `~25%` center-bright optical vignetting
  dome (`458.98` center vs. `362.64-366.90` outer thirds), which inflates
  raw Lambertian correlation (`+0.44854`) while pulling the peak `~1.02` km
  off zero (`dy=-2, dx=-1`). Dividing by `ctxflat.txt` flattens the
  cross-track profile within `~0.8%` (`394.04-397.19`), pulls the Lambertian
  peak straight to `(0, 0)` (`118.4` m), and improves every local-contrast
  metric (`HP`: `+0.20802 -> +0.22023`; `grad`: `+0.28501 -> +0.31201`).
- **3D MOLA terrain parallax is measurable directly in the pixels:**
  Comparing calibrated Lambertian correlation under MOLA-DEM projection vs.
  smooth-ellipsoid projection shifts the peak from `(+1, +1)` (`646.0` m)
  to `(0, 0)` (`118.4` m) and raises zero-shift correlation (`+0.28575 ->
  +0.29840`).

## 6. Status flags and scientific limitations

Verified within this software/numerical layer:

- `spice_dem_lattice_evaluated`: `true`
- `spline_validation_within_tolerance`: `true`
- `ctxcal_radiometry_applied`: `true`
- `vignetting_bias_quantified`: `true`
- `spice_dem_zero_shift_peak_achieved`: `true`

Remaining explicitly `false`:

- `ctx_mola_alignment_verified`: `false`
- `native_ctx_pixel_registration_verified`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- Alignment is evaluated at the `463` m/px MOLA MEG128 scale (roughly
  `82.4x` coarser than CTX's `~5.6` m/px native scale); sub-MOLA-pixel
  (`48-136` m) consistency does not certify native `5.6` m CTX pixel
  registration or sub-pixel absolute cartographic accuracy.
- Real Martian surface albedo variations (dark basalt sand vs. bright dust)
  cap global Lambertian correlation around `+0.30-0.31` even at zero shift.
- SPICE/DEM lattice points use `abcorr="NONE"`; prior Commit 34 audits
  bounded `NONE` vs. `LT+S` terrain-intercept differences to `<= 0.07` m on
  T01 corners.
- Independent USGS ISIS `campt` / `ctxcal` / `cam2map` parity remains
  unverified.
- Offline regression tests run deterministically on synthetic terrain and
  injectable stubs; authentic 8-kernel + EDR + MOLA execution runs locally
  via CLI and is excluded from CI dependencies.