# Multi-Scene, Multi-Tile & Multi-Mode MRO CTX SPICE/DEM Alignment Audit

**Module:** `src/pipeline/mro_spice_ctx_multiscene_alignment_audit.py`
**Regression Suite:** `tests/test_mro_spice_ctx_multiscene_alignment_audit.py` (100% offline synthetic)
**Read-Only API Endpoint:** `GET /api/v1/audits/ctx_multiscene_alignment`
**Scope:** `4` verified `MROX_0005` observations across `2` MOLA MEG128 tiles (`megr44n000hb.img`, `megr44n090hb.img`) and `3` CTX detector readout modes

---

## 1. Objective

Validate whether SPICE/DEM-projected and `ctxcal.txt`-calibrated sub-MOLA-pixel `(0, 0)` alignment generalizes **blind** across:

1. **Multiple MOLA MEG128 longitude quadrants:** `megr44n000hb.img` (`0-44 deg N`, `0-90 deg E`) and `megr44n090hb.img` (`0-44 deg N`, `90-180 deg E`).
2. **Three distinct CTX readout modes:**
   - Standard full-width `SPATIAL_SUMMING=1` (`5,056` samples, `SAMPLE_FIRST_PIXEL=0`, `LABEL_RECORDS=1`)
   - Truncated-width `SPATIAL_SUMMING=1` (`4,096` samples, `SAMPLE_FIRST_PIXEL=0`, no right dark suffix)
   - Windowed `SPATIAL_SUMMING=2` (`1,280` samples, `SAMPLE_FIRST_PIXEL=1248`, `LABEL_RECORDS=2`, `63,488` lines = `762.85 km` strip, zero-filled dark columns `c0..7`)
3. **Diverse Martian topography:** Steep crater rims (`3.14-5.62 km` relief, up to `15.95 deg` off-nadir emission) through nearly flat volcanic plains (`0.116 km` total relief).

---

## 2. Zero-Spline Exact Raycast Architecture

On `T01_000880`'s `239.2 s` (`762.85 km`) arc, along-track spline interpolation introduced `12.10 m` held-out error at `129` knots due to spacecraft attitude variation. Because every column along a single pushbroom CTX line shares the exact same spacecraft position and attitude frame, the module replaces all trajectory/ray splines with:

1. Exact per-block-line `spice.spkpos("MRO", et, "IAU_MARS", "NONE", "MARS")` and `spice.pxform("MRO_CTX", "IAU_MARS", et)` (`0.13 s` for `3,968` block lines),
2. Exact IK optical rays per block column under verified full-line `ConvA` mapping (`detector_sample = ((sfp - 16 if sfp > 0 else 0) + summing * col + 0.5 * (summing - 1)) - 37.0`) and `summing * exposure_ms` timing,
3. Exact analytic triaxial ellipsoid intersection and vectorized 34-iteration first-crossing bisection against the target MOLA MEG128 tile (`<= 3.3e-8 m` radial residual).

Independent closure checks against `spice.sincpt` across all `18` interior verification points spanning the `4` scenes agree to **`<= 1.643e-9 m` (`1.64 nm`)**.

---

## 3. Authentic Local 4-Scene Results (`MROX_0005` + 8 SPICE Kernels + 2 MOLA Tiles)

All four raw EDR files and both MOLA tiles passed exact byte-size, SHA-256, and embedded PDS3 `uint32` `CHECKSUM` checks (`T01_000883`: `0x9FD7A4D6`; `T01_000885`: `0x97939502`; `T01_000867_2005`: `0x79843CF6`; `T01_000880`: `0x934C7A3C`).

| Scene (`MROX_0005`) | Tile & Relief | Mode (`L x S`, `sum`, `sfp`) | `sincpt` Max Err | Cal. Lambert `(dy, dx)` | Cal. High-Pass `(dy, dx)` | Cal. Gradient `(dy, dx)` |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| **`T01_000883`** *(Nili Fossae, `8.32 deg` Em)* | `megr44n000hb` (`1.59 km`) | `7168x5056`, `sum=1`, `sfp=0` | `0.21 nm` | **`+0.2995` `(0,0)`** (`93.7 m`) | **`+0.2263` `(0,0)`** (`113.5 m`) | **`+0.3183` `(0,0)`** (`39.6 m`) |
| **`T01_000885`** *(Henry Crater rim, `15.95 deg` Em)* | `megr44n000hb` (`3.14 km`) | `21504x5056`, `sum=1`, `sfp=0` | `0.41 nm` | **`+0.6995` `(0,0)`** (`155.0 m`) | **`+0.5826` `(0,0)`** (`75.9 m`) | **`+0.5028` `(0,0)`** (`70.5 m`) |
| **`T01_000867_2005`** *(Elysium plains, `0.60 deg` Em)* | `megr44n090hb` (`0.12 km`, flat) | `5120x4096`, `sum=1`, `sfp=0` | `0.42 nm` | `-0.1806` *(albedo-dominated)* | **`+0.2116` `(0,0)`** (`170.2 m`) | **`+0.2088` `(0,0)`** (`40.2 m`) |
| **`T01_000880`** *(N. Cerberus, `763 km`, `0.09 deg` Em)* | `megr44n090hb` (`5.62 km`) | `63488x1280`, `sum=2`, `sfp=1248` | `1.64 nm` | **`+0.4614` `(0,0)`** (`111.3 m`) | **`+0.5579` `(0,0)`** (`98.3 m`) | **`+0.6181` `(0,0)`** (`95.3 m`) |

### Key Conclusions

1. **Multi-tile, multi-mode zero-shift alignment reproduced (`4 / 4` scenes):** Every observation—spanning `2` MOLA tiles, `3` detector widths (`5056`, `4096`, `1280`), `SPATIAL_SUMMING=1` and `2`, and `SAMPLE_FIRST_PIXEL=0` and `1248`—peaks at **`(0, 0)`** on both calibrated high-pass and calibrated gradient magnitude (`39.6-95.3 m` gradient sub-pixel residual on the `463 m/px` MOLA grid), with `unrotated` gradient orientation confirmed on all `4` scenes.
2. **High-relief terrain match (`3 / 3` scenes):** On every scene with `>= 0.25 km` relief (`T01_000883`, `T01_000885`, `T01_000880`), full calibrated Lambertian locks to `(0, 0)` and improves over smooth-ellipsoid projection.
3. **Low-relief physical boundary documented (`T01_000867_2005`):** Over flat volcanic plains (`0.116 km` relief, `0.26 deg` median slope), broad-scale CTX brightness is dominated by surface albedo rather than slope shading (`-0.1806` full Lambertian), whereas local-contrast high-pass (`+0.2116`) and gradient magnitude (`+0.2088`, `40.2 m` sub-pixel) lock cleanly to `(0, 0)`.
4. **Hardware dark-column behavior handled explicitly (`T01_000880`):** All `63,488` lines of `T01_000880` contain zeroed dark reference pixels (`c0..7 == 0`); the pipeline detects this and records `dark_reference_mode = "skipped_zero_filled_dark_columns"` while applying exact `ctxcal.txt` Rules 2-3 flat alignment and `2x` pair averaging.

---

## 4. Explicit Scientific Restraint & Open Limitations

- **MOLA posting limit (`~463 m/px`):** Sub-MOLA-pixel alignment (`40-170 m` residual) does not verify native `~5.6-11.3 m/px` CTX pixel registration (`native_ctx_pixel_registration_verified = false`, `ctx_mola_alignment_verified = false`).
- **Remaining MROX_0005 boundary cases:** Tile-straddling observations (crossing `0 deg` latitude or `90 deg` longitude boundaries) and southern-hemisphere / polar MOLA tiles are not yet tested.
- **External parity & certification:** `historical_calibration_validated`, `isis_execution_verified`, and `scientific_processing_approved` remain strictly `false`.