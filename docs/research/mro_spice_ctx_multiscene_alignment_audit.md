# Multi-Scene MRO CTX SPICE/DEM & `ctxcal.txt` Alignment Generalization Audit

**Module:** `src/pipeline/mro_spice_ctx_multiscene_alignment_audit.py`
**Regression Suite:** `tests/test_mro_spice_ctx_multiscene_alignment_audit.py` (100% offline synthetic)
**Read-Only API Endpoint:** `GET /api/v1/audits/ctx_multiscene_alignment`
**Volume / DEM Scope:** `MROX_0005` (`2` observations inside local 8-kernel SPICE CK `2006-10-03..09` and MOLA `MEGR44N000HB`)

---

## 1. Objective

Validate whether the sub-MOLA-pixel `(0, 0)` alignment achieved on baseline observation `T01_000883_2006_XI_20N281W` generalizes **blind** (without per-scene parameter tuning) to a second, geometrically steeper, 3x longer `MROX_0005` observation inside local SPICE CK and MOLA MEG128 coverage: `T01_000885_1910_XI_11N335W` (*Henry Crater rim*, `21,504 x 5,056`, `15.95 deg` off-nadir emission, `~3.14 km` relief).

---

## 2. Direct Vectorized Per-Block Ray-to-DEM Formulation

Coarse `(lat_dem, lon_dem)` surface splining (`25 x 9` knots over `129.6 km`) produced up to `55.60 m` held-out interpolation error across Henry Crater rim's steep `3.14 km` parallax transitions. Replacing direct DEM-coordinate splining with:

1. Smooth `CubicSpline` interpolation of spacecraft `origin(line)` and `RectBivariateSpline` interpolation of unit camera rays `ray_u(line, sample)` in `IAU_MARS`, paired with
2. Direct vectorized first-crossing bisection of all `16 x 16` anti-aliased CTX sub-blocks against the MOLA MEG128 planetary-radius DEM (`34` bisection steps, radial residual `<= 3.3e-8 m`),

collapsed mid-cell held-out raycast error to **`1.28 m` max** on `T01_000883` (`mean 0.95 m`, down from `8.96 m`) and **`2.38 m` max** on `T01_000885` (`mean 1.06 m`, down from `55.60 m`)—less than half of one native CTX pixel on both scenes.

---

## 3. Authentic Local 2-Scene Results (`MROX_0005` + 8 SPICE Kernels + `MEGR44N000HB`)

Both raw EDR files passed exact byte-size, SHA-256, and embedded PDS3 `uint32` `CHECKSUM` verification (`T01_000883`: `36,246,464` bytes, `0x9FD7A4D6`; `T01_000885`: `108,729,280` bytes, `0x97939502`).

### Scene Comparison Summary (`dy, dx in [-8, +8]` on `0.463 km/px` MOLA Grid)

| Scene & Mode | Valid Cells | Zero-Shift Corr | Peak Corr | Integer `(dy, dx)` | Sub-Pixel Residual |
| --- | ---: | ---: | ---: | :---: | ---: |
| **`T01_000883` (Nili Fossae, `8.32 deg` Em, `82-288 m` parallax)** | | | | | |
| Unwarped bounding box vs. Lambertian | `8,054` | `+0.31733` | `+0.35657` | `(-8, +4)` | `4,124.0 m` |
| SPICE/DEM raw *(unflattened)* vs. Lambertian | `5,954` | `+0.43851` | `+0.44408` | `(-1, -1)` | `776.6 m` |
| SPICE/Ellipsoid `ctxcal.txt` vs. Lambertian | `5,936` | `+0.28849` | `+0.29671` | `(+1, +1)` | `664.1 m` |
| **SPICE/DEM `ctxcal.txt` vs. Lambertian** | **`5,954`** | **`+0.29955`** | **`+0.29955`** | **`(0, 0)`** | **`93.6 m`** |
| **SPICE/DEM `ctxcal.txt` HP vs. Lambertian HP** | **`5,328`** | **`+0.22696`** | **`+0.22696`** | **`(0, 0)`** | **`113.2 m`** |
| **SPICE/DEM `ctxcal.txt` grad vs. Lambertian grad** | **`5,646`** | **`+0.31877`** | **`+0.31877`** | **`(0, 0)`** | **`40.2 m`** |
| **`T01_000885` (Henry Crater rim, `15.95 deg` Em, `0-660 m` parallax)** | | | | | |
| Unwarped bounding box vs. Lambertian | `28,882` | `+0.29868` | `+0.32027` | `(+8, +1)` | `3,738.5 m` |
| SPICE/DEM raw *(unflattened)* vs. Lambertian | `17,977` | `+0.36941` | `+0.38229` | `(-6, -8)` | `4,734.8 m` |
| SPICE/Ellipsoid `ctxcal.txt` vs. Lambertian | `17,680` | `+0.68078` | `+0.68078` | `(0, 0)` | `16.1 m` |
| **SPICE/DEM `ctxcal.txt` vs. Lambertian** | **`17,977`** | **`+0.69950`** | **`+0.69950`** | **`(0, 0)`** | **`154.9 m`** |
| **SPICE/DEM `ctxcal.txt` HP vs. Lambertian HP** | **`16,622`** | **`+0.58270`** | **`+0.58270`** | **`(0, 0)`** | **`76.0 m`** |
| **SPICE/DEM `ctxcal.txt` grad vs. Lambertian grad** | **`17,305`** | **`+0.50275`** | **`+0.50275`** | **`(0, 0)`** | **`70.4 m`** |

### Key Conclusions

1. **Multi-scene zero-shift generalization confirmed:** Both independent observations collapse `~3.7-4.1 km` unwarped drifts to `(0, 0)` integer shift across all three calibrated comparisons (Lambertian, high-pass, and gradient magnitude), with `unrotated` orientation decisively outperforming all flips and 90-degree rotations.
2. **Flat-fielding is physically essential:** Without `ctxflat.txt`, CTX lens vignetting biases `T01_000885` by `4.73 km` (`(-6, -8)`) and halves Lambertian correlation (`+0.369` vs. `+0.700`).
3. **3D DEM parallax improves terrain match on both scenes:** Replacing the smooth ellipsoid with MOLA MEG128 ray intersection increases zero-shift Lambertian correlation on both `T01_000883` (`+0.2885 -> +0.2996`, eliminating a `(+1, +1)` `664 m` offset) and `T01_000885` (`+0.6808 -> +0.6995`, plus `+0.065` high-pass and `+0.046` gradient gains).

---

## 4. Explicit Scientific Restraint & Open Limitations

- **MOLA posting limit (`~463 m/px`):** Sub-MOLA-pixel alignment (`40-155 m` residual) does not verify native `~5.6-5.9 m/px` CTX pixel registration (`native_ctx_pixel_registration_verified = false`, `ctx_mola_alignment_verified = false`).
- **Limited scene sample:** Only `2` `MROX_0005` observations fall within both the staged Oct 3-9 CK and `MEGR44N000HB`; testing across additional MOLA tiles, solar longitudes, and `SPATIAL_SUMMING=2` observations remains open.
- **External parity & certification:** `historical_calibration_validated`, `isis_execution_verified`, and `scientific_processing_approved` remain strictly `false`.