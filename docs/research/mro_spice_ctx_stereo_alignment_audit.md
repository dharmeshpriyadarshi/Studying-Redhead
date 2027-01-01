# Native-Scale Cross-Orbit MRO CTX Stereo Alignment Audit

**Module:** `src/pipeline/mro_spice_ctx_stereo_alignment_audit.py`
**Regression Suite:** `tests/test_mro_spice_ctx_stereo_alignment_audit.py` (100% offline synthetic)
**Read-Only API Endpoint:** `GET /api/v1/audits/ctx_stereo_alignment`
**Stereo Pair:** `T01_000881_2477_XI_67N229W` (Orbit `881`, `Em = 23.14 deg`) vs. `T01_000894_2477_XI_67N229W` (Orbit `894`, `Em = 0.09 deg`)
**MOLA Topography Tile:** `megr88n090hb.img` (`44-88 deg N`, `90-180 deg E`, SHA-256 `054b827a...`)

---

## 1. Objective

Break the `463 m/px` MOLA MEG128 ground-posting ceiling by projecting **two independent MRO orbits covering the same Martian ground** (`IoU = 0.8413`, `2,213.8 km^2` over the Phoenix landing-site region in Vastitas Borealis, `66.88-68.11 deg N`, `129.42-131.19 deg E`) onto common metric grids using our zero-spline 8-kernel SPICE + MOLA DEM raycaster and `ctxcal.txt` radiometry.

Because Orbit `881` views the surface at `23.14 deg` off-nadir while Orbit `894` views nadir (`0.09 deg`) under matched solar lighting (`Inc = 54.95 deg` vs. `53.32 deg`, `SolAz = 155.02 deg` vs. `154.27 deg`), this pair directly tests:
1. Whether 3D MOLA DEM ray intersection collapses kilometer-scale cross-orbit stereo terrain parallax.
2. What residual cross-orbit CTX-to-CTX error remains at native `~8 m/px` (`1x1` full-resolution pixels) when using unadjusted NAIF reconstructed SPK/CK kernels.

---

## 2. Blind Photogrammetric Elevation Validation

Before staging `megr88n090hb.img`, sweeping uniform radial offsets `dr` relative to the triaxial Mars ellipsoid (`R_ell = 3,379.105 km` at `67.50 deg N`) yielded an East stereo sensitivity of `426.0 m/km` (matching `tan(23.14 deg) = 0.4274` to `0.3%`) and predicted that parallax crosses zero at **`R ~ 3,376.49 km`**. Subsequent staging of authentic `megr88n090hb.img` measured **`3,376.5012 km`** at `(67.50 deg N, 130.30 deg E)` (`11 m` agreement; `532.6 m` total relief across the overlap).

---

## 3. Authentic Local Results (`ctx_stereo_alignment_audit.json`, `4,912 B`)

| Scale & Projection | Valid Cells | Zero-Shift `r` | Peak `r` | Offset `(dN, dE)` | Radial Residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| `48.0 m/px` (`8x8` blocks) -- **SPICE/Ellipsoid (no DEM)** | `744,402` | `+0.0080` | `+0.5656` | `(-70.12 m, -1,113.45 m)` | **`1,115.65 m`** (`185.94` CTX px) |
| `48.0 m/px` (`8x8` blocks) -- **SPICE/MOLA DEM (`megr88n090hb`)** | `740,302` | **`+0.7609`** | **`+0.7609`** | `(-3.58 m, -6.06 m)` | **`7.04 m`** (`1.17` CTX px) |
| **`8.0 m/px` (`1x1` native CTX, 5 patches) -- SPICE/MOLA DEM** | `100%` fill | `+0.01-0.06` | **`+0.5481`** (med) | **`(-4.76 +- 3.26 m, -23.56 +- 2.22 m)`** | **`24.36 m`** (`4.06` CTX px) |

### Scale-Invariance & Aberration Verification (Center Patch, `1x1` Native Pixels)

Across a `6x` change in grid posting on the identical `4.1 x 4.1 km` Center patch, the measured residual remained invariant within `1.4 m`:
- `48.0 m/px` (`NONE`): `25.3 m` (`peak_r = +0.6494`)
- `24.0 m/px` (`NONE`): `24.7 m` (`peak_r = +0.7401`)
- `12.0 m/px` (`NONE`): `23.9 m` (`peak_r = +0.5421`)
- `8.0 m/px` (`NONE`): `24.5 m` (`peak_r = +0.5447`)
- `12.0 m/px` (`LT+S`): `22.2 m` (`peak_r = +0.4638`)

---

## 4. Scientific Interpretation & Locked Restraint Flags

1. **97.82% stereo parallax collapse confirmed:** Incorporating MOLA MEG128 ray intersection (`4.6e-7 m` bisection closure) collapses the `1,115.65 m` ellipsoid stereo parallax to a tightly uniform `24.36 m` median residual (`21.48-27.92 m`, `+-2.2 m` East dispersion across `45+ km` of overlap).
2. **Unadjusted SPK/CK pointing limit isolated:** The remaining `~24 m` (`~4.1` native CTX px) cross-orbit offset is consistent with unadjusted MRO reconstructed SPK/CK cross-orbit pointing/ephemeris uncertainty (~16 arcsec roll or ~24 m cross-track offset between Orbits `881` and `894`).
3. **Explicit restraint enforced:** Because sub-pixel (`< 6 m`) cross-orbit registration is not achieved without cross-orbit bundle adjustment, the audit explicitly locks:
   - `stereo_parallax_collapse_observed = true`
   - `native_scale_cross_orbit_subpixel_closed = false`
   - `bundle_adjustment_applied = false`
   - `ctx_mola_alignment_verified = false`
   - `scientific_processing_approved = false`
