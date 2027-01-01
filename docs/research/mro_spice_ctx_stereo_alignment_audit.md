# Native-Scale Cross-Orbit MRO CTX Stereo Alignment & Pointing Adjustment Audit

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
3. Whether a strictly held-out **2-DOF rigid `MRO_CTX` camera-frame attitude correction** (pitch + roll fit on strip endpoints only) closes blind interior check patches below `1` native CTX pixel (`< 6.0 m`).

---

## 2. Blind Photogrammetric Elevation Validation

Before staging `megr88n090hb.img`, sweeping uniform radial offsets `dr` relative to the triaxial Mars ellipsoid (`R_ell = 3,379.105 km` at `67.50 deg N`) yielded an East stereo sensitivity of `426.0 m/km` (matching `tan(23.14 deg) = 0.4274` to `0.3%`) and predicted that parallax crosses zero at **`R ~ 3,376.49 km`**. Subsequent staging of authentic `megr88n090hb.img` measured **`3,376.5012 km`** at `(67.50 deg N, 130.30 deg E)` (`11 m` agreement; `532.6 m` total relief across the overlap).

---

## 3. Authentic Local Results (`ctx_stereo_alignment_audit.json`, `8,471 B`)

| Stage / Projection | Posting & Scope | Zero-Shift `r` | Peak `r` | Offset `(dN, dE)` | Radial Residual |
| --- | --- | ---: | ---: | ---: | ---: |
| **1. SPICE/Ellipsoid (no DEM)** | `48.0 m/px`, full overlap (`744,402` cells) | `+0.0080` | `+0.5656` | `(-70.12 m, -1,113.45 m)` | **`1,115.65 m`** (`185.94` CTX px) |
| **2. SPICE/MOLA DEM (`megr88n090hb`)** | `48.0 m/px`, full overlap (`740,302` cells) | `+0.7609` | `+0.7609` | `(-3.58 m, -6.06 m)` | **`7.04 m`** (`1.17` CTX px) |
| **3. Raw SPICE/MOLA DEM (unadjusted)** | `8.0 m/px`, `1x1` native, 5 patches | `+0.01-0.09` | `+0.5481` (med) | `(-4.76 +- 3.26 m, -23.56 +- 2.22 m)` | **`24.36 m`** (`4.06` CTX px) |
| **4. Post-2-DOF Rigid Attitude BA (held-out)** | `8.0 m/px`, `1x1` native, 3 blind interior patches | **`+0.4851`** (med) | **`+0.4851`** (med) | **`(-0.83 +- 2.03 m, -2.31 +- 1.87 m)`** | **`3.30 m` med / `5.24 m` max** (`0.55` / `0.87` CTX px) |

### Scale-Invariance & Aberration Verification (Center Patch, `1x1` Native Pixels)

Across a `6x` change in grid posting on the identical `4.1 x 4.1 km` Center patch, the unadjusted residual remained invariant within `1.4 m`:
- `48.0 m/px` (`NONE`): `25.3 m` (`peak_r = +0.6494`)
- `24.0 m/px` (`NONE`): `24.7 m` (`peak_r = +0.7401`)
- `12.0 m/px` (`NONE`): `23.9 m` (`peak_r = +0.5421`)
- `8.0 m/px` (`NONE`): `24.5 m` (`peak_r = +0.5447`)
- `12.0 m/px` (`LT+S`): `22.2 m` (`peak_r = +0.4638`)

---

## 4. Held-Out 2-DOF Rigid Pointing Bundle Adjustment

Fitting a rigid 2-DOF camera-frame attitude correction (`rx` pitch + `ry` roll) on Orbit `881` (holding nadir Orbit `894` fixed) using **only the 2 endpoint control patches** (`south` at `67.12 deg N`, `north` at `67.88 deg N`) yielded:

- **Solved attitude offset:** `rx_pitch = -12.64 arcsec`, `ry_roll = +1.59 arcsec` (consistent with expected raw MRO reconstructed CK pointing uncertainty).
- **Blind held-out interior closure (`mid_south`, `center`, `mid_north`):**
  - `min / median / max` radial residual: **`1.58 m` / `3.30 m` (`0.55` CTX px) / `5.24 m` (`0.87` CTX px)** -- all 3 held-out patches closed strictly below `1` native CTX pixel (`< 6.0 m`).
  - Relative error reduction: **`86.45%`** from raw unadjusted SPICE/DEM (`24.36 m -> 3.30 m`) and **`99.70%`** total reduction from smooth ellipsoid (`1,115.65 m -> 3.30 m`).
- **Model selection note:** Adding a 3rd boresight-twist (`rz`) degree of freedom from two collinear along-track control points proved weakly conditioned (`+208.4 arcsec`) and degraded worst-case held-out error (`5.27 m -> 5.53 m`); 2-DOF pitch+roll is physically well-conditioned and preferred.

---

## 5. Scientific Interpretation & Locked Restraint Flags

1. **Both terrain parallax and cross-orbit pointing error are now quantitatively separated:** MOLA DEM raycasting removes `97.82%` of ellipsoid stereo parallax (`1,115.65 m -> 24.36 m`), and a single 2-DOF rigid attitude offset removes `86.45%` of the remaining cross-orbit pointing bias (`24.36 m -> 3.30 m` blind held-out median).
2. **Explicit restraint enforced:** Because this bundle adjustment is relative (Orbit `881` tied to nadir Orbit `894` on one stereo pair) and external USGS ISIS parity plus absolute geodetic control remain open, the audit preserves:
   - `stereo_parallax_collapse_observed = true`
   - `native_scale_cross_orbit_subpixel_closed = false` *(raw unadjusted SPK/CK)*
   - `bundle_adjustment_applied = true`
   - `bundle_adjusted_held_out_subpixel_closed = true` *(relative 2-DOF held-out `< 6 m`)*
   - `ctx_mola_alignment_verified = false`
   - `scientific_processing_approved = false`
