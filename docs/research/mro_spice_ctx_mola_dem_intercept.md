# MRO CTX 3D Ray Intersection Against MOLA MEG128 Planetary Radius DEM

## 1. Research objective

Document the 8-kernel SPICE 3D ray-vs-terrain intersection audit for
product `T01_000883_2006_XI_20N281W` against the locally staged Mars
Global Surveyor MOLA MEGDR 128 pixels/degree planetary-radius grid
(`MEGR44N000HB`, `0-90` deg E by `0-44` deg N).

Using planetary radius (`megr44n000hb.img`, measured radially from Mars's
center of mass in the IAU2000 body-fixed planetocentric frame) rather
than areoid-referenced topography (`megt*`) enables direct 3D ray-surface
intersection in `IAU_MARS` (`499`) without introducing an unmodeled
areoid-vs-ellipsoid datum offset. For `("modeled_center", "NONE")` and
`("modeled_center", "LT+S")`, the module evaluates scene center
(`line=3583`, `science_index=2499`) and all four scene corners:

- Finds the first crossing of each 3D `IAU_MARS` ray with the bilinearly
  interpolated MOLA radius surface via bracketed bisection to
  sub-millimeter radial closure (`<= 1e-6` m).
- Quantifies local terrain elevation relative to the `pck00008.tpc`
  triaxial ellipsoid and the resulting off-nadir horizontal parallax
  shift (`ellipsoid -> DEM`).
- Compares both the smooth-ellipsoid and MOLA-DEM footprints against the
  archived ODE `c0a` footprint (center/corner chords and polygon IoU).
- Evaluates `CENTER` (`abcorr="NONE"`) emission, incidence, and phase
  angles against both the smooth ellipsoid normal and the local MOLA DEM
  surface normal derived by central differences of $R(\phi, \lambda)$.

## 2. MOLA MEG128, kernel, and solver parameters

- CTX product: `T01_000883_2006_XI_20N281W` (`MRO_CTX` / `J2000` / `IAU_MARS` `10014`, observer `499` `MARS`)
- MOLA DEM product: `MEGR44N000HB` (`urn:nasa:pds:mgs_mola_topography_derived:data_meg128:megr44n000hb`)
  - `megr44n000hb.img`: `129761280` bytes, local SHA-256 `b180ccf90aa8dd76f1fcadbcc53f8269250b488fab150160c7e3b0dc047ce3da`
  - `megr44n000hb.xml`: `15222` bytes, local SHA-256 `554e9919edcbdc4e54ff5f42742b5e90f8be7a4c6ab46211babe1dcfe43744d4`
  - `megr44n000hb.lbl`: `4575` bytes, local SHA-256 `3c8cc46bb0ee3e9ca9509ac465689fe5904b7210f24e625e0275c76fbbbaa79d`
  - Raster geometry: `5632` lines x `11520` samples, `SignedMSB2` (`>i2`), `128.0` px/deg (`0.0078125` deg, ~463 m/px at equator), `OFFSET = 3396000.0` m, `SCALING_FACTOR = 1.0`, `R_km = (3396000 + DN) / 1000`, pixel-center registration `row = (44.0 - lat) * 128 - 0.5`, `col = lon * 128 - 0.5`
- SPICE kernels (`8`): Commit 31 verified local kernel set (`mar063.bsp`, `pck00008.tpc`, plus Commit 28's 6 kernels)
- Archived ODE reference (`artifacts/ctx_ode/`): Commit 32 pinned ZIP (`26442` bytes) and KML (`3343` bytes); `c0a` center `(78.4995, 20.3883)`, `c0a.dbf` angles `Em = 8.32` deg, `In = 46.65` deg, `Ph = 54.53` deg
- Solver parameters:
  - Slant-range scan bracket: `s_ellip +/- 30.0` km (`241` steps, taking first exterior-to-interior sign crossing)
  - Bisection limit: `80` iterations; radial root tolerance `DEM_RADIAL_RESIDUAL_TOLERANCE_M = 1e-6` m; parallax sanity cap `5000.0` m
  - For `LT+S`, `fixed_ellipsoid_trgepc_approximation = true` (ray propagated from the ellipsoid `sincpt()` target epoch without re-iterating the `~3-7` microsecond differential light-time across the `~0.8-2.0` km elevation delta)

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_mola_dem_intercept.py`
  - `CTXMolaDemInterceptAuditError`
  - `MolaMeg128RadiusGrid` (context-managed `>i2` memmap or in-memory test array, bilinear `radius_km`, central-difference `surface_normal_iau`, `bbox_radius_stats_km`)
  - `_ellipsoid_radius_km`, `_angle_between_unit_deg`, `_intersect_ray_with_dem`
  - `CTXMolaDemIntersector`
  - `audit_ctx_mola_dem_intercept`
- Offline regression suite: `tests/test_mro_spice_ctx_mola_dem_intercept.py` (`4` tests)

## 4. Authentic local T01 MOLA MEG128 results

### Summary metrics

- T01 MOLA radius window (`102 x 78` px): `min = 3391.564` km, `median = 3392.534` km, `max = 3393.114` km
- `max_dem_radial_residual_m`: `9.094947017729282e-10` m (`< 1` nm across all 10 intercepts; `34-37` bisection iterations)
- `modeled_center`, `NONE`:
  - `elevation_vs_ellipsoid_range_m`: `[-1973.831, -807.199]` m
  - `ellipsoid_to_dem_shift_range_m`: `[105.457, 280.363]` m
  - Polygon IoU vs. archived ODE `c0a`: `0.982645` (ellipsoid) -> `0.981236` (MOLA DEM); DEM planar area `0.365556` sq deg (archived `0.369312` sq deg)
- `modeled_center`, `LT+S` (`fixed_ellipsoid_trgepc_approximation = true`):
  - `elevation_vs_ellipsoid_range_m`: `[-1973.748, -807.314]` m
  - `ellipsoid_to_dem_shift_range_m`: `[105.453, 280.431]` m
  - Polygon IoU vs. archived ODE `c0a`: `0.982497` (ellipsoid) -> `0.981089` (MOLA DEM); DEM planar area `0.365556` sq deg

### Scene center and corners (`modeled_center`, `NONE`)

| Point | Line, Sci | Elev vs. ellip (m) | `d_slant` (m) | Ellip -> DEM (m) | `dlon`, `dlat` (deg) | Ellip -> ODE (m) | DEM -> ODE (m) | DEM `(lon, lat)` (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `CENTER` | `3583, 2499` | `-1279.81` | `+1293.37` | `187.67` | `-0.00334, -0.00051` | `92.13` | `126.87` | `(78.49763, 20.38707)` |
| `L7167_S4999` | `7167, 4999` | `-1144.28` | `+1149.05` | `105.46` | `-0.00187, -0.00032` | `334.85` | `440.26` | `(78.70215, 20.77354)` |
| `L0_S4999` | `0, 4999` | `-1973.83` | `+1982.12` | `182.48` | `-0.00323, -0.00055` | `182.21` | `356.43` | `(78.79408, 20.05869)` |
| `L0_S0` | `0, 0` | `-1388.72` | `+1416.57` | `280.36` | `-0.00498, -0.00072` | `371.79` | `137.45` | `(78.29161, 19.99984)` |
| `L7167_S0` | `7167, 0` | `-807.20` | `+823.34` | `162.72` | `-0.00290, -0.00042` | `11.56` | `161.17` | `(78.19716, 20.71460)` |

Under `("modeled_center", "LT+S")`, `CENTER` lands at `(78.49764, 20.38701)` (`elev = -1279.81` m, `Ellip -> DEM = 187.67` m, `ODE: 94.01 m -> 128.43 m`), with corner shifts matching `NONE` within `<= 0.07` m.

### Center illumination angles (`modeled_center`, `NONE`)

Local MOLA DEM surface slope at the center intercept: **`1.5851` deg**.

| Surface normal | Emission (deg) | `d_Em` vs. DBF | Incidence (deg) | `d_In` vs. DBF | Phase (deg) | `d_Ph` vs. DBF |
| --- | --- | --- | --- | --- | --- | --- |
| Smooth ellipsoid normal at DEM point | `8.3105` | `-0.0095` | `46.6437` | `-0.0063` | `54.5211` | `-0.0089` |
| Local MOLA DEM slope normal | `9.5684` | `+1.2484` | `45.8765` | `-0.7735` | `54.5211` | `-0.0089` |

## 5. Diagnostic findings

- **Topographic parallax matches off-nadir geometry:** T01 sits `~0.81-1.97` km below the `pck00008.tpc` triaxial ellipsoid. Under T01's `5.23-11.38` deg off-nadir viewing angles, intersecting MOLA shifts every ground intercept westward/southward by `105.5-280.4` m, matching $\Delta h \tan(\text{Em})$ to within `~1` m (e.g., at `L0_S0`, `1388.7 m * tan(11.38 deg) = 279.5 m` vs. measured `280.4` m).
- **Archived ODE `c0a` was not generated via MOLA MEG128 ray intersection:** On the smooth ellipsoid (`NONE`), scene center sits `+0.00147` deg east of ODE `c0a` (`92.13` m). Dropping `-1279.81` m onto MOLA shifts center `-0.00334` deg westward, overshooting ODE `c0a` on the west side (`126.87` m) and lowering polygon IoU slightly (`0.982645 -> 0.981236`). Corner residuals improve only at `L0_S0` (`371.79 -> 137.45` m) while widening on the other three corners (where `c0a` longitudes are quantized to `0.01` deg).
- **Archived `c0a.dbf` illumination angles use a smooth reference normal:** Evaluating illumination at the DEM intercept with the smooth ellipsoid normal changes `Em` by only `+0.0032` deg (`8.3073 -> 8.3105` deg), whereas using the local `1.5851` deg MOLA slope normal shifts `Em` by `+1.258` deg (`9.5684` deg) and `In` by `-0.767` deg (`45.8765` deg).

## 6. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `archived_ode_footprint_fingerprints_verified`: `true`
- `mola_meg128_local_fingerprints_verified`: `true`
- `mola_meg128_radius_grid_loaded`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `mars_body_center_499_resolved`: `true`
- `triaxial_ellipsoid_intersection_completed`: `true`
- `dem_terrain_intersection_completed`: `true`
- `dem_vs_ellipsoid_parallax_quantified`: `true`
- `dem_local_slope_illumination_audited`: `true`

Remaining explicitly `false`:

- `ctx_mola_alignment_verified`: `false`
- `independent_nasa_mola_checksum_verified`: `false`
- `archived_footprint_parity_verified`: `false`
- `archived_illumination_parity_verified`: `false`
- `archived_ga_variant_planetographic_verified`: `false`
- `archived_derivation_method_verified`: `false`
- `de421_planetary_ephemeris_compared`: `false`
- `independent_nasa_spk_checksum_verified`: `false`
- `independent_nasa_pck_checksum_verified`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- MOLA MEG128 has `1/128` deg (~463 m/px) posting with inter-track interpolation across gaps up to `12` km (per `megr44n000hb.lbl`); sub-463 m crater rims, scarps, and slopes are unresolved.
- Neither `megr44n000hb.xml` nor `megr44n000hb.lbl` publishes an upstream MD5/SHA-256 digest; local SHA-256 fingerprints verify local integrity only.
- `LT+S` DEM intersections reuse the ellipsoid `sincpt()` target epoch (`trgepc`) without re-iterating differential light-time across the `~0.8-2.0` km elevation delta.
- Computing DEM ray intercepts does not verify pixel-level CTX-to-MOLA image registration (`ctx_mola_alignment_verified`), `de421.bsp` planetary ephemeris parity, or USGS ISIS `campt` parity.
- Offline tests exercise `audit_ctx_mola_dem_intercept` with a synthetic sloped grid and fake SPICE API; authentic 8-kernel + `megr44n000hb.img` execution ran locally via CLI and does not run inside CI.