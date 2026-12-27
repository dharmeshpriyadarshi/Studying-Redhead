# MRO CTX Solar Illumination, Seasonal Longitude, and DBF Angle Audit

## 1. Research objective

Document the 8-kernel SPICE solar illumination (`ilumin`), Mars seasonal
solar longitude (`lspcn`), and detector-layout provenance audit for
product `T01_000883_2006_XI_20N281W`.

Building on Commits 31 and 32, this layer uses the solar ephemeris
segment already carried in `mar063.bsp` (`SUN` relative to Solar System
Barycenter `0`, bridged to Mars body center `499`) to evaluate scene-
center (`line=3583`, `science_index=2499`) emission, incidence, phase,
and solar longitude (`L_s`) against the locally archived `c0a.dbf`
attributes (`EmAngle`, `InAngle`, `PhAngle`, `SolLong`) across seven
`(timing_convention, abcorr)` configurations:

- `("modeled_center", "NONE")`
- `("modeled_center", "LT")`
- `("modeled_center", "LT+S")`
- `("modeled_center", "CN")`
- `("modeled_center", "CN+S")`
- `("nominal", "NONE")`
- `("nominal", "LT+S")`

In addition, every geometric (`abcorr="NONE"`) point is cross-checked
against an independent analytic triaxial-ellipsoid vector calculation
using `spkpos("SUN", et, "IAU_MARS", "NONE", "499")`, `sincpt()` vs.
`ilumin()` `trgepc` and `srfvec` consistency is verified with mode-aware
tolerances, corner illumination ranges are audited across all four scene
corners (`modeled_center`, `NONE`), and the CTX detector row layout
(`5056` stored samples vs. `5000` modeled science samples) is recorded.

## 2. Observation, detector layout, kernel, and tolerance parameters

- Product: `T01_000883_2006_XI_20N281W`
- Source / inertial / Mars-fixed frames: `MRO_CTX` / `J2000` / `IAU_MARS` (`10014`)
- Observer body: `499` (`MARS`); illumination source: `SUN`; surface method: `ELLIPSOID` (`pck00008.tpc`, `[3396.19, 3396.19, 3376.2]` km)
- Detector layout (`mro_spice_ctx_optics`):
  - `stored_samples`: `5056`
  - `detector_samples`: `5000`
  - `science_samples_modeled`: `5000`
  - `extra_stored_columns`: `56`
  - `sampling_factor`: `1`
  - `sample_first_pixel`: `0`
  - `detector_lines`: `1`
- Archived `c0a.dbf` reference angles (`t01_000883_2006_xi_20n281w_img.zip`, `26442` bytes, local SHA-256 `c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda`; `.kml`, `3343` bytes, local SHA-256 `cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862`):
  - `EmAngle`: `8.32` deg
  - `InAngle`: `46.65` deg
  - `PhAngle`: `54.53` deg
  - `SolLong` (`L_s`): `115.71` deg
- Kernels (`8`): Commit 31 verified local kernel set (`mar063.bsp`, `74976256` bytes, local SHA-256 `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1`; `pck00008.tpc`, `112892` bytes, local SHA-256 `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b`; plus Commit 28's 6 kernels)
- Validation tolerances enforced by `CTXIlluminationAuditor`:
  - `ANALYTIC_ANGLE_TOLERANCE_DEG`: `1e-6` deg (`abcorr="NONE"`)
  - `SINCPT_ILUMIN_TRGEPC_TOLERANCE_S`: `1e-6` s
  - `SINCPT_ILUMIN_SRFVEC_TOLERANCE_BY_MODE_M`: `NONE: 1e-6` m, `CN: 1e-3` m, `CN+S: 1e-3` m, `LT: 5e-2` m, `LT+S: 5e-2` m
  - DBF angle sanity bounds: `MAX_EMISSION_DIFF_DEG = 0.5`, `MAX_INCIDENCE_DIFF_DEG = 0.5`, `MAX_PHASE_DIFF_DEG = 0.5`, `MAX_SOL_LONG_DIFF_DEG = 0.1`

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_illumination_audit.py`
  - `CTXIlluminationAuditError`
  - `_validated_scalar_float`, `_validated_angle_deg`, `_validated_ilumin`, `_validated_sun_position`
  - `_analytic_illumination_deg`, `_wrap_diff_deg_180`
  - `CTXIlluminationAuditor`
  - `audit_ctx_illumination`
- Offline regression suite: `tests/test_mro_spice_ctx_illumination_audit.py` (`4` tests)

## 4. Sampled T01 illumination and seasonal longitude results

### Summary metrics

- `max_analytic_vs_ilumin_angle_diff_deg`: `8.970602038971265e-14`
- `max_sincpt_vs_ilumin_trgepc_diff_s`: `0.0`
- `max_sincpt_vs_ilumin_srfvec_diff_m`: `0.01342830719453168` (`modeled_center`, `LT`)
- `corner_angle_ranges_none_deg`:
  - `emission`: `[5.228163670225979, 11.379427763042584]`
  - `incidence`: `[46.32838151615096, 46.96308939390181]`
  - `phase`: `[51.7228510921789, 57.31112618924074]`

### Scene-center (`line=3583`, `science_index=2499`) vs. archived `c0a.dbf`

| Timing convention | `abcorr` | Em (deg) | `d_Em` (deg) | In (deg) | `d_In` (deg) | Ph (deg) | `d_Ph` (deg) | `L_s` (deg) | `d_Ls` (deg) | `sincpt` vs `ilumin` `srfvec` (m) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `modeled_center` | `NONE` | `8.307306` | `-0.012694` | `46.646624` | `-0.003376` | `54.521069` | `-0.008931` | `115.710711` | `+0.000711` | `0.0` |
| `modeled_center` | `LT` | `8.307467` | `-0.012533` | `46.646407` | `-0.003593` | `54.521069` | `-0.008931` | `115.710709` | `+0.000709` | `0.013428` |
| `modeled_center` | `LT+S` | `8.307309` | `-0.012691` | `46.650695` | `+0.000695` | `54.525031` | `-0.004969` | `115.706387` | `-0.003613` | `0.013420` |
| `modeled_center` | `CN` | `8.307468` | `-0.012532` | `46.646407` | `-0.003593` | `54.521071` | `-0.008929` | `115.710709` | `+0.000709` | `9.039e-06` |
| `modeled_center` | `CN+S` | `8.307310` | `-0.012690` | `46.650695` | `+0.000695` | `54.525033` | `-0.004967` | `115.706387` | `-0.003613` | `1.257e-05` |
| `nominal` | `NONE` | `8.307307` | `-0.012693` | `46.646637` | `-0.003363` | `54.521081` | `-0.008919` | `115.710711` | `+0.000711` | `0.0` |
| `nominal` | `LT+S` | `8.307310` | `-0.012690` | `46.650708` | `+0.000708` | `54.525044` | `-0.004956` | `115.706387` | `-0.003613` | `0.013406` |

Sun-to-Mars center distance (`abcorr="NONE"`): `242036412.4009861` km (`modeled_center`) and `242036412.40247962` km (`nominal`).

### Four scene corners (`modeled_center`, `NONE`)

| Corner | Line | Science idx | Em (deg) | In (deg) | Ph (deg) | `L_s` (deg) | Sun dist (km) | Max analytic err (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `L0_S0` | `0` | `0` | `11.379428` | `46.516893` | `57.311126` | `115.710675` | `242036423.104` | `1.954e-14` |
| `L0_S4999` | `0` | `4999` | `5.244543` | `46.963089` | `51.904659` | `115.710675` | `242036423.104` | `4.086e-14` |
| `L7167_S4999` | `7167` | `4999` | `5.228164` | `46.777161` | `51.722851` | `115.710747` | `242036401.695` | `8.971e-14` |
| `L7167_S0` | `7167` | `0` | `11.363867` | `46.328382` | `57.146747` | `115.710747` | `242036401.695` | `4.974e-14` |

## 5. Diagnostic findings

- **Mode-dependent `sincpt` vs. `ilumin` `srfvec` behavior:** `trgepc` matches to `0.0` s across all modes and corners. For `srfvec`, `NONE` matches to `0.0` m and converged Newtonian light-time (`CN`, `CN+S`) matches within `9.04–12.57` micrometers, whereas single-iteration `LT` and `LT+S` show a `~1.34` cm (`0.013406–0.013428` m) discrepancy due to single-pass light-time initialization differences between `sincpt` and `ilumin`. Mode-aware tolerances preserve micrometer/millimeter rigor on `NONE` and `CN`/`CN+S` without masking real divergences.
- **Strong agreement with all four `c0a.dbf` angles:** Across all seven configurations, emission, incidence, phase, and `L_s` stay within `0.0127` deg, `0.0036` deg, `0.0089` deg, and `0.0036` deg respectively of the `0.01` deg-reported DBF values. Enabling stellar aberration (`LT+S`, `CN+S`) brings incidence (`+0.0007` deg) and phase (`-0.0050` deg) closer to the archived values while shifting `L_s` slightly (`-0.0036` deg vs. `+0.0007` deg).
- **Persistent `~0.0127` deg emission offset:** `all_within_0p005_deg` is `false` for all seven configurations because the emission residual (`-0.0125` to `-0.0127` deg) exceeds half a `0.01` deg rounding step; it likely reflects differences between the 2007 index-table ephemeris/pointing/terrain model and the current 8-kernel triaxial ellipsoid solution.
- **Detector width accounting:** `optical_model.layout` records `stored_samples = 5056` and `detector_samples = 5000` (`extra_stored_columns = 56`), confirming why our SPICE pipeline models `5000` active detector columns rather than the `5056` `LINE_SAMPLES` reported in the attached PDS3 label.

## 6. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `archived_ode_footprint_fingerprints_verified`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `mars_body_center_499_resolved`: `true`
- `triaxial_ellipsoid_intersection_completed`: `true`
- `solar_ephemeris_sun_to_mars_resolved`: `true`
- `center_illumination_audit_completed`: `true`
- `analytic_vs_ilumin_closure_verified`: `true`
- `archived_dbf_angles_compared`: `true`

Remaining explicitly `false`:

- `archived_illumination_parity_verified`: `false`
- `archived_footprint_parity_verified`: `false`
- `archived_ga_variant_planetographic_verified`: `false`
- `archived_derivation_method_verified`: `false`
- `de421_planetary_ephemeris_compared`: `false`
- `independent_nasa_spk_checksum_verified`: `false`
- `independent_nasa_pck_checksum_verified`: `false`
- `dem_terrain_intersection_completed`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- Illumination and emission angles are computed against the smooth `pck00008.tpc` triaxial ellipsoid normal without MOLA/HRSC DEM surface slope, elevation, or terrain shadowing.
- Solar and Mars positions come solely from `mar063.bsp`; `de421.bsp` has not yet been compared for planetary ephemeris parity.
- Agreement within `<= 0.0127` deg against `c0a.dbf` does not verify exact parity with the 2007 `PDS Archive Index Table` derivation or replace USGS ISIS `campt` validation.
- Local SHA-256 digests for `mar063.bsp`, `pck00008.tpc`, and the archived ODE ZIP/KML files are local fingerprints rather than independently certified upstream checksums.
- Offline tests exercise `audit_ctx_illumination` with a synthetic polar-orbit fake SPICE API; authentic 8-kernel execution ran locally via CLI and does not run inside CI.