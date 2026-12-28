# `MROX_0005` `index.tab` vs. 8-Kernel SPICE & ODE Footprint Parity Audit

## 1. Research objective

Compare the official `MROX_0005/index/index.tab` (`43` rows x `51` columns)
against:

1. WUSTL ODE `T01_000883_2006_XI_20N281W` footprint archive
   (`t01_000883_2006_xi_20n281w_img.zip` and `.kml`) via pure-stdlib DBF/XML
   inspection (avoiding `geopandas`/`fiona` compatibility issues).
2. `pck00008.tpc` Mars ellipsoid (`re = 3396.19 km`, `rp = 3376.20 km`,
   `f = 0.0058860076`) planetographic/west-longitude to planetocentric/
   east-longitude conversions, contrasted against `mola_ref` (`3396.00 /
   3376.20 km`) and sphere (`3396.19 / 3396.19 km`).
3. Modeled T01 8-kernel SPICE ellipsoid footprints (`NONE` and `LT+S`), ground
   scale/aspect/skew/azimuths, MRO-relative distances/angles, sub-points,
   solar distance, `L_s`, and `LTST` (`et2lst`).
4. All `43` `MROX_0005` rows using the `SPATIAL_SUMMING`-scaled midpoint
   epoch (`start_time + 0.5 * lines * spatial_summing * line_exposure_duration_s`),
   while also recording unscaled residuals for `SPATIAL_SUMMING > 1`.

## 2. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_index_parity_audit.py`
  - `CTXIndexParityAuditError`
  - `_verify_pinned`, `_read_dbf_bytes`, `_inspect_ode_shapefile_zip`
  - `_parse_all_index_rows`, `_pg_to_pc_deg`, `_pc_to_pg_deg`, `_east_to_west_deg`,
    `_west_to_east_deg`, `_wrap_hour_diff`, `_haversine_m`, `_cw_angle_deg`,
    `_summarize_residuals`
  - `_evaluate_ode_vs_index_conversion`, `_evaluate_t01_footprint_and_orientation`,
    `_evaluate_t01_ancillary_modes`, `_audit_mrox0005_volume`,
    `audit_ctx_index_parity`
- Offline regression suite: `tests/test_mro_spice_ctx_index_parity_audit.py` (`2` tests)

## 3. Authentic local results

### ODE shapefile ZIP & `index.tab` -> KML corner conversion

- All three `.dbf` variants (`_c0a`, `_c180a`, `_ga`) are identical
  (`all_dbfs_identical = true`, `ShpSource = "PDS Archive Index Table"`).
- All three `.shp.xml` files explicitly contain
  `"All latitudes are planetocentric."` (`_c0a`: `-180..180` E, `_c180a`:
  `0..360` E, `_ga`: `0..360` E global). Consequently,
  `archived_ga_variant_planetographic_verified` remains `false`.
- Radii comparison converting `index.tab` `(areographic/pg, W)` corners to ODE
  KML `(pc, E)`:
  - **`pck00008` (`3396.19 / 3376.20 km`)**: `max_abs_dlat = 4.72e-5 deg`,
    **`4/4`** corners exact at 4 decimals (`UL: 20.0016`, `UR: 20.0610`,
    `LL: 20.7152`, `LR: 20.7747`).
  - **`mola_ref` (`3396.00 / 3376.20 km`)**: `max_abs_dlat = 0.002113 deg`,
    `0/4` exact.
  - **`sphere` (`3396.19 / 3396.19 km`)**: `max_abs_dlat = 0.225300 deg`,
    `0/4` exact.
- Center comparison: ODE center `[78.4995, 20.3883]` vs. converted `index.tab`
  center `[78.5, 20.388105]` (`d = [-0.000500, +0.000195] deg`).

### T01 footprint, scale, orientation & `NONE`/`LT`/`LT+S` ancillary check

- `modeled_center NONE` vs. `index.tab` `(pg, W)`:
  - Center: `20.60946, 281.49903` vs. `20.61, 281.50` (`62.3 m`).
  - Corners: `UL 371.9 m`, `UR 183.9 m`, `LL 11.1 m`, `LR 334.8 m`.
  - Dimensions & orientation: `width_5000 = 28.106 km` (idx `28.45`, ratio
    `1.0122`), `px_w = 5.621 m` (idx `5.68`), `height = 42.650 km` (idx `43.05`,
    ratio `1.0094`), `aspect = 1.0585` (idx `1.06`), `skew = 89.970 deg` (idx
    `90.1`), `north_az = 277.114 deg` (idx `277.19`), `sub_solar_az = 199.119
    deg` (idx `199.55`).
- `t01_ancillary_modes` (`NONE` matches `index.tab` to 2 decimals on
  MRO-relative quantities):
  - `SPACECRAFT_ALTITUDE`: `278.451 km` (idx `278.45`)
  - `TARGET_CENTER_DISTANCE`: `3672.175 km` (idx `3672.17`; `LT`/`LT+S` shift
    by `+/- 0.179 km`)
  - `SLANT_DISTANCE`: `281.184 km` (idx `281.18`)
  - `EMISSION_ANGLE`: `8.318 deg` (idx `8.32`)
  - `INCIDENCE_ANGLE`: `46.646 deg` (idx `46.65`)
  - `PHASE_ANGLE`: `54.533 deg` (idx `54.53`)
  - `SOLAR_DISTANCE`: `LT` gives `242034088.59 km` (idx `242034088.6`,
    `-0.014 km`), vs. `NONE` `-4.04 km`.
  - `LOCAL_TIME`: `et2lst = 15.3572 h` vs. idx `15.37 h` (`+0.0128 h`).

### Volume-wide `MROX_0005` check (`43/43` rows, `SPATIAL_SUMMING`-scaled midpoint)

| Metric | Mean | Std | Min | Max | Max abs |
| --- | ---: | ---: | ---: | ---: | ---: |
| `subSC(NEAR POINT, NONE) - idx` (deg) | `-0.00018` | `0.00285` | `-0.00459` | `+0.00456` | `0.00459` |
| `subSC(NEAR POINT, LT) - idx` (deg) | `-0.00012` | `0.00288` | `-0.00449` | `+0.00478` | `0.00478` |
| `subSC(INTERCEPT, NONE) - idx` (deg) | `+0.00104` | `0.01602` | `-0.02712` | `+0.02633` | `0.02712` |
| `subSOL(NEAR POINT, NONE) - idx` (deg) | `-0.24106` | `0.00246` | `-0.24609` | `-0.23625` | `0.24609` |
| `subSOL(INTERCEPT, NONE) - idx` (deg) | `-0.00023` | `0.00247` | `-0.00490` | `+0.00469` | `0.00490` |
| `subSOL(INTERCEPT, LT) - idx` (deg) | `-0.00023` | `0.00247` | `-0.00490` | `+0.00469` | `0.00490` |
| `SOLAR_DISTANCE(ctr, NONE) - idx` (km) | `-4.02496` | `0.13903` | `-4.33271` | `-3.74161` | `4.33271` |
| `SOLAR_DISTANCE(ctr, LT) - idx` (km) | `+0.01741` | `0.12043` | `-0.26306` | `+0.23784` | `0.26306` |
| `SOLAR_DISTANCE(ctr, LT+S) - idx` (km) | `+0.13360` | `0.15401` | `-0.18624` | `+0.44259` | `0.44259` |
| `L_s(NONE) - idx` (deg) | `+0.00449` | `0.00270` | `+0.00021` | `+0.00958` | `0.00958` |
| `L_s(LT+S) - idx` (deg) | `+0.00016` | `0.00270` | `-0.00412` | `+0.00525` | `0.00525` |
| `idx_LT - et2lst` (h) | `+0.00654` | `0.00683` | `-0.02389` | `+0.01528` | `0.02389` |
| `idx_LT - sub_solar_self` (h) | `+0.00673` | `0.00686` | `-0.02400` | `+0.01533` | `0.02400` |

`SPATIAL_SUMMING = 2` diagnostic (`T01_000880_2033_XN_23N199W`, `63488` lines,
`1.884 ms`):

- Unscaled midpoint: `d_subSC = -3.20024 deg`, `d_sol = +85.758 km`.
- `SPATIAL_SUMMING`-scaled midpoint: `d_subSC = -0.00086 deg`,
  `d_sol = +0.207 km` (brings all `43/43` rows inside the rounding envelope).

## 4. Status flags and limitations

Verified within this software/comparison layer:

- `mrox0005_index_fingerprints_verified`: `true`
- `index_vs_ode_corner_conversion_verified`: `true`
- `ode_ga_variant_explicitly_planetocentric_confirmed`: `true`
- `t01_index_parity_comparison_completed`: `true`
- `mrox0005_volume_wide_solar_subpoint_audit_completed`: `true`

Remaining explicitly `false`:

- `archived_ga_variant_planetographic_verified`: `false`
- `archived_footprint_parity_verified`: `false`
- `archived_illumination_parity_verified`: `false`
- `archived_derivation_method_verified`: `false`
- `ctx_mola_alignment_verified`: `false`
- `image_georegistration_verified`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`