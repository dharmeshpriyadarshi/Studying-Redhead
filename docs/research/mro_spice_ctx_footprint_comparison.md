# MRO CTX SPICE Ellipsoid vs. Archived ODE Footprint Cross-Comparison Audit

## 1. Research objective

Document the cross-comparison audit between Commit 31's 8-kernel SPICE
triaxial Mars ellipsoid intercepts for product
`T01_000883_2006_XI_20N281W` and the locally archived PDS Geosciences
Orbital Data Explorer (ODE) shapefile ZIP (`c0a` and `ga` variants) and
KML footprint derived from the PDS Archive Index Table.

This layer compares corner bijection, ellipsoid chord residuals,
Mars-2000 spherical great-circle residuals, polygon area and IoU,
center residuals, outward `0.01` deg longitude quantization diagnostics,
the `ga.shp` planetocentric equality anomaly, and center ellipsoid
emission angle versus the archived DBF `EmAngle` attribute across three
configurations:

- `("modeled_center", "NONE")`
- `("modeled_center", "LT+S")`
- `("nominal", "NONE")`

## 2. Archived footprint, kernel, and validation parameters

- Product: `T01_000883_2006_XI_20N281W` (`ODEId = 9031059`)
- Archived shapefile ZIP:
  - Path: `artifacts/ctx_ode/shapefiles/t01_000883_2006_xi_20n281w_img.zip`
  - Bytes: `26442`
  - Local SHA-256 fingerprint: `c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda`
- Archived KML:
  - Path: `artifacts/ctx_ode/kml/t01_000883_2006_xi_20n281w_img.kml`
  - Bytes: `3343`
  - Local SHA-256 fingerprint: `cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862`
- Archived metadata provenance (`c0a.dbf` and `c0a.shp.xml`):
  - `ShpSource`: `PDS Archive Index Table`
  - `CreateDate`: `2007-05-18T01:07:39.000`
  - `c0a.shp.xml` generation timestamp: `2020-01-15T17:14:24.381` (*"All latitudes are planetocentric."*)
  - `UTCstart`: `2006-10-04T07:32:21.079`
  - `UTCend`: `2006-10-04T07:32:34.531`
  - `EmAngle`: `8.32` deg, `InAngle`: `46.65` deg, `PhAngle`: `54.53` deg, `SolLong`: `115.71` deg
  - `c0a.prj` and `ga.prj`: `GEOGCS["GCS_Mars_2000_Sphere",DATUM["D_Mars_2000_Sphere",SPHEROID["Mars_2000_Sphere_IAU_IAG",3396190.0,0.0]],PRIMEM["Reference_Meridian",0.0],UNIT["Degree",0.0174532925199433]]`
  - Archived bounds (`[west, south, east, north]`): `[78.2, 20.0016, 78.8, 20.7747]`
  - Archived center (`[east_lon, lat]`): `[78.4995, 20.3883]`
  - Archived planar area: `0.3693119999999934` sq deg
  - Archived `c0a` vertices (`[east_lon, lat]`): `[78.71, 20.7747]`, `[78.8, 20.061]`, `[78.29, 20.0016]`, `[78.2, 20.7152]`
  - `ga.shp` check: `ga_matches_c0a_numerically = true` (same vertex coordinates as `c0a.shp`, not converted to planetographic latitudes)
- SPICE frame and sample geometry:
  - Source / inertial / Mars-fixed frames: `MRO_CTX` / `J2000` / `IAU_MARS` (`10014`)
  - Observer body: `499` (`MARS`); surface method: `ELLIPSOID` (`pck00008.tpc`, `[3396.19, 3396.19, 3376.2]` km)
  - Mars-2000 reference sphere radius for great-circle residual: `3396.19` km
  - Active SPICE science samples modeled: `5000` (`attached_label_line_samples = 5056`)
  - Kernels (`8`): Commit 31 verified local kernel set (`mar063.bsp`, `74976256` bytes, local SHA-256 `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1`; `pck00008.tpc`, `112892` bytes, local SHA-256 `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b`; plus Commit 28's 6 kernels)
- Sanity tolerances enforced by the comparison auditor:
  - `MAX_CORNER_CHORD_TOLERANCE_M`: `1000.0` m
  - `MAX_CENTER_CHORD_TOLERANCE_M`: `500.0` m
  - `MAX_RELATIVE_AREA_DIFF`: `0.05` (5%)
  - `MAX_EMISSION_ANGLE_DIFF_DEG`: `1.0` deg
  - `CENTER_ATTR_TOLERANCE_DEG`: `1e-6` deg

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_footprint_comparison.py`
  - `CTXFootprintComparisonAuditError`
  - `_verify_local_file`, `_read_zip_member`, `_parse_dbf`, `_dbf_float`
  - `_latlon_to_ellipsoid_xyz`, `_spherical_distance_m`, `_ellipsoid_emission_angle_deg`
  - `_load_archived_footprint`
  - `CTXFootprintComparisonAuditor`
  - `audit_ctx_footprint_comparison`
- Offline regression suite: `tests/test_mro_spice_ctx_footprint_comparison.py` (`4` tests)

## 4. Cross-comparison results across configurations

### Configuration summary metrics

| Timing convention | `abcorr` | SPICE area (sq deg) | Area diff (sq deg) | Relative area diff | Polygon IoU | Max corner chord (m) | Max corner sphere (m) | Center chord (m) | Center sphere (m) | Emission angle diff (deg) | Outward `0.01` deg lon match |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `modeled_center` | `NONE` | `0.36451717045066667` | `-0.004794829549326751` | `0.01298314040520437` | `0.9826445022536661` | `371.7890457443052` | `372.04717470130805` | `92.1348872295557` | `92.20111545537942` | `-0.012694239691949605` | `true` |
| `modeled_center` | `LT+S` | `0.36451696793539745` | `-0.004795032064595972` | `0.012983688763419703` | `0.9824967735065777` | `372.7342024421997` | `372.9929793275428` | `94.0121042473195` | `94.07966497099507` | `-0.01268995343981949` | `true` |
| `nominal` | `NONE` | `0.36451686610853307` | `-0.004795133891460357` | `0.01298396448385225` | `0.9825086202239515` | `372.66303762600177` | `372.92176586414615` | `93.86817878168857` | `93.93563738992339` | `-0.012692824792203794` | `true` |

### Corner-by-corner residuals (`modeled_center`, `NONE` — baseline)

| Archived idx | Archived `(east_lon, lat)` | Matched SPICE corner | SPICE `(east_lon, lat)` | `d_elon` (deg) | `d_lat_pc` (deg) | Chord diff (m) | Sphere diff (m) | Edge / outward `0.01` lon |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `0` | `(78.71, 20.7747)` | `L7167_S4999` | `(78.70402068795565, 20.77386018191026)` | `-0.005979312044345875` | `-0.0008398180897408736` | `334.8472930308947` | `335.09729603769154` | `east` / `78.71` (`true`) |
| `1` | `(78.8, 20.061)` | `L0_S4999` | `(78.79730960545321, 20.05924609111932)` | `-0.002690394546789321` | `-0.001753908880679944` | `182.21219573788892` | `182.33902467475244` | `east` / `78.8` (`true`) |
| `2` | `(78.29, 20.0016)` | `L0_S0` | `(78.2965862880539, 20.000554912886674)` | `0.006586288053895828` | `-0.0010450871133258488` | `371.7890457443052` | `372.04717470130805` | `west` / `78.29` (`true`) |
| `3` | `(78.2, 20.7152)` | `L7167_S0` | `(78.20006606922097, 20.715014890972977)` | `6.606922096352719e-05` | `-0.0001851090270221789` | `11.559075038331954` | `11.567580179757522` | `west` / `78.2` (`true`) |

### Center comparison (`line=3583`, `science_index=2499` vs. archived `[78.4995, 20.3883]`)

| Timing convention | `abcorr` | SPICE `(east_lon, lat)` | `d_elon` (deg) | `d_lat_pc` (deg) | Chord diff (m) | Sphere diff (m) | Ellipsoid emission (deg) | Archived `EmAngle` (deg) | Diff (deg) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `modeled_center` | `NONE` | `(78.50096768039103, 20.38757412846275)` | `0.0014676803910305125` | `-0.0007258715372522317` | `92.1348872295557` | `92.20111545537942` | `8.30730576030805` | `8.32` | `-0.012694239691949605` |
| `modeled_center` | `LT+S` | `(78.50097473959421, 20.38752010456841)` | `0.0014747395942151797` | `-0.0007798954315916262` | `94.0121042473195` | `94.07966497099507` | `8.30731004656018` | `8.32` | `-0.01268995343981949` |
| `nominal` | `NONE` | `(78.50097427495893, 20.387524285108075)` | `0.0014742749589373716` | `-0.0007757148919260715` | `93.86817878168857` | `93.93563738992339` | `8.307307175207796` | `8.32` | `-0.012692824792203794` |

## 5. Diagnostic findings

- **Planetocentric CRS confirmed for archived `c0a` (and `ga` anomaly):** The archived `c0a` corners match our SPICE planetocentric latitudes within `-0.000185` to `-0.001808` deg (~11–107 m), whereas planetographic latitudes diverge by `+0.217` to `+0.225` deg (~13 km). Notably, `ga.shp` stores the exact same vertex coordinates as `c0a.shp` (`ga_matches_c0a_numerically = true`) rather than planetographic latitudes.
- **Outward `0.01` deg longitude quantization:** Across all three configurations, flooring our western-edge longitudes and ceiling our eastern-edge longitudes to `0.01` deg reproduces all four archived corner longitudes exactly (`78.71`, `78.80`, `78.29`, `78.20`). Outward longitude rounding in the archived `PDS Archive Index Table` likely contributes substantially to the longitudinal corner residuals (up to `~373` m) and the `~1.30%` area excess; the wider `LINE_SAMPLES = 5056` label width (versus `5000` active science samples modeled) could also contribute.
- **Systematic negative latitude residual:** All four corners and the center exhibit a consistent negative `SPICE - archived` planetocentric latitude offset (`-0.000185` to `-0.001808` deg across configs), which is substantially larger than either the `LT+S` shift (~2–3 m) or the `nominal` vs. `modeled_center` timing shift (~1.7–3 m). It likely stems from differences between the 2007 index-table ephemeris/pointing/terrain model and the current 8-kernel triaxial ellipsoid solution.
- **Emission-angle agreement:** The computed ellipsoid-normal center emission angle (`8.3073` deg) lies within `-0.0127` deg of the archived DBF `EmAngle` (`8.32` deg) across all three configurations.

## 6. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `archived_ode_footprint_fingerprints_verified`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `mars_body_center_499_resolved`: `true`
- `triaxial_ellipsoid_intersection_completed`: `true`
- `archived_footprint_comparison_completed`: `true`
- `archived_corner_bijection_verified`: `true`
- `archived_crs_planetocentric_confirmed`: `true`

Remaining explicitly `false`:

- `archived_footprint_parity_verified`: `false`
- `archived_ga_variant_planetographic_verified`: `false`
- `archived_derivation_method_verified`: `false`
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

- Agreement within `~12–373` m at corners (`~92–94` m at center, IoU `~0.9825`) does not establish exact footprint parity or confirm ODE's internal footprint generation algorithm.
- Archived shapefile `ga.shp` numerically duplicates `c0a.shp` and should not be treated as a validated planetographic product.
- Both SPICE intercepts and the archived Mars-2000 sphere lack MOLA/HRSC DEM terrain elevation in this comparison layer.
- Local SHA-256 digests for `mar063.bsp`, `pck00008.tpc`, and the archived ODE ZIP/KML files are local fingerprints rather than independently certified upstream checksums.
- Offline tests exercise `audit_ctx_footprint_comparison` with a synthetic polar-orbit fake SPICE API and stubbed ZIP/DBF/PRJ archives; authentic 8-kernel execution against `artifacts/ctx_ode/` ran locally via CLI and does not run inside CI.