# MRO CTX Triaxial Mars Ellipsoid Intersection and Aberration Sensitivity Audit

## 1. Research objective

Document the observation-specific triaxial Mars ellipsoid surface
intersection audit for product `T01_000883_2006_XI_20N281W` built atop
Commit 30's 8-kernel Mars body-center (`499`) bridge.

This layer evaluates SPICE `sincpt("ELLIPSOID", "MARS", et, "IAU_MARS",
...)` across sampled lines (`0`, `3583`, `7167`) and science samples
(`0`, `2499`, `4999`) using the `pck00008.tpc` triaxial ellipsoid
(`[3396.19, 3396.19, 3376.2]` km). Every geometric (`abcorr="NONE"`)
intercept is cross-checked against an independent closed-form quadratic
ray-ellipsoid solver and against `srfvec` vector closure. In addition,
because `mar063.bsp` includes segment `(4, 0, 1, 2)` (`MARS BARYCENTER`
relative to Solar System Barycenter `0`), the scene center pixel
(`line=3583`, `science_index=2499`) is audited across all five SPICE
aberration modes (`NONE`, `LT`, `LT+S`, `CN`, `CN+S`).

## 2. Observation, kernel, and validation parameters

- Product: `T01_000883_2006_XI_20N281W`
- Target body: `-74` (`MRO` observer for `sincpt`)
- Surface body: `499` (`MARS`)
- Surface method: `ELLIPSOID` (triaxial ellipsoid only; no DEM/DSK terrain)
- Source frame: `MRO_CTX` (`-74021`)
- Inertial frame: `J2000` (`1`)
- Mars-fixed frame: `IAU_MARS` (`10014`)
- Baseline aberration correction: `NONE` (with center sensitivity audited across `NONE`, `LT`, `LT+S`, `CN`, `CN+S`)
- Line count: `7168` (sampled lines `0`, `3583`, `7167`)
- Science samples: `5000` (sampled indices `0`, `2499`, `4999`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`, half-line period `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Mars triaxial ellipsoid (`pck00008.tpc`):
  - `radii_km`: `[3396.19, 3396.19, 3376.2]`
  - `polar_flattening_ac`: `0.005886007555525526`
- Kernel manifest (`8` kernels): `naif0012.tls`, `mro_sclkscet_00094_65536.tsc`, `mro_v16.tf`, `mro_ctx_v11.ti`, `mro_sc_psp_061003_061009.bc`, `mro_psp1.bsp`, `pck00008.tpc` (`112892` bytes, local SHA-256 `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b`), and `mar063.bsp` (`74976256` bytes, local SHA-256 `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1`)
- Kernel pool discipline: symlink rejection, `t01_audit.verify_kernel` size/SHA verification, `ktotal("ALL") == 8`, `ktotal("CK") == 1`, `ktotal("SPK") == 2`, `ktotal("TEXT") == 5`, frame ID validation (`MRO_CTX`, `J2000`, `IAU_MARS`), reverse-order `unload()`, and post-teardown `ktotal("ALL") == 0` assertion
- Validation tolerances: `1e-10` for ellipsoid surface residual `|(x/a)^2 + (y/b)^2 + (z/c)^2 - 1|`, `1e-3` m for `sincpt` vs. analytic and `srfvec` closure, and `1e-9` s for `trgepc == et` under `abcorr="NONE"`

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_ellipsoid_intercept.py`
  - `CTXEllipsoidInterceptAuditError`
  - `_analytic_ellipsoid_intercept`
  - `_validated_sincpt`, `_validated_reclat`
  - `CTXEllipsoidIntersector`
  - `audit_ctx_ellipsoid_intercept`
- Offline regression suite: `tests/test_mro_spice_ctx_ellipsoid_intercept.py`

## 4. Sampled T01 triaxial ellipsoid intercept results (`modeled_center`)

### Summary metrics

- `max_analytic_vs_sincpt_diff_m`: `1.3877247074257981e-09`
- `max_srfvec_closure_error_m`: `0.0`
- `max_ellipsoid_surface_residual`: `6.661338147750939e-16`
- `mid_line_chord_swath_km` (`line=3583`, `sci 0 -> 4999`): `28.10662230823143`
- `center_along_track_chord_km` (`sci=2499`, `line 0 -> 7167`): `42.650661168188705`
- `slant_range_min_km`: `279.2756987894453`
- `slant_range_max_km`: `283.847226266676`
- `planetocentric_lat_bounds_deg`: `[20.000554912886674, 20.77386018191026]`
- `east_lon_bounds_deg`: `[78.20006606922097, 78.79730960545321]`
- `west_lon_bounds_deg`: `[281.2026903945468, 281.79993393077905]`

### Geometric (`abcorr="NONE"`) intercepts vs. analytic ellipsoid closure

| Line | Science index | Planetocentric lat (deg) | East lon (deg) | West lon (deg) | Slant range (km) | Analytic vs `sincpt` (m) | Ellipsoid residual |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `0` | `0` | `20.000554912886674` | `78.2965862880539` | `281.7034137119461` | `283.3399573809323` | `9.374856803373543e-10` | `2.220446049250313e-16` |
| `0` | `2499` | `20.030276162653443` | `78.54858558673321` | `281.4514144132668` | `280.9221747355034` | `1.3877247074257981e-09` | `5.551115123125783e-16` |
| `0` | `4999` | `20.05924609111932` | `78.79730960545321` | `281.2026903945468` | `279.2756987894453` | `1.1368683772161603e-10` | `1.1102230246251565e-16` |
| `3583` | `0` | `20.35779986407036` | `78.24816247138287` | `281.7518375286171` | `283.59578785587183` | `9.443537991180705e-10` | `3.3306690738754696e-16` |
| `3583` | `2499` | `20.38757412846275` | `78.50096768039103` | `281.499032319609` | `281.1771069694592` | `1.016845989170083e-09` | `6.661338147750939e-16` |
| `3583` | `4999` | `20.416589162274903` | `78.7504913902985` | `281.2495086097015` | `279.5304466810391` | `4.547473508864641e-10` | `1.1102230246251565e-16` |
| `7167` | `0` | `20.715014890972977` | `78.20006606922097` | `281.79993393077905` | `283.847226266676` | `5.084229945850415e-10` | `0.0` |
| `7167` | `2499` | `20.744820864277237` | `78.4536860491347` | `281.5463139508653` | `281.4290516984046` | `1.1368683772161603e-10` | `2.220446049250313e-16` |
| `7167` | `4999` | `20.77386018191026` | `78.70402068795565` | `281.2959793120443` | `279.78356337745913` | `6.431098710768743e-10` | `0.0` |

### Center-pixel aberration sensitivity (`line=3583`, `science_index=2499`)

| `abcorr` | Target light time (ms) | Planetocentric lat (deg) | East lon (deg) | Slant range (km) | Shift vs `NONE` (m) |
| --- | --- | --- | --- | --- | --- |
| `NONE` | `0.0` | `20.38757412846275` | `78.50096768039103` | `281.1771069694592` | `0.0` |
| `LT` | `0.9378492832183838` | `20.38774545660668` | `78.50077161982524` | `281.16342226919903` | `14.882263155930458` |
| `LT+S` | `0.9378492832183838` | `20.38752010456841` | `78.50097473959421` | `281.16206646382443` | `3.2238819861868575` |
| `CN` | `0.9378492832183838` | `20.387745554645452` | `78.50077150740559` | `281.1634144402417` | `14.89078847350485` |
| `CN+S` | `0.9378492832183838` | `20.387520202613604` | `78.50097462716931` | `281.16205863486005` | `3.217363425329523` |

## 5. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `mars_body_center_499_resolved`: `true`
- `triaxial_ellipsoid_intersection_completed`: `true`
- `analytic_vs_sincpt_closure_verified`: `true`
- `aberration_sensitivity_audited`: `true`

Remaining explicitly `false`:

- `independent_nasa_spk_checksum_verified`: `false`
- `independent_nasa_pck_checksum_verified`: `false`
- `dem_terrain_intersection_completed`: `false`
- `archived_footprint_parity_verified`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- Surface intercepts are evaluated on the smooth `pck00008.tpc` triaxial
  ellipsoid (`[3396.19, 3396.19, 3376.2]` km) without MOLA/HRSC DEM
  terrain elevation; real Mars topography shifts off-nadir ground
  coordinates substantially relative to the reference ellipsoid.
- `LT+S` and `CN+S` use the Mars barycenter velocity from `mar063.bsp`
  (`(4, 0, 1, 2)`); `de421.bsp` has not yet been compared for planetary
  aberration parity.
- Cross-comparison against T01's archived PDS3 footprint bounds and
  USGS ISIS `campt` outputs is deferred to subsequent milestones.
- `mar063.bsp` and `pck00008.tpc` SHA-256 digests remain local
  fingerprints rather than independently certified upstream NASA
  checksums.
- Offline tests exercise `audit_ctx_ellipsoid_intercept` with a
  synthetic rotating-ellipsoid fake SPICE API; authentic 8-kernel
  execution ran locally via CLI and does not run inside CI.