# MRO CTX Per-Line Inertial (J2000) Ray-Origin and State Geometry Audit

## 1. Research objective

Document the observation-specific pairing of per-line MRO Context Camera
(CTX) inertial `J2000` camera rays with `MRO` (`-74`) inertial position
and velocity vectors for product `T01_000883_2006_XI_20N281W`.

This layer queries `spkezr("-74", et, "J2000", "NONE", "4")` from the
verified local trajectory kernel `mro_psp1.bsp` at each sampled line's
modeled epoch and pairs those ray origins with Commit 27's propagated
`J2000` unit rays (`pxform("MRO_CTX", "J2000", et)`). It explicitly uses
the SPK's native center (`4` / `MARS BARYCENTER`) and geometric
`abcorr="NONE"` because local kernels do not yet include a planetary or
Mars-satellite ephemeris bridging `4` to `499` (`MARS` body center) or a
local `PCK` (`pck00008.tpc`) for `IAU_MARS` orientation.

## 2. Observation, kernel, and validation parameters

- Product: `T01_000883_2006_XI_20N281W`
- Target body: `-74` (`MRO`)
- Observer body: `4` (`MARS BARYCENTER`, native DAF segment center of `mro_psp1.bsp`; unique descriptor `(-74, 4, 1, 1)`)
- Source frame: `MRO_CTX` (`-74021`)
- Target frame: `J2000` (`1`)
- Aberration correction: `NONE` (geometric only)
- Line count: `7168` (sampled lines `0`, `3583`, `7167`)
- Science samples: `5000` (sampled indices `0`, `2499`, `4999`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`, half-line period `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Kernel manifest (`6` kernels): `pointing.KERNELS` (`naif0012.tls`, `mro_sclkscet_00094_65536.tsc`, `mro_v16.tf`, `mro_ctx_v11.ti`, `mro_sc_psp_061003_061009.bc`) plus `mro_psp1.bsp` (`197176320` bytes)
- Kernel pool discipline: symlink rejection, `t01_audit.verify_kernel` size/SHA verification, `ktotal("ALL") == 6`, `ktotal("CK") == 1`, `ktotal("SPK") == 1`, frame ID validation, reverse-order `unload()`, and post-teardown `ktotal("ALL") == 0` assertion
- Rotation & invariance tolerance: `1e-8`

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_inertial_geometry.py`
  - `CTXInertialGeometryAuditError`
  - `CTXInertialLineGeometry`
  - `audit_ctx_inertial_geometry`
- Offline regression suite: `tests/test_mro_spice_ctx_inertial_geometry.py`

## 4. Sampled T01 inertial geometry results (`modeled_center`)

### Summary metrics

- `max_unit_norm_error`: `4.440892098500626e-16`
- `max_fov_preservation_error_deg`: `5.799805080641818e-13`
- `displacement_start_to_mid_km` (`0 -> 3583`): `22.937996519125182`
- `displacement_start_to_end_km` (`0 -> 7167`): `45.88084877613793`
- `orbital_arc_start_to_end_deg` (`0 -> 7167`): `0.715848721574133`
- `center_ray_science_index`: `2499`
- `center_ray_drift_start_to_mid_deg` (`0 -> 3583`): `0.35474640357131676`
- `center_ray_drift_start_to_end_deg` (`0 -> 7167`): `0.7112553885403194`

### Sampled `MRO` (`-74`) inertial states relative to `4` (`MARS BARYCENTER`, `J2000`, `NONE`)

| Line | Epoch ET (TDB s) | `position_j2000_km` | `velocity_j2000_km_s` | Radius (km) | Speed (km/s) | Geometric LT (s) |
| --- | --- | --- | --- | --- | --- | --- |
| `0` | `213219206.26228184` | `[1439.7215117034107, 2630.2203269516126, 2119.6035073099483]` | `[1.2817934706520688, -2.3598871848820884, 2.102752416483334]` | `3671.9989144567617` | `3.4108107176745364` | `0.012248469954693662` |
| `3583` | `213219212.98757282` | `[1448.3136418046631, 2614.298040024633, 2133.7034280065154]` | `[1.2733681924735119, -2.375144589358697, 2.090337739849827]` | `3672.1733300323503` | `3.4106143494396486` | `0.012249051742430257` |
| `7167` | `213219219.71474084` | `[1456.851320564145, 2598.2689786021792, 2147.7234872435597]` | `[1.2648920797680703, -2.390310154459817, 2.0778395532650427]` | `3672.3471558464544` | `3.4104181293627884` | `0.012249631562934295` |

### Ray angles relative to inward barycenter direction (`-r_hat`)

| Line | Science index `0` (deg) | Science index `2499` (deg) | Science index `4999` (deg) |
| --- | --- | --- | --- |
| `0` | `10.535741938762827` | `7.708497865455986` | `4.878345888902367` |
| `3583` | `10.530761670981304` | `7.703530365333203` | `4.87340754266214` |
| `7167` | `10.520794917486993` | `7.693604688334221` | `4.863573791100645` |

## 5. Status flags and scientific limitations

Verified within this software/numerical layer:

- `per_line_j2000_state_queried`: `true`
- `per_line_j2000_rotation_applied`: `true`
- `rigid_rotation_invariance_verified`: `true`

Remaining explicitly `false`:

- `mars_body_center_499_resolved`: `false`
- `mars_fixed_geometry_verified`: `false`
- `light_time_and_aberration_applied`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `surface_intersection_completed`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- Querying `spkezr("-74", et, "J2000", "NONE", "MARS")` against local
  kernels raises `SPICE(SPKINSUFFDATA)` because `mro_psp1.bsp` references
  center `4` (`MARS BARYCENTER`) and no Mars-satellite/planetary
  ephemeris SPK bridging `4` and `499` is furnished locally.
- `artifacts/mro_spice/kernels/pck/pck00008.tpc` is not present locally,
  so `IAU_MARS` rotation matrices and Mars triaxial radii remain
  unavailable.
- All state queries use `abcorr="NONE"` without light-time or stellar
  aberration modeling; no terrain/ellipsoid intersection or ISIS
  execution parity is claimed.
- Offline tests exercise `audit_ctx_inertial_geometry` with a circular-
  orbit fake SPICE API; authentic-kernel verification was run locally via
  CLI and does not execute in CI.