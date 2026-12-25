# MRO CTX Instantaneous IAU_MARS Frame-Bridge and PCK Radii Audit

## 1. Research objective

Document the observation-specific integration of the local text
Planetary Constants Kernel (`pck00008.tpc`) on top of Commit 28's
inertial `J2000` geometry layer for product `T01_000883_2006_XI_20N281W`.

This layer evaluates instantaneous `MRO_CTX -> J2000 -> IAU_MARS`
rotations at each sampled line's modeled epoch, verifies frame
composition consistency and `spkpos("-74", et, "IAU_MARS", "NONE", "4")`
position-rotation agreement, confirms rigid-rotation invariance of
cross-track FOV and off-barycenter-nadir angles, and reads Mars triaxial
ellipsoid radii via `bodvrd("MARS", "RADII", 3)`. It explicitly retains
observer `4` (`MARS BARYCENTER`) and geometric `abcorr="NONE"` because
`mar063.bsp` (and `de421.bsp`) are not yet audited or furnished locally
to resolve Mars body center `499`.

## 2. Observation, kernel, and validation parameters

- Product: `T01_000883_2006_XI_20N281W`
- Target body: `-74` (`MRO`)
- Observer body: `4` (`MARS BARYCENTER`, native DAF segment center of `mro_psp1.bsp`)
- Source frame: `MRO_CTX` (`-74021`)
- Inertial frame: `J2000` (`1`)
- Mars-fixed frame: `IAU_MARS` (`10014`)
- Aberration correction: `NONE` (instantaneous geometric rotation only)
- Line count: `7168` (sampled lines `0`, `3583`, `7167`)
- Science samples: `5000` (sampled indices `0`, `2499`, `4999`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`, half-line period `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Added text PCK kernel:
  - Filename: `pck00008.tpc` (declared in `mro_2006_v12.tm`)
  - Bytes: `112892`
  - Local SHA-256 fingerprint: `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b`
- Mars triaxial ellipsoid (`bodvrd("MARS", "RADII", 3)` from `pck00008.tpc`):
  - `radii_km`: `[3396.19, 3396.19, 3376.2]`
  - `polar_flattening_ac`: `0.005886007555525526`
- Kernel manifest (`7` kernels): Commit 28's `6` kernels plus `pck00008.tpc`
- Kernel pool discipline: symlink rejection, `t01_audit.verify_kernel` size/SHA verification, `ktotal("ALL") == 7`, `ktotal("CK") == 1`, `ktotal("SPK") == 1`, `ktotal("TEXT") == 5`, frame ID validation (`MRO_CTX`, `J2000`, `IAU_MARS`), reverse-order `unload()`, and post-teardown `ktotal("ALL") == 0` assertion
- Validation tolerances: `1e-8` for rotations, composition, unit norms, FOV, and nadir invariance; `1e-6` km for `IAU_MARS` position-rotation consistency

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_mars_fixed_bridge.py`
  - `CTXMarsFixedBridgeAuditError`
  - `CTXMarsFixedFrameBridge`
  - `audit_ctx_mars_fixed_bridge`
- Offline regression suite: `tests/test_mro_spice_ctx_mars_fixed_bridge.py`

## 4. Sampled T01 instantaneous `IAU_MARS` bridge results (`modeled_center`)

### Summary metrics

- `max_frame_composition_error`: `1.1102230246251565e-16`
- `max_position_rotation_consistency_km`: `4.547473508864641e-13`
- `max_unit_norm_error`: `4.440892098500626e-16`
- `max_fov_preservation_error_deg`: `5.151434834260726e-13`
- `max_nadir_angle_invariance_error_deg`: `7.460698725481052e-14`
- `displacement_iau_mars_start_to_mid_km` (`0 -> 3583`): `23.076305205020695`
- `displacement_iau_mars_start_to_end_km` (`0 -> 7167`): `46.15724216333612`
- `center_ray_science_index`: `2499`
- `center_ray_iau_mars_drift_start_to_mid_deg` (`0 -> 3583`): `0.35593895085490357`
- `center_ray_iau_mars_drift_start_to_end_deg` (`0 -> 7167`): `0.7139777246826863`

### Sampled `MRO` (`-74`) instantaneous `IAU_MARS` positions relative to `4` (`NONE`)

| Line | Epoch ET (TDB s) | `position_iau_mars_km` | Radius (km) | Position consistency (km) | Frame composition err |
| --- | --- | --- | --- | --- | --- |
| `0` | `213219206.26228184` | `[644.9967656041057, 3386.8083817080883, 1263.7579616855908]` | `3671.9989144567617` | `2.2737367544323206e-13` | `5.551115123125783e-17` |
| `3583` | `213219212.98757282` | `[646.2469089706065, 3378.640950546497, 1285.304331952973]` | `3672.17333003235` | `4.547473508864641e-13` | `1.1102230246251565e-16` |
| `7167` | `213219219.71474084` | `[647.4643801186027, 3370.338453620351, 1306.8061132314756]` | `3672.3471558464544` | `0.0` | `1.1102230246251565e-16` |

### Sampled `ray_iau_mars` unit directions and barycenter-nadir invariance

| Line | Science index | `ray_iau_mars` | Off-barycenter-nadir `IAU_MARS` (deg) | `J2000` vs `IAU_MARS` diff (deg) |
| --- | --- | --- | --- | --- |
| `0` | `0` | `[0.006724660281821129, -0.9316061170200435, -0.3634072394366012]` | `10.535741938762827` | `0.0` |
| `0` | `2499` | `[-0.04256232191599155, -0.931727732776225, -0.3606547944070553]` | `7.708497865455938` | `4.796163466380676e-14` |
| `0` | `4999` | `[-0.0918238420379377, -0.9295737417484191, -0.35701686330653276]` | `4.878345888902367` | `0.0` |
| `3583` | `0` | `[0.006318974134528799, -0.929360846874515, -0.36911852684818103]` | `10.530761670981235` | `6.927791673660977e-14` |
| `3583` | `2499` | `[-0.042971173468846026, -0.9294558526567666, -0.36642229218866246]` | `7.7035303653331555` | `4.707345624410664e-14` |
| `3583` | `4999` | `[-0.09223486559858048, -0.9272807595912055, -0.3628265735306177]` | `4.873407542662066` | `7.460698725481052e-14` |
| `7167` | `0` | `[0.005832825714843766, -0.9270709340333706, -0.3748405813338183]` | `10.520794917487065` | `7.105427357601002e-14` |
| `7167` | `2499` | `[-0.043460555727253894, -0.9271332119136962, -0.37220315348270816]` | `7.693604688334221` | `0.0` |
| `7167` | `4999` | `[-0.0927262917172668, -0.9249310131287936, -0.3686522152068378]` | `4.86357379110072` | `7.460698725481052e-14` |

## 5. Status flags and scientific limitations

Verified within this software/numerical layer:

- `pck_local_fingerprint_verified`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `instantaneous_iau_mars_rotation_applied`: `true`
- `frame_composition_consistent`: `true`
- `rigid_rotation_invariance_verified`: `true`

Remaining explicitly `false`:

- `independent_nasa_pck_checksum_verified`: `false`
- `mars_body_center_499_resolved`: `false`
- `light_time_and_aberration_applied`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `surface_intersection_completed`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- `pck00008.tpc` was retrieved via the allowlisted NASA NAIF URL and
  verified against its pinned byte length (`112892`), but its SHA-256
  value is a local fingerprint rather than an independently certified
  upstream NASA checksum.
- Positions remain referenced to `4` (`MARS BARYCENTER`) rather than
  `499` (`MARS` body center) because `mar063.bsp` (declared in
  `mro_2006_v12.tm`) is not yet acquired or audited.
- Rotating rays and spacecraft positions into `IAU_MARS` at the
  instantaneous line epoch `et` with `abcorr="NONE"` omits light-time
  delay between spacecraft and Mars surface and omits stellar aberration.
- Offline tests exercise `audit_ctx_mars_fixed_bridge` with a rotating-
  planet fake SPICE API; authentic 7-kernel execution ran locally via
  CLI and does not run inside CI.