# MRO CTX Mars Body-Center (499) Geometry and 4 <-> 499 Ephemeris Bridge Audit

## 1. Research objective

Document the observation-specific integration of the Martian satellite
ephemeris SPK (`mar063.bsp`) on top of Commit 29's instantaneous
`IAU_MARS` frame-bridge layer for product `T01_000883_2006_XI_20N281W`.

Prior layers referenced `MRO` (`-74`) relative to `4` (`MARS BARYCENTER`,
the native DAF segment center of `mro_psp1.bsp`) because no local SPK
bridged `4` to `499` (`MARS` body center). Furnishing `mar063.bsp`
provides the `(499, 4, 1, 3)` segment covering the T01 scan window
without requiring `de421.bsp`. This layer resolves `MRO` ray origins
relative to `499` in both `J2000` and instantaneous `IAU_MARS`
(`abcorr="NONE"`), verifies exact `4` <-> `499` vector closure and
rotation consistency, and quantifies the ~3.145 m barycenter-to-body-
center offset and its ~3.93e-5 deg off-nadir shift.

## 2. Observation, kernel, and validation parameters

- Product: `T01_000883_2006_XI_20N281W`
- Target body: `-74` (`MRO`)
- Resolved observer body: `499` (`MARS`)
- Barycenter reference body: `4` (`MARS BARYCENTER`, native segment center of `mro_psp1.bsp`)
- Source frame: `MRO_CTX` (`-74021`)
- Inertial frame: `J2000` (`1`)
- Mars-fixed frame: `IAU_MARS` (`10014`)
- Aberration correction: `NONE` (instantaneous geometric bridge only)
- Line count: `7168` (sampled lines `0`, `3583`, `7167`)
- Science samples: `5000` (sampled indices `0`, `2499`, `4999`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`, half-line period `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Added Martian ephemeris SPK kernel:
  - Filename: `mar063.bsp` (declared in `mro_2006_v12.tm`; PDS3 label `START_TIME = 1962-12-03T00:00:00`, `STOP_TIME = 2024-12-30T00:00:00`)
  - Bytes: `74976256`
  - Local SHA-256 fingerprint: `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1`
  - Covering `499` DAF segment: `(target=499, center=4, frame_id=1, spk_type=3, start_et=-1170158358.8168645, end_et=788788865.1838697)`
- Mars triaxial ellipsoid (`pck00008.tpc`, `bodvrd("MARS", "RADII", 3)`):
  - `radii_km`: `[3396.19, 3396.19, 3376.2]`
  - `polar_flattening_ac`: `0.005886007555525526`
- Kernel manifest (`8` kernels): Commit 29's `7` kernels plus `mar063.bsp`
- Kernel pool discipline: symlink rejection, `t01_audit.verify_kernel` size/SHA verification, `ktotal("ALL") == 8`, `ktotal("CK") == 1`, `ktotal("SPK") == 2`, `ktotal("TEXT") == 5`, frame ID validation (`MRO_CTX`, `J2000`, `IAU_MARS`), reverse-order `unload()`, and post-teardown `ktotal("ALL") == 0` assertion
- Validation tolerances: `1e-8` for rotations, composition, unit norms, FOV, and nadir invariance; `1e-6` km for `IAU_MARS` rotation consistency and `4` <-> `499` vector closure

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_mars_body_center.py`
  - `CTXMarsBodyCenterAuditError`
  - `CTXMarsBodyCenterBridge`
  - `audit_ctx_mars_body_center`
- Offline regression suite: `tests/test_mro_spice_ctx_mars_body_center.py`

## 4. Sampled T01 Mars body-center (`499`) results (`modeled_center`)

### Summary metrics

- `min_barycenter_offset_m`: `3.1448728370125414`
- `max_barycenter_offset_m`: `3.144876022329417`
- `max_frame_composition_error`: `1.1102230246251565e-16`
- `max_position_rotation_consistency_km`: `3.2155493553843715e-13`
- `max_offset_rotation_consistency_km`: `4.336841777040303e-19`
- `max_barycenter_closure_error_j2000_km`: `0.0`
- `max_barycenter_closure_error_iau_mars_km`: `4.547473508864641e-13`
- `max_unit_norm_error`: `4.440892098500626e-16`
- `max_fov_preservation_error_deg`: `5.151434834260726e-13`
- `max_body_center_nadir_invariance_error_deg`: `1.5010215292932116e-13`
- `orbital_arc_j2000_499_start_to_end_deg` (`0 -> 7167`): `0.7158483598781284`
- `displacement_iau_mars_499_start_to_mid_km` (`0 -> 3583`): `23.076305685301943`
- `displacement_iau_mars_499_start_to_end_km` (`0 -> 7167`): `46.157243130422216`
- `center_ray_science_index`: `2499`
- `center_ray_iau_mars_drift_start_to_mid_deg` (`0 -> 3583`): `0.35593895085490357`
- `center_ray_iau_mars_drift_start_to_end_deg` (`0 -> 7167`): `0.7139777246826863`

### Sampled `MRO` (`-74`) instantaneous `IAU_MARS` states relative to `499` (`MARS`, `NONE`)

| Line | Epoch ET (TDB s) | `position_iau_mars_499_km` | `radius_499_km` | `r_499 - r_4` (m) | `|499 - 4|` (m) | `IAU_MARS` closure err (km) |
| --- | --- | --- | --- | --- | --- | --- |
| `0` | `213219206.26228184` | `[644.9995387897577, 3386.809864781798, 1263.757974290068]` | `3672.000773802211` | `1.8593454492474848` | `3.1448728370125414` | `0.0` |
| `3583` | `213219212.98757282` | `[646.2496828299837, 3378.6424323631204, 1285.3043445562294]` | `3672.1751859705105` | `1.855938160133519` | `3.1448744318245763` | `0.0` |
| `7167` | `213219219.71474084` | `[647.4671546513189, 3370.3399341792287, 1306.806125833511]` | `3672.349008304019` | `1.8524575648370956` | `3.144876022329417` | `4.547473508864641e-13` |

### Body-center (`499`) off-nadir angles (`IAU_MARS`) and shift relative to barycenter (`4`)

| Line | Science index | Off-nadir `499` `IAU_MARS` (deg) | `4 -> 499` shift (deg) | `J2000` vs `IAU_MARS` invariance diff (deg) |
| --- | --- | --- | --- | --- |
| `0` | `0` | `10.535781229219046` | `3.929045621831051e-05` | `3.375077994860476e-14` |
| `0` | `2499` | `7.70853720082122` | `3.9335365281445434e-05` | `4.618527782440651e-14` |
| `0` | `4999` | `4.878385307956935` | `3.941905456805728e-05` | `1.4921397450962104e-13` |
| `3583` | `0` | `10.530800976705011` | `3.930572377619512e-05` | `3.552713678800501e-14` |
| `3583` | `2499` | `7.703569717968069` | `3.935263491339214e-05` | `9.592326932761353e-14` |
| `3583` | `4999` | `4.873446983200003` | `3.944053793691893e-05` | `7.460698725481052e-14` |
| `7167` | `0` | `10.520834239357987` | `3.932187092203776e-05` | `3.552713678800501e-14` |
| `7167` | `2499` | `7.693644059556704` | `3.937122248309777e-05` | `0.0` |
| `7167` | `4999` | `4.863613255152128` | `3.946405140808906e-05` | `1.5010215292932116e-13` |

## 5. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `mars_triaxial_radii_loaded`: `true`
- `mars_body_center_499_resolved`: `true`
- `barycenter_vector_closure_verified`: `true`
- `instantaneous_iau_mars_rotation_applied`: `true`
- `frame_composition_consistent`: `true`
- `rigid_rotation_invariance_verified`: `true`

Remaining explicitly `false`:

- `independent_nasa_spk_checksum_verified`: `false`
- `independent_nasa_pck_checksum_verified`: `false`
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

- `mar063.bsp` (`74976256` bytes) and `pck00008.tpc` (`112892` bytes)
  were retrieved from NASA NAIF and verified against their observed
  HTTP `Content-Length` sizes, but their SHA-256 values are local
  fingerprints rather than independently certified upstream NASA
  checksums.
- All state queries remain strictly geometric (`abcorr="NONE"`) at the
  instantaneous line epoch `et`, omitting target-to-observer light-time
  delay, Mars rotation during light transit, and stellar aberration.
- No triaxial ellipsoid or DEM ray-surface intersection (`sincpt`) has
  been executed yet, and no comparison against USGS ISIS `campt` or
  archived PDS3 footprint coordinates is claimed.
- Offline tests exercise `audit_ctx_mars_body_center` with a synthetic
  rotating-planet fake SPICE API; authentic 8-kernel execution ran
  locally via CLI and does not run inside CI.