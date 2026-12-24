# MRO CTX Per-Line Inertial (J2000) Camera-Ray Propagation Audit

## 1. Research objective

Document the observation-specific propagation of paired MRO Context
Camera (CTX) line-timing epochs and `MRO_CTX` (`-74021`) instrument-frame
rays into the inertial `J2000` (`1`) frame for product
`T01_000883_2006_XI_20N281W`.

This module evaluates `pxform("MRO_CTX", "J2000", et)` at each sampled
line's modeled epoch using verified local reconstructed CK/FK/SCLK/LSK/IK
kernels, checks rigid-rotation invariance (unit norm and cross-track FOV
width), and measures center-ray inertial drift across the scan. It does
not perform Mars-fixed frame transformations, spacecraft ephemeris lookup,
light-time/aberration correction, ISIS runtime execution, or surface
intersection.

## 2. Observation, frame, and validation parameters

- Product: `T01_000883_2006_XI_20N281W`
- Source frame: `MRO_CTX` (`-74021`)
- Target frame: `J2000` (`1`)
- Line count: `7168` (sampled lines `0`, `3583`, `7167`)
- Science samples: `5000` (sampled indices `0`, `2499`, `4999`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`, line period `0.001877` s, half-line period `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Rotation validation tolerance: `1e-8` (orthogonality residual `max|R R^T - I|` and `|det(R) - 1|`, plus propagated unit-norm and cross-track FOV preservation checks)
- Kernel pool discipline: symlink rejection, `t01_audit.verify_kernel` size/SHA verification, `ktotal("ALL") == 5` and `ktotal("CK") == 1` inventory checks, reverse-order `unload()`, and post-teardown `ktotal("ALL") == 0` assertion

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_inertial_rays.py`
  - `CTXInertialRayAuditError`
  - `CTXInertialRayPropagator`
  - `audit_ctx_inertial_rays`
- Offline regression suite: `tests/test_mro_spice_ctx_inertial_rays.py`

## 4. Sampled T01 inertial propagation results (`modeled_center`)

### Summary metrics

- `max_unit_norm_error`: `4.440892098500626e-16`
- `max_fov_preservation_error_deg`: `5.799805080641818e-13`
- `center_ray_science_index`: `2499`
- `center_ray_drift_start_to_mid_deg` (`0 -> 3583`, `6.725291` s offset delta): `0.35474640357131676`
- `center_ray_drift_start_to_end_deg` (`0 -> 7167`, `13.452459` s offset delta): `0.7112553885403194`

### Propagated `J2000` unit rays

| Line | `modeled_center` offset (s) | Epoch ET (TDB s) | Science index | `ray_j2000` | Norm error | Angle from boresight (deg) |
| --- | --- | --- | --- | --- | --- | --- |
| `0` | `0.0009385` | `213219206.26228184` | `0` | `[-0.2390828495292466, -0.6962828640725631, -0.6767788148722478]` | `0.0` | `2.8783841179044134` |
| `0` | `0.0009385` | `213219206.26228184` | `2499` | `[-0.28175667402877763, -0.7030773659253595, -0.6529130065818106]` | `0.0` | `0.04975454944780458` |
| `0` | `0.0009385` | `213219206.26228184` | `4999` | `[-0.3238101763258894, -0.7081654547121475, -0.6274142638322259]` | `0.0` | `2.7833893829121243` |
| `3583` | `6.7262295` | `213219212.98757282` | `0` | `[-0.2413975228109557, -0.6919193090773513, -0.6804225934716268]` | `1.1102230246251565e-16` | `2.8783841179044134` |
| `3583` | `6.7262295` | `213219212.98757282` | `2499` | `[-0.28409892195969866, -0.698688499759725, -0.6565989512973973]` | `0.0` | `0.04975454944780458` |
| `3583` | `6.7262295` | `213219212.98757282` | `4999` | `[-0.3261743220267748, -0.7037619581630791, -0.6311334390545649]` | `1.1102230246251565e-16` | `2.7833893829121243` |
| `7167` | `13.4533975` | `213219219.71474084` | `0` | `[-0.24378653666411465, -0.687520448651061, -0.6840202900703758]` | `4.440892098500626e-16` | `2.8783841179044134` |
| `7167` | `13.4533975` | `213219219.71474084` | `2499` | `[-0.2865162038059351, -0.6942577446133844, -0.6602383274250091]` | `4.440892098500626e-16` | `0.04975454944780458` |
| `7167` | `13.4533975` | `213219219.71474084` | `4999` | `[-0.3286140128291202, -0.6993100809169954, -0.6348056720762734]` | `4.440892098500626e-16` | `2.7833893829121243` |

## 5. Status flags and scientific limitations

Verified within this software/numerical layer:

- `per_line_j2000_rotation_applied`: `true`
- `rigid_rotation_invariance_verified`: `true`

Remaining explicitly `false`:

- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `light_time_and_aberration_applied`: `false`
- `mars_fixed_geometry_verified`: `false`
- `surface_intersection_completed`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- `audit_ctx_inertial_rays` checks kernel checksums against the pinned
  local manifest in `pointing.KERNELS`, which has not been independently
  re-certified against upstream NASA archive checksums inside this run.
- Applying the 2012 `mro_ctx_v11.ti` optical parameters and modeled
  line-center epochs to a 2006 T01 observation does not establish
  historical calibration validity or physical exposure timing.
- Target rays reside in inertial `J2000` without light-time, stellar
  aberration, spacecraft position, Mars-fixed (`IAU_MARS`) rotation, or
  terrain/ellipsoid intersection.
- Offline tests exercise `audit_ctx_inertial_rays` with a fake SPICE API;
  authentic-kernel verification was run locally via CLI and is not run
  inside CI.