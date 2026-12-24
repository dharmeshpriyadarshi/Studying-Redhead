# MRO CTX Instrument-Frame Camera-Ray Reconstruction Audit

## 1. Research objective

Document the observation-specific camera-ray reconstruction for
the selected MRO Context Camera observation (`T01_000883_2006_XI_20N281W`),
mapping undistorted focal-plane coordinates `(xu, yu)` and the archived
focal length into normalized direction vectors in `MRO_CTX` (`-74021`).

This module establishes a deterministic instrument-frame ray convention
and defensive validation. It does not certify physical camera
calibration, ISIS execution parity, spacecraft pointing accuracy,
or planetary surface geolocation.

## 2. Observation and frame scope

- Product: `T01_000883_2006_XI_20N281W`
- Instrument frame: `MRO_CTX` (`-74021`)
- Boresight axis reference: `(0.0, 0.0, 1.0)`
- Detector layout: 5,056 stored samples, 5,000 science samples
- Archived focal length used: `352.9271664` mm
- Ray convention: `normalized_[xu, yu, focal_length]_in_MRO_CTX`

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_rays.py`
  - `CTXRayAuditError`
  - `CTXCameraRayModel`
  - `audit_ctx_rays`
- Regression suite: `tests/test_mro_spice_ctx_rays.py`

## 4. Sampled T01 audit results

Evaluating `audit_ctx_rays` across 5,000 science samples produced:

| Science index | Modeled `MRO_CTX` unit ray | Angle from boresight (deg) |
| --- | --- | --- |
| `0` | `[-8.501670957667107e-06, -0.050216150598160016, 0.9987383732223492]` | `2.8783841179044134` |
| `2499` | `[-8.600117186760525e-06, -0.0008683380093915015, 0.9999996229574987]` | `0.04975454944780458` |
| `4999` | `[-8.50887222738958e-06, 0.04856020315503839, 0.9988202574022718]` | `2.7833893829121243` |

## 5. Scientific limitations and open flags

All of the following remain explicitly `false`:

- `physical_accuracy_validated`: `false`
- `isis_execution_verified`: `false`
- `historical_calibration_validated`: `false`
- `surface_intersection_completed`: `false`

Key caveats:

- The 2012 `mro_ctx_v11.ti` calibration parameters are applied to a
  2006 T01 observation without independent historical validation.
- Along-track `detector_line = 0.0` follows the previously investigated
  ISIS source-level convention rather than an independently verified
  physical exposure-center model.
- Remote GitHub Actions CI verification for the associated commit
  must be confirmed independently.