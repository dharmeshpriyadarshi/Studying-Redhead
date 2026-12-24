# MRO CTX Line-Timing and Camera-Ray Integration Audit

## 1. Research objective

Document the observation-specific integration of MRO Context Camera (CTX)
line-timing offsets with normalized instrument-frame camera rays for
product `T01_000883_2006_XI_20N281W`.

This integration pairs zero-based image line indices (`0..7167`) with
normalized `MRO_CTX` (`-74021`) direction vectors across science samples
(`0..4999`) under explicit timing conventions (`nominal` or
`modeled_center`). It remains decoupled from per-line CK/SPK attitude
propagation, ISIS runtime execution, and planetary surface intersection.

## 2. Observation and model parameters

- Product: `T01_000883_2006_XI_20N281W`
- Instrument frame: `MRO_CTX` (`-74021`)
- Line count: `7168` (zero-based indices `0..7167`)
- Exposure duration: `1.877` ms (`sampling_factor = 1`)
- Line period: `0.001877` s (half-line period: `0.0009385` s)
- Reference start ET: `213219206.26134333` TDB seconds past J2000
- Default timing convention audited: `modeled_center`
- Science samples: `5000` (zero-based indices `0..4999`)
- Focal length: `352.9271664` mm

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_ray_timing.py`
  - `CTXRayTimingAuditError`
  - `CTXLineRayIntegrator`
  - `audit_ctx_ray_timing`
- Offline regression suite: `tests/test_mro_spice_ctx_ray_timing.py`

## 4. Sampled T01 integration results (`modeled_center`)

Evaluating `audit_ctx_ray_timing` across lines `0`, `3583`, and `7167`
paired with science indices `0`, `2499`, and `4999` produced 9 records.

### Line epochs

| Line index | `modeled_center` offset (s) | Epoch ET (TDB s past J2000) |
| --- | --- | --- |
| `0` | `0.0009385` | `213219206.26228184` |
| `3583` | `6.7262295` | `213219212.98757282` |
| `7167` | `13.4533975` | `213219219.71474084` |

### Paired `MRO_CTX` rays (invariant across lines in instrument frame)

| Science index | Modeled `MRO_CTX` unit ray | Angle from boresight (deg) |
| --- | --- | --- |
| `0` | `[-8.501670957667107e-06, -0.050216150598160016, 0.9987383732223492]` | `2.8783841179044134` |
| `2499` | `[-8.600117186760525e-06, -0.0008683380093915015, 0.9999996229574987]` | `0.04975454944780458` |
| `4999` | `[-8.50887222738958e-06, 0.04856020315503839, 0.9988202574022718]` | `2.7833893829121243` |

## 5. Scientific limitations and open flags

All of the following remain explicitly `false`:

- `per_line_pointing_propagated`: `false`
- `physical_timing_validated`: `false`
- `isis_execution_verified`: `false`
- `surface_intersection_completed`: `false`

Key caveats:

- Exact `Decimal` line offsets are converted to IEEE-754 `float` when
  added to `start_et_tdb_seconds`; sub-microsecond floating-point
  representation limits apply to TDB seconds past J2000.
- Instrument-frame rays are identical across lines here because
  time-dependent spacecraft attitude rotations (`MRO_CTX` to `J2000` or
  Mars-fixed frames) are intentionally deferred.
- Neither physical exposure-center timing nor ISIS execution parity has
  been certified for `T01_000883_2006_XI_20N281W`.