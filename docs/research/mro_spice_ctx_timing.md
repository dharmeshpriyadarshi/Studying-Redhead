# MRO CTX Observation Line-Timing Audit

## 1. Research objective

Establish a reproducible, observation-specific timing model
for the selected MRO Context Camera (CTX) observation.

The investigation builds upon the navigation and reconstructed
pointing audits established in Commits 22 and 23.

Its purpose is to reconcile the original archived acquisition
metadata with spacecraft-clock-derived ephemeris time and to
distinguish nominal line timing from modeled line-center timing.

It does not certify physical exposure timing, pointing accuracy,
pixel-level camera geometry, or surface geolocation.

## 2. Selected observation

Product: T01_000883_2006_XI_20N281W

Instrument: MRO Context Camera

Acquisition date: October 4, 2006

Dataset: MRO-M-CTX-2-EDR-L0-V1.0

Observation metadata from the original attached PDS3 label:

| Parameter | Archived value |
| --- | --- |
| START_TIME | 2006-10-04T07:32:21.079 |
| STOP_TIME | 2006-10-04T07:32:34.531 |
| SPACECRAFT_CLOCK_START_COUNT | 0844414359:228 |
| SPACECRAFT_CLOCK_STOP_COUNT | N/A |
| LINE_EXPOSURE_DURATION | 1.877 MSEC |
| SAMPLING_FACTOR | 1 |
| LINES | 7168 |
| LINE_SAMPLES | 5056 |
| SAMPLE_FIRST_PIXEL | 0 |

The spacecraft-clock stop count is unavailable.

The recorded sample count must not be interpreted as the
number of science-detector elements.

## 3. Authentic label provenance

Local artifact:

artifacts/ctx_ode/pds3_labels/t01_000883_2006_xi_20n281w_attached_label.bin

Size: 5056 bytes

Locally recorded SHA-256:

c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc

The audit verifies the byte count, SHA-256 fingerprint,
PDS3 structure, observation identity, and expected timing fields.

The recorded fingerprint establishes consistency with the
previously acquired local artifact.

Independent NASA-published checksum authentication has
not been established.

## 4. Time-reference kernel dependencies

Leap-second kernel:

- Filename: naif0012.tls
- Size: 6558 bytes
- SHA-256:
  c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5

Spacecraft-clock kernel:

- Filename: mro_sclkscet_00094_65536.tsc
- Size: 29228 bytes
- SHA-256:
  690523572c85b67942c0d91efab4df08f6ee790d611fb6c226e845ad60a515af

MRO spacecraft-clock identifier: -74

Both kernels are verified against their previously recorded
local fingerprints before being furnished to CSPICE.

The authentic files remain outside Git.

## 5. Timing convention and reference evidence

The CTX Standard Data Product Software Interface
Specification describes the use of the actual spacecraft
clock for acquisition timing and the nominal relationship
between line exposure duration, preceding image lines,
and sampling factor.

Reference:

https://planetarydata.jpl.nasa.gov/img/data/mro/ctx/mrox_4205/document/ctxsis.pdf

Relevant material: July 2009 specification, archived label
keyword definitions on printed pages 5-6.

The USGS ISIS 10.0.0 CTX camera implementation converts
the spacecraft-clock count into an ephemeris-time reference
and establishes the line rate from the exposure duration
and spatial summing factor.

Reference:

https://isis.astrogeology.usgs.gov/10.0.0/Object/Programmer/_c_t_x_camera_8cpp_source.html

The ISIS line-scan detector-map implementation evaluates
the time associated with a parent image line using its
one-based line-coordinate convention and a half-line offset.

Reference:

https://isis.astrogeology.usgs.gov/10.0.0/Object/Programmer/_line_scan_camera_detector_map_8cpp_source.html

These references establish documented and implemented timing
conventions. ISIS was not executed against T01 as part of
this audit, and the source comparison is not independent
validation of physical exposure timing.

## 6. Mathematical timing model

Let:

- N be the number of image lines.
- i be a zero-based line index, from 0 through N - 1.
- e be the archived line exposure duration in milliseconds.
- s be the sampling factor.
- t0 be the SCLK-derived ephemeris-time reference.

Nominal line period:

    period = e * s / 1000

Nominal line epoch:

    t_nominal(i) = t0 + i * period

ISIS-style modeled line-center epoch:

    t_center(i) = t0 + (i + 0.5) * period

First-to-last nominal line offset:

    (N - 1) * period

Full nominal acquisition duration:

    N * period

For T01:

| Quantity | Seconds |
| --- | ---: |
| Nominal line period | 0.001877 |
| Half-line interval | 0.0009385 |
| First-to-last nominal offset | 13.452459 |
| Full nominal duration | 13.454336 |

Nominal offsets are calculated using Decimal arithmetic.
SPICE ephemeris-time calculations use floating-point values.

Exact decimal representation does not imply that the
archived exposure duration is physically known to arbitrary
precision.

## 7. Authentic spacecraft-clock reconciliation

The following results were obtained using the verified
local LSK and SCLK kernels.

All ET values are TDB seconds past J2000.

| Quantity | Value |
| --- | ---: |
| Commanded UTC start converted to ET | 213219206.26134333 |
| Commanded UTC stop converted to ET | 213219219.71334332 |
| SCLK-derived start ET | 213219206.26107287 |
| Commanded label duration in seconds | 13.451999992132187 |

SCLK-derived start minus commanded UTC start:

-0.00027045607566833496 seconds

The clock-derived start is approximately 0.270 ms earlier
than the commanded UTC start.

## 8. Sampled line epochs

The first, second, two central, and final image lines were
evaluated under both timing conventions.

| Zero-based line | Nominal offset (s) | Modeled center offset (s) | Nominal ET | Modeled center ET |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 0.000000 | 0.0009385 | 213219206.26107287 | 213219206.26201138 |
| 1 | 0.001877 | 0.0028155 | 213219206.26294988 | 213219206.2638884 |
| 3583 | 6.725291 | 6.7262295 | 213219212.9863639 | 213219212.98730236 |
| 3584 | 6.727168 | 6.7281065 | 213219212.98824087 | 213219212.98917937 |
| 7167 | 13.452459 | 13.4533975 | 213219219.71353188 | 213219219.7144704 |

The modeled center offset is one-half nominal line interval
later than the nominal offset.

These are modeled epochs, not independent time measurements.

## 9. Commanded stop-time comparison

| Modeled quantity | Difference from commanded stop (s) |
| --- | ---: |
| Final nominal line | 0.00018855929374694824 |
| Final modeled line center | 0.0011270642280578613 |
| Modeled acquisition end | 0.0020655393600463867 |

The nominal final-line epoch agrees most closely with the
commanded stop timestamp.

However, the commanded stop is not an independent
spacecraft-clock stop measurement. Therefore, this agreement
does not establish the correct physical exposure-center
convention for T01.

No scientific acceptance threshold is inferred from
these residuals.

## 10. Permanent implementation

Source:

src/pipeline/mro_spice_ctx_timing.py

The implementation provides:

- An immutable deterministic CTX line-timing model.
- Exact nominal and modeled center offset calculations.
- Original T01 label fingerprint verification.
- Strict observation and timing metadata checks.
- Reuse of existing PDS3 parsing utilities.
- Reuse of existing kernel-verification utilities.
- Separate conversion of UTC and spacecraft-clock values.
- Sampled nominal and modeled center ET calculations.
- Signed start-time and stop-time residuals.
- Rejection of invalid timing order.
- Kernel-pool isolation and restoration checks.
- JSON-serializable audit output.
- Explicit unresolved scientific validation flags.

Only the LSK and SCLK are required by this timing audit.

No reconstructed CK, SPK, optical geometry, or Mars-fixed
surface intersection is evaluated by this module.

## 11. Offline regression verification

Test module:

tests/test_mro_spice_ctx_timing.py

Focused regression checkpoint:

- 70 tests passed.
- 98% combined statement and branch coverage.
- 122 executable statements.
- 2 uncovered statements.
- 44 branches.
- 2 partially covered branches.

Tests use synthetic, locally fingerprinted label and kernel
fixtures and a simulated SPICE interface.

They cover valid timing calculations, invalid numerical
inputs, malformed labels, tampered artifacts, missing kernels,
kernel-pool isolation, conversion failures, simulated
symbolic-link rejection, and defensive timing-order checks.

The remaining uncovered statements are the default SpiceyPy
import and the module CLI entry point. Both were exercised
separately during authentic local execution.

Synthetic regression results do not establish independent
physical timing accuracy.

## 12. Reproduction

Authentic audit:

    python -m src.pipeline.mro_spice_ctx_timing

Focused offline regression:

    python -m pytest tests/test_mro_spice_ctx_timing.py -q

Focused statement and branch coverage:

    python -m pytest tests/test_mro_spice_ctx_timing.py --cov=src.pipeline.mro_spice_ctx_timing --cov-branch --cov-report=term-missing -q

The authentic audit requires the previously acquired original
T01 label and both time kernels.

The regression suite requires no NASA downloads or genuine
mission kernels.

## 13. Scientific status

| Validation criterion | Status |
| --- | --- |
| Original local label fingerprint | Verified |
| Local LSK and SCLK fingerprints | Verified |
| Clock-derived start evaluated | Yes |
| Nominal timing convention evaluated | Yes |
| ISIS-style center convention evaluated | Yes |
| Kernel pool restored | Yes |
| Independent NASA checksum authentication | Not verified |
| Independent per-line timing accuracy | Not verified |
| Physical exposure-center convention | Not verified |
| Pixel-level camera geometry | Not verified |
| Scientific processing approval | False |

## 14. Remaining research requirements

Before scientifically defensible CTX surface projection,
the project must still investigate:

- Recorded image samples versus science-detector samples.
- Detector indexing and coordinate conventions.
- Focal-plane coordinate transformations.
- Archived optical distortion equations.
- Historical calibration applicability.
- Line-level spacecraft attitude and position evaluation.
- Mars-fixed reference frames and surface intersection.
- Independent geometric validation.

The timing audit establishes one necessary foundation
for subsequent geometry research. It does not establish
a complete CTX camera model.
