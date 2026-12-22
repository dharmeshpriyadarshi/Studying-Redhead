# MRO T01 Observation-Specific Predicted CK Coverage

## 1. Purpose

This milestone establishes reproducible observation-specific
coverage reconciliation for a selected CTX observation using
authentic NASA MRO SPICE kernels.

This is a coverage-availability audit, not spacecraft
attitude validation or camera geometry reconstruction.

## 2. Observation provenance

CTX product:

T01_000883_2006_XI_20N281W

Acquisition start (UTC):

2006-10-04T07:32:21.079000

Acquisition stop (UTC):

2006-10-04T07:32:34.531000

Audited CTX label SHA-256:

c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc

Associated meta-kernel:

mro_2006_v12.tm

The permanent audit obtains observation timestamps
from the existing MRO provenance report rather than
hardcoding them in the runtime implementation.

## 3. Authentic supporting kernels

All fingerprints below were calculated locally.
Independent NASA checksum authentication is not claimed.

### Leap-seconds kernel

File: naif0012.tls
Size: 6558 bytes

SHA-256:

c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5

### Spacecraft-clock kernel

File: mro_sclkscet_00094_65536.tsc
Size: 29228 bytes

SHA-256:

690523572c85b67942c0d91efab4df08f6ee790d611fb6c226e845ad60a515af

### Frame kernel

File: mro_v16.tf
Size: 118674 bytes

SHA-256:

aa7390e218910c9bd9733d1ab40800bc467e9ecc5cf7be9286ceb6afb552132e

### Predicted CK

File: mro_sc_psp_060924_061013p.bc
Size: 11784192 bytes

SHA-256:

ae277bc5882772b963fb70f2de051f4aee6f209ebdd1bc472d8106c4eb8dc80a

The kernel is classified as a predicted CK.

It must not be represented as reconstructed
telemetry-based spacecraft pointing.

All authentic kernels remain in ignored local
research-artifact storage.

## 4. Frame and clock association

Authentic frame-kernel verification established:

CK object ID: -74000
Associated SPK object ID: -74
Associated SCLK ID: -74
Spacecraft frame: MRO_SPACECRAFT

The association was verified using the archived
frame declaration and CSPICE ckmeta().

## 5. Time conversion results

The archived LSK and SCLK were used to convert
the audited UTC observation timestamps into ET
and continuous encoded spacecraft-clock ticks.

### Observation start

UTC: 2006-10-04T07:32:21.079000

ET (TDB seconds past J2000):

213219206.26134333

Encoded SCLK ticks:

216170075025.06924

### Observation stop

UTC: 2006-10-04T07:32:34.531000

ET (TDB seconds past J2000):

213219219.71334332

Encoded SCLK ticks:

216170078468.78125

The ET/SCLK numerical round-trip residual was
approximately 0.0000298023 milliseconds at
both endpoints.

This demonstrates internal numerical consistency.

It does not independently validate the absolute
accuracy of the archived clock correlation.

## 6. Authentic predicted CK coverage

CK object ID: -74000

Coverage function: ckcov

Angular velocity required: true
Coverage level: INTERVAL
Coverage tolerance: 0.0
Time system: SCLK

Merged interpolation intervals: 1

Interval start:

215953231656.06912

Interval end:

216363573567.11282

All interval boundaries are encoded SCLK ticks.

The entire T01 observation interval was contained
within this reported interpolation interval.

Full observation coverage: true

Containing interval index: 0

Coverage margin before the observation:

216843369.00012207 encoded SCLK ticks

Coverage margin after the observation:

193495098.3315735 encoded SCLK ticks

These margins are tick differences, not
physical time durations in seconds.

## 7. Permanent implementation

Observation coverage reconciliation:

src/pipeline/mro_spice_observation_coverage.py

Authentic T01 audit:

src/pipeline/mro_spice_t01_audit.py

Offline regression tests:

tests/test_mro_spice_observation_coverage.py

tests/test_mro_spice_t01_audit.py

The permanent audit:

- Reads the existing provenance report.
- Validates the expected observation and kernel references.
- Checks local kernel sizes and SHA-256 fingerprints.
- Requires an initially empty SPICE kernel pool.
- Loads the supporting LSK, SCLK and FK.
- Verifies CK-to-SCLK association.
- Obtains authentic CK interpolation coverage.
- Converts observation timestamps into encoded SCLK.
- Checks complete observation containment.
- Restores the loaded-kernel inventory.
- Preserves explicit scientific limitations.

## 8. Reproduction

Activate the project Python environment.

Run the permanent authentic audit:

python -m src.pipeline.mro_spice_t01_audit

Run the offline regression tests:

python -m pytest tests/test_mro_spice_observation_coverage.py tests/test_mro_spice_t01_audit.py -v

The authentic audit requires the four previously
acquired local NASA kernels.

Offline regression tests use synthetic fixtures
and simulated CSPICE interfaces.

No NASA binary downloads are required by
the offline test suite.

## 9. Scientific interpretation

The verified result establishes that the selected
authentic predicted CK reports interpolation
coverage throughout the complete T01 observation.

The result does not establish:

- Independent NASA checksum authentication.
- Absolute spacecraft-clock correlation accuracy.
- Reconstructed CK pointing coverage.
- Authentic SPK binary trajectory coverage.
- Accuracy of predicted spacecraft attitude.
- Availability of every instrument frame transform.
- Valid CTX camera geometry.
- CTX-to-MOLA registration accuracy.

The audit does not perform a camera pointing
transformation or a surface intersection.

Scientific status:

predicted_ck_t01_coverage: true

clock_correlation_accuracy_verified: false

reconstructed_ck_coverage_verified: false

spk_binary_coverage_verified: false

spacecraft_attitude_accuracy_verified: false

camera_geometry_reconstructed: false

scientific_processing_approved: false

## 10. Next scientific requirements

The next investigation should verify authentic
SPK trajectory coverage for T01 and investigate
reconstructed CK availability.

Subsequent work must validate the complete
spacecraft and CTX instrument frame chain before
attempting scientific camera reconstruction.

Predicted coverage alone must not be used
to certify planetary geospatial outputs.
