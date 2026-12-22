# MRO T01 Navigation Coverage Verification

## 1. Research objective

This milestone verifies authentic MRO spacecraft trajectory
and reconstructed spacecraft-orientation coverage for the
selected CTX observation T01.

It extends the earlier predicted CK and spacecraft-clock
verification.

The findings concern navigation-data availability only.

No spacecraft attitude accuracy, camera geometry or
planetary geospatial accuracy is certified.

## 2. Observation identification

CTX product:

T01_000883_2006_XI_20N281W

Acquisition start UTC:

2006-10-04T07:32:21.079000

Acquisition stop UTC:

2006-10-04T07:32:34.531000

Audited CTX label SHA-256:

c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc

Meta-kernel reference:

mro_2006_v12.tm

The permanent audit reuses the established provenance
and observation-specific predicted CK audit.

## 3. Authentic trajectory SPK

Filename:

mro_psp1.bsp

Expected and observed size:

197176320 bytes

Locally calculated SHA-256:

50f32de03a2fd4acdcb0adf8e76d9e3faacbb9bf3411452bf14c08b7f5918c86

Binary identification:

DAF/SPK

Object inventory:

-74

Coverage time system:

TDB seconds past J2000

Merged coverage intervals: 1

Internal coverage gaps: 0

Coverage interval:

Start: 211315200.0
End:   220885265.18391928

## 4. T01 trajectory coverage

T01 start ET:

213219206.26134333

T01 end ET:

213219219.71334332

Both observation boundaries are contained within
the same authentic SPK coverage interval.

Complete T01 SPK coverage: true

Margin before observation:

1904006.2613433301 seconds

Margin after observation:

7666045.4705759585 seconds

These are ET coverage margins, not accuracy
estimates or orbit-position uncertainties.

## 5. Authentic reconstructed CK candidate

Filename:

mro_sc_psp_061003_061009.bc

Expected and observed size:

219461632 bytes

Locally calculated SHA-256:

c2462cdd8d80dd6d346252afcc95725308b601268c7a62da17fb7f236d176efd

Binary identification:

DAF/CK

Object inventory:

-74000

Classification:

Primary reconstructed spacecraft-orientation candidate
identified through the archived provenance records.

The binary inspection verifies coverage and object IDs;
it does not independently certify the reconstruction
method or pointing accuracy.

Associated spacecraft clock:

-74

## 6. Reconstructed CK coverage

CSPICE function:

ckcov

Coverage tolerance:

0.0

Output time system:

Encoded SCLK ticks

Results:

SEGMENT, needav=False:
1 interval, complete T01 coverage.

SEGMENT, needav=True:
1 interval, complete T01 coverage.

INTERVAL, needav=False:
3 intervals, complete T01 coverage.

INTERVAL, needav=True:
3 intervals, complete T01 coverage.

Angular-velocity-supported interpolation coverage
was reported throughout the complete T01 observation.

## 7. Reconstructed interpolation intervals

The following are the three merged interpolation
intervals obtained using needav=True.

Interval 1:

216141008515.72794
to
216291303523.1166

Interval 2:

216291857279.50446
to
216291874432.3756

Interval 3:

216291903617.81793
to
216295852615.45837

There are two internal gaps between these intervals.

The gaps are outside the T01 observation interval.

T01 start:

216170075025.06924 encoded SCLK ticks

T01 end:

216170078468.78125 encoded SCLK ticks

The complete observation lies inside interval 1.

Complete T01 reconstructed CK interpolation
coverage: true

No physical durations are inferred directly
from encoded SCLK tick differences.

## 8. Scientific interpretation

The authentic archive files report:

- Spacecraft trajectory coverage throughout T01.
- Predicted orientation coverage throughout T01.
- Reconstructed orientation coverage throughout T01.
- Reconstructed interpolation coverage with angular
  velocity required throughout T01.

The reconstructed CK has two later interpolation gaps,
neither affecting this observation.

SPK coverage verifies the availability of ephemeris
segments, not the accuracy of spacecraft position.

CK interpolation coverage verifies the availability
of attitude information under the tested settings,
not the accuracy of the pointing solution.

## 9. Permanent implementation

Source:

src/pipeline/mro_spice_t01_navigation.py

Offline tests:

tests/test_mro_spice_t01_navigation.py

The implementation reuses:

- mro_spice_provenance.py
- mro_spice_t01_audit.py
- mro_spice_binary_coverage.py
- mro_spice_observation_coverage.py

The permanent audit verifies local kernel fingerprints,
checks archived candidate references, extracts SPK
and CK coverage, and reconciles coverage against T01.

It does not require loading the SPK or reconstructed CK
into the global SPICE furnished-kernel inventory.

## 10. Reproduction

Run the authentic local navigation audit:

python -m src.pipeline.mro_spice_t01_navigation

Run the offline regression tests:

python -m pytest tests/test_mro_spice_t01_navigation.py -v

The authentic audit requires previously acquired
local NASA SPICE kernels.

Offline tests use synthetic SPICE responses and
synthetic kernel fixtures.

No network acquisition is required for CI testing.

## 11. Integrity limitations

All SHA-256 fingerprints were calculated locally.

Independent NASA-published checksum authentication
has not been established for these binaries.

The original acquisition system did not support
resuming interrupted transfers.

Large binary downloads were therefore acquired
using staged HTTP byte-range transfers.

The completed files were checked for expected
size, SPICE binary signatures and local SHA-256
before protected publication.

Authentic NASA binaries remain outside Git
in ignored research-artifact storage.

## 12. Outstanding scientific requirements

The following have not been established:

- Independent NASA checksum authentication.
- Accuracy of the archived trajectory solution.
- Accuracy of reconstructed spacecraft pointing.
- Complete CTX instrument frame-chain validation.
- Camera distortion and geometric calibration.
- Valid ray-surface intersections on Mars.
- CTX-to-MOLA registration accuracy.
- Spatially independent validation of derived outputs.

Required scientific flags:

independent_nasa_checksums_verified: false

trajectory_accuracy_verified: false

spacecraft_attitude_accuracy_verified: false

camera_geometry_reconstructed: false

scientific_processing_approved: false

## 13. Next research phase

The next phase should audit the spacecraft-to-CTX
instrument frame chain, relevant instrument kernels,
and camera geometry definitions.

Actual pointing transformations should be tested
at observation-specific epochs before camera
reconstruction or surface intersection is approved.

Navigation coverage alone must not be treated as
complete scientific geometry validation.
