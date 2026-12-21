# MRO SPICE Runtime and Binary Coverage Verification

## 1. Research scope

This milestone establishes a reproducible Python SPICE
runtime and initial read-only SPK/CK binary inspection.

It extends the previously verified MRO geometry
provenance and controlled kernel acquisition systems.

The implementation supports:

- SPICE runtime and leap-seconds kernel verification.
- SPK object identification and ephemeris coverage.
- CK object identification and coverage inspection.
- CK segment and interpolation interval separation.
- Local binary size and SHA-256 verification.
- Explicit scientific uncertainty and approval flags.

Actual SPK binary inspection remains outstanding.

Successful binary inspection does not independently
establish valid spacecraft or CTX camera geometry.

## 2. Runtime environment

Verification date: 2026-12-20

Python: 3.11.9
SpiceyPy: 8.4.0
CSPICE toolkit: CSPICE_N0067
NumPy: 1.26.4
SciPy: 1.12.0
Rasterio: 1.3.9

SpiceyPy was added to:

- requirements.txt
- requirements.lock.txt
- requirements-dev.lock.txt

The existing scientific package versions were
preserved during installation.

## 3. Authentic leap-seconds kernel verification

Kernel: naif0012.tls

Local location:

artifacts/mro_spice/kernels/lsk/naif0012.tls

Size: 6558 bytes

Locally recorded SHA-256:

c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5

The kernel was loaded using SpiceyPy.

A controlled UTC-to-ET-to-UTC round-trip succeeded.

Original UTC:

2006-10-04T07:32:21.079

Computed ephemeris time:

213219206.26134333

Recovered UTC:

2006-10-04T07:32:21.079

The runtime test verified that the loaded-kernel
inventory was restored after the operation.

This test does not establish spacecraft-clock
conversion or spacecraft geometry.

## 4. Binary inspection architecture

Runtime module:

src/pipeline/mro_spice_runtime.py

Binary coverage module:

src/pipeline/mro_spice_binary_coverage.py

Regression tests:

- tests/test_mro_spice_runtime.py
- tests/test_mro_spice_binary_coverage.py
- tests/test_mro_spice_ck_coverage.py

The regression tests use synthetic kernel contents
and simulated SPICE interfaces.

They do not require archived NASA binary files.

SPK inspection uses:

- spkobj
- spkcov
- wncard
- wnfetd

CK inspection uses:

- ckobj
- ckcov
- wncard
- wnfetd

The binary inspection functions operate on filenames
without furnishing their kernels into the global
SPICE loaded-kernel inventory.

SPK coverage is expressed in ephemeris time:
TDB seconds past J2000.

CK coverage is initially expressed in encoded
spacecraft-clock ticks.

These time representations are not interchangeable.

## 5. Authentic predicted CK acquisition

Kernel:

mro_sc_psp_060924_061013p.bc

Source: NASA NAIF archived MRO SPICE collection.

Kernel classification: predicted spacecraft orientation.

Local location:

artifacts/mro_spice/kernels/ck/mro_sc_psp_060924_061013p.bc

File size:

11784192 bytes

Locally calculated SHA-256:

ae277bc5882772b963fb70f2de051f4aee6f209ebdd1bc472d8106c4eb8dc80a

The binary identification word was verified:

DAF/CK

The local fingerprint was independently recalculated
after acquisition and matched the recorded value.

No independently authenticated NASA checksum has
yet been established.

The kernel remains an ignored research artifact,
not a source-controlled binary dependency.

## 6. Authentic CK segment inventory

The DAF header reports:

- Double descriptor components: 2
- Integer descriptor components: 6

DAF segments: 2

CK object ID:

-74000

Reference frame ID:

-74900

CK data types:

Type 3: 2 segments

Angular velocity data:

Present in both segments.

Segment 1 encoded SCLK boundaries:

Start: 215953231656.06912
End:   216177816901.09604

Segment 2 encoded SCLK boundaries:

Start: 216177816901.09604
End:   216363573567.11282

The independent CKOBJ inventory agreed with
the object identifiers extracted from DAF descriptors.

## 7. Authentic CK coverage

The CK was inspected using:

Object ID: -74000
Coverage tolerance: 0.0
Output time system: SCLK

For needav=False:

SEGMENT coverage:
- Merged intervals: 1
- Internal gaps: 0

INTERVAL coverage:
- Merged intervals: 1
- Internal gaps: 0

For needav=True:

Both SEGMENT and INTERVAL coverage matched the
corresponding needav=False results.

Merged coverage boundaries:

Start: 215953231656.06912
End:   216363573567.11282

All boundaries are encoded spacecraft-clock ticks.

No conversion into physical seconds or UTC is
claimed from these tick values.

The permanent inspect_ck implementation was
also executed against the authentic binary.

Its reported object inventory and coverage agreed
with the direct CSPICE inspection.

The SPICE loaded-kernel inventory remained unchanged.

## 8. Scientific interpretation

For the inspected predicted CK and object -74000,
CSPICE returned one continuous interpolation
coverage interval under the tested settings.

This is evidence of reported binary pointing
coverage, not independent verification of
spacecraft attitude accuracy.

Predicted orientation must remain distinguished
from reconstructed telemetry-based orientation.

The following remain unverified:

- Independent NASA checksum authentication.
- Real SPK binary object and temporal coverage.
- Appropriate SCLK kernel loading and conversion.
- Observation-specific T01 pointing availability.
- Correct spacecraft and instrument frame chains.
- Attitude accuracy and uncertainty.
- Camera geometry reconstruction.
- CTX-to-MOLA registration.

No scientific processing approval is granted.

scientific_processing_approved: false

planetary_data_scientifically_certified: false

## 9. Reproducible local commands

Run the offline SPICE regression tests:

python -m pytest tests/test_mro_spice_runtime.py tests/test_mro_spice_binary_coverage.py tests/test_mro_spice_ck_coverage.py -v

Verify the authentic LSK runtime:

python -m src.pipeline.mro_spice_runtime

Inspect the existing acquisition inventory:

python -m src.pipeline.mro_spice_acquisition

Acquiring an authentic binary requires the
separate controlled retrieval workflow.

The acquisition command rejects an existing
destination rather than overwriting it.

Actual NASA binary files are not required
for the offline regression suite.

## 10. Implementation limitations

The current inspection functions do not provide:

- A general automatic coverage-window sizing strategy.
- Automatic retries for binary acquisition.
- Automatic resume of interrupted downloads.
- Independent NASA checksum authentication.
- SCLK-to-ET coverage conversion.
- Observation-specific coverage reconciliation.
- SPK/CK combined geometry verification.

Coverage-window capacity must be reviewed when
inspecting future CKs with many intervals.

The authentic CK inspected in this milestone
returned only one merged interpolation interval.

## 11. Next scientific milestone

The next development phase should:

1. Acquire and verify the relevant MRO SCLK kernel.
2. Establish spacecraft-clock identity and conversion.
3. Map CTX observation timestamps into encoded SCLK.
4. Assess observation-specific predicted CK coverage.
5. Acquire and inspect an appropriate trajectory SPK.
6. Compare predicted and reconstructed CK evidence.
7. Audit supporting frame and instrument definitions.
8. Document gaps and uncertainties before geometry.

No camera geometry or registration should be
approved until the necessary evidence is verified.

## 12. Reference documentation

NASA NAIF CK coverage:

https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/ckcov_c.html

NASA NAIF CK required reading:

https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/ck.html

NASA NAIF SCLK required reading:

https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/req/sclk.html

NASA NAIF SPK coverage:

https://naif.jpl.nasa.gov/pub/naif/toolkit_docs/C/cspice/spkcov_c.html
