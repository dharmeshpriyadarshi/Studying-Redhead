# MRO SPICE Observation Geometry Provenance

## 1. Research objective

Studying Redhead aims to investigate Martian surface
observations using authentic planetary data.

This research task establishes an offline, reproducible
SPICE metadata provenance inventory for three Mars
Reconnaissance Orbiter Context Camera (CTX) observations.

The objective is to identify candidate spacecraft
trajectory and orientation kernels, verify archived
metadata identity, and preserve supporting kernel
dependencies.

This is a metadata provenance audit.

It does not calculate spacecraft positions, spacecraft
orientation, camera geometry, or image registration.

## 2. Source observations

The investigation uses three previously validated
NASA CTX Experiment Data Records.

Dataset:

MRO-M-CTX-2-EDR-L0-V1.0

Observations:

| Product | Acquisition start | Archived quality |
|---|---|---|
| T01_000883_2006_XI_20N281W | 2006-10-04T07:32:21.079 | OK |
| P02_001754_2021_XI_22N281W | 2006-12-11T03:06:05.008 | ERROR |
| P03_002176_2024_XI_22N283W | 2007-01-13T00:14:39.013 | OK |

The original CTX PDS3 labels were acquired using
bounded HTTP byte-range requests.

Their SHA-256 fingerprints remain pinned in:

src/pipeline/ctx_pds3_label_audit.py

No complete CTX IMG rasters were acquired.

P02 remains subject to additional image-quality review.

## 3. NASA MRO SPICE archive

The SPICE metadata originates from the archived
Mars Reconnaissance Orbiter SPICE dataset:

MRO-M-SPICE-6-V1.0

The following locally preserved evidence was examined:

- Two detached SPK labels.
- Four detached CK labels.
- Two annual text meta-kernels.

The archived source files are stored beneath:

artifacts/mro_spice/

All metadata files are checked against SHA-256
fingerprints recorded in the provenance auditor.

These fingerprints identify the downloaded bytes.
They are not independent NASA digital signatures.

## 4. Candidate spacecraft trajectory kernels

Two archived SPK labels were acquired:

| SPK file | Label SHA-256 |
|---|---|
| mro_psp1.bsp | 723bc69f159275d63ead0f0d332e1e3d921760db639298065bc1c5daaae4337e |
| mro_psp2.bsp | 1fa3c51698ec96ac793cd041d01a41cdc4e7272d93613c35896197a733630036 |

Declared time intervals:

mro_psp1.bsp:
2006-09-12T06:38:55 through 2007-01-01T01:00:00

mro_psp2.bsp:
2007-01-01T00:00:00 through 2007-04-01T01:00:00

Preliminary candidate associations:

| Observation | Candidate SPK |
|---|---|
| T01 | mro_psp1.bsp |
| P02 | mro_psp1.bsp |
| P03 | mro_psp2.bsp |

Each CTX acquisition interval falls within its
associated SPK label's declared time interval.

The binary SPK files have not been downloaded or inspected.

Internal ephemeris coverage, object identifiers,
reference frames, and trajectory accuracy remain
unverified.

## 5. Candidate spacecraft orientation kernels

Four archived CK detached labels were acquired.

| CK file | Label SHA-256 |
|---|---|
| mro_sc_psp_061205_061211.bc | 2947d780f8f7f305c783879614c90d4b4a78cdad4324fa47d9387a40046e4a7c |
| mro_sc_psp_070109_070115.bc | f8a33c5254e83434aed8876450b1a500b3e8210febec5307c00c2988333a1bd2 |
| mro_sc_psp_061003_061009.bc | 0571f10886e962c194c199c6dcd910b0b6de28e425e33e42e464cc5e0746fa7b |
| mro_sc_psp_060924_061013p.bc | 468d9107b5af62745eb75ccaf5c770af8ec937f7c09d6c73ca33ea71f25d19b5 |

Candidate associations:

| Observation | Primary CK candidate | Alternative |
|---|---|---|
| P02 | mro_sc_psp_061205_061211.bc | None selected |
| P03 | mro_sc_psp_070109_070115.bc | None selected |
| T01 | mro_sc_psp_061003_061009.bc | mro_sc_psp_060924_061013p.bc |

The primary candidates have filenames associated
with telemetry-based spacecraft orientation.

The alternative T01 filename is associated
with predicted spacecraft orientation.

These categories are filename-derived classifications.

They do not independently establish spacecraft
orientation accuracy or uninterrupted coverage.

Each candidate's PDS3 label interval contains
the relevant CTX acquisition interval.

## 6. Archived meta-kernels

Two NASA text meta-kernels were retrieved.

mro_2006_v12.tm

SHA-256:
741c4efc3697a50ce10b7c2f00d4d42305877fb6f493009762d509ecbaf0758d

mro_2007_v12.tm

SHA-256:
f763e8266dfc46a52b4447954cceaca219a0eeb819329b8369e9085d3ea6c89e

The meta-kernels provide archived references to
SPICE resources associated with their respective
observation periods.

They are treated as provenance inventories.

They have not been loaded into a SPICE runtime.

## 7. Supporting kernel dependencies

The examined meta-kernels reference the following
supporting resources.

| Kernel type | 2006 inventory | 2007 inventory |
|---|---|---|
| FK | mro_v16.tf | mro_v15.tf |
| CTX IK | mro_ctx_v11.ti | mro_ctx_v11.ti |
| LSK | naif0012.tls | naif0011.tls |
| SCLK | mro_sclkscet_00094_65536.tsc | mro_sclkscet_00061_65536.tsc |

The auditor also extracts the PCK reference from
each corresponding meta-kernel.

The original reference associations are preserved
for each observation.

Different kernel versions must not be combined
without a separate compatibility and applicability
assessment.

These supporting kernels have not been independently
downloaded, hash-verified, or loaded.

## 8. Spacecraft clock limitations

The original CTX labels include spacecraft-clock
start counts.

However, their spacecraft-clock stop-count fields
are reported as N/A.

This audit does not invent missing clock values.

It also does not perform spacecraft-clock conversion.

Clock parsing and conversion require appropriate
SPICE spacecraft-clock information and verification
of the relevant clock partition and time system.

The relationship between observation UTC timestamps
and the required CK encoded spacecraft-clock times
remains unverified.

## 9. Offline provenance implementation

Source module:

src/pipeline/mro_spice_provenance.py

Regression tests:

tests/test_mro_spice_provenance.py

Execute the audit using:

python -m src.pipeline.mro_spice_provenance

The implementation revalidates:

- Original CTX label provenance.
- Pinned SPK detached-label fingerprints.
- Pinned CK detached-label fingerprints.
- Archived SPICE dataset identifiers.
- Kernel product identifiers and kernel types.
- Pinned meta-kernel fingerprints.
- Meta-kernel kernel-load references.
- Observation-to-kernel label time containment.
- Candidate CK filename classifications.
- Required supporting-kernel reference inventory.
- Preservation of unverified scientific states.

The auditor operates entirely on existing local files.

No network requests are performed.

## 10. Generated research artifact

The audit writes:

artifacts/mro_spice/ctx_geometry_provenance_audit.json

The report contains three observation records,
associated candidate SPK and CK metadata, and
references to supporting SPICE resources.

The report is generated locally.

Its existence does not establish independent
scientific certification.

## 11. Regression testing

The initial implementation passed 31 offline
regression tests.

The tests cover:

- Modified metadata fingerprints.
- Incorrect kernel product identifiers.
- Invalid dataset or kernel types.
- Invalid label time intervals.
- Duplicate PDS3 metadata fields.
- Missing PDS3 END markers.
- Invalid meta-kernel structure.
- Duplicate kernel references.
- Missing or ambiguous frame dependencies.
- Incorrect candidate CK coverage.
- Missing SPK or CK references.
- Incomplete observation inventories.
- Unsafe scientific approval states.

Passing these tests demonstrates the behavior
of the implemented metadata checks.

It does not independently validate orbital
or camera geometry calculations.

## 12. Scientific limitations

The following have NOT been established:

- Binary SPK segment coverage.
- Binary CK segment coverage.
- Absence of CK interpolation gaps.
- Required SPICE object and frame identifiers.
- Spacecraft-clock conversion consistency.
- Spacecraft attitude at observation times.
- Spacecraft position at observation times.
- CTX instrument pointing geometry.
- Detector and optical calibration.
- Complete original IMG pixel integrity.
- Pixel-to-footprint georeferencing.
- CTX-to-MOLA spatial alignment.
- Scientific validity of downstream models.

The selected kernel labels identify candidate
resources for later verification.

A label time-window match is insufficient
to establish usable binary kernel coverage.

## 13. Scientific approval state

archived_label_time_windows_checked: true

spk_binary_coverage_verified: false

ck_binary_coverage_verified: false

spacecraft_orientation_verified: false

spacecraft_clock_conversion_verified: false

camera_geometry_reconstructed: false

ctx_mola_alignment_verified: false

scientific_processing_approved: false

The project remains research-first.

Successful provenance validation does not
authorize scientific image processing.

## 14. Next research phase

The next phase should investigate:

1. Binary SPK segment coverage using SPICE.
2. Binary CK coverage and internal gaps.
3. Required CK object identifiers and frames.
4. Appropriate SCLK and leap-second dependencies.
5. Consistent spacecraft-clock conversions.
6. Availability of CTX instrument pointing data.
7. Coordinate compatibility with the MOLA product.

Binary kernel acquisition must be deliberate,
size-aware, and provenance-verified.

Geometry reconstruction should begin only after
these prerequisites have been established.
