# NASA CTX PDS3 Attached-Label Provenance Audit

## 1. Research purpose

Studying Redhead investigates Mars using authentic planetary
observations. This audit establishes reproducible metadata
provenance for three Mars Reconnaissance Orbiter Context
Camera (CTX) Experiment Data Records (EDRs).

The purpose is to verify archived label identity, consistency,
basic image-record layout, acquisition chronology, and
reported data-quality flags.

This audit does not certify image pixels, geometric accuracy,
CTX-to-MOLA alignment, or scientific processing readiness.

## 2. Dataset and observation inventory

Archive dataset: MRO-M-CTX-2-EDR-L0-V1.0
Instrument: CTX
Target: Mars
Label format: attached PDS3
Original products: NASA Planetary Data System archive
Discovery metadata: NASA Orbital Data Explorer (ODE)

Observations:

| Product ID | Volume | Acquisition start (UTC, as labelled) | Orbit | Quality |
|---|---|---|---:|---|
| P02_001754_2021_XI_22N281W | MROX_0022 | 2006-12-11 03:06:05.008 | 1754 | ERROR |
| P03_002176_2024_XI_22N283W | MROX_0039 | 2007-01-13 00:14:39.013 | 2176 | OK |
| T01_000883_2006_XI_20N281W | MROX_0005 | 2006-10-04 07:32:21.079 | 883 | OK |

Product creation timestamps are distinct from observation
acquisition timestamps.

## 3. Metadata acquisition

The original CTX EDR labels are embedded at the beginning
of their IMG files.

Acquisition used bounded HTTP byte-range requests with:

- HTTP 206 Partial Content required
- Exact Content-Range validation
- Explicit byte-count limits
- Identity content encoding
- Redirects disabled
- No acceptance of HTTP 200 full-body delivery

P02 was extracted from a previously verified 65,536-byte
prefix. P03 and T01 were retrieved with initial 4,096-byte
probes followed by exact 5,056-byte label requests.

No complete IMG raster was downloaded.

Extracted local label files are stored in:

artifacts/ctx_ode/pds3_labels/

The archived labels are local research inputs and are not
included as source-code dependencies in the repository.

## 4. Pinned label fingerprints

SHA-256 values of the extracted attached-label records:

P02:
d390c9549565ab2968d8d3d3045382035ad6b055d8a7836cdd170adbc28b2356

P03:
7d93b24c4069531d8e8045eaa080929f2f6f25238694fed7171f845533400113

T01:
c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc

These fingerprints identify bytes recovered during this
research workflow. They are not independently authenticated
NASA digital signatures.

## 5. Record-layout verification

All three products report:

- RECORD_TYPE = FIXED_LENGTH
- RECORD_BYTES = 5056
- LABEL_RECORDS = 1
- ^IMAGE = 2
- LINE_SAMPLES = 5056
- SAMPLE_BITS = 8

The attached label occupies the first 5,056-byte record.
The image begins at byte offset 5,056.

| Product | Lines | Expected complete IMG bytes | HTTP-reported IMG bytes | Match |
|---|---:|---:|---:|---|
| P02 | 7168 | 36246464 | 36246464 | Yes |
| P03 | 20480 | 103551936 | 103551936 | Yes |
| T01 | 7168 | 36246464 | 36246464 | Yes |

This establishes consistency between declared record layouts
and previously observed HTTP file lengths.

It does not verify every byte of the remote IMG files or
prove that the image pixels are scientifically valid.

## 6. Offline provenance validation

Implementation:

src/pipeline/ctx_pds3_label_audit.py

Synthetic regression tests:

tests/test_ctx_pds3_label_audit.py

Execute:

python -m src.pipeline.ctx_pds3_label_audit

The audit verifies:

- Exact pinned label SHA-256 hashes
- Original saved ODE discovery-response SHA-256
- Expected product inventory and archive volumes
- PDS version, record type, target, instrument, dataset
- Product identifiers and embedded IMG filenames
- Record lengths, label boundaries, and image pointers
- Image sample layout and declared image dimensions
- Orbit identifiers and product creation timestamps
- Chronologically valid acquisition intervals
- Archived data-quality flags

The validator rejects inconsistent metadata rather than
silently correcting or ignoring it.

The saved ODE discovery response is hash-checked, but this
does not independently authenticate NASA's upstream archive.

## 7. Observation quality screening

P02 reports:

DATA_QUALITY_DESC = ERROR

P03 and T01 report:

DATA_QUALITY_DESC = OK

P02 remains in the provenance inventory and is explicitly
flagged for further scientific quality review.

An OK flag is an archived quality indication. It does not
prove geometric registration, absence of all artefacts, or
suitability for a particular scientific analysis.

No observation is approved for image processing solely
because its metadata audit passed.

## 8. Relationship to CTX footprint validation

The preceding footprint audit checked saved ODE geographic
polygons and their consistency with ODE KML centre points.

Those checks do not establish that IMG pixels are registered
to the polygons or to a MOLA elevation grid.

The three candidate footprints have no pairwise overlap.
This limits direct overlap-based cross-comparisons between
the selected CTX observations.

Independent image geometry and coordinate-reference review
remain necessary.

## 9. Read-only research API

Endpoint:

GET /api/v1/audits/ctx_pds3_label

Report file:

artifacts/ctx_ode/ctx_pds3_label_audit.json

The endpoint serves an existing local audit report. It does
not fetch NASA resources, regenerate the report, validate
its current freshness, or modify the underlying observations.

Report generation and API consumption are separate actions.

The API must not convert metadata-integrity success into
scientific-processing approval.

## 10. Scientific limitations

The following remain unverified:

- Complete IMG raster byte integrity
- Detailed cause and extent of P02's ERROR condition
- CTX detector and instrument calibration
- Missing image rows, gaps, or other imaging artefacts
- Independent spacecraft geometry and SPICE reconciliation
- Planetary coordinate conventions and map projections
- Pixel-to-footprint georeferencing
- CTX-to-MOLA spatial alignment
- Geographically separated modelling evaluation
- Scientific validity of downstream anomaly detection

The current active pipeline profile is an Earth smoke test,
not a certified Mars image-processing workflow.

## 11. Approval state

label_metadata_integrity_passed: true

all_products_data_quality_ok: false

image_georegistration_verified: false

ctx_mola_alignment_verified: false

scientific_processing_approved: false

The research may progress to additional provenance,
observation geometry, and quality investigations, but no
scientific processing is authorized by this audit alone.

## 12. Next scientific investigation

Priorities:

1. Investigate the P02 quality flag and possible image gaps.
2. Review authoritative CTX archive documentation and
   observation geometry metadata.
3. Determine the appropriate SPICE and camera model inputs.
4. Audit coordinate conventions against the selected MOLA
   product before any spatial integration.
5. Keep calibration and visualization downstream of
   independently validated scientific processing.
