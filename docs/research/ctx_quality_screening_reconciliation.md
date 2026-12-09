# CTX Observation Screening and Cross-Audit Reconciliation

## Scope

This work extends the Studying Redhead research pipeline
using authentic archived NASA CTX observation metadata.

It reconciles existing evidence rather than deriving
new spacecraft geometry or processing image pixels.

## Source evidence

The research inputs are:

1. Saved NASA ODE discovery records.
2. Previously acquired PDS3 attached-label records.
3. Previously verified ODE footprint archives.
4. Offline, pinned metadata-integrity checks.

All three observations belong to the CTX EDR dataset:

MRO-M-CTX-2-EDR-L0-V1.0

## Archived observation quality

| Observation | Label quality | Screening disposition |
|---|---|---|
| P02_001754_2021_XI_22N281W | ERROR | Hold for quality review |
| P03_002176_2024_XI_22N283W | OK | Candidate for geometry review |
| T01_000883_2006_XI_20N281W | OK | Candidate for geometry review |

P02 remains in the provenance inventory.

An ERROR label requires investigation of possible
acquisition or transmission problems before using
the image scientifically.

An OK label does not independently establish
pixel integrity, geometric accuracy, or calibration.

No observation is approved for scientific processing.

## Observation screening

Implementation:

src/pipeline/ctx_observation_screen.py

Tests:

tests/test_ctx_observation_screen.py

The screening process revalidates the saved label
evidence, checks pinned label identities and archived
quality flags, and assigns conservative dispositions.

Its output does not contain calibrated imagery.

Generated local report:

artifacts/ctx_ode/ctx_observation_screen.json

## Cross-audit reconciliation

Implementation:

src/pipeline/ctx_cross_audit.py

Tests:

tests/test_ctx_cross_audit.py

The cross-audit independently reruns existing
offline metadata auditors and checks agreement
between their product inventories.

Its checks include:

- Product identifier completeness and uniqueness.
- Agreement on archived volume identifiers.
- Agreement on pinned label identities.
- Agreement on archived quality flags.
- Agreement on quality-hold dispositions.
- Presence of existing footprint-integrity evidence.
- Completeness of footprint-pair inventory.
- Preservation of unapproved scientific states.

Generated local report:

artifacts/ctx_ode/ctx_cross_audit.json

The reconciliation audit establishes consistency
among existing audit results.

It is not an independent reconstruction of the
CTX camera model, spacecraft position or footprint
derivation method.

## Footprint interpretation

The three existing footprints have no pairwise
geographic overlap in their ODE metadata.

This is not evidence of image-to-image registration,
nor proof that the original IMG pixels align with
the archived polygons.

Polygon overlap is measured in longitude-latitude
coordinate space for metadata checking.

It is not a calibrated planetary surface-area
measurement.

## Read-only API

GET /api/v1/audits/ctx_observation_screen

GET /api/v1/audits/ctx_cross_audit

These endpoints serve locally generated reports
through the existing fixed audit-file allowlist.

The HTTP layer does not rerun the scientific
auditors or independently authenticate the
contents of a previously generated report.

The API does not download planetary imagery
or execute scientific modelling.

## Unresolved scientific requirements

The following remain outstanding:

- Full CTX IMG integrity.
- Explanation and extent of P02 quality problems.
- CTX camera and detector calibration.
- Independent spacecraft geometry verification.
- SPICE kernel provenance and applicability.
- Planetary longitude and latitude conventions.
- Image-to-footprint spatial registration.
- CTX-to-MOLA coordinate compatibility.
- CTX-to-MOLA geometric alignment.
- Scientific evaluation of model outputs.

The current Earth smoke-test pipeline remains
separate from certified Mars data processing.

## Scientific approval

image_pixel_integrity_verified: false

image_georegistration_verified: false

ctx_mola_alignment_verified: false

scientific_processing_approved: false

No scientific certification is granted by
successful metadata screening or reconciliation.
