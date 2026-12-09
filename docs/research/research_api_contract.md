

\# Studying Redhead — Read-only Research API



\## Purpose



Provide controlled access to research metadata for the

future React/WebGL planetary exploration interface.



The first API version does not perform scientific

processing, planetary coordinate transformations,

terrain rendering, model training, or inference.



\## Endpoints



GET /api/v1/health



Returns service availability. Does not verify NASA

network availability or scientific data readiness.



GET /api/v1/capabilities



Reports implemented components and unavailable features.



GET /api/v1/sources



Returns entries from the validated planetary source

catalog. Candidate records remain source candidates.



GET /api/v1/audits/{audit\_id}



Reads an existing local audit report through a fixed

allowlist of identifiers:



\- mola\_scientific

\- ctx\_discovery



\## Error handling



\- 404: unknown or missing audit

\- 405: unsupported HTTP method

\- 503: invalid catalog, malformed audit, oversized audit,

&#x20; or invalid scientific approval state



\## Research safeguards



No raster downloads or model inference are triggered.



Scientific processing approval remains false.



Missing research outputs are never fabricated.



The existing MOLA and CTX audits are not treated as

proof of validated planetary coordinates or calibrated

imagery.



\## Security and deployment



The initial service is designed for local development.



Only explicitly permitted local audit paths are readable.



No upload, delete, or unrestricted filesystem API exists.



No permissive CORS configuration is enabled.



Authentication, deployment hardening, resource controls,

and production monitoring remain future work.



\## Planned integration



The eventual frontend will use React with a planetary

terrain visualization engine.



Future API revisions may serve validated terrain tiles,

scientific provenance, and independently evaluated

anomaly layers after the research pipeline is ready.

## CTX footprint integrity audit

GET /api/v1/audits/ctx_footprint

Returns the previously generated, local CTX footprint
integrity report from:

artifacts/ctx_ode/ctx_footprint_audit.json

This identifier is explicitly allowlisted.

The endpoint does not download NASA files, run
geospatial processing, or generate missing reports.

A missing report returns HTTP 404.

Footprint geometry integrity does not establish
scientific image registration.

Scientific processing approval remains false.

## CTX PDS3 attached-label provenance audit

GET /api/v1/audits/ctx_pds3_label

Returns the previously generated offline report at:

artifacts/ctx_ode/ctx_pds3_label_audit.json

Generate the report locally using:

python -m src.pipeline.ctx_pds3_label_audit

The audit reads the three previously acquired attached PDS3
labels and the saved NASA ODE discovery snapshot. It checks
pinned label hashes, PDS3 record layout, product identifiers,
acquisition timing, image dimensions, and archived quality
flags.

Archived quality results:
- P02_001754_2021_XI_22N281W: ERROR
- P03_002176_2024_XI_22N283W: OK
- T01_000883_2006_XI_20N281W: OK

A successful metadata-integrity audit does not mean all
observations have acceptable image quality.

The prior HTTP IMG sizes were observed during bounded range
requests. This audit checks the recorded sizes against the
attached-label layouts; it does not independently re-download
or verify the complete IMG file contents.

The API reads the existing report without regenerating or
revalidating it. Missing reports return HTTP 404. Invalid
scientific approval states are rejected.

No full IMG rasters are downloaded by the audit or API.

Image calibration, geometric registration, CTX-MOLA alignment,
and scientific processing approval remain unverified.

## CTX observation screening and reconciliation

Additional allowlisted read-only audit identifiers:

- ctx_observation_screen
- ctx_cross_audit

Endpoints:

GET /api/v1/audits/ctx_observation_screen

GET /api/v1/audits/ctx_cross_audit

The screening report is generated offline using:

python -m src.pipeline.ctx_observation_screen

The cross-audit report is generated offline using:

python -m src.pipeline.ctx_cross_audit

The API returns existing local JSON reports. It does
not create them, rerun validation, contact NASA, or
verify that an existing report is current.

Missing reports return HTTP 404.

The shared audit handler rejects absent or invalid
top-level scientific-processing approval states.

The returned observations retain these dispositions:

- P02: hold for archived quality investigation.
- P03: candidate for geometric investigation.
- T01: candidate for geometric investigation.

A geometry-review candidate is not an approved
scientific processing product.

Neither endpoint provides calibrated image pixels,
verified georegistration, CTX-MOLA alignment,
or scientifically certified planetary terrain.

See docs/research/ctx_quality_screening_reconciliation.md
for research methods and limitations.
