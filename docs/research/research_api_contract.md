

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
