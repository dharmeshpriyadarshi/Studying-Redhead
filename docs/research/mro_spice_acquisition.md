# NASA MRO SPICE Kernel Acquisition and Integrity

## 1. Research objective

Studying Redhead requires authentic NASA spacecraft
navigation and instrument information before attempting
scientific reconstruction of Mars observation geometry.

This development milestone establishes a controlled
acquisition mechanism for the SPICE resources identified
by the preceding MRO geometry-provenance investigation.

The acquisition mechanism is separate from the
scientific provenance auditor.

Downloading a kernel does not establish its suitability
for a particular CTX observation.

## 2. Previous evidence

Previous implementation:

src/pipeline/mro_spice_provenance.py

The provenance investigation verified:

- Three CTX observation labels.
- Two SPK detached labels.
- Four CK detached labels.
- Two annual MRO SPICE meta-kernels.
- Observation containment within declared label intervals.
- References to supporting SPICE resources.

Actual binary SPK and CK coverage remains unverified.

Scientific processing approval remains false.

## 3. Acquisition inventory

The acquisition inventory contains 14 unique files:

- Two SPK spacecraft trajectory candidates.
- Four CK spacecraft orientation candidates.
- Eight supporting text kernels.

The supporting files comprise:

- Two frame kernels (FK).
- One CTX instrument kernel (IK).
- Two leap-seconds kernels (LSK).
- One planetary constants kernel (PCK).
- Two spacecraft-clock kernels (SCLK).

The total HTTP-reported acquisition size was
approximately 928.72 MiB during the December 19-20,
2026 preflight.

The preflight inspected HTTP response metadata only.

These values are not independently authenticated
binary-file checksums.

## 4. Acquisition architecture

Offline inventory and publication:

src/pipeline/mro_spice_acquisition.py

Controlled HTTPS retrieval:

src/pipeline/mro_spice_retrieval.py

Tests:

tests/test_mro_spice_acquisition.py

tests/test_mro_spice_retrieval.py

The two modules have separate responsibilities.

The acquisition module verifies the provenance
inventory and safely publishes supplied byte streams.

The retrieval module performs authorized HTTPS requests.

The existing provenance auditor does not make
network requests.

## 5. Network restrictions

The retrieval layer uses a fixed NASA NAIF
archive location.

Requests must match the existing allowlisted
kernel types and filenames.

The HTTP transport requires:

- HTTPS certificate verification.
- No automatic redirects.
- Streaming responses.
- Explicit connection and read timeouts.
- An unencoded, complete HTTP 200 response.
- An exact expected Content-Length.

The CLI defaults to dry-run behavior.

A network download requires the explicit
--fetch argument.

## 6. Publication and integrity safeguards

A download is first written to a temporary file.

The implementation:

1. Checks the expected HTTP response properties.
2. Streams bytes into a temporary file.
3. Rejects an excessive byte count.
4. Rejects truncated responses.
5. Calculates a SHA-256 fingerprint.
6. Optionally compares against a supplied hash.
7. Flushes and synchronizes the temporary file.
8. Publishes using a hard-link operation.
9. Removes the temporary file.

The final publication must never overwrite an
existing destination file.

If hard-link publication is unsupported by the
filesystem, the operation fails.

The implementation does not silently substitute
an overwriting move or rename operation.

Interrupted downloads do not become final
published kernel files.

Automatic retries and resumable downloads are
not implemented in this milestone.

## 7. First authentic NASA kernel acquisition

The first live acquisition used:

naif0012.tls

Kernel category:

LSK — leap-seconds kernel

Expected HTTP byte count:

6558

Observed local byte count:

6558

Locally calculated SHA-256:

c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5

Local artifact:

artifacts/mro_spice/kernels/lsk/naif0012.tls

The acquired file passed checks for:

- Expected byte count.
- SHA-256 calculation.
- ASCII decoding.
- KPL/LSK identification.
- SPICE text-kernel section markers.
- Presence of the DELTET/DELTA_AT variable.
- Absence of abandoned acquisition temporary files.

These checks provide reproducible local
file-integrity and basic structural evidence.

They do not constitute independent NASA
checksum authentication.

The kernel has not yet been loaded into
a SPICE runtime.

## 8. Reproducible commands

Inspect the complete offline acquisition manifest:

python -m src.pipeline.mro_spice_acquisition

Perform a dry-run selection:

python -m src.pipeline.mro_spice_retrieval --kind lsk --filename naif0012.tls

A real download requires explicit authorization:

python -m src.pipeline.mro_spice_retrieval --kind lsk --filename naif0012.tls --fetch

Do not rerun the download command against
an existing destination.

The acquisition layer intentionally rejects
existing files rather than overwriting them.

## 9. Test methodology

The acquisition and retrieval tests use synthetic
HTTP responses.

No NASA network access is required to execute
the regression tests.

The tests cover:

- Provenance inventory consistency.
- Unknown and unapproved kernel identifiers.
- Missing or contradictory manifest entries.
- Dry-run network isolation.
- Complete successful byte streams.
- Truncated or oversized responses.
- Unexpected HTTP status codes.
- Redirect responses.
- Encoded responses.
- Partial-content responses.
- Incorrect Content-Length values.
- Incorrect SHA-256 values.
- Connection interruption.
- Existing destination protection.
- Publication-time destination races.
- Temporary-file cleanup.

The synthetic tests verify acquisition behavior,
not the scientific content of SPICE kernels.

## 10. Scientific limitations

The following remain unverified:

- Independently authenticated NASA binary checksums.
- Complete acquisition of the remaining kernels.
- SPK segment object identifiers.
- SPK ephemeris coverage.
- CK instrument or frame identifiers.
- CK interpolation coverage and internal gaps.
- Spacecraft-clock conversion.
- Spacecraft attitude.
- Camera orientation and geometry.
- CTX image georegistration.
- CTX-to-MOLA alignment.

No binary SPK or CK files were downloaded
during this milestone.

No camera geometry was reconstructed.

scientific_processing_approved: false

planetary_data_scientifically_certified: false

## 11. Next research milestone

The next development phase should establish
a deliberate binary SPICE verification procedure.

Before acquiring large SPK and CK files:

1. Confirm available disk space and bandwidth.
2. Select the smallest scientifically useful
   verification experiment.
3. Establish SPICE runtime and toolkit provenance.
4. Validate downloaded binary completeness.
5. Inspect binary object identifiers and segments.
6. Determine actual temporal coverage and gaps.
7. Verify supporting clock and frame compatibility.

SPK and CK coverage verification must be kept
separate from camera geometry reconstruction.

No scientific approval should be inferred
from successful acquisition alone.
