# MRO CTX Instrument and Reconstructed Pointing Audit

## 1. Research objective

Verify the archived MRO Context Camera (CTX) instrument
definition and evaluate reconstructed spacecraft pointing
at three epochs of the selected CTX observation.

This work builds on the authenticated-by-local-fingerprint
SPK and reconstructed CK coverage audit in Commit 22.

The objective is navigation and instrument-definition
consistency, not certified camera geometry.

## 2. Observation

Product:

T01_000883_2006_XI_20N281W

Start UTC:

2006-10-04T07:32:21.079000

End UTC:

2006-10-04T07:32:34.531000

Start ET:

213219206.26134333

Midpoint ET:

213219212.9873433

End ET:

213219219.71334332

ET values are TDB seconds past J2000.

Observation duration:

13.452 seconds

The permanent implementation reuses the existing
observation-specific provenance and navigation audits.

## 3. Authentic kernel dependencies

The following local kernels were inspected and verified.

LSK:
naif0012.tls
6558 bytes

SCLK:
mro_sclkscet_00094_65536.tsc
29228 bytes

FK:
mro_v16.tf
118674 bytes

IK:
mro_ctx_v11.ti
17812 bytes

Reconstructed spacecraft CK:
mro_sc_psp_061003_061009.bc
219461632 bytes

Local IK SHA-256:

965fb83b480d483c33a2def2aee287db4efedfe40243295f6754f7cf396c3978

Local FK SHA-256:

aa7390e218910c9bd9733d1ab40800bc467e9ecc5cf7be9286ceb6afb552132e

Local reconstructed CK SHA-256:

c2462cdd8d80dd6d346252afcc95725308b601268c7a62da17fb7f236d176efd

All fingerprints were calculated locally.

Independent NASA-published checksum verification
has not been established.

Authentic binary files remain outside Git.

## 4. CTX instrument frame

Instrument name:

MRO_CTX

Instrument and frame ID:

-74021

Spacecraft frame:

MRO_SPACECRAFT (-74000)

Intermediate reconstructed CK reference:

MRO_MME_OF_DATE (-74900)

Inertial target frame:

J2000 (1)

The archived FK resolves the fixed CTX-to-spacecraft
transformation.

With the reconstructed CK loaded, CSPICE resolves
the time-dependent CTX-to-J2000 transformation.

## 5. Instrument FOV

Instrument ID:

-74021

Shape:

RECTANGLE

Reference frame:

MRO_CTX

Boresight:

[0.0, 0.0, 1.0]

Boundary vector count:

4

The archived FOV definition uses angular extents.

It must not be mistaken for a complete calibrated
pixel-level camera projection model.

## 6. CTX detector and optical metadata

The archived IK reports:

Focal length:
352.9271664 mm

Pixel pitch:
0.007 mm

Detector samples:
5000

Detector lines:
1

Boresight sample:
2543.46099

Boresight line:
0.430442527

Radial distortion coefficients:

-0.0073433925920054505
 0.000028375878636241697
 0.000000012841989124027099

The single detector-line definition is consistent
with the CTX line-scan camera architecture.

Pixel-level geometry requires observation-specific
line timing and a validated optical model.

## 7. Historical calibration provenance

The archived mro_ctx_v11.ti instrument kernel is
Version 1.1, dated August 23, 2012.

Its USGS addendum contains a Version 5.0 update
dated April 17, 2012.

That update changed focal length, distortion
coefficients and boresight offsets based on
in-flight calibration using CTX-to-HRSC image
and terrain correspondences.

The IK also documents a distortion-coefficient
sign error in earlier versions.

T01 was acquired on October 4, 2006.

The presence of 2012 calibration parameters in
the archive does not establish their accuracy
or historical applicability to T01.

Nor does the later publication date, by itself,
establish that the parameters are unsuitable.

Historical calibration applicability:
NOT VERIFIED.

Source:

https://naif.jpl.nasa.gov/pub/naif/pds/data/mro-m-spice-6-v1.0/mrosp_1000/data/ik/mro_ctx_v11.ti

## 8. Reconstructed spacecraft pointing

Only the reconstructed spacecraft CK was loaded
for the attitude experiments.

The CK object identifier is:

-74000

Spacecraft clock identifier:

-74

The direct CKGPAV request used:

Reference frame: MRO_MME_OF_DATE
Tolerance: 0.0 encoded SCLK ticks

Direct CK pointing and angular velocity were
retrieved successfully at all three sample epochs.

Requested and returned SCLK ticks matched
at each epoch.

## 9. Angular velocity measurements

Values retrieved from the reconstructed CK,
expressed in radians per second:

START

[0.0005033684586031505,
 -0.0007918545495830736,
 -0.00005866654717144319]

Magnitude:
0.0009401357330561068

MIDPOINT

[0.0004916979541128263,
 -0.0007855345823352297,
 -0.00007540498508925073]

Magnitude:
0.0009297942621352494

END

[0.0004835970468529911,
 -0.0007970067324167484,
 -0.00007968649508530477]

Magnitude:
0.0009356472480275548

These are retrieved CK-model values.

They are not independently measured attitude
accuracy or uncertainty estimates.

## 10. Frame transformation consistency

At each observation epoch, the direct rotation:

MRO_CTX to J2000

was compared with the composed transformation:

MRO_CTX
to MRO_SPACECRAFT
to MRO_MME_OF_DATE
to J2000

Maximum direct-versus-composed matrix difference
at each epoch:

1.1102230246251565e-16

Direct CK attitude matrices also matched the
corresponding SPICE spacecraft-frame rotations.

Maximum CK-versus-frame matrix difference:

0.0

The equality verifies internal numerical
consistency using the same underlying kernel data.

It is not independent pointing validation.

## 11. Inertial boresight measurements

CTX boresight in J2000 at START:

[-0.282497378145088,
 -0.7031882663016988,
 -0.652473366105286]

At MIDPOINT:

[-0.28484033505540957,
 -0.6987985847147514,
 -0.656160438860941]

At END:

[-0.28725764324190634,
 -0.6943681654901354,
 -0.6597998917497414]

Start-to-end boresight angular separation:

0.7113317982318693 degrees

This measures the change between the sampled
boresight directions in the adopted kernel model.

It is not a pointing error or an independently
validated instantaneous angular rate.

## 12. Permanent implementation

Source module:

src/pipeline/mro_spice_ctx_pointing.py

Offline regression suite:

tests/test_mro_spice_ctx_pointing.py

The source module verifies:

- Navigation coverage prerequisites.
- T01 observation identity and provenance.
- Local kernel sizes and fingerprints.
- Kernel-pool isolation and cleanup.
- CTX instrument frame identifiers.
- Field-of-view and optical metadata.
- Three direct reconstructed CK lookups.
- Retrieved angular velocity and timestamps.
- Rotation orthogonality and determinants.
- CK versus frame-matrix agreement.
- Direct versus composed frame transformations.
- Start-to-end inertial boresight displacement.

## 13. Test strategy

The dedicated offline suite contains 31 test cases.

Tests use synthetic kernel files, controlled
provenance reports and a simulated SPICE interface.

The tests exercise both successful operation
and invalid scientific conditions.

They do not require NASA binary downloads.

The authentic local audit is separate from
the synthetic CI regression tests.

## 14. Reproduction

Authentic local audit:

python -m src.pipeline.mro_spice_ctx_pointing

Focused offline regression:

python -m pytest tests/test_mro_spice_ctx_pointing.py -v

The authentic audit requires previously acquired
local NASA kernels.

The offline suite runs without those binaries.

## 15. Explicit scientific limitations

Independent NASA checksum authentication:
NOT VERIFIED

Independent spacecraft pointing accuracy:
NOT VERIFIED

Historical CTX calibration applicability:
NOT VERIFIED

Pixel-level CTX camera geometry:
NOT VERIFIED

Mars-fixed frame transformation:
NOT VERIFIED

Terrain or ellipsoid ray intersection:
NOT VERIFIED

CTX-to-MOLA geometric registration:
NOT VERIFIED

Scientific processing approved:
FALSE

Neither successful SPICE lookups nor numerical
matrix agreement establish geospatial accuracy.

## 16. Next research requirements

Before any scientifically defensible CTX
surface projection, investigate:

- Per-line observation timing.
- Camera coordinate and pixel conventions.
- Archived optical distortion equations.
- Historical calibration applicability.
- Mars orientation and reference-frame kernels.
- Spacecraft position and surface geometry.
- Independent geometric validation.

Do not infer a complete camera model from
a rectangle FOV or a single boresight vector.
