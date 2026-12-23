# MRO CTX Detector and Optical Model Audit

## 1. Research objective

Establish a reproducible, observation-specific detector and
optical model for the selected MRO Context Camera observation.

This investigation builds upon:

- MRO spacecraft navigation and reconstructed CK coverage.
- CTX instrument definition and reconstructed pointing.
- CTX spacecraft-clock and line-timing reconciliation.

The objective is to reconstruct the archived detector coordinate,
affine focal-plane, and radial distortion conventions before
constructing camera rays or performing surface projection.

This investigation does not certify physical camera calibration,
surface geolocation, or scientific processing readiness.

## 2. Selected observation

Product: T01_000883_2006_XI_20N281W

Instrument: MRO Context Camera (CTX)

Acquisition date: October 4, 2006

Dataset: MRO-M-CTX-2-EDR-L0-V1.0

| Parameter | Archived value |
| --- | --- |
| LINES | 7168 |
| LINE_SAMPLES | 5056 |
| SAMPLING_FACTOR | 1 |
| SAMPLE_FIRST_PIXEL | 0 |
| LINE_PREFIX_BYTES | 0 |
| LINE_SUFFIX_BYTES | 0 |
| SAMPLE_BITS | 8 |
| RECORD_BYTES | 5056 |
| SAMPLE_TYPE | UNSIGNED_INTEGER |

The observation-specific timing model is documented separately
in mro_spice_ctx_timing.md.

## 3. Authentic artifact provenance

Original attached PDS3 label:

    artifacts/ctx_ode/pds3_labels/t01_000883_2006_xi_20n281w_attached_label.bin

Size: 5056 bytes

Locally recorded SHA-256:

    c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc

Archived CTX instrument kernel:

    artifacts/mro_spice/kernels/ik/mro_ctx_v11.ti

Size: 17812 bytes

Locally recorded SHA-256:

    965fb83b480d483c33a2def2aee287db4efedfe40243295f6754f7cf396c3978

SPICE instrument identifier: -74021

The permanent optical audit verifies the expected artifact
sizes and SHA-256 fingerprints before accepting their contents.

These checks establish consistency with the previously
acquired local NASA artifacts.

Independent NASA-published checksum authentication has
not been established.

## 4. Recorded samples versus science samples

The original PDS3 label reports 5056 stored samples per line.

The CTX Software Interface Specification describes additional
non-science pixels in the recorded image data.

For the investigated, unsummed T01 acquisition:

    5056 = 38 + 5000 + 18

| Region | Sample count | Zero-based stored index |
| --- | --- | --- |
| Prefix pixels | 38 | 0-37 |
| Science-detector pixels | 5000 | 38-5037 |
| Suffix pixels | 18 | 5038-5055 |

The non-science pixels are included in the stored sample count.

They must not be confused with additional PDS3 line-prefix
or line-suffix bytes, both of which are declared as zero.

The 5000 derived science samples agree with the archived
instrument kernel's detector definition.

Actual image pixel values were not inspected.

The layout implementation deliberately rejects other acquisition
configurations that have not yet been investigated.

## 5. Detector indexing convention

Let:

- j denote a zero-based stored sample index.
- i denote a zero-based science sample index.
- s denote a one-based modeled detector sample coordinate.

For the investigated T01 layout:

    i = j - 38

    j = i + 38

    s = i + 1

The valid science sample domain is:

    0 <= i <= 4999

The valid stored science sample domain is:

    38 <= j <= 5037

| Stored index | Science index | Detector sample |
| --- | --- | --- |
| 38 | 0 | 1 |
| 39 | 1 | 2 |
| 2537 | 2499 | 2500 |
| 2538 | 2500 | 2501 |
| 5036 | 4998 | 4999 |
| 5037 | 4999 | 5000 |

The modeled detector line coordinate is 0.0 under the
investigated ISIS CTX source-level convention.

This value is not a physical detector-row measurement and
must not be confused with the acquired image line index.

## 6. Archived instrument parameters

Parameters were read from the verified instrument kernel
using the INS-74021 keyword prefix.

| Parameter | Archived value |
| --- | --- |
| PIXEL_SAMPLES | 5000 |
| PIXEL_LINES | 1 |
| CCD_CENTER | (2500.5, 0.5) |
| BORESIGHT_SAMPLE | 2543.46099 |
| BORESIGHT_LINE | 0.430442527 |
| PIXEL_PITCH | 0.007 mm |
| FOCAL_LENGTH | 352.9271664 mm |
| TRANSX | (0, 0, 0.007) |
| TRANSY | (0, 0.007, 0) |
| ITRANSS | (0, 0, 142.85714285714) |
| ITRANSL | (0, 142.85714285714, 0) |

The nominal CCD center and the calibrated boresight are
distinct quantities.

The investigated focal-plane convention uses the calibrated
boresight as its coordinate origin.

The calibrated focal length is retained for subsequent
camera-ray research. It is not used to construct camera
rays in the present audit.

## 7. Distorted focal-plane coordinates

Define the boresight-centered detector coordinates:

    ds = s - 2543.46099

    dl = 0.0 - 0.430442527

The archived affine model evaluates:

    xd = TRANSX[0] + TRANSX[1] * ds + TRANSX[2] * dl

    yd = TRANSY[0] + TRANSY[1] * ds + TRANSY[2] * dl

For T01 this reduces to:

    xd = 0.007 * dl

    yd = 0.007 * ds

Coordinates are expressed in millimeters.

Across all 5000 science sample centers:

    xd = -0.003013097689 mm

    minimum yd = -17.797226930000 mm

    maximum yd = +17.195773070000 mm

The detector sample direction maps to the focal-plane
Y coordinate rather than the X coordinate under the
archived affine transformation.

The inverse affine transformation uses the archived
ITRANSS and ITRANSL coefficient vectors and restores
the calibrated boresight offsets.

## 8. Archived radial distortion convention

The verified instrument kernel contains the following
OD_K coefficients:

    k0 = -0.0073433925920054505

    k1 = 2.8375878636241697e-05

    k2 = 1.2841989124027099e-08

The archived signs are retained without modification.

Define the distorted radius:

    r^2 = xd^2 + yd^2

The radial distortion fraction is:

    d(r) = k0 + k1 * r^2 + k2 * r^4

The investigated observed-to-ideal coordinate convention is:

    xu = xd - d(r) * xd

    yu = yd - d(r) * yd

Equivalently:

    xu = xd * (1 - d(r))

    yu = yd * (1 - d(r))

This is a radial coordinate correction, not a surface
position correction.

The equation was evaluated using the archived coefficients
and the ISIS CameraDistortionMap source-level convention.

ISIS was not executed against the authentic T01 observation.

## 9. Radial domain and numerical inversion

The modeled radial mapping is:

    ru = r * (1 - k0 - k1 * r^2 - k2 * r^4)

Its derivative is:

    d(ru)/dr = 1 - k0 - 3*k1*r^2 - 5*k2*r^4

| Metric | Evaluated value |
| --- | --- |
| Maximum distorted radius | 17.79722718506102 mm |
| Maximum modeled undistorted radius | 17.74503159915216 mm |
| Minimum radial derivative | 0.9739380890202815 |
| Minimum radial scale | 0.9970672068538479 |
| Maximum radial scale | 1.0073433920389074 |

The evaluated radial mapping is strictly increasing over
the investigated detector domain.

The project implements bounded numerical bisection to
recover distorted coordinates from modeled undistorted
coordinates.

The inversion is limited to the investigated radial domain,
uses at most 80 iterations, and applies a radial interval
termination tolerance of 1e-12 millimeters.

This numerical inverse is a project implementation.
It is not presented as a reproduction of the ISIS
iterative inversion algorithm.

## 10. Sampled focal-plane results

| Science index | Distorted Y (mm) | Modeled undistorted Y (mm) |
| --- | --- | --- |
| 0 | -17.797226930000 | -17.745031344839 |
| 1 | -17.790226930000 | -17.738213668526 |
| 2499 | -0.304226930000 | -0.306460188680 |
| 2500 | -0.297226930000 | -0.299408838831 |
| 2542 | -0.003226930000 | -0.003250626612 |
| 2543 | +0.003773070000 | +0.003800777132 |
| 4998 | +17.188773070000 | +17.151621457045 |
| 4999 | +17.195773070000 | +17.158457462496 |

The modeled correction varies across the detector.

The maximum modeled correction occurs at science sample
index 0, corresponding to stored sample index 38.

    Maximum correction = 0.05219558590886166 mm

    Pixel-equivalent correction = 7.456512272694523

The pixel-equivalent quantity is calculated by dividing the
two-dimensional focal-plane correction magnitude by the
archived detector pitch.

It is not an independently measured image displacement,
surface geolocation error, or spatial accuracy estimate.

## 11. Complete detector numerical consistency

All 5000 science sample centers were evaluated.

| Numerical consistency metric | Maximum residual |
| --- | --- |
| Affine sample-coordinate round trip | 5.093170329928398e-11 pixels |
| Affine line-coordinate round trip | 8.659739592076221e-15 pixels |
| Adjacent distorted Y spacing | 2.1033522146218786e-15 mm |
| Inverse radial coordinate round trip | 2.5401904627950253e-13 mm |

The corresponding inverse radial pixel-equivalent residual
is approximately 3.63e-11 pixels.

The permanent audit enforces the following engineering
consistency thresholds:

- Affine sample-coordinate residual: 1e-8 pixels.
- Affine line-coordinate residual: 1e-8 pixels.
- Adjacent detector spacing residual: 1e-10 mm.
- Inverse radial residual: 1e-9 mm.

These thresholds establish numerical consistency of the
implemented mathematical transformations.

They do not establish physical camera accuracy.

## 12. Historical calibration applicability

The archived mro_ctx_v11.ti instrument kernel was issued
in August 2012.

Its calibration history records updated focal length,
boresight, and radial distortion parameters derived from
in-flight calibration work, including a correction to
the previously used distortion coefficient signs.

The selected T01 acquisition occurred in October 2006.

The temporal difference between acquisition and calibration
revision does not, by itself, establish either suitability
or unsuitability of the archived calibration.

Independent evidence establishing the applicability and
physical accuracy of this calibration for the specific
2006 observation remains necessary.

## 13. Permanent implementation

Source module:

    src/pipeline/mro_spice_ctx_optics.py

The frozen T01DetectorLayout data model provides:

- Observation-specific detector layout validation.
- Stored-to-science sample conversion.
- Science-to-stored sample conversion.
- Modeled detector sample coordinates.

The frozen T01OpticalModel data model provides:

- Archived affine focal-plane transformations.
- Inverse affine coordinates.
- Radial distortion correction.
- Radial domain and monotonicity checks.
- Bounded numerical inversion.

The audit_ctx_optics function provides:

- Verified label provenance and optical record metadata.
- Verified local IK provenance.
- SPICE instrument parameter extraction.
- Complete 5000-sample numerical evaluation.
- Explicit scientific limitation flags.

The audit requires an initially empty SPICE kernel inventory,
furnishes only the required instrument kernel, and attempts
to restore the inventory after parameter extraction.

The authentic local execution successfully restored the
kernel pool.

## 14. Offline regression results

Test module:

    tests/test_mro_spice_ctx_optics.py

The permanent regression suite contains 89 passing tests.

Focused coverage audit:

| Coverage metric | Result |
| --- | --- |
| Statements | 266 |
| Missing statements | 9 |
| Branches | 88 |
| Partial branches | 7 |
| Combined statement and branch coverage | 95% |

The regression suite includes:

- Detector layout and index validation.
- Archived affine transformation consistency.
- Radial correction and numerical inversion.
- Invalid numerical and optical parameters.
- Missing and modified artifact rejection.
- Invalid record layout metadata.
- Simulated artifact modification between reads.
- Instrument kernel fingerprint verification.
- Simulated symbolic-link rejection.
- SPICE inventory isolation.
- Simulated loading and parameter extraction failures.
- Invalid instrument parameter vectors.
- Kernel pool restoration failure detection.
- Nonfinite and non-monotonic detector results.
- Numerical consistency threshold enforcement.
- JSON report and CLI function behavior.

Offline tests use synthetic artifacts with real locally
computed fingerprints and a simulated SPICE interface.

The production artifact fingerprints remain unchanged.

The remaining uncovered statements include additional
defensive numerical and artifact-state paths, the default
SpiceyPy import, and the module entry point.

The authentic CLI execution separately exercised the
default SpiceyPy integration and module entry point.

Offline regression results are not independent scientific
camera calibration evidence.

## 15. Reproduction

Authentic optical audit:

    python -m src.pipeline.mro_spice_ctx_optics

Focused offline regression:

    python -m pytest tests/test_mro_spice_ctx_optics.py -q

Focused coverage audit:

    python -m pytest tests/test_mro_spice_ctx_optics.py --cov=src.pipeline.mro_spice_ctx_optics --cov-branch --cov-report=term-missing -q

Combined CTX timing and optical regression:

    python -m pytest tests/test_mro_spice_ctx_timing.py tests/test_mro_spice_ctx_optics.py -q

The authentic optical audit requires the verified local
T01 label and CTX instrument kernel.

The focused offline regression suite requires no NASA
downloads or genuine mission kernels.

## 16. Source references

NASA PDS CTX Software Interface Specification
(sample layout; printed page 6):

https://planetarydata.jpl.nasa.gov/img/data/mro/ctx/mrox_4205/document/ctxsis.pdf

NASA NAIF archived CTX instrument kernel:

https://naif.jpl.nasa.gov/pub/naif/MRO/kernels/ik/mro_ctx_v11.ti

USGS ISIS 10.0.0 mroctx2isis documentation:

https://isis.astrogeology.usgs.gov/10.0.0/Application/presentation/Tabbed/mroctx2isis/mroctx2isis.html

USGS ISIS 10.0.0 CTXCamera implementation:

https://isis.astrogeology.usgs.gov/10.0.0/Object/Programmer/_c_t_x_camera_8cpp_source.html

USGS ISIS 10.0.0 CameraDistortionMap implementation:

https://isis.astrogeology.usgs.gov/10.0.0/Object/Programmer/_camera_distortion_map_8cpp_source.html

ISIS source-level comparisons establish the provenance of
the investigated coordinate and distortion conventions.

They do not constitute independent execution-level
comparison or validation against ISIS-generated geometry.

## 17. Scientific status

| Validation criterion | Status |
| --- | --- |
| Original local label fingerprint | Verified |
| Local IK fingerprint | Verified |
| Science sample layout reconciled | Yes |
| Detector coordinate convention evaluated | Yes |
| Forward affine mapping evaluated | Yes |
| Inverse affine numerical consistency | Yes |
| Archived radial correction evaluated | Yes |
| Inverse radial numerical consistency | Yes |
| Kernel pool restored in authentic execution | Yes |
| Independent NASA checksum authentication | Not verified |
| Actual image pixel content inspected | No |
| ISIS executed against T01 | No |
| Historical calibration applicability | Not independently verified |
| Independent optical geometry | Not verified |
| Camera rays reconstructed | No |
| Pixel-level camera geometry | Not verified |
| Scientific processing approval | False |

## 18. Remaining geometry research

The following research remains necessary before scientifically
defensible CTX surface projection:

- Camera-ray direction and focal-plane axis conventions.
- Integration of modeled line epochs with optical coordinates.
- Instrument-to-spacecraft and inertial frame transformations.
- Line-level reconstructed spacecraft attitude and position.
- Mars body-fixed frame transformations.
- Reference-surface and terrain intersection.
- Historical calibration applicability.
- Independent camera and surface geometry comparisons.
- Geolocation uncertainty and artefact assessment.

The detector and optical audit establishes necessary camera
model foundations, not a complete validated CTX camera model.
