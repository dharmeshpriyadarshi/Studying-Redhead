"""Observation-specific CTX optical geometry foundations.

Models the investigated T01 detector layout, archived affine
transformation and radial distortion convention.

Does not certify physical calibration or surface geometry.
"""

import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path

from src.pipeline import ctx_pds3_label_audit as pds3
from src.pipeline import mro_spice_ctx_timing as timing
from src.pipeline import mro_spice_ctx_pointing as pointing
from src.pipeline import mro_spice_t01_audit as t01


class CTXOpticalAuditError(RuntimeError):
    """Invalid CTX optical model or detector coordinates."""


def _finite_number(value):
    if type(value) not in (int, float):
        return False

    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def _validate_index(index, count):
    if type(index) is not int or not 0 <= index < count:
        raise CTXOpticalAuditError("Invalid image sample index")


def _affine(coefficients, first, second):
    return (
        coefficients[0]
        + coefficients[1] * first
        + coefficients[2] * second
    )


@dataclass(frozen=True)
class T01DetectorLayout:
    """Validated sample layout for the selected T01 acquisition."""

    stored_samples: int
    sampling_factor: int
    sample_first_pixel: int
    detector_samples: int
    detector_lines: int

    def __post_init__(self):
        values = (
            self.stored_samples,
            self.sampling_factor,
            self.sample_first_pixel,
            self.detector_samples,
            self.detector_lines,
        )

        if (
            any(type(value) is not int for value in values)
            or values != (5056, 1, 0, 5000, 1)
        ):
            raise CTXOpticalAuditError(
                "Unsupported T01 detector layout"
            )

    @property
    def prefix_pixels(self):
        return 38

    @property
    def suffix_pixels(self):
        return 18

    @property
    def science_samples(self):
        return (
            self.stored_samples
            - self.prefix_pixels
            - self.suffix_pixels
        )

    def science_index_from_stored(self, stored_index):
        _validate_index(stored_index, self.stored_samples)

        index = stored_index - self.prefix_pixels

        if not 0 <= index < self.science_samples:
            raise CTXOpticalAuditError(
                "Stored sample is outside the science region"
            )

        return index

    def stored_index_from_science(self, science_index):
        _validate_index(
            science_index, self.science_samples
        )

        return self.prefix_pixels + science_index

    def detector_sample(self, science_index):
        _validate_index(
            science_index, self.science_samples
        )

        return science_index + 1.0


@dataclass(frozen=True)
class T01OpticalModel:
    """Archived T01 optical model with bounded radial inversion."""

    layout: T01DetectorLayout

    boresight_sample: float
    boresight_line: float

    pixel_pitch_mm: float
    focal_length_mm: float

    transx: tuple
    transy: tuple
    itranss: tuple
    itransl: tuple

    od_k: tuple

    def __post_init__(self):
        if not isinstance(self.layout, T01DetectorLayout):
            raise CTXOpticalAuditError("Invalid detector layout")

        scalars = (
            self.boresight_sample,
            self.boresight_line,
            self.pixel_pitch_mm,
            self.focal_length_mm,
        )

        if not all(_finite_number(value) for value in scalars):
            raise CTXOpticalAuditError(
                "Invalid optical calibration parameter"
            )

        if not (
            1 <= self.boresight_sample
            <= self.layout.detector_samples
            and 0 <= self.boresight_line <= 1
            and self.pixel_pitch_mm > 0
            and self.focal_length_mm > 0
        ):
            raise CTXOpticalAuditError(
                "Unexpected optical calibration parameter"
            )

        for coefficients in (
            self.transx,
            self.transy,
            self.itranss,
            self.itransl,
            self.od_k,
        ):
            if (
                type(coefficients) is not tuple
                or len(coefficients) != 3
                or not all(
                    _finite_number(value)
                    for value in coefficients
                )
            ):
                raise CTXOpticalAuditError(
                    "Invalid optical coefficient vector"
                )

        pitch = self.pixel_pitch_mm

        if (
            self.transx != (0, 0, pitch)
            or self.transy != (0, pitch, 0)
        ):
            raise CTXOpticalAuditError(
                "Unexpected T01 affine orientation"
            )

        inverse_pitch = 1.0 / pitch

        if not (
            self.itranss[:2] == (0, 0)
            and self.itransl[0] == 0
            and self.itransl[2] == 0
            and math.isclose(
                self.itranss[2], inverse_pitch,
                rel_tol=0.0, abs_tol=1e-10,
            )
            and math.isclose(
                self.itransl[1], inverse_pitch,
                rel_tol=0.0, abs_tol=1e-10,
            )
        ):
            raise CTXOpticalAuditError(
                "Invalid inverse affine coefficients"
            )

        k0, k1, k2 = self.od_k

        if not (k0 < 0.0 < k1 and k2 > 0.0):
            raise CTXOpticalAuditError(
                "Unexpected archived distortion coefficient signs"
            )

        derivative = self.minimum_radial_derivative

        if not math.isfinite(derivative) or derivative <= 0:
            raise CTXOpticalAuditError(
                "Radial mapping is not monotonic in detector domain"
            )

    def distorted_focal_plane(self, science_index):
        """Map a science sample center to distorted focal plane."""

        sample = self.layout.detector_sample(science_index)

        # ISIS CTX source-level detector convention.
        detector_line = 0.0

        centered_sample = sample - self.boresight_sample
        centered_line = detector_line - self.boresight_line

        return (
            _affine(self.transx, centered_sample, centered_line),
            _affine(self.transy, centered_sample, centered_line),
        )

    def inverse_affine(self, x, y):
        """Recover modeled sample and line detector coordinates."""

        if not (_finite_number(x) and _finite_number(y)):
            raise CTXOpticalAuditError(
                "Invalid focal-plane coordinates"
            )

        sample = (
            _affine(self.itranss, x, y)
            + self.boresight_sample
        )

        line = (
            _affine(self.itransl, x, y)
            + self.boresight_line
        )

        return sample, line

    @property
    def maximum_distorted_radius_mm(self):
        first = self.distorted_focal_plane(0)

        last = self.distorted_focal_plane(
            self.layout.science_samples - 1
        )

        return max(
            math.hypot(*first),
            math.hypot(*last),
        )

    def _distortion_fraction(self, radius_squared):
        k0, k1, k2 = self.od_k

        return k0 + radius_squared * (
            k1 + radius_squared * k2
        )

    def _radial_mapping(self, radius):
        return radius * (
            1.0 - self._distortion_fraction(radius * radius)
        )

    @property
    def minimum_radial_derivative(self):
        k0, k1, k2 = self.od_k

        r = self.maximum_distorted_radius_mm
        r2 = r * r

        return (
            1.0 - k0
            - 3.0 * k1 * r2
            - 5.0 * k2 * r2 * r2
        )

    @property
    def maximum_undistorted_radius_mm(self):
        return self._radial_mapping(
            self.maximum_distorted_radius_mm
        )

    def undistort(self, x, y):
        """Apply the archived observed-to-ideal radial equation."""

        if not (_finite_number(x) and _finite_number(y)):
            raise CTXOpticalAuditError(
                "Invalid distorted focal-plane coordinates"
            )

        radius = math.hypot(x, y)

        if radius > self.maximum_distorted_radius_mm + 1e-12:
            raise CTXOpticalAuditError(
                "Distorted radius outside T01 model domain"
            )

        fraction = self._distortion_fraction(
            x * x + y * y
        )

        ux = x - fraction * x
        uy = y - fraction * y

        if not (
            math.isfinite(ux)
            and math.isfinite(uy)
            and 1.0 - fraction > 0.0
        ):
            raise CTXOpticalAuditError(
                "Invalid radial distortion correction"
            )

        return ux, uy

    def recover_distorted(self, ux, uy):
        """Invert the radial equation within the modeled domain."""

        if not (_finite_number(ux) and _finite_number(uy)):
            raise CTXOpticalAuditError(
                "Invalid undistorted focal-plane coordinates"
            )

        target = math.hypot(ux, uy)

        if target == 0.0:
            return 0.0, 0.0

        if target > self.maximum_undistorted_radius_mm + 1e-12:
            raise CTXOpticalAuditError(
                "Undistorted radius outside T01 model domain"
            )

        lower = 0.0
        upper = self.maximum_distorted_radius_mm

        for _ in range(80):
            middle = (lower + upper) / 2.0

            if self._radial_mapping(middle) < target:
                lower = middle
            else:
                upper = middle

            if upper - lower <= 1e-12:
                break

        else:
            raise CTXOpticalAuditError(
                "Radial inversion did not converge"
            )

        radius = (lower + upper) / 2.0
        factor = radius / target

        return ux * factor, uy * factor



ROOT = timing.ROOT
PRODUCT_ID = timing.PRODUCT_ID

IK_SPEC = next(
    entry for entry in pointing.KERNELS
    if entry[0] == "ik"
)

IK_FIELDS = {
    "PIXEL_SAMPLES": 1,
    "PIXEL_LINES": 1,
    "CCD_CENTER": 2,
    "BORESIGHT_SAMPLE": 1,
    "BORESIGHT_LINE": 1,
    "PIXEL_PITCH": 1,
    "FOCAL_LENGTH": 1,
    "TRANSX": 3,
    "TRANSY": 3,
    "ITRANSS": 3,
    "ITRANSL": 3,
    "OD_K": 3,
}


def _read_optical_label_metadata(root):
    """Reuse the verified T01 label and inspect record layout."""

    metadata, _ = timing._read_t01_timing_metadata(root)

    path = (
        root / "ctx_ode" / "pds3_labels"
        / timing.LABEL_FILENAME
    )

    if path.is_symlink() or not path.is_file():
        raise CTXOpticalAuditError(
            "Invalid optical label artifact"
        )

    if path.stat().st_size != metadata["label_bytes"]:
        raise CTXOpticalAuditError(
            "Optical label size mismatch"
        )

    raw = path.read_bytes()

    if (
        len(raw) != metadata["label_bytes"]
        or hashlib.sha256(raw).hexdigest()
        != metadata["label_sha256"]
    ):
        raise CTXOpticalAuditError(
            "Optical label fingerprint mismatch"
        )

    try:
        fields, _ = pds3.parse_fields(raw)

        record_layout = {
            "line_prefix_bytes": pds3.number(
                fields, "LINE_PREFIX_BYTES"
            ),
            "line_suffix_bytes": pds3.number(
                fields, "LINE_SUFFIX_BYTES"
            ),
            "sample_bits": pds3.number(
                fields, "SAMPLE_BITS"
            ),
            "record_bytes": pds3.number(
                fields, "RECORD_BYTES"
            ),
            "sample_type": pds3.value(
                fields, "SAMPLE_TYPE"
            ),
        }

    except ValueError as error:
        raise CTXOpticalAuditError(
            "Invalid optical record layout metadata"
        ) from error

    if record_layout != {
        "line_prefix_bytes": 0,
        "line_suffix_bytes": 0,
        "sample_bits": 8,
        "record_bytes": 5056,
        "sample_type": "UNSIGNED_INTEGER",
    }:
        raise CTXOpticalAuditError(
            "Unexpected T01 optical record layout"
        )

    return {
        **metadata,
        "record_layout": record_layout,
    }


def _read_instrument_parameters(root, spice_api):
    """Verify and read only the archived CTX instrument kernel."""

    kind, filename, size, digest = IK_SPEC

    path = root / "mro_spice" / "kernels" / kind / filename

    if path.is_symlink():
        raise CTXOpticalAuditError(
            "Symbolic-link instrument kernel rejected"
        )

    fingerprint = t01.verify_kernel(path, size, digest)

    absolute = str(path.resolve())
    loaded = False
    parameters = {}

    try:
        spice_api.furnsh(absolute)
        loaded = True

        if spice_api.ktotal("ALL") != 1:
            raise CTXOpticalAuditError(
                "Unexpected furnished instrument kernel inventory"
            )

        for name, count in IK_FIELDS.items():
            values = tuple(
                float(value)
                for value in spice_api.gdpool(
                    f"INS-74021_{name}", 0, 16
                )
            )

            if (
                len(values) != count
                or not all(math.isfinite(v) for v in values)
            ):
                raise CTXOpticalAuditError(
                    f"Invalid instrument parameter: {name}"
                )

            parameters[name] = values

    finally:
        if loaded:
            spice_api.unload(absolute)

        if spice_api.ktotal("ALL") != 0:
            raise CTXOpticalAuditError(
                "SPICE kernel pool not restored"
            )

    return parameters, fingerprint


def _build_optical_model(metadata, parameters):
    """Construct the observation-specific optical model."""

    if (
        parameters["PIXEL_SAMPLES"] != (5000.0,)
        or parameters["PIXEL_LINES"] != (1.0,)
        or parameters["CCD_CENTER"] != (2500.5, 0.5)
    ):
        raise CTXOpticalAuditError(
            "Unexpected archived detector definition"
        )

    layout = T01DetectorLayout(
        stored_samples=metadata["recorded_line_samples"],
        sampling_factor=metadata["sampling_factor"],
        sample_first_pixel=metadata["sample_first_pixel"],
        detector_samples=int(parameters["PIXEL_SAMPLES"][0]),
        detector_lines=int(parameters["PIXEL_LINES"][0]),
    )

    return T01OpticalModel(
        layout=layout,
        boresight_sample=parameters["BORESIGHT_SAMPLE"][0],
        boresight_line=parameters["BORESIGHT_LINE"][0],
        pixel_pitch_mm=parameters["PIXEL_PITCH"][0],
        focal_length_mm=parameters["FOCAL_LENGTH"][0],
        transx=parameters["TRANSX"],
        transy=parameters["TRANSY"],
        itranss=parameters["ITRANSS"],
        itransl=parameters["ITRANSL"],
        od_k=parameters["OD_K"],
    )


def _evaluate_detector(model):
    """Evaluate all science sample centers without reading image pixels."""

    selected = {
        0, 1, 2499, 2500, 2542, 2543, 4998, 4999
    }

    samples = []

    x_values = []
    y_values = []
    uy_values = []
    scales = []

    max_affine_sample_error = 0.0
    max_affine_line_error = 0.0
    max_spacing_error = 0.0
    max_radial_error = 0.0

    max_correction = 0.0
    max_correction_index = None

    previous_y = None
    previous_uy = None

    for index in range(model.layout.science_samples):
        x, y = model.distorted_focal_plane(index)
        ux, uy = model.undistort(x, y)

        recovered_sample, recovered_line = (
            model.inverse_affine(x, y)
        )

        rx, ry = model.recover_distorted(ux, uy)

        if not all(
            math.isfinite(value)
            for value in (
                x, y, ux, uy,
                recovered_sample, recovered_line,
                rx, ry,
            )
        ):
            raise CTXOpticalAuditError(
                "Nonfinite optical model result"
            )

        detector_sample = model.layout.detector_sample(index)

        max_affine_sample_error = max(
            max_affine_sample_error,
            abs(recovered_sample - detector_sample),
        )

        max_affine_line_error = max(
            max_affine_line_error,
            abs(recovered_line),
        )

        radial_error = math.hypot(rx - x, ry - y)

        max_radial_error = max(
            max_radial_error, radial_error
        )

        correction = math.hypot(ux - x, uy - y)

        if correction > max_correction:
            max_correction = correction
            max_correction_index = index

        scale = 1.0 - model._distortion_fraction(
            x * x + y * y
        )

        if previous_y is not None:
            if y <= previous_y or uy <= previous_uy:
                raise CTXOpticalAuditError(
                    "Non-monotonic detector sweep"
                )

            max_spacing_error = max(
                max_spacing_error,
                abs(
                    (y - previous_y)
                    - model.pixel_pitch_mm
                ),
            )

        previous_y = y
        previous_uy = uy

        x_values.append(x)
        y_values.append(y)
        uy_values.append(uy)
        scales.append(scale)

        if index in selected:
            samples.append({
                "stored_sample_index": (
                    model.layout.stored_index_from_science(
                        index
                    )
                ),
                "science_sample_index": index,
                "detector_sample": detector_sample,
                "modeled_detector_line": 0.0,
                "distorted_focal_plane_mm": [x, y],
                "modeled_undistorted_focal_plane_mm": [
                    ux, uy
                ],
                "radial_scale": scale,
                "correction_mm": correction,
                "inverse_radial_residual_mm": radial_error,
            })

    # Engineering consistency checks, not positional
    # or physical camera accuracy requirements.

    if (
        max_affine_sample_error > 1e-8
        or max_affine_line_error > 1e-8
        or max_spacing_error > 1e-10
        or max_radial_error > 1e-9
    ):
        raise CTXOpticalAuditError(
            "Optical numerical consistency failure"
        )

    return {
        "science_sample_centers_evaluated": len(x_values),
        "maximum_distorted_radius_mm": (
            model.maximum_distorted_radius_mm
        ),
        "maximum_undistorted_radius_mm": (
            model.maximum_undistorted_radius_mm
        ),
        "minimum_radial_derivative": (
            model.minimum_radial_derivative
        ),
        "minimum_radial_scale": min(scales),
        "maximum_radial_scale": max(scales),
        "distorted_x_range_mm": [
            min(x_values), max(x_values)
        ],
        "distorted_y_range_mm": [
            min(y_values), max(y_values)
        ],
        "undistorted_y_range_mm": [
            min(uy_values), max(uy_values)
        ],
        "maximum_affine_sample_residual_pixels": (
            max_affine_sample_error
        ),
        "maximum_affine_line_residual_pixels": (
            max_affine_line_error
        ),
        "maximum_adjacent_sample_spacing_residual_mm": (
            max_spacing_error
        ),
        "maximum_inverse_radial_residual_mm": (
            max_radial_error
        ),
        "maximum_modeled_correction_mm": max_correction,
        "maximum_correction_science_index": (
            max_correction_index
        ),
        "maximum_correction_pixel_equivalent": (
            max_correction / model.pixel_pitch_mm
        ),
        "sampled_focal_plane_coordinates": samples,
    }


def audit_ctx_optics(root=ROOT, *, spice_api=None):
    """Audit the T01 optical model using verified local artifacts."""

    root = Path(root)

    if spice_api is None:
        import spiceypy as spice_api

    if spice_api.ktotal("ALL") != 0:
        raise CTXOpticalAuditError(
            "SPICE kernel pool must initially be empty"
        )

    metadata = _read_optical_label_metadata(root)

    parameters, fingerprint = _read_instrument_parameters(
        root, spice_api
    )

    model = _build_optical_model(metadata, parameters)

    detector = _evaluate_detector(model)

    return {
        "audit_kind": "mro_ctx_t01_optical_model",
        "product_id": PRODUCT_ID,
        "label_metadata": metadata,
        "ik_filename": IK_SPEC[1],
        "ik_sha256": fingerprint,
        "instrument_parameters": parameters,
        "sample_layout": {
            "stored_samples": model.layout.stored_samples,
            "prefix_pixels": model.layout.prefix_pixels,
            "science_samples": model.layout.science_samples,
            "suffix_pixels": model.layout.suffix_pixels,
            "first_science_stored_index": (
                model.layout.stored_index_from_science(0)
            ),
            "last_science_stored_index": (
                model.layout.stored_index_from_science(
                    model.layout.science_samples - 1
                )
            ),
        },
        "detector_sweep": detector,
        "local_label_fingerprint_verified": True,
        "local_instrument_kernel_fingerprint_verified": True,
        "sample_layout_reconciled": True,
        "detector_coordinate_convention_evaluated": True,
        "forward_affine_mapping_evaluated": True,
        "inverse_affine_numerical_consistency": True,
        "archived_radial_correction_evaluated": True,
        "inverse_radial_numerical_consistency": True,
        "kernel_pool_restored": True,
        "actual_image_pixel_content_inspected": False,
        "isis_executed_against_t01": False,
        "independent_nasa_checksums_verified": False,
        "historical_calibration_applicability_verified": False,
        "independent_optical_geometry_verified": False,
        "camera_rays_reconstructed": False,
        "pixel_level_camera_geometry_verified": False,
        "scientific_processing_approved": False,
    }


def main():
    print(json.dumps(audit_ctx_optics(), indent=2))


if __name__ == "__main__":
    main()
