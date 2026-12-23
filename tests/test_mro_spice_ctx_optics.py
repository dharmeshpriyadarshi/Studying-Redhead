"""Offline tests for observation-specific CTX optical modeling."""

import hashlib
import json
import math
from pathlib import Path
from dataclasses import replace

import pytest

from src.pipeline import mro_spice_ctx_optics as audit
from src.pipeline.mro_spice_ctx_optics import (
    CTXOpticalAuditError,
    T01DetectorLayout,
    T01OpticalModel,
)


@pytest.fixture
def layout():
    return T01DetectorLayout(5056, 1, 0, 5000, 1)


@pytest.fixture
def model(layout):
    return T01OpticalModel(
        layout=layout,
        boresight_sample=2543.46099,
        boresight_line=0.430442527,
        pixel_pitch_mm=0.007,
        focal_length_mm=352.9271664,
        transx=(0.0, 0.0, 0.007),
        transy=(0.0, 0.007, 0.0),
        itranss=(0.0, 0.0, 142.85714285714),
        itransl=(0.0, 142.85714285714, 0.0),
        od_k=(
            -0.0073433925920054505,
            2.8375878636241697e-05,
            1.2841989124027099e-08,
        ),
    )


def test_layout_dimensions(layout):
    assert layout.prefix_pixels == 38
    assert layout.suffix_pixels == 18
    assert layout.science_samples == 5000


@pytest.mark.parametrize(
    "stored, science, detector",
    [
        (38, 0, 1.0),
        (39, 1, 2.0),
        (2537, 2499, 2500.0),
        (2538, 2500, 2501.0),
        (5036, 4998, 4999.0),
        (5037, 4999, 5000.0),
    ],
)
def test_layout_mapping(layout, stored, science, detector):
    assert layout.science_index_from_stored(stored) == science
    assert layout.stored_index_from_science(science) == stored
    assert layout.detector_sample(science) == detector


@pytest.mark.parametrize(
    "index",
    [-1, 0, 37, 5038, 5055, 5056, True, 38.0],
)
def test_invalid_stored_science_sample(layout, index):
    with pytest.raises(CTXOpticalAuditError):
        layout.science_index_from_stored(index)


@pytest.mark.parametrize(
    "index",
    [-1, 5000, True, 1.0, "1"],
)
def test_invalid_science_index(layout, index):
    with pytest.raises(CTXOpticalAuditError):
        layout.stored_index_from_science(index)

    with pytest.raises(CTXOpticalAuditError):
        layout.detector_sample(index)


@pytest.mark.parametrize(
    "override",
    [
        {"stored_samples": 5055},
        {"sampling_factor": 2},
        {"sample_first_pixel": 1},
        {"detector_samples": 4999},
        {"detector_lines": 2},
    ],
)
def test_uninvestigated_layout_rejected(layout, override):
    with pytest.raises(CTXOpticalAuditError):
        replace(layout, **override)


@pytest.mark.parametrize(
    "index, expected_y",
    [
        (0, -17.79722693),
        (1, -17.79022693),
        (2499, -0.30422693),
        (2500, -0.29722693),
        (4999, 17.19577307),
    ],
)
def test_focal_plane_coordinates(model, index, expected_y):
    x, y = model.distorted_focal_plane(index)

    assert x == pytest.approx(
        -0.003013097689, abs=1e-12, rel=0
    )

    assert y == pytest.approx(
        expected_y, abs=1e-12, rel=0
    )


def test_complete_affine_consistency(model):
    previous_y = None

    for index in range(model.layout.science_samples):
        x, y = model.distorted_focal_plane(index)

        sample, line = model.inverse_affine(x, y)

        assert sample == pytest.approx(
            index + 1.0, abs=1e-8, rel=0
        )

        assert line == pytest.approx(
            0.0, abs=1e-8, rel=0
        )

        if previous_y is not None:
            assert y - previous_y == pytest.approx(
                0.007, abs=1e-10, rel=0
            )

        previous_y = y


def test_radial_model_domain(model):
    assert model.maximum_distorted_radius_mm == pytest.approx(
        17.79722718506102, abs=1e-12, rel=0
    )

    assert model.minimum_radial_derivative == pytest.approx(
        0.9739380890202815, abs=1e-12, rel=0
    )

    assert model.maximum_undistorted_radius_mm == pytest.approx(
        17.74503159915216, abs=1e-12, rel=0
    )


@pytest.mark.parametrize(
    "index, expected_y",
    [
        (0, -17.745031344839),
        (2499, -0.306460188680),
        (2542, -0.003250626612),
        (2543, 0.003800777132),
        (4999, 17.158457462496),
    ],
)
def test_sampled_radial_corrections(model, index, expected_y):
    x, y = model.distorted_focal_plane(index)
    ux, uy = model.undistort(x, y)

    assert uy == pytest.approx(
        expected_y, abs=1e-11, rel=0
    )

    assert math.isfinite(ux)


def test_complete_radial_consistency(model):
    maximum_correction = 0.0
    maximum_index = None
    previous_y = None

    for index in range(model.layout.science_samples):
        x, y = model.distorted_focal_plane(index)

        ux, uy = model.undistort(x, y)

        rx, ry = model.recover_distorted(ux, uy)

        assert math.hypot(rx - x, ry - y) <= 1e-9

        correction = math.hypot(ux - x, uy - y)

        if correction > maximum_correction:
            maximum_correction = correction
            maximum_index = index

        if previous_y is not None:
            assert uy > previous_y

        previous_y = uy

    assert maximum_index == 0

    assert maximum_correction == pytest.approx(
        0.05219558590886166,
        abs=1e-10, rel=0,
    )


def test_optical_origin(model):
    assert model.undistort(0.0, 0.0) == (0.0, 0.0)
    assert model.recover_distorted(0.0, 0.0) == (0.0, 0.0)


@pytest.mark.parametrize(
    "value",
    [float("nan"), float("inf"), True, "0"],
)
def test_invalid_focal_plane_inputs(model, value):
    with pytest.raises(CTXOpticalAuditError):
        model.inverse_affine(value, 0.0)

    with pytest.raises(CTXOpticalAuditError):
        model.undistort(value, 0.0)

    with pytest.raises(CTXOpticalAuditError):
        model.recover_distorted(value, 0.0)


def test_radial_extrapolation_rejected(model):
    with pytest.raises(CTXOpticalAuditError):
        model.undistort(
            model.maximum_distorted_radius_mm + 1.0,
            0.0,
        )

    with pytest.raises(CTXOpticalAuditError):
        model.recover_distorted(
            model.maximum_undistorted_radius_mm + 1.0,
            0.0,
        )


@pytest.mark.parametrize(
    "override",
    [
        {"layout": None},
        {"pixel_pitch_mm": 0.0},
        {"focal_length_mm": 0.0},
        {"boresight_sample": 0.0},
        {"boresight_line": 2.0},
        {"transx": (0.0, 0.007)},
        {"transy": (0.0, 0.0, 0.007)},
        {"itranss": (0.0, 0.0, 100.0)},
        {"itransl": (0.0, 0.0, 142.85714285714)},
        {"od_k": (0.007, 0.00001, 0.000001)},
        {"od_k": (float("nan"), 0.00001, 0.000001)},
        {"od_k": (-0.007, 1.0, 1.0)},
    ],
)
def test_invalid_optical_model(model, override):
    with pytest.raises(CTXOpticalAuditError):
        replace(model, **override)


class FakeOpticalSpice:
    """Synthetic SPICE interface for deterministic offline tests."""

    def __init__(self):
        self.loaded = []
        self.furnished = []
        self.unloaded = []

        self.preloaded = False
        self.extra_inventory = False
        self.retain_loaded = False
        self.fail_load = False
        self.fail_parameter = None

        self.parameters = {
            "PIXEL_SAMPLES": (5000.0,),
            "PIXEL_LINES": (1.0,),
            "CCD_CENTER": (2500.5, 0.5),
            "BORESIGHT_SAMPLE": (2543.46099,),
            "BORESIGHT_LINE": (0.430442527,),
            "PIXEL_PITCH": (0.007,),
            "FOCAL_LENGTH": (352.9271664,),
            "TRANSX": (0.0, 0.0, 0.007),
            "TRANSY": (0.0, 0.007, 0.0),
            "ITRANSS": (0.0, 0.0, 142.85714285714),
            "ITRANSL": (0.0, 142.85714285714, 0.0),
            "OD_K": (
                -0.0073433925920054505,
                2.8375878636241697e-05,
                1.2841989124027099e-08,
            ),
        }

    def ktotal(self, kind):
        assert kind == "ALL"
        return (
            len(self.loaded)
            + int(self.preloaded)
            + int(self.extra_inventory and bool(self.loaded))
        )

    def furnsh(self, path):
        if self.fail_load:
            raise RuntimeError("Simulated IK load failure")

        self.loaded.append(path)
        self.furnished.append(path)

    def unload(self, path):
        self.unloaded.append(path)

        if not self.retain_loaded:
            self.loaded.remove(path)

    def gdpool(self, keyword, start, room):
        assert self.loaded
        assert keyword.startswith("INS-74021_")
        assert start == 0
        assert room == 16

        name = keyword.removeprefix("INS-74021_")

        if name == self.fail_parameter:
            raise RuntimeError("Simulated parameter read failure")

        return self.parameters[name]


@pytest.fixture
def optical_environment(tmp_path, monkeypatch):
    """Create synthetic artifacts with real local fingerprints."""

    label = (
        tmp_path / "ctx_ode" / "pds3_labels"
        / audit.timing.LABEL_FILENAME
    )

    label.parent.mkdir(parents=True)

    def write_label(overrides=None, missing=None, duplicate=None):
        fields = {
            "PDS_VERSION_ID": "PDS3",
            "PRODUCT_ID": '"T01_000883_2006_XI_20N281W"',
            "INSTRUMENT_ID": "CTX",
            "TARGET_NAME": "MARS",
            "DATA_SET_ID": '"MRO-M-CTX-2-EDR-L0-V1.0"',
            "START_TIME": "2006-10-04T07:32:21.079",
            "STOP_TIME": "2006-10-04T07:32:34.531",
            "SPACECRAFT_CLOCK_START_COUNT": '"0844414359:228"',
            "SPACECRAFT_CLOCK_STOP_COUNT": '"N/A"',
            "LINE_EXPOSURE_DURATION": "1.877 <MSEC>",
            "SAMPLING_FACTOR": "1",
            "LINES": "7168",
            "LINE_SAMPLES": "5056",
            "SAMPLE_FIRST_PIXEL": "0",
            "LINE_PREFIX_BYTES": "0",
            "LINE_SUFFIX_BYTES": "0",
            "SAMPLE_BITS": "8",
            "RECORD_BYTES": "5056",
            "SAMPLE_TYPE": "UNSIGNED_INTEGER",
        }

        fields.update(overrides or {})

        if missing is not None:
            fields.pop(missing)

        lines = [
            f"{name} = {value}"
            for name, value in fields.items()
        ]

        if duplicate is not None:
            lines.append(f"{duplicate} = {fields[duplicate]}")

        lines.append("END")

        raw = ("\n".join(lines) + "\n").encode("ascii")
        raw = raw.ljust(5056, b" ")

        label.write_bytes(raw)

        monkeypatch.setattr(
            audit.timing,
            "LABEL_SHA256",
            hashlib.sha256(raw).hexdigest(),
        )

    write_label()

    ik = (
        tmp_path / "mro_spice" / "kernels"
        / "ik" / "mro_ctx_v11.ti"
    )

    ik.parent.mkdir(parents=True)

    raw = b"SYNTHETIC CTX INSTRUMENT KERNEL FIXTURE"
    ik.write_bytes(raw)

    monkeypatch.setattr(
        audit,
        "IK_SPEC",
        (
            "ik",
            ik.name,
            len(raw),
            hashlib.sha256(raw).hexdigest(),
        ),
    )

    return {
        "root": tmp_path,
        "label": label,
        "ik": ik,
        "write_label": write_label,
        "spice": FakeOpticalSpice(),
    }


def run_optical_audit(environment):
    return audit.audit_ctx_optics(
        environment["root"],
        spice_api=environment["spice"],
    )


def assert_optical_pool_restored(spice):
    assert spice.loaded == []
    assert spice.unloaded == list(reversed(spice.furnished))
    assert spice.ktotal("ALL") == 0


def test_complete_synthetic_optical_audit(optical_environment):
    report = run_optical_audit(optical_environment)

    assert report["audit_kind"] == "mro_ctx_t01_optical_model"
    assert report["product_id"] == "T01_000883_2006_XI_20N281W"

    assert report["label_metadata"]["record_layout"] == {
        "line_prefix_bytes": 0,
        "line_suffix_bytes": 0,
        "sample_bits": 8,
        "record_bytes": 5056,
        "sample_type": "UNSIGNED_INTEGER",
    }

    assert report["ik_sha256"] == hashlib.sha256(
        optical_environment["ik"].read_bytes()
    ).hexdigest()

    assert report["sample_layout"] == {
        "stored_samples": 5056,
        "prefix_pixels": 38,
        "science_samples": 5000,
        "suffix_pixels": 18,
        "first_science_stored_index": 38,
        "last_science_stored_index": 5037,
    }

    sweep = report["detector_sweep"]

    assert sweep["science_sample_centers_evaluated"] == 5000

    assert sweep["distorted_y_range_mm"] == pytest.approx(
        [-17.79722693, 17.19577307]
    )

    assert sweep["minimum_radial_derivative"] == pytest.approx(
        0.9739380890202815
    )

    assert sweep["maximum_correction_science_index"] == 0

    assert sweep["maximum_correction_pixel_equivalent"] == pytest.approx(
        7.456512272694523
    )

    assert sweep["maximum_inverse_radial_residual_mm"] < 1e-9
    assert sweep["maximum_affine_sample_residual_pixels"] < 1e-8
    assert sweep["maximum_affine_line_residual_pixels"] < 1e-8
    assert sweep["maximum_adjacent_sample_spacing_residual_mm"] < 1e-10

    assert [
        item["science_sample_index"]
        for item in sweep["sampled_focal_plane_coordinates"]
    ] == [0, 1, 2499, 2500, 2542, 2543, 4998, 4999]

    for key in (
        "local_label_fingerprint_verified",
        "local_instrument_kernel_fingerprint_verified",
        "sample_layout_reconciled",
        "detector_coordinate_convention_evaluated",
        "forward_affine_mapping_evaluated",
        "inverse_affine_numerical_consistency",
        "archived_radial_correction_evaluated",
        "inverse_radial_numerical_consistency",
        "kernel_pool_restored",
    ):
        assert report[key] is True

    for key in (
        "actual_image_pixel_content_inspected",
        "isis_executed_against_t01",
        "independent_nasa_checksums_verified",
        "historical_calibration_applicability_verified",
        "independent_optical_geometry_verified",
        "camera_rays_reconstructed",
        "pixel_level_camera_geometry_verified",
        "scientific_processing_approved",
    ):
        assert report[key] is False

    json.dumps(report, allow_nan=False)

    spice = optical_environment["spice"]

    assert spice.furnished == [
        str(optical_environment["ik"].resolve())
    ]

    assert_optical_pool_restored(spice)


@pytest.mark.parametrize("failure", ["missing", "size", "hash"])
def test_invalid_optical_label(optical_environment, failure):
    path = optical_environment["label"]

    if failure == "missing":
        path.unlink()
    elif failure == "size":
        path.write_bytes(path.read_bytes()[:-1])
    else:
        path.write_bytes(b"X" + path.read_bytes()[1:])

    with pytest.raises(audit.timing.CTXTimingAuditError):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


@pytest.mark.parametrize(
    "field, value",
    [
        ("LINE_PREFIX_BYTES", "1"),
        ("LINE_SUFFIX_BYTES", "1"),
        ("SAMPLE_BITS", "16"),
        ("RECORD_BYTES", "5057"),
        ("SAMPLE_TYPE", "SIGNED_INTEGER"),
    ],
)
def test_unexpected_record_layout(optical_environment, field, value):
    optical_environment["write_label"](overrides={field: value})

    with pytest.raises(
        CTXOpticalAuditError,
        match="Unexpected T01 optical record layout",
    ):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


@pytest.mark.parametrize("failure", ["missing", "duplicate"])
def test_malformed_record_layout(optical_environment, failure):
    optical_environment["write_label"](
        **{failure: "RECORD_BYTES"}
    )

    with pytest.raises(
        CTXOpticalAuditError,
        match="Invalid optical record layout metadata",
    ):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


def test_optical_label_changes_between_reads(
    optical_environment, monkeypatch
):
    target = optical_environment["label"]
    original = Path.read_bytes
    count = 0

    def changed_read(path):
        nonlocal count

        raw = original(path)

        if path == target:
            count += 1

            if count == 2:
                return raw[:-1] + b"X"

        return raw

    monkeypatch.setattr(Path, "read_bytes", changed_read)

    with pytest.raises(
        CTXOpticalAuditError,
        match="Optical label fingerprint mismatch",
    ):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


@pytest.mark.parametrize("failure", ["missing", "size", "hash"])
def test_invalid_optical_kernel(optical_environment, failure):
    path = optical_environment["ik"]

    if failure == "missing":
        path.unlink()
    elif failure == "size":
        path.write_bytes(path.read_bytes()[:-1])
    else:
        path.write_bytes(b"X" + path.read_bytes()[1:])

    with pytest.raises(audit.t01.T01AuditError):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


def test_symbolic_link_kernel_rejected(
    optical_environment, monkeypatch
):
    target = optical_environment["ik"]
    original = Path.is_symlink

    monkeypatch.setattr(
        Path,
        "is_symlink",
        lambda path: path == target or original(path),
    )

    with pytest.raises(
        CTXOpticalAuditError,
        match="Symbolic-link instrument kernel rejected",
    ):
        run_optical_audit(optical_environment)

    assert optical_environment["spice"].furnished == []


def test_preloaded_optical_kernel_pool(optical_environment):
    spice = optical_environment["spice"]
    spice.preloaded = True

    with pytest.raises(
        CTXOpticalAuditError,
        match="SPICE kernel pool must initially be empty",
    ):
        run_optical_audit(optical_environment)

    assert spice.furnished == []
    assert spice.ktotal("ALL") == 1


def test_optical_kernel_load_failure(optical_environment):
    spice = optical_environment["spice"]
    spice.fail_load = True

    with pytest.raises(RuntimeError, match="Simulated IK load failure"):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


def test_unexpected_optical_inventory(optical_environment):
    spice = optical_environment["spice"]
    spice.extra_inventory = True

    with pytest.raises(
        CTXOpticalAuditError,
        match="Unexpected furnished instrument kernel inventory",
    ):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


def test_optical_parameter_read_failure(optical_environment):
    spice = optical_environment["spice"]
    spice.fail_parameter = "FOCAL_LENGTH"

    with pytest.raises(
        RuntimeError,
        match="Simulated parameter read failure",
    ):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


@pytest.mark.parametrize(
    "name, values",
    [
        ("PIXEL_PITCH", ()),
        ("TRANSX", (0.0, 0.0)),
        ("OD_K", (math.nan, 1.0, 1.0)),
    ],
)
def test_invalid_instrument_vector(optical_environment, name, values):
    spice = optical_environment["spice"]
    spice.parameters[name] = values

    with pytest.raises(
        CTXOpticalAuditError,
        match=f"Invalid instrument parameter: {name}",
    ):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


@pytest.mark.parametrize(
    "name, values",
    [
        ("PIXEL_SAMPLES", (4999.0,)),
        ("PIXEL_LINES", (2.0,)),
        ("CCD_CENTER", (2500.0, 0.5)),
    ],
)
def test_unexpected_detector_definition(
    optical_environment, name, values
):
    spice = optical_environment["spice"]
    spice.parameters[name] = values

    with pytest.raises(CTXOpticalAuditError):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


@pytest.mark.parametrize(
    "name, values",
    [
        ("TRANSX", (0.0, 0.007, 0.0)),
        ("OD_K", (0.007, 0.00003, 0.00000001)),
    ],
)
def test_invalid_archived_calibration(
    optical_environment, name, values
):
    spice = optical_environment["spice"]
    spice.parameters[name] = values

    with pytest.raises(CTXOpticalAuditError):
        run_optical_audit(optical_environment)

    assert_optical_pool_restored(spice)


def test_optical_pool_restoration_failure(optical_environment):
    spice = optical_environment["spice"]
    spice.retain_loaded = True

    with pytest.raises(
        CTXOpticalAuditError,
        match="SPICE kernel pool not restored",
    ):
        run_optical_audit(optical_environment)

    assert spice.ktotal("ALL") == 1
    assert spice.unloaded == spice.furnished


def test_nonfinite_detector_result(model, monkeypatch):
    monkeypatch.setattr(
        T01OpticalModel,
        "inverse_affine",
        lambda self, x, y: (math.nan, 0.0),
    )

    with pytest.raises(
        CTXOpticalAuditError,
        match="Nonfinite optical model result",
    ):
        audit._evaluate_detector(model)


def test_nonmonotonic_detector_sweep(model, monkeypatch):
    original = T01OpticalModel.distorted_focal_plane

    def duplicate_sample(self, index):
        return original(self, 0 if index == 1 else index)

    monkeypatch.setattr(
        T01OpticalModel,
        "distorted_focal_plane",
        duplicate_sample,
    )

    with pytest.raises(
        CTXOpticalAuditError,
        match="Non-monotonic detector sweep",
    ):
        audit._evaluate_detector(model)


def test_detector_numerical_consistency_failure(model, monkeypatch):
    original = T01OpticalModel.inverse_affine

    def inaccurate_inverse(self, x, y):
        sample, line = original(self, x, y)
        return sample + 0.1, line

    monkeypatch.setattr(
        T01OpticalModel,
        "inverse_affine",
        inaccurate_inverse,
    )

    with pytest.raises(
        CTXOpticalAuditError,
        match="Optical numerical consistency failure",
    ):
        audit._evaluate_detector(model)


def test_optical_audit_cli(monkeypatch, capsys):
    expected = {
        "product_id": audit.PRODUCT_ID,
        "scientific_processing_approved": False,
    }

    monkeypatch.setattr(
        audit, "audit_ctx_optics", lambda: expected
    )

    audit.main()

    assert json.loads(capsys.readouterr().out) == expected
