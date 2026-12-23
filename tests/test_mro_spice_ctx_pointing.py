"""Offline regression tests for T01 reconstructed CTX pointing.

All kernels, provenance and SPICE responses are synthetic.
No NASA binary downloads or network access are required.
"""

import hashlib
import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_pointing as audit


PRODUCT = "T01_000883_2006_XI_20N281W"


def rotation_y(angle):
    """Synthetic right-handed rotation about the Y axis."""

    c = math.cos(angle)
    s = math.sin(angle)

    return np.array([
        [c, 0.0, s],
        [0.0, 1.0, 0.0],
        [-s, 0.0, c],
    ])


class FakeSpice:
    """Minimal controlled SPICE interface for offline tests."""

    def __init__(self):
        self.loaded = []
        self.preloaded = False
        self.fail_load_number = None
        self.fail_ck_lookup = False
        self.ck_override = None
        self.ck_found_flag = None
        self.frame_overrides = {}

        self.frame_ids = dict(audit.FRAMES)

        self.fov = (
            "RECTANGLE",
            "MRO_CTX",
            [0.0, 0.0, 1.0],
            4,
            [
                [-0.01, 0.05, 1.0],
                [-0.01, -0.05, 1.0],
                [0.01, -0.05, 1.0],
                [0.01, 0.05, 1.0],
            ],
        )

        self.calibration = {
            "INS-74021_FOCAL_LENGTH": [352.9271664],
            "INS-74021_PIXEL_PITCH": [0.007],
            "INS-74021_BORESIGHT_SAMPLE": [2543.46099],
            "INS-74021_BORESIGHT_LINE": [0.430442527],
            "INS-74021_OD_K": [
                -0.0073433925920054505,
                2.8375878636241697e-05,
                1.2841989124027099e-08,
            ],
            "INS-74021_PIXEL_SAMPLES": [5000.0],
            "INS-74021_PIXEL_LINES": [1.0],
        }

    def ktotal(self, kind):
        if kind == "ALL":
            return len(self.loaded) + int(self.preloaded)

        if kind == "CK":
            return sum(path.endswith(".bc") for path in self.loaded)

        raise AssertionError(f"Unexpected inventory kind: {kind}")

    def furnsh(self, path):
        if (
            self.fail_load_number is not None
            and len(self.loaded) + 1 == self.fail_load_number
        ):
            raise RuntimeError("Synthetic kernel loading failure")

        if not Path(path).is_file():
            raise RuntimeError("Synthetic kernel missing")

        self.loaded.append(path)

    def unload(self, path):
        self.loaded.remove(path)

    def namfrm(self, name):
        return self.frame_ids[name]

    def getfov(self, instrument, room):
        assert instrument == -74021
        assert room == 4
        return self.fov

    def gdpool(self, keyword, start, room):
        assert start == 0
        assert room == 16
        return self.calibration[keyword]

    def sce2c(self, clock_id, et):
        assert clock_id == -74
        return et * 256.0

    def ckgpav(self, object_id, ticks, tolerance, reference):
        assert object_id == -74000
        assert tolerance == 0.0
        assert reference == "MRO_MME_OF_DATE"

        if self.fail_ck_lookup:
            raise RuntimeError("Synthetic CK lookup failure")

        et = ticks / 256.0
        matrix = rotation_y((et - 1000.0) * 0.001)
        av = np.array([0.0, 0.001, 0.0])

        result = (
            matrix,
            av,
            ticks,
        ) if self.ck_override is None else self.ck_override

        if self.ck_found_flag is not None:
            return (*result, self.ck_found_flag)

        return result

    def pxform(self, from_frame, to_frame, et):
        key = (from_frame, to_frame)

        if key in self.frame_overrides:
            return self.frame_overrides[key]

        spacecraft_rotation = rotation_y(
            (et - 1000.0) * 0.001
        )

        identity = np.eye(3)

        transforms = {
            ("MRO_MME_OF_DATE", "MRO_SPACECRAFT"):
                spacecraft_rotation,

            ("MRO_SPACECRAFT", "MRO_MME_OF_DATE"):
                spacecraft_rotation.T,

            ("MRO_CTX", "MRO_SPACECRAFT"):
                identity,

            ("MRO_MME_OF_DATE", "J2000"):
                identity,

            ("MRO_CTX", "J2000"):
                spacecraft_rotation.T,
        }

        return transforms[key]


@pytest.fixture
def environment(tmp_path, monkeypatch):
    """Create synthetic dependencies with genuine local hashing."""

    kernel_root = tmp_path / "mro_spice" / "kernels"

    specifications = []

    for kind, filename, _, _ in audit.KERNELS:
        path = kernel_root / kind / filename
        path.parent.mkdir(parents=True, exist_ok=True)

        contents = f"SYNTHETIC:{kind}:{filename}".encode()
        path.write_bytes(contents)

        specifications.append((
            kind,
            filename,
            len(contents),
            hashlib.sha256(contents).hexdigest(),
        ))

    monkeypatch.setattr(
        audit,
        "KERNELS",
        tuple(specifications),
    )

    def synthetic_verify_kernel(path, expected_size, expected_sha):
        path = Path(path)

        if not path.is_file():
            raise FileNotFoundError("Synthetic kernel missing")

        contents = path.read_bytes()

        if (
            len(contents) != expected_size
            or hashlib.sha256(contents).hexdigest()
            != expected_sha
        ):
            raise ValueError("Synthetic kernel fingerprint mismatch")

        return hashlib.sha256(contents).hexdigest()

    monkeypatch.setattr(
        audit.t01_audit,
        "verify_kernel",
        synthetic_verify_kernel,
    )

    navigation = {
        "product_id": PRODUCT,
        "spk_t01_coverage_verified": True,
        "predicted_ck_t01_coverage_verified": True,
        "reconstructed_ck_t01_coverage_verified": True,
        "scientific_processing_approved": False,
    }

    t01 = {
        "product_id": PRODUCT,
        "epochs": {
            "start": {
                "et_tdb_seconds": 1000.0,
            },
            "end": {
                "et_tdb_seconds": 1013.452,
            },
        },
    }

    observation = {
        "product_id": PRODUCT,
        "supporting_kernel_references": {
            "fk": "$KERNELS/fk/mro_v16.tf",
            "ctx_ik": "$KERNELS/ik/mro_ctx_v11.ti",
        },
    }

    provenance = {
        "observations": [observation],
    }

    monkeypatch.setattr(
        audit.navigation,
        "audit_navigation",
        lambda root, **kwargs: navigation,
    )

    monkeypatch.setattr(
        audit.t01_audit,
        "audit_t01",
        lambda root, **kwargs: t01,
    )

    monkeypatch.setattr(
        audit.provenance,
        "build_report",
        lambda root: provenance,
    )

    return {
        "root": tmp_path,
        "kernel_root": kernel_root,
        "navigation": navigation,
        "t01": t01,
        "observation": observation,
        "provenance": provenance,
        "spice": FakeSpice(),
    }


def run_audit(env):
    return audit.audit_ctx_pointing(
        env["root"],
        spice_api=env["spice"],
    )


def test_successful_three_epoch_audit(environment):
    report = run_audit(environment)

    assert report["audit_kind"] == (
        "mro_ctx_t01_reconstructed_pointing"
    )

    assert report["product_id"] == PRODUCT
    assert len(report["epochs"]) == 3

    assert [sample["epoch"] for sample in report["epochs"]] == [
        "START", "MIDPOINT", "END",
    ]

    assert report["instrument"]["fov_shape"] == "RECTANGLE"
    assert report["instrument"]["frame"] == "MRO_CTX"

    assert report["direct_ck_pointing_evaluated"] is True
    assert report["angular_velocity_retrieved"] is True
    assert report["frame_composition_consistent"] is True

    for sample in report["epochs"]:
        assert sample["ck_frame_matrix_max_difference"] < 1e-9
        assert sample["rotation_composition_max_difference"] < 1e-9
        assert sample["returned_sclk_ticks"] == (
            sample["requested_sclk_ticks"]
        )

    assert report["start_to_end_boresight_change_degrees"] > 0

    assert report["independent_pointing_accuracy_verified"] is False
    assert report["historical_calibration_applicability_verified"] is False
    assert report["pixel_level_camera_geometry_verified"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["scientific_processing_approved"] is False

    assert environment["spice"].loaded == []


def test_explicit_ck_found_flag_supported(environment):
    environment["spice"].ck_found_flag = True

    result = run_audit(environment)

    assert len(result["epochs"]) == 3
    assert environment["spice"].loaded == []


def test_unavailable_ck_record_rejected(environment):
    environment["spice"].ck_found_flag = False

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="not found",
    ):
        run_audit(environment)

    assert environment["spice"].loaded == []


def test_preloaded_kernel_pool_rejected(environment):
    environment["spice"].preloaded = True

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="initially be empty",
    ):
        run_audit(environment)


@pytest.mark.parametrize(
    "field",
    [
        "spk_t01_coverage_verified",
        "predicted_ck_t01_coverage_verified",
        "reconstructed_ck_t01_coverage_verified",
    ],
)
def test_missing_navigation_coverage_rejected(environment, field):
    environment["navigation"][field] = False

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="navigation coverage",
    ):
        run_audit(environment)


def test_navigation_scientific_approval_rejected(environment):
    environment["navigation"][
        "scientific_processing_approved"
    ] = True

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="navigation coverage",
    ):
        run_audit(environment)


def test_mismatched_product_identity_rejected(environment):
    environment["t01"]["product_id"] = "OTHER_PRODUCT"

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="identity mismatch",
    ):
        run_audit(environment)


@pytest.mark.parametrize("count", [0, 2])
def test_missing_or_duplicate_provenance_rejected(environment, count):
    observation = environment["observation"]

    environment["provenance"]["observations"] = [
        observation.copy() for _ in range(count)
    ]

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="exactly one",
    ):
        run_audit(environment)


@pytest.mark.parametrize("field", ["fk", "ctx_ik"])
def test_wrong_kernel_provenance_rejected(environment, field):
    environment["observation"][
        "supporting_kernel_references"
    ][field] = "WRONG_REFERENCE"

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="instrument dependency",
    ):
        run_audit(environment)


def test_missing_kernel_rejected(environment):
    kernel = (
        environment["kernel_root"]
        / "ik"
        / "mro_ctx_v11.ti"
    )

    kernel.unlink()

    with pytest.raises(
        FileNotFoundError,
        match="Synthetic kernel missing",
    ):
        run_audit(environment)


def test_modified_kernel_rejected(environment):
    kernel = (
        environment["kernel_root"]
        / "ik"
        / "mro_ctx_v11.ti"
    )

    data = bytearray(kernel.read_bytes())
    data[0] ^= 1
    kernel.write_bytes(data)

    with pytest.raises(
        ValueError,
        match="fingerprint mismatch",
    ):
        run_audit(environment)


def test_invalid_observation_interval_rejected(environment):
    environment["t01"]["epochs"]["end"][
        "et_tdb_seconds"
    ] = 999.0

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="observation interval",
    ):
        run_audit(environment)


def test_wrong_frame_identifier_rejected(environment):
    environment["spice"].frame_ids["MRO_CTX"] = -999

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="frame identifier",
    ):
        run_audit(environment)

    assert environment["spice"].loaded == []


def test_wrong_fov_shape_rejected(environment):
    spice = environment["spice"]

    spice.fov = (
        "CIRCLE",
        *spice.fov[1:],
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="field-of-view",
    ):
        run_audit(environment)

    assert spice.loaded == []


def test_wrong_boresight_rejected(environment):
    spice = environment["spice"]

    shape, frame, _, count, bounds = spice.fov

    spice.fov = (
        shape, frame, [1.0, 0.0, 0.0], count, bounds,
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="field-of-view",
    ):
        run_audit(environment)


def test_incomplete_optical_calibration_rejected(environment):
    environment["spice"].calibration[
        "INS-74021_OD_K"
    ] = [0.0]

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="calibration entry",
    ):
        run_audit(environment)


def test_invalid_focal_length_rejected(environment):
    environment["spice"].calibration[
        "INS-74021_FOCAL_LENGTH"
    ] = [-352.9271664]

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="detector or optical",
    ):
        run_audit(environment)


def test_nonfinite_angular_velocity_rejected(environment):
    spice = environment["spice"]

    spice.ck_override = (
        np.eye(3),
        np.array([math.nan, 0.0, 0.0]),
        256000.0,
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="angular velocity",
    ):
        run_audit(environment)

    assert spice.loaded == []


def test_stale_ck_timestamp_rejected(environment):
    spice = environment["spice"]

    spice.ck_override = (
        np.eye(3),
        np.zeros(3),
        256005.0,
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="clock timestamp",
    ):
        run_audit(environment)


def test_malformed_ck_matrix_rejected(environment):
    environment["spice"].ck_override = (
        np.eye(2),
        np.zeros(3),
        256000.0,
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="matrix dimensions",
    ):
        run_audit(environment)


def test_ck_frame_disagreement_rejected(environment):
    environment["spice"].ck_override = (
        rotation_y(0.2),
        np.zeros(3),
        256000.0,
    )

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="transformations disagree",
    ):
        run_audit(environment)


def test_frame_composition_disagreement_rejected(environment):
    environment["spice"].frame_overrides[
        ("MRO_CTX", "J2000")
    ] = rotation_y(0.2)

    with pytest.raises(
        audit.CTXPointingAuditError,
        match="transformations disagree",
    ):
        run_audit(environment)


@pytest.mark.parametrize(
    "bad_matrix",
    [
        np.eye(2),
        np.full((3, 3), math.nan),
        np.diag([2.0, 1.0, 1.0]),
    ],
)
def test_invalid_rotations_rejected(bad_matrix):
    with pytest.raises(audit.CTXPointingAuditError):
        audit._rotation(bad_matrix, "Synthetic rotation")


def test_ck_lookup_failure_preserves_cleanup(environment):
    spice = environment["spice"]
    spice.fail_ck_lookup = True

    with pytest.raises(
        RuntimeError,
        match="Synthetic CK lookup failure",
    ):
        run_audit(environment)

    assert spice.loaded == []


def test_partial_kernel_load_preserves_cleanup(environment):
    spice = environment["spice"]
    spice.fail_load_number = 4

    with pytest.raises(
        RuntimeError,
        match="Synthetic kernel loading failure",
    ):
        run_audit(environment)

    assert spice.loaded == []
