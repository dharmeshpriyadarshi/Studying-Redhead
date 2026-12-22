"""Offline tests for MRO T01 navigation coverage.

All CK/SPK data and SPICE responses are synthetic.
No network or authentic NASA artifact is required.
"""

import hashlib
import math

import pytest

from src.pipeline import mro_spice_t01_navigation as audit
from src.pipeline.mro_spice_observation_coverage import (
    CoverageAssessmentError,
)


class FakeSpice:
    """Small simulated CSPICE coverage interface."""

    def __init__(self):
        self.preloaded = False
        self.objects = [-74000]
        self.fail_coverage = False
        self.calls = []

        self.windows = {
            ("SEGMENT", False): [(100.0, 210.0)],
            ("SEGMENT", True): [(100.0, 210.0)],
            ("INTERVAL", False): [
                (100.0, 160.0),
                (170.0, 180.0),
                (190.0, 210.0),
            ],
            ("INTERVAL", True): [
                (100.0, 160.0),
                (170.0, 180.0),
                (190.0, 210.0),
            ],
        }

    def ktotal(self, kind):
        assert kind == "ALL"
        return 1 if self.preloaded else 0

    def ckobj(self, filename):
        self.calls.append(("ckobj", filename))
        return self.objects

    def ckcov(
        self, filename, object_id, needav,
        level, tol, timsys, window
    ):
        assert object_id == -74000
        assert tol == 0.0
        assert timsys == "SCLK"
        assert window == {"capacity": 20000}

        self.calls.append(("ckcov", level, needav))

        if self.fail_coverage:
            raise RuntimeError("Synthetic CK coverage failure")

        return self.windows[(level, needav)]

    def wncard(self, window):
        return len(window)

    def wnfetd(self, window, index):
        return window[index]


@pytest.fixture
def setup_audit(tmp_path, monkeypatch):
    """Prepare verified synthetic provenance and CK data."""

    ck_path = (
        tmp_path
        / "mro_spice"
        / "kernels"
        / "ck"
        / audit.CK_NAME
    )

    ck_path.parent.mkdir(parents=True)

    contents = b"synthetic-reconstructed-ck"
    ck_path.write_bytes(contents)

    monkeypatch.setattr(
        audit, "CK_BYTES", len(contents)
    )

    monkeypatch.setattr(
        audit,
        "CK_SHA256",
        hashlib.sha256(contents).hexdigest(),
    )

    t01 = {
        "product_id": "T01_000883_2006_XI_20N281W",
        "ctx_label_sha256": "synthetic-label-hash",
        "meta_kernel": "mro_2006_v12.tm",
        "ck_object_id": -74000,
        "sclk_id": -74,
        "scientific_processing_approved": False,
        "coverage": {
            "full_interval_covered": True,
        },
        "epochs": {
            "start": {
                "et_tdb_seconds": 1000.0,
                "encoded_sclk_ticks": 110.0,
            },
            "end": {
                "et_tdb_seconds": 1013.452,
                "encoded_sclk_ticks": 120.0,
            },
        },
    }

    observation = {
        "product_id": t01["product_id"],
        "ctx_label_sha256": t01["ctx_label_sha256"],
        "meta_kernel": t01["meta_kernel"],
        "scientific_processing_approved": False,
        "trajectory_candidate": {
            "filename": audit.SPK_NAME,
            "declared_time_window_contains_observation": True,
        },
        "orientation_primary_candidate": {
            "filename": audit.CK_NAME,
            "declared_time_window_contains_observation": True,
        },
    }

    provenance_report = {
        "observations": [observation],
    }

    spk_report = {
        "inspection_kind": "spk_binary_coverage",
        "sha256": audit.SPK_SHA256,
        "object_count": 1,
        "objects": [{
            "object_id": -74,
            "intervals": [{
                "start_et_tdb": 900.0,
                "end_et_tdb": 1200.0,
            }],
        }],
    }

    monkeypatch.setattr(
        audit.predicted,
        "audit_t01",
        lambda root, **kwargs: t01,
    )

    monkeypatch.setattr(
        audit.provenance,
        "build_report",
        lambda root: provenance_report,
    )

    def fake_spk_inspection(
        path, *, expected_bytes,
        expected_sha256, spice_api
    ):
        assert path.name == audit.SPK_NAME
        assert expected_bytes == audit.SPK_BYTES
        assert expected_sha256 == audit.SPK_SHA256
        assert isinstance(spice_api, FakeSpice)
        return spk_report

    monkeypatch.setattr(
        audit, "inspect_spk", fake_spk_inspection
    )

    return {
        "root": tmp_path,
        "ck_path": ck_path,
        "t01": t01,
        "observation": observation,
        "provenance": provenance_report,
        "spk": spk_report,
        "spice": FakeSpice(),
    }


def run_audit(setup):
    return audit.audit_navigation(
        setup["root"],
        spice_api=setup["spice"],
        window_factory=lambda size: {"capacity": size},
    )


def test_complete_authentic_style_coverage(setup_audit):
    result = run_audit(setup_audit)

    assert result["audit_kind"] == "mro_t01_navigation_coverage"
    assert result["spk_t01_coverage_verified"] is True
    assert result["reconstructed_ck_t01_coverage_verified"] is True
    assert result["predicted_ck_t01_coverage_verified"] is True

    ck = result["reconstructed_ck"]["coverage"]

    assert ck["segment_needav_false"]["interval_count"] == 1
    assert ck["segment_needav_true"]["interval_count"] == 1
    assert ck["interval_needav_false"]["interval_count"] == 3
    assert ck["interval_needav_true"]["interval_count"] == 3

    assert ck["interval_needav_true"]["internal_gap_count"] == 2
    assert ck["interval_needav_true"]["coverage"][
        "full_interval_covered"
    ] is True

    assert result["trajectory_accuracy_verified"] is False
    assert result["spacecraft_attitude_accuracy_verified"] is False
    assert result["camera_geometry_reconstructed"] is False
    assert result["scientific_processing_approved"] is False

    calls = setup_audit["spice"].calls
    assert len([c for c in calls if c[0] == "ckcov"]) == 4


def test_spk_missing_t01_coverage(setup_audit):
    setup_audit["spk"]["objects"][0]["intervals"] = [{
        "start_et_tdb": 900.0,
        "end_et_tdb": 1005.0,
    }]

    result = run_audit(setup_audit)

    assert result["spk_t01_coverage_verified"] is False
    assert result["reconstructed_ck_t01_coverage_verified"] is True
    assert result["scientific_processing_approved"] is False


def test_reconstructed_ck_gap_crosses_t01(setup_audit):
    setup_audit["spice"].windows[
        ("INTERVAL", True)
    ] = [
        (100.0, 115.0),
        (125.0, 210.0),
    ]

    result = run_audit(setup_audit)

    assert result["reconstructed_ck_t01_coverage_verified"] is False
    assert result["scientific_processing_approved"] is False


def test_angular_velocity_coverage_can_be_absent(setup_audit):
    setup_audit["spice"].windows[
        ("INTERVAL", True)
    ] = []

    result = run_audit(setup_audit)

    ck = result["reconstructed_ck"]["coverage"]

    assert ck["interval_needav_false"]["coverage"][
        "full_interval_covered"
    ] is True

    assert ck["interval_needav_true"]["coverage"][
        "full_interval_covered"
    ] is False

    assert result["reconstructed_ck_t01_coverage_verified"] is False


def test_modified_ck_fingerprint_rejected(setup_audit):
    path = setup_audit["ck_path"]

    original = path.read_bytes()
    path.write_bytes(b"X" + original[1:])

    with pytest.raises(
        audit.predicted.T01AuditError,
        match="SHA-256",
    ):
        run_audit(setup_audit)


def test_missing_ck_rejected(setup_audit):
    setup_audit["ck_path"].unlink()

    with pytest.raises(
        audit.predicted.T01AuditError,
        match="Missing kernel",
    ):
        run_audit(setup_audit)


def test_unexpected_spk_fingerprint_rejected(setup_audit):
    setup_audit["spk"]["sha256"] = "incorrect"

    with pytest.raises(
        audit.NavigationAuditError,
        match="SPK object inventory",
    ):
        run_audit(setup_audit)


def test_unexpected_spk_object_rejected(setup_audit):
    setup_audit["spk"]["objects"][0]["object_id"] = -999

    with pytest.raises(
        audit.NavigationAuditError,
        match="SPK object inventory",
    ):
        run_audit(setup_audit)


def test_unexpected_ck_object_rejected(setup_audit):
    setup_audit["spice"].objects = [-74001]

    with pytest.raises(
        audit.NavigationAuditError,
        match="CK object inventory",
    ):
        run_audit(setup_audit)


def test_unexpected_provenance_rejected(setup_audit):
    setup_audit["observation"][
        "trajectory_candidate"
    ]["filename"] = "incorrect.bsp"

    with pytest.raises(
        audit.NavigationAuditError,
        match="provenance",
    ):
        run_audit(setup_audit)


def test_predicted_coverage_prerequisite_required(setup_audit):
    setup_audit["t01"]["coverage"][
        "full_interval_covered"
    ] = False

    with pytest.raises(
        audit.NavigationAuditError,
        match="Predicted CK prerequisite",
    ):
        run_audit(setup_audit)


def test_preloaded_kernel_pool_rejected(setup_audit):
    setup_audit["spice"].preloaded = True

    with pytest.raises(
        audit.NavigationAuditError,
        match="initially be empty",
    ):
        run_audit(setup_audit)


def test_ck_coverage_failure_is_not_silenced(setup_audit):
    setup_audit["spice"].fail_coverage = True

    with pytest.raises(
        RuntimeError,
        match="Synthetic CK coverage failure",
    ):
        run_audit(setup_audit)

    assert setup_audit["spice"].ktotal("ALL") == 0


def test_overlapping_ck_intervals_rejected(setup_audit):
    setup_audit["spice"].windows[
        ("INTERVAL", True)
    ] = [
        (100.0, 160.0),
        (150.0, 210.0),
    ]

    with pytest.raises(CoverageAssessmentError):
        run_audit(setup_audit)


def test_invalid_ephemeris_times_rejected():
    with pytest.raises(
        audit.NavigationAuditError,
        match="ephemeris times",
    ):
        audit._et_coverage(
            math.nan,
            1013.452,
            [],
        )


def test_duplicate_observation_provenance_rejected(setup_audit):
    setup_audit["provenance"]["observations"].append(
        setup_audit["observation"].copy()
    )

    with pytest.raises(
        audit.NavigationAuditError,
        match="Expected one audited T01 observation",
    ):
        run_audit(setup_audit)
