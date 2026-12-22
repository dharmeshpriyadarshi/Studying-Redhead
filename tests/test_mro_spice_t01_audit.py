"""Offline regression tests for the permanent T01 CK audit.

All kernel files and CSPICE responses are synthetic.
No NASA artifacts, network calls or real SPICE kernel
loading are required.
"""

import hashlib
import math

import pytest

from src.pipeline import mro_spice_t01_audit as audit


START_UTC = "2006-10-04T07:32:21.079000"
END_UTC = "2006-10-04T07:32:34.531000"


class FakeSpice:
    """Synthetic subset of the CSPICE interface."""

    def __init__(self):
        self.loaded = []
        self.events = []
        self.clock_id = -74
        self.spacecraft_id = -74
        self.object_ids = [-74000]
        self.intervals = [(100.0, 200.0)]
        self.residual_seconds = 0.0
        self.fail_conversion = False

    def ktotal(self, kind):
        assert kind == "ALL"
        return len(self.loaded)

    def furnsh(self, path):
        self.events.append(("load", path))
        self.loaded.append(path)

    def unload(self, path):
        self.events.append(("unload", path))
        self.loaded.remove(path)

    def ckmeta(self, object_id, kind):
        assert object_id == -74000

        if kind == "SCLK":
            return self.clock_id

        if kind == "SPK":
            return self.spacecraft_id

        raise AssertionError("Unexpected metadata request")

    def ckobj(self, path):
        return self.object_ids

    def ckcov(
        self,
        path,
        object_id,
        needav,
        level,
        tol,
        timsys,
        window,
    ):
        assert object_id == -74000
        assert needav is True
        assert level == "INTERVAL"
        assert tol == 0.0
        assert timsys == "SCLK"

        self.events.append(("ckcov", object_id))
        return self.intervals

    def wncard(self, window):
        return len(window)

    def wnfetd(self, window, index):
        return window[index]

    def str2et(self, utc):
        if self.fail_conversion:
            raise RuntimeError("Synthetic conversion failure")

        if utc == START_UTC:
            return 1000.0

        if utc == END_UTC:
            return 1013.452

        raise AssertionError("Unexpected observation timestamp")

    def sce2c(self, clock_id, et):
        assert clock_id == -74

        if et == 1000.0:
            return 110.0

        if et == 1013.452:
            return 120.0

        raise AssertionError("Unexpected ephemeris time")

    def sct2e(self, clock_id, ticks):
        assert clock_id == -74

        if ticks == 110.0:
            return 1000.0 + self.residual_seconds

        if ticks == 120.0:
            return 1013.452 + self.residual_seconds

        raise AssertionError("Unexpected SCLK value")


@pytest.fixture
def setup_audit(tmp_path, monkeypatch):
    """Create small synthetic files and compatible provenance."""

    specs = {}

    for kind, (name, _, _) in audit.KERNEL_SPECS.items():
        content = f"synthetic-{kind}-kernel".encode("ascii")

        path = (
            tmp_path
            / "mro_spice"
            / "kernels"
            / kind
            / name
        )

        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(content)

        specs[kind] = (
            name,
            len(content),
            hashlib.sha256(content).hexdigest(),
        )

    monkeypatch.setattr(audit, "KERNEL_SPECS", specs)

    references = {
        kind: f"$KERNELS/{kind}/{specs[kind][0]}"
        for kind in ("lsk", "sclk", "fk")
    }

    observation = {
        "product_id": audit.PRODUCT_ID,
        "ctx_label_sha256": "synthetic-ctx-fingerprint",
        "meta_kernel": "mro_2006_v12.tm",
        "acquisition_start": START_UTC,
        "acquisition_stop": END_UTC,
        "orientation_alternative_candidate": {
            "filename": specs["ck"][0],
            "classification_from_filename":
                "predicted_filename_candidate",
        },
        "supporting_kernel_references": references,
        "scientific_processing_approved": False,
    }

    report = {
        "audit_kind": "mro_ctx_spice_geometry_provenance",
        "scientific_processing_approved": False,
        "observations": [observation],
    }

    monkeypatch.setattr(
        audit.provenance,
        "build_report",
        lambda root: report,
    )

    return {
        "root": tmp_path,
        "specs": specs,
        "observation": observation,
        "report": report,
    }


def run_audit(setup, spice=None):
    return audit.audit_t01(
        setup["root"],
        spice_api=spice if spice is not None else FakeSpice(),
        window_factory=lambda capacity: {"capacity": capacity},
    )


def test_successful_predicted_ck_coverage(setup_audit):
    spice = FakeSpice()

    result = run_audit(setup_audit, spice)

    assert result["audit_kind"] == (
        "mro_t01_predicted_ck_coverage"
    )
    assert result["product_id"] == audit.PRODUCT_ID
    assert result["ck_object_id"] == -74000
    assert result["sclk_id"] == -74
    assert result["ck_classification"] == "predicted"

    assert result["coverage"]["full_interval_covered"] is True
    assert result["coverage"]["interval_count"] == 1

    assert result["epochs"]["start"][
        "encoded_sclk_ticks"
    ] == 110.0

    assert result["epochs"]["end"][
        "encoded_sclk_ticks"
    ] == 120.0

    assert result["scientific_processing_approved"] is False
    assert result["clock_correlation_accuracy_verified"] is False
    assert result["spacecraft_attitude_accuracy_verified"] is False
    assert result["reconstructed_ck_coverage_verified"] is False

    assert spice.loaded == []
    assert len([
        event for event in spice.events
        if event[0] == "load"
    ]) == 3

    assert len([
        event for event in spice.events
        if event[0] == "unload"
    ]) == 3


def test_modified_ck_is_rejected_before_loading(setup_audit):
    name = setup_audit["specs"]["ck"][0]

    path = (
        setup_audit["root"]
        / "mro_spice" / "kernels" / "ck" / name
    )

    data = path.read_bytes()
    path.write_bytes(b"X" + data[1:])

    spice = FakeSpice()

    with pytest.raises(
        audit.T01AuditError,
        match="SHA-256",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []
    assert spice.events == []


def test_missing_kernel_is_rejected(setup_audit):
    name = setup_audit["specs"]["sclk"][0]

    path = (
        setup_audit["root"]
        / "mro_spice" / "kernels" / "sclk" / name
    )

    path.unlink()

    with pytest.raises(
        audit.T01AuditError,
        match="Missing kernel",
    ):
        run_audit(setup_audit)


def test_wrong_meta_kernel_is_rejected(setup_audit):
    setup_audit["observation"]["meta_kernel"] = (
        "unexpected.tm"
    )

    with pytest.raises(
        audit.T01AuditError,
        match="predicted CK provenance",
    ):
        run_audit(setup_audit)


def test_wrong_supporting_kernel_is_rejected(setup_audit):
    setup_audit["observation"][
        "supporting_kernel_references"
    ]["sclk"] = "$KERNELS/sclk/incorrect.tsc"

    with pytest.raises(
        audit.T01AuditError,
        match="supporting kernel",
    ):
        run_audit(setup_audit)


def test_nonempty_kernel_pool_is_preserved(setup_audit):
    spice = FakeSpice()
    spice.loaded.append("external-kernel")

    with pytest.raises(
        audit.T01AuditError,
        match="must initially be empty",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == ["external-kernel"]
    assert spice.events == []


def test_wrong_clock_association_cleans_up(setup_audit):
    spice = FakeSpice()
    spice.clock_id = -74999

    with pytest.raises(
        audit.T01AuditError,
        match="association mismatch",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []
    assert len([
        event for event in spice.events
        if event[0] == "unload"
    ]) == 3


def test_wrong_ck_object_inventory_cleans_up(setup_audit):
    spice = FakeSpice()
    spice.object_ids = [-74001]

    with pytest.raises(
        audit.T01AuditError,
        match="CK object inventory",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []


def test_empty_ck_coverage_is_not_certified(setup_audit):
    spice = FakeSpice()
    spice.intervals = []

    result = run_audit(setup_audit, spice)

    assert result["coverage"]["full_interval_covered"] is False
    assert result["coverage"]["interval_count"] == 0
    assert result["scientific_processing_approved"] is False
    assert spice.loaded == []


def test_gap_blocks_full_observation_coverage(setup_audit):
    spice = FakeSpice()
    spice.intervals = [
        (100.0, 115.0),
        (125.0, 200.0),
    ]

    result = run_audit(setup_audit, spice)

    assert result["coverage"]["full_interval_covered"] is False
    assert result["coverage"]["interval_count"] == 2
    assert spice.loaded == []


def test_conversion_failure_cleans_up(setup_audit):
    spice = FakeSpice()
    spice.fail_conversion = True

    with pytest.raises(
        RuntimeError,
        match="Synthetic conversion failure",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []


def test_large_roundtrip_residual_is_rejected(setup_audit):
    spice = FakeSpice()
    spice.residual_seconds = 0.02

    with pytest.raises(
        audit.T01AuditError,
        match="exceeds 10 ms",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []


def test_nonfinite_conversion_is_rejected(setup_audit):
    spice = FakeSpice()
    spice.residual_seconds = math.nan

    with pytest.raises(
        audit.T01AuditError,
        match="Nonfinite time conversion",
    ):
        run_audit(setup_audit, spice)

    assert spice.loaded == []


def test_unapproved_provenance_is_rejected(setup_audit):
    setup_audit["report"]["scientific_processing_approved"] = True

    with pytest.raises(
        audit.T01AuditError,
        match="Unexpected provenance state",
    ):
        run_audit(setup_audit)
