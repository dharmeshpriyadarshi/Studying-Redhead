"""Offline SPK binary coverage regression tests."""

import hashlib

import pytest

from src.pipeline import mro_spice_binary_coverage as coverage


class FakeSpice:
    """Synthetic SPK metadata returned through SPICE-like methods."""

    def __init__(self):
        self.objects = [-74, 499]
        self.windows = {
            -74: [(100.0, 200.0), (250.0, 300.0)],
            499: [(50.0, 400.0)],
        }
        self.inspected = []

    def spkobj(self, path):
        self.inspected.append(path)
        return self.objects

    def spkcov(self, path, object_id):
        return self.windows[object_id]

    def wncard(self, window):
        return len(window)

    def wnfetd(self, window, index):
        return window[index]


@pytest.fixture
def synthetic_spk(tmp_path):

    # This is test data, not a valid physical SPK.
    # FakeSpice supplies the synthetic coverage metadata.
    data = b"DAF/SPK synthetic test data"

    path = tmp_path / "synthetic.bsp"
    path.write_bytes(data)

    return {
        "path": path,
        "bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
    }


def inspect(sample, spice=None):

    return coverage.inspect_spk(
        sample["path"],
        expected_bytes=sample["bytes"],
        expected_sha256=sample["sha256"],
        spice_api=spice or FakeSpice(),
    )


def test_identifies_objects_and_coverage(synthetic_spk):

    report = inspect(synthetic_spk)

    assert report["object_count"] == 2

    assert [
        entry["object_id"]
        for entry in report["objects"]
    ] == [-74, 499]

    spacecraft = report["objects"][0]

    assert spacecraft["interval_count"] == 2
    assert spacecraft["gap_count"] == 1

    assert spacecraft["intervals"] == [
        {
            "start_et_tdb": 100.0,
            "end_et_tdb": 200.0,
        },
        {
            "start_et_tdb": 250.0,
            "end_et_tdb": 300.0,
        },
    ]

    assert spacecraft["gaps"] == [{
        "start_et_tdb": 200.0,
        "end_et_tdb": 250.0,
        "duration_seconds": 50.0,
    }]

    assert report["time_system"] == (
        "TDB seconds past J2000"
    )

    assert report["scientific_processing_approved"] is False
    assert report["ctx_observation_coverage_assessed"] is False
    assert report["independent_nasa_checksum_verified"] is False


def test_missing_spk_is_rejected(tmp_path):

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="missing",
    ):
        coverage.inspect_spk(
            tmp_path / "missing.bsp",
            expected_bytes=5,
            expected_sha256="0" * 64,
            spice_api=FakeSpice(),
        )


def test_wrong_byte_count_is_rejected(synthetic_spk):

    synthetic_spk["bytes"] += 1

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="byte count",
    ):
        inspect(synthetic_spk)


def test_modified_spk_is_rejected(synthetic_spk):

    original = synthetic_spk["path"].read_bytes()

    synthetic_spk["path"].write_bytes(
        b"X" + original[1:]
    )

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="SHA-256",
    ):
        inspect(synthetic_spk)


def test_invalid_fingerprint_is_rejected(synthetic_spk):

    synthetic_spk["sha256"] = "not-a-hash"

    with pytest.raises(
        ValueError,
        match="SHA-256",
    ):
        inspect(synthetic_spk)


def test_reversed_interval_is_rejected(synthetic_spk):

    spice = FakeSpice()

    spice.windows[-74] = [
        (200.0, 100.0)
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="Reversed",
    ):
        inspect(synthetic_spk, spice)


def test_overlapping_intervals_are_rejected(
    synthetic_spk
):

    spice = FakeSpice()

    spice.windows[-74] = [
        (100.0, 200.0),
        (150.0, 250.0),
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="not disjoint",
    ):
        inspect(synthetic_spk, spice)


def test_nonfinite_interval_is_rejected(
    synthetic_spk
):

    spice = FakeSpice()

    spice.windows[-74] = [
        (float("nan"), 200.0)
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="Nonfinite",
    ):
        inspect(synthetic_spk, spice)


def test_empty_object_inventory_is_not_certified(
    synthetic_spk
):

    spice = FakeSpice()
    spice.objects = []

    report = inspect(synthetic_spk, spice)

    assert report["object_count"] == 0
    assert report["objects"] == []
    assert report["scientific_processing_approved"] is False
