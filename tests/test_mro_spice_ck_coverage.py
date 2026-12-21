"""Offline CK binary coverage regression tests."""

import hashlib

import pytest

from src.pipeline import mro_spice_binary_coverage as coverage


class FakeSpice:
    """Synthetic CK inventory and coverage windows."""

    def __init__(self):

        self.objects = [-74000, -74001]

        self.windows = {
            ("SEGMENT", -74000): [
                (100.0, 400.0),
            ],
            ("INTERVAL", -74000): [
                (100.0, 180.0),
                (240.0, 400.0),
            ],
            ("SEGMENT", -74001): [
                (50.0, 300.0),
            ],
            ("INTERVAL", -74001): [
                (50.0, 300.0),
            ],
        }

        self.calls = []

    def ckobj(self, path):
        self.calls.append(("ckobj", path))
        return self.objects

    def ckcov(
        self,
        path,
        object_id,
        needav,
        level,
        tol,
        timsys,
    ):
        self.calls.append((
            "ckcov",
            object_id,
            needav,
            level,
            tol,
            timsys,
        ))

        return self.windows[(level, object_id)]

    def wncard(self, window):
        return len(window)

    def wnfetd(self, window, index):
        return window[index]


@pytest.fixture
def synthetic_ck(tmp_path):

    # Synthetic bytes only, NOT an authentic SPICE CK.
    # FakeSpice supplies the simulated object inventory.
    data = b"DAF/CK  synthetic regression fixture"

    path = tmp_path / "synthetic.bc"
    path.write_bytes(data)

    return {
        "path": path,
        "bytes": len(data),
        "sha256": hashlib.sha256(data).hexdigest(),
    }


def inspect(sample, spice=None):

    return coverage.inspect_ck(
        sample["path"],
        expected_bytes=sample["bytes"],
        expected_sha256=sample["sha256"],
        spice_api=spice if spice is not None else FakeSpice(),
    )


def test_identifies_ck_objects_and_both_coverage_levels(
    synthetic_ck
):
    spice = FakeSpice()

    report = inspect(synthetic_ck, spice)

    assert report["object_count"] == 2

    assert [
        item["object_id"]
        for item in report["objects"]
    ] == [-74001, -74000]

    spacecraft = report["objects"][1]

    assert spacecraft["segment_coverage"]["interval_count"] == 1
    assert spacecraft["segment_coverage"]["gap_count"] == 0

    interpolation = spacecraft["interpolation_coverage"]

    assert interpolation["interval_count"] == 2
    assert interpolation["gap_count"] == 1

    assert interpolation["gaps"] == [{
        "start_sclk_ticks": 180.0,
        "end_sclk_ticks": 240.0,
        "width_ticks": 60.0,
    }]

    assert report["time_system"] == "encoded SCLK ticks"
    assert report["coverage_tolerance_ticks"] == 0.0

    assert report["scientific_processing_approved"] is False
    assert report["sclk_to_et_conversion_verified"] is False
    assert report["ctx_observation_coverage_assessed"] is False

    calls = [
        item for item in spice.calls
        if item[0] == "ckcov"
    ]

    assert len(calls) == 4

    assert {
        item[3] for item in calls
    } == {"SEGMENT", "INTERVAL"}

    assert all(
        item[2] is False
        and item[4] == 0.0
        and item[5] == "SCLK"
        for item in calls
    )


def test_missing_ck_is_rejected(tmp_path):

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="missing",
    ):
        coverage.inspect_ck(
            tmp_path / "missing.bc",
            expected_bytes=5,
            expected_sha256="0" * 64,
            spice_api=FakeSpice(),
        )


def test_wrong_ck_extension_is_rejected(
    synthetic_ck
):
    renamed = synthetic_ck["path"].with_suffix(".bsp")

    synthetic_ck["path"].rename(renamed)
    synthetic_ck["path"] = renamed

    with pytest.raises(
        coverage.BinaryCoverageError,
        match=r"\.bc",
    ):
        inspect(synthetic_ck)


def test_wrong_byte_count_is_rejected(
    synthetic_ck
):
    synthetic_ck["bytes"] += 1

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="byte count",
    ):
        inspect(synthetic_ck)


def test_modified_ck_is_rejected(
    synthetic_ck
):
    original = synthetic_ck["path"].read_bytes()

    synthetic_ck["path"].write_bytes(
        b"X" + original[1:]
    )

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="SHA-256",
    ):
        inspect(synthetic_ck)


def test_invalid_fingerprint_is_rejected(
    synthetic_ck
):
    synthetic_ck["sha256"] = "invalid"

    with pytest.raises(
        ValueError,
        match="SHA-256",
    ):
        inspect(synthetic_ck)


def test_reversed_interval_is_rejected(
    synthetic_ck
):
    spice = FakeSpice()

    spice.windows[("INTERVAL", -74000)] = [
        (200.0, 100.0),
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="Reversed",
    ):
        inspect(synthetic_ck, spice)


def test_overlapping_intervals_are_rejected(
    synthetic_ck
):
    spice = FakeSpice()

    spice.windows[("INTERVAL", -74000)] = [
        (100.0, 200.0),
        (150.0, 250.0),
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="not disjoint",
    ):
        inspect(synthetic_ck, spice)


def test_nonfinite_interval_is_rejected(
    synthetic_ck
):
    spice = FakeSpice()

    spice.windows[("SEGMENT", -74000)] = [
        (float("nan"), 200.0),
    ]

    with pytest.raises(
        coverage.BinaryCoverageError,
        match="Nonfinite",
    ):
        inspect(synthetic_ck, spice)


def test_empty_ck_inventory_is_not_certified(
    synthetic_ck
):
    spice = FakeSpice()
    spice.objects = []

    report = inspect(synthetic_ck, spice)

    assert report["object_count"] == 0
    assert report["objects"] == []
    assert report["scientific_processing_approved"] is False


def test_singleton_ck_interval_is_preserved(
    synthetic_ck
):
    spice = FakeSpice()

    spice.windows[("INTERVAL", -74000)] = [
        (150.0, 150.0),
    ]

    report = inspect(synthetic_ck, spice)

    intervals = report["objects"][1][
        "interpolation_coverage"
    ]["intervals"]

    assert intervals == [{
        "start_sclk_ticks": 150.0,
        "end_sclk_ticks": 150.0,
    }]
