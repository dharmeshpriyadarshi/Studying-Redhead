"""Offline MRO observation-coverage reconciliation tests.

The recorded T01 fixture is evidence from an earlier local
experiment, not independently authenticated NASA coverage.
"""

import math

import pytest

from src.pipeline import mro_spice_observation_coverage as audit


def test_recorded_t01_coverage_reconciles():

    # Recorded authentic-CSPICE result, 2026-12-21.
    start = 216170075025.06924
    end = 216170078468.78125

    intervals = [
        (
            215953231656.06912,
            216363573567.11282,
        ),
    ]

    result = audit.assess_observation_ticks(
        start,
        end,
        intervals,
    )

    assert result["full_interval_covered"] is True
    assert result["containing_interval_index"] == 0
    assert result["interval_count"] == 1

    assert result["margin_before_ticks"] == pytest.approx(
        216843369.00012207
    )

    assert result["margin_after_ticks"] == pytest.approx(
        193495098.3315735
    )

    assert result["time_system"] == "encoded SCLK ticks"
    assert result["scientific_processing_approved"] is False


def test_exact_coverage_boundaries_are_inclusive():

    result = audit.assess_observation_ticks(
        100.0,
        200.0,
        [(100.0, 200.0)],
    )

    assert result["full_interval_covered"] is True
    assert result["margin_before_ticks"] == 0.0
    assert result["margin_after_ticks"] == 0.0


@pytest.mark.parametrize(
    ("start", "end"),
    [
        (90.0, 130.0),
        (120.0, 210.0),
        (90.0, 210.0),
    ],
)
def test_partial_or_excess_coverage_is_not_full(
    start, end
):

    result = audit.assess_observation_ticks(
        start,
        end,
        [(100.0, 200.0)],
    )

    assert result["full_interval_covered"] is False
    assert result["containing_interval_index"] is None
    assert result["margin_before_ticks"] is None
    assert result["margin_after_ticks"] is None


def test_observation_spanning_internal_gap_is_rejected():

    result = audit.assess_observation_ticks(
        105.0,
        125.0,
        [
            (100.0, 110.0),
            (120.0, 130.0),
        ],
    )

    assert result["full_interval_covered"] is False
    assert result["interval_count"] == 2


def test_observation_inside_second_interval():

    result = audit.assess_observation_ticks(
        122.0,
        128.0,
        [
            (100.0, 110.0),
            (120.0, 130.0),
        ],
    )

    assert result["full_interval_covered"] is True
    assert result["containing_interval_index"] == 1


def test_empty_coverage_is_not_approved():

    result = audit.assess_observation_ticks(
        100.0,
        200.0,
        [],
    )

    assert result["full_interval_covered"] is False
    assert result["interval_count"] == 0
    assert result["scientific_processing_approved"] is False


@pytest.mark.parametrize(
    ("start", "end"),
    [
        (200.0, 100.0),
        (100.0, 100.0),
        (math.nan, 200.0),
        (100.0, math.inf),
    ],
)
def test_invalid_observation_intervals_are_rejected(
    start, end
):

    with pytest.raises(
        audit.CoverageAssessmentError
    ):
        audit.assess_observation_ticks(
            start,
            end,
            [(100.0, 200.0)],
        )


@pytest.mark.parametrize(
    "intervals",
    [
        [(200.0, 100.0)],
        [(100.0, 200.0), (150.0, 250.0)],
        [(300.0, 400.0), (100.0, 200.0)],
        [(100.0, 200.0), (200.0, 300.0)],
        [(100.0, math.nan)],
    ],
)
def test_malformed_coverage_windows_are_rejected(
    intervals
):

    with pytest.raises(
        audit.CoverageAssessmentError
    ):
        audit.assess_observation_ticks(
            110.0,
            120.0,
            intervals,
        )


def test_malformed_interval_pair_is_rejected():

    with pytest.raises(
        audit.CoverageAssessmentError
    ):
        audit.assess_observation_ticks(
            110.0,
            120.0,
            [(100.0,)],
        )


def test_boolean_time_value_is_rejected():

    with pytest.raises(
        audit.CoverageAssessmentError
    ):
        audit.assess_observation_ticks(
            True,
            120.0,
            [(100.0, 200.0)],
        )
