"""Offline MRO CK observation-coverage reconciliation.

All input times are encoded spacecraft-clock ticks.

This module does not load SPICE kernels, perform clock
conversions, access NASA services, or reconstruct geometry.

It assesses coverage only. It does not establish the
accuracy of spacecraft pointing.
"""

import math

from numbers import Real


class CoverageAssessmentError(ValueError):
    """Invalid observation time or coverage-window data."""


def _finite_tick(value, label):
    """Validate one numeric encoded-SCLK value."""

    if isinstance(value, bool) or not isinstance(
        value, Real
    ):
        raise CoverageAssessmentError(
            f"{label} must be a numeric SCLK value"
        )

    result = float(value)

    if not math.isfinite(result):
        raise CoverageAssessmentError(
            f"{label} must be finite"
        )

    return result


def assess_observation_ticks(
    start_ticks,
    end_ticks,
    coverage_intervals,
):
    """Assess containment in a CK interpolation window.

    Parameters
    ----------
    start_ticks, end_ticks:
        Encoded spacecraft-clock values obtained from an
        independently established clock conversion.

    coverage_intervals:
        Ordered, disjoint (start, end) pairs returned from
        a CK interpolation-coverage inspection.

    Returns
    -------
    dict:
        Coverage containment and margins expressed in
        encoded SCLK ticks.

    Notes
    -----
    This is a conservative single-interval containment test.

    A positive result indicates reported CK coverage,
    not validated attitude, camera geometry, or accuracy.
    """

    start = _finite_tick(
        start_ticks,
        "Observation start",
    )

    end = _finite_tick(
        end_ticks,
        "Observation end",
    )

    if start >= end:
        raise CoverageAssessmentError(
            "Observation end must follow start"
        )

    if not isinstance(
        coverage_intervals,
        (list, tuple),
    ):
        raise CoverageAssessmentError(
            "Coverage intervals must be a sequence"
        )

    normalized = []
    previous_end = None

    for index, pair in enumerate(coverage_intervals):

        if (
            not isinstance(pair, (tuple, list))
            or len(pair) != 2
        ):
            raise CoverageAssessmentError(
                f"Malformed coverage interval {index}"
            )

        left = _finite_tick(
            pair[0],
            f"Coverage {index} start",
        )

        right = _finite_tick(
            pair[1],
            f"Coverage {index} end",
        )

        if left > right:
            raise CoverageAssessmentError(
                "Reversed coverage interval"
            )

        if (
            previous_end is not None
            and left <= previous_end
        ):
            raise CoverageAssessmentError(
                "Coverage intervals overlap or are unordered"
            )

        normalized.append((left, right))
        previous_end = right

    containing_index = None
    before = None
    after = None

    for index, (left, right) in enumerate(normalized):

        if left <= start and end <= right:

            containing_index = index
            before = start - left
            after = right - end

            break

    return {
        "time_system": "encoded SCLK ticks",
        "observation_start_sclk_ticks": start,
        "observation_end_sclk_ticks": end,
        "interval_count": len(normalized),
        "full_interval_covered":
            containing_index is not None,
        "containing_interval_index": containing_index,
        "margin_before_ticks": before,
        "margin_after_ticks": after,
        "spacecraft_attitude_accuracy_verified": False,
        "camera_geometry_reconstructed": False,
        "scientific_processing_approved": False,
    }
