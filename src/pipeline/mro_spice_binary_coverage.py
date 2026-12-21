"""Read-only MRO SPICE binary coverage inspection.

Initial scope: SPK object identification and TDB coverage windows.

This module performs no network requests, kernel downloads,
geometry reconstruction, or scientific certification.
"""

import hashlib
import math
import re

from pathlib import Path


class BinaryCoverageError(RuntimeError):
    """Binary integrity or coverage validation failed."""


def _coverage_intervals(spice_api, window):
    """Extract and validate disjoint SPICE coverage intervals."""

    count = int(spice_api.wncard(window))

    if count < 0:
        raise BinaryCoverageError(
            "Invalid SPICE interval count"
        )

    intervals = []
    gaps = []
    previous_end = None

    for index in range(count):

        start, end = spice_api.wnfetd(window, index)

        start = float(start)
        end = float(end)

        if not (
            math.isfinite(start)
            and math.isfinite(end)
        ):
            raise BinaryCoverageError(
                "Nonfinite SPK coverage endpoint"
            )

        if start > end:
            raise BinaryCoverageError(
                "Reversed SPK coverage interval"
            )

        if previous_end is not None:

            if start <= previous_end:
                raise BinaryCoverageError(
                    "SPK coverage intervals are not disjoint"
                )

            gaps.append({
                "start_et_tdb": previous_end,
                "end_et_tdb": start,
                "duration_seconds": start - previous_end,
            })

        intervals.append({
            "start_et_tdb": start,
            "end_et_tdb": end,
        })

        previous_end = end

    return intervals, gaps


def inspect_spk(
    path,
    *,
    expected_bytes,
    expected_sha256,
    spice_api=None,
):
    """Inspect one SPK using an explicitly supplied local fingerprint.

    A matching caller-supplied fingerprint does not establish
    independent NASA checksum authentication.

    The SPK is inspected by filename without furnishing it
    into the process-global SPICE kernel pool.
    """

    kernel = Path(path)

    if not kernel.is_file():
        raise BinaryCoverageError(
            "SPK file is missing"
        )

    if kernel.suffix.lower() != ".bsp":
        raise BinaryCoverageError(
            "Expected a .bsp SPK file"
        )

    if (
        type(expected_bytes) is not int
        or expected_bytes <= 0
    ):
        raise ValueError(
            "Expected SPK size must be positive"
        )

    if not isinstance(expected_sha256, str):
        raise ValueError(
            "Expected SHA-256 must be hexadecimal"
        )

    if not re.fullmatch(
        r"[a-f0-9]{64}",
        expected_sha256,
    ):
        raise ValueError(
            "Expected SHA-256 must be lowercase hexadecimal"
        )

    actual_bytes = kernel.stat().st_size

    if actual_bytes != expected_bytes:
        raise BinaryCoverageError(
            "SPK byte count mismatch"
        )

    # Stream the digest calculation instead of loading
    # large spacecraft trajectory files into RAM.
    digest = hashlib.sha256()

    with kernel.open("rb") as handle:

        while True:

            chunk = handle.read(1024 * 1024)

            if not chunk:
                break

            digest.update(chunk)

    actual_sha256 = digest.hexdigest()

    if actual_sha256 != expected_sha256:
        raise BinaryCoverageError(
            "SPK SHA-256 fingerprint mismatch"
        )

    if kernel.stat().st_size != expected_bytes:
        raise BinaryCoverageError(
            "SPK size changed during inspection"
        )

    if spice_api is None:
        import spiceypy as spice_api

    kernel_path = str(kernel.resolve())

    # SPKOBJ identifies the objects actually present
    # in this binary file.
    object_ids = sorted(
        {
            int(object_id)
            for object_id in spice_api.spkobj(kernel_path)
        }
    )

    objects = []

    for object_id in object_ids:

        # SPKCOV returns ephemeris coverage in seconds
        # past J2000 TDB.
        window = spice_api.spkcov(
            kernel_path,
            object_id,
        )

        intervals, gaps = _coverage_intervals(
            spice_api,
            window,
        )

        objects.append({
            "object_id": object_id,
            "interval_count": len(intervals),
            "intervals": intervals,
            "gap_count": len(gaps),
            "gaps": gaps,
        })

    return {
        "inspection_kind": "spk_binary_coverage",
        "filename": kernel.name,
        "bytes": actual_bytes,
        "sha256": actual_sha256,
        "sha256_matches_supplied_fingerprint": True,
        "independent_nasa_checksum_verified": False,
        "time_system": "TDB seconds past J2000",
        "object_count": len(objects),
        "objects": objects,
        "ctx_observation_coverage_assessed": False,
        "ck_binary_coverage_verified": False,
        "camera_geometry_reconstructed": False,
        "scientific_processing_approved": False,
    }

def _ck_coverage_intervals(spice_api, window):
    """Validate a CK window expressed in encoded SCLK ticks."""

    count = int(spice_api.wncard(window))

    if count < 0:
        raise BinaryCoverageError(
            "Invalid CK interval count"
        )

    intervals = []
    gaps = []
    previous_end = None

    for index in range(count):

        start, end = spice_api.wnfetd(window, index)

        start = float(start)
        end = float(end)

        if not (
            math.isfinite(start)
            and math.isfinite(end)
        ):
            raise BinaryCoverageError(
                "Nonfinite CK coverage endpoint"
            )

        if start > end:
            raise BinaryCoverageError(
                "Reversed CK coverage interval"
            )

        if previous_end is not None:

            if start <= previous_end:
                raise BinaryCoverageError(
                    "CK coverage intervals are not disjoint"
                )

            gaps.append({
                "start_sclk_ticks": previous_end,
                "end_sclk_ticks": start,
                "width_ticks": start - previous_end,
            })

        intervals.append({
            "start_sclk_ticks": start,
            "end_sclk_ticks": end,
        })

        previous_end = end

    return {
        "interval_count": len(intervals),
        "intervals": intervals,
        "gap_count": len(gaps),
        "gaps": gaps,
    }


def inspect_ck(
    path,
    *,
    expected_bytes,
    expected_sha256,
    spice_api=None,
):
    """Inspect CK object IDs and both levels of SCLK coverage.

    Uses CKOBJ and CKCOV directly on the supplied file.

    CK data are not furnished into the process-global
    SPICE kernel pool.

    No SCLK-to-ET conversion is performed.

    A matching SHA-256 establishes agreement with the
    supplied fingerprint, not independent NASA authentication.
    """

    kernel = Path(path)

    if not kernel.is_file():
        raise BinaryCoverageError(
            "CK file is missing"
        )

    if kernel.suffix.lower() != ".bc":
        raise BinaryCoverageError(
            "Expected a .bc CK file"
        )

    if (
        type(expected_bytes) is not int
        or expected_bytes <= 0
    ):
        raise ValueError(
            "Expected CK size must be positive"
        )

    if (
        not isinstance(expected_sha256, str)
        or re.fullmatch(
            r"[a-f0-9]{64}",
            expected_sha256,
        ) is None
    ):
        raise ValueError(
            "Expected SHA-256 must be lowercase hexadecimal"
        )

    actual_bytes = kernel.stat().st_size

    if actual_bytes != expected_bytes:
        raise BinaryCoverageError(
            "CK byte count mismatch"
        )

    digest = hashlib.sha256()

    with kernel.open("rb") as handle:

        while True:

            chunk = handle.read(1024 * 1024)

            if not chunk:
                break

            digest.update(chunk)

    actual_sha256 = digest.hexdigest()

    if actual_sha256 != expected_sha256:
        raise BinaryCoverageError(
            "CK SHA-256 fingerprint mismatch"
        )

    if kernel.stat().st_size != expected_bytes:
        raise BinaryCoverageError(
            "CK size changed during inspection"
        )

    if spice_api is None:
        import spiceypy as spice_api

    kernel_path = str(kernel.resolve())

    object_ids = sorted({
        int(object_id)
        for object_id in spice_api.ckobj(kernel_path)
    })

    objects = []

    for object_id in object_ids:

        segment_window = spice_api.ckcov(
            kernel_path,
            object_id,
            False,
            "SEGMENT",
            0.0,
            "SCLK",
        )

        interval_window = spice_api.ckcov(
            kernel_path,
            object_id,
            False,
            "INTERVAL",
            0.0,
            "SCLK",
        )

        segment_coverage = _ck_coverage_intervals(
            spice_api,
            segment_window,
        )

        interpolation_coverage = _ck_coverage_intervals(
            spice_api,
            interval_window,
        )

        objects.append({
            "object_id": object_id,
            "segment_coverage": segment_coverage,
            "interpolation_coverage":
                interpolation_coverage,
        })

    return {
        "inspection_kind": "ck_binary_coverage",
        "filename": kernel.name,
        "bytes": actual_bytes,
        "sha256": actual_sha256,
        "sha256_matches_supplied_fingerprint": True,
        "independent_nasa_checksum_verified": False,
        "time_system": "encoded SCLK ticks",
        "coverage_tolerance_ticks": 0.0,
        "angular_velocity_required": False,
        "object_count": len(objects),
        "objects": objects,
        "sclk_to_et_conversion_verified": False,
        "ctx_observation_coverage_assessed": False,
        "spk_binary_coverage_verified": False,
        "camera_geometry_reconstructed": False,
        "scientific_processing_approved": False,
    }
