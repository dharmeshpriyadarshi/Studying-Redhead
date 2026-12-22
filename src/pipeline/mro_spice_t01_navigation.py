"""Reproducible MRO T01 navigation coverage audit.

Authentic SPK trajectory and reconstructed CK coverage.
Does not reconstruct geometry or certify scientific accuracy.
"""

import json
import math
from pathlib import Path

from src.pipeline import mro_spice_provenance as provenance
from src.pipeline import mro_spice_t01_audit as predicted
from src.pipeline.mro_spice_binary_coverage import inspect_spk
from src.pipeline.mro_spice_observation_coverage import (
    assess_observation_ticks,
)

ROOT = Path(__file__).resolve().parents[2] / "artifacts"

SPK_NAME = "mro_psp1.bsp"
SPK_BYTES = 197176320
SPK_SHA256 = (
    "50f32de03a2fd4acdcb0adf8e76d9e3"
    "faacbb9bf3411452bf14c08b7f5918c86"
)

CK_NAME = "mro_sc_psp_061003_061009.bc"
CK_BYTES = 219461632
CK_SHA256 = (
    "c2462cdd8d80dd6d346252afcc957253"
    "08b601268c7a62da17fb7f236d176efd"
)

SPK_ID = -74
CK_ID = -74000


class NavigationAuditError(RuntimeError):
    """Navigation provenance or coverage verification failed."""


def _et_coverage(start, end, intervals):
    """Assess containment in validated SPK ET intervals."""

    if not (
        math.isfinite(start)
        and math.isfinite(end)
        and start < end
    ):
        raise NavigationAuditError("Invalid T01 ephemeris times")

    containing = None

    for index, item in enumerate(intervals):
        left = item["start_et_tdb"]
        right = item["end_et_tdb"]

        if left <= start and end <= right:
            containing = index
            break

    return {
        "time_system": "TDB seconds past J2000",
        "interval_count": len(intervals),
        "full_interval_covered": containing is not None,
        "containing_interval_index": containing,
        "scientific_processing_approved": False,
    }


def _ck_window(
    spice_api,
    filename,
    start,
    end,
    *,
    level,
    needav,
    window_factory,
):
    """Inspect one authentic CK coverage configuration."""

    window = spice_api.ckcov(
        filename,
        CK_ID,
        needav,
        level,
        0.0,
        "SCLK",
        window_factory(20000),
    )

    intervals = [
        tuple(
            map(float, spice_api.wnfetd(window, index))
        )
        for index in range(int(spice_api.wncard(window)))
    ]

    assessment = assess_observation_ticks(
        start,
        end,
        intervals,
    )

    return {
        "level": level,
        "angular_velocity_required": needav,
        "interval_count": len(intervals),
        "internal_gap_count": max(0, len(intervals) - 1),
        "intervals": [
            {
                "start_sclk_ticks": left,
                "end_sclk_ticks": right,
            }
            for left, right in intervals
        ],
        "coverage": assessment,
    }


def audit_navigation(
    root=ROOT,
    *,
    spice_api=None,
    window_factory=None,
):
    """Verify authentic T01 SPK and reconstructed CK coverage."""

    root = Path(root)

    if spice_api is None:
        import spiceypy as spice_api

    if window_factory is None:
        from spiceypy.utils.support_types import SPICEDOUBLE_CELL
        window_factory = SPICEDOUBLE_CELL

    if spice_api.ktotal("ALL") != 0:
        raise NavigationAuditError(
            "SPICE kernel pool must initially be empty"
        )

    # Reuse the existing permanent predicted-CK audit.
    t01 = predicted.audit_t01(
        root,
        spice_api=spice_api,
        window_factory=window_factory,
    )

    if (
        t01["scientific_processing_approved"] is not False
        or t01["coverage"]["full_interval_covered"] is not True
        or t01["ck_object_id"] != CK_ID
        or t01["sclk_id"] != SPK_ID
    ):
        raise NavigationAuditError(
            "Predicted CK prerequisite was not verified"
        )

    report = provenance.build_report(root)

    matches = [
        item
        for item in report["observations"]
        if item["product_id"] == t01["product_id"]
    ]

    if len(matches) != 1:
        raise NavigationAuditError(
            "Expected one audited T01 observation"
        )

    observation = matches[0]

    spk_candidate = observation["trajectory_candidate"]
    ck_candidate = observation["orientation_primary_candidate"]

    if (
        observation["ctx_label_sha256"]
        != t01["ctx_label_sha256"]
        or observation["meta_kernel"] != t01["meta_kernel"]
        or spk_candidate["filename"] != SPK_NAME
        or ck_candidate["filename"] != CK_NAME
        or spk_candidate[
            "declared_time_window_contains_observation"
        ] is not True
        or ck_candidate[
            "declared_time_window_contains_observation"
        ] is not True
        or observation["scientific_processing_approved"] is not False
    ):
        raise NavigationAuditError(
            "Unexpected SPK or reconstructed CK provenance"
        )

    kernel_root = root / "mro_spice" / "kernels"
    spk_path = kernel_root / "spk" / SPK_NAME
    ck_path = kernel_root / "ck" / CK_NAME

    # Verify CK fingerprint independently before inspection.
    ck_digest = predicted.verify_kernel(
        ck_path,
        CK_BYTES,
        CK_SHA256,
    )

    # The existing SPK inspector verifies its full fingerprint.
    spk_report = inspect_spk(
        spk_path,
        expected_bytes=SPK_BYTES,
        expected_sha256=SPK_SHA256,
        spice_api=spice_api,
    )

    if (
        spk_report["inspection_kind"] != "spk_binary_coverage"
        or spk_report["sha256"] != SPK_SHA256
        or spk_report["object_count"] != 1
        or spk_report["objects"][0]["object_id"] != SPK_ID
    ):
        raise NavigationAuditError(
            "Unexpected authentic SPK object inventory"
        )

    et_start = t01["epochs"]["start"]["et_tdb_seconds"]
    et_end = t01["epochs"]["end"]["et_tdb_seconds"]

    spk_coverage = _et_coverage(
        et_start,
        et_end,
        spk_report["objects"][0]["intervals"],
    )

    ck_filename = str(ck_path.resolve())

    objects = sorted(
        int(value)
        for value in spice_api.ckobj(ck_filename)
    )

    if objects != [CK_ID]:
        raise NavigationAuditError(
            "Unexpected reconstructed CK object inventory"
        )

    tick_start = t01["epochs"]["start"][
        "encoded_sclk_ticks"
    ]
    tick_end = t01["epochs"]["end"][
        "encoded_sclk_ticks"
    ]

    ck_coverage = {}

    for needav in (False, True):
        for level in ("SEGMENT", "INTERVAL"):
            key = f"{level.lower()}_needav_{str(needav).lower()}"

            ck_coverage[key] = _ck_window(
                spice_api,
                ck_filename,
                tick_start,
                tick_end,
                level=level,
                needav=needav,
                window_factory=window_factory,
            )

    reconstructed = ck_coverage[
        "interval_needav_true"
    ]["coverage"]["full_interval_covered"]

    if spice_api.ktotal("ALL") != 0:
        raise NavigationAuditError(
            "SPICE kernel pool was not restored"
        )

    return {
        "audit_kind": "mro_t01_navigation_coverage",
        "product_id": t01["product_id"],
        "ctx_label_sha256": t01["ctx_label_sha256"],
        "spk": {
            "filename": SPK_NAME,
            "bytes": SPK_BYTES,
            "sha256": SPK_SHA256,
            "object_id": SPK_ID,
            "coverage": spk_coverage,
        },
        "reconstructed_ck": {
            "filename": CK_NAME,
            "bytes": CK_BYTES,
            "sha256": ck_digest,
            "object_id": CK_ID,
            "classification": "reconstructed_candidate",
            "coverage": ck_coverage,
        },
        "predicted_ck_t01_coverage_verified": True,
        "spk_t01_coverage_verified": (
            spk_coverage["full_interval_covered"]
        ),
        "reconstructed_ck_t01_coverage_verified": (
            reconstructed
        ),
        "independent_nasa_checksums_verified": False,
        "trajectory_accuracy_verified": False,
        "spacecraft_attitude_accuracy_verified": False,
        "camera_geometry_reconstructed": False,
        "scientific_processing_approved": False,
    }


def main():
    print(json.dumps(audit_navigation(), indent=2))


if __name__ == "__main__":
    main()
