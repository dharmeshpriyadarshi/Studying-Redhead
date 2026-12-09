"""Reconcile CTX label, footprint, and quality screening evidence.

Offline metadata consistency only. No image registration is inferred.
"""

import json
import math
from itertools import combinations
from pathlib import Path

from src.pipeline import ctx_footprint_audit as footprints
from src.pipeline import ctx_observation_screen as screening
from src.pipeline import ctx_pds3_label_audit as labels


ROOT = Path("artifacts/ctx_ode")
OUTPUT_NAME = "ctx_cross_audit.json"

SAFETY_FLAGS = (
    "image_georegistration_verified",
    "ctx_mola_alignment_verified",
    "scientific_processing_approved",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def inventory(report, source):
    require(
        isinstance(report, dict),
        f"Invalid {source} report.",
    )

    products = report.get("products")

    require(
        isinstance(products, list)
        and len(products) == len(labels.EXPECTED),
        f"Invalid {source} product count.",
    )

    indexed = {}

    for product in products:
        require(
            isinstance(product, dict),
            f"Invalid {source} product entry.",
        )

        identifier = product.get("product_id")

        require(
            isinstance(identifier, str)
            and identifier in labels.EXPECTED,
            f"Unexpected {source} product identifier.",
        )

        require(
            identifier not in indexed,
            f"Duplicate {source} product identifier.",
        )

        indexed[identifier] = product

    require(
        set(indexed) == set(labels.EXPECTED),
        f"Missing {source} product.",
    )

    return indexed


def verify_pairs(report):
    """Check inventory consistency, not independent geometry."""

    pairs = report.get("pairs")

    require(
        isinstance(pairs, list),
        "Missing footprint pair inventory.",
    )

    identifiers = sorted(labels.EXPECTED)

    expected_pairs = set(
        combinations(identifiers, 2)
    )

    require(
        len(pairs) == len(expected_pairs),
        "Incorrect footprint pair count.",
    )

    observed = set()
    overlaps = 0

    for pair in pairs:
        require(
            isinstance(pair, dict),
            "Invalid footprint pair entry.",
        )

        first = pair.get("first")
        second = pair.get("second")

        require(
            isinstance(first, str)
            and isinstance(second, str)
            and first != second,
            "Invalid footprint pair identifiers.",
        )

        key = tuple(sorted((first, second)))

        require(
            key in expected_pairs
            and key not in observed,
            "Unexpected or duplicate footprint pair.",
        )

        observed.add(key)

        area = pair.get("planar_overlap_square_degrees")

        require(
            isinstance(area, (int, float))
            and not isinstance(area, bool)
            and math.isfinite(area)
            and area >= 0,
            "Invalid footprint overlap measurement.",
        )

        if area > 0:
            overlaps += 1

    require(
        observed == expected_pairs,
        "Incomplete footprint pair inventory.",
    )

    return len(pairs), overlaps


def reconcile_reports(label_report, footprint_report, screen_report):
    """Fail closed on contradictory archived metadata."""

    require(
        label_report.get("audit_kind")
        == "ctx_pds3_label_provenance",
        "Unexpected label audit kind.",
    )

    require(
        footprint_report.get("audit_kind")
        == "ctx_footprint_integrity",
        "Unexpected footprint audit kind.",
    )

    require(
        screen_report.get("audit_kind")
        == "ctx_observation_quality_screen",
        "Unexpected screening audit kind.",
    )

    require(
        screen_report.get("source_audit_kind")
        == label_report["audit_kind"],
        "Screening source mismatch.",
    )

    require(
        label_report.get("label_metadata_integrity_passed")
        is True,
        "Label integrity not verified.",
    )

    require(
        footprint_report.get("ode_polygon_integrity_passed")
        is True,
        "Footprint integrity not verified.",
    )

    require(
        screen_report.get("quality_screening_complete")
        is True
        and screen_report.get("metadata_integrity_source_passed")
        is True,
        "Quality screening incomplete.",
    )

    require(
        footprint_report.get(
            "footprint_derivation_method_verified"
        ) is False,
        "Unexpected footprint derivation approval.",
    )

    for source, report in (
        ("label", label_report),
        ("footprint", footprint_report),
        ("screening", screen_report),
    ):
        for flag in SAFETY_FLAGS:
            require(
                report.get(flag) is False,
                f"Unsafe {source} approval state: {flag}",
            )

    require(
        screen_report.get("image_pixel_integrity_verified")
        is False,
        "Unexpected pixel integrity approval.",
    )

    labels_by_id = inventory(label_report, "label")
    footprints_by_id = inventory(
        footprint_report, "footprint"
    )
    screens_by_id = inventory(screen_report, "screening")

    pair_count, overlapping_pairs = verify_pairs(
        footprint_report
    )

    results = []
    holds = []
    candidates = []

    for identifier in sorted(labels.EXPECTED):
        pinned = labels.EXPECTED[identifier]

        label = labels_by_id[identifier]
        footprint = footprints_by_id[identifier]
        screened = screens_by_id[identifier]

        require(
            label.get("volume_id")
            == footprint.get("volume_id")
            == pinned["volume"],
            f"Volume disagreement: {identifier}",
        )

        require(
            label.get("label_sha256") == pinned["sha256"],
            f"Label identity disagreement: {identifier}",
        )

        quality = label.get("data_quality_desc")

        require(
            quality == pinned["quality"]
            and screened.get("archived_data_quality") == quality,
            f"Quality disagreement: {identifier}",
        )

        hold = quality == "ERROR"

        require(
            label.get("quality_review_required") is hold
            and screened.get("quality_review_required") is hold,
            f"Review flag disagreement: {identifier}",
        )

        disposition = (
            "hold_for_quality_review"
            if hold
            else "candidate_for_geometry_review"
        )

        require(
            screened.get("screening_disposition") == disposition,
            f"Screening disposition disagreement: {identifier}",
        )

        for flag in (
            "polygon_valid",
            "variant_geometries_equal",
            "centre_inside_polygon",
            "intersects_search_window",
        ):
            require(
                footprint.get(flag) is True,
                f"Footprint evidence incomplete: {identifier}: {flag}",
            )

        for flag in SAFETY_FLAGS + (
            "image_pixel_integrity_verified",
            "ready_for_scientific_processing",
        ):
            require(
                screened.get(flag) is False,
                f"Unsafe product state: {identifier}: {flag}",
            )

        if hold:
            holds.append(identifier)
        else:
            candidates.append(identifier)

        results.append({
            "product_id": identifier,
            "volume_id": pinned["volume"],
            "archived_data_quality": quality,
            "screening_disposition": disposition,
            "ode_footprint_metadata_valid": True,
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "ready_for_scientific_processing": False,
            "scientific_processing_approved": False,
        })

    require(
        label_report.get("products_checked") == len(results),
        "Label product count disagreement.",
    )

    require(
        screen_report.get("products_checked") == len(results),
        "Screening product count disagreement.",
    )

    require(
        label_report.get("quality_warning_products") == holds
        and screen_report.get("quality_hold_product_ids") == holds,
        "Quality hold inventory disagreement.",
    )

    require(
        screen_report.get("geometry_review_candidate_ids")
        == candidates,
        "Geometry candidate inventory disagreement.",
    )

    require(
        label_report.get("all_products_data_quality_ok")
        is (len(holds) == 0),
        "Global quality summary disagreement.",
    )

    return {
        "audit_kind": "ctx_cross_audit_consistency",
        "products_checked": len(results),
        "footprint_pairs_checked": pair_count,
        "overlapping_footprint_pairs": overlapping_pairs,
        "cross_audit_integrity_passed": True,
        "quality_hold_product_ids": holds,
        "geometry_review_candidate_ids": candidates,
        "footprint_derivation_method_verified": False,
        "image_pixel_integrity_verified": False,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": results,
    }


def build_report(root=ROOT):
    """Revalidate local sources instead of trusting cached reports."""

    root = Path(root)

    label_report = labels.build_report(root)

    footprint_report = footprints.audit_saved_footprints(root)

    screen_report = screening.screen_report(label_report)

    return reconcile_reports(
        label_report,
        footprint_report,
        screen_report,
    )


def main():
    report = build_report()

    output = ROOT / OUTPUT_NAME
    temporary = ROOT / (OUTPUT_NAME + ".tmp")

    temporary.write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )

    temporary.replace(output)

    print(json.dumps({
        "products_checked": report["products_checked"],
        "footprint_pairs_checked":
            report["footprint_pairs_checked"],
        "quality_hold_product_ids":
            report["quality_hold_product_ids"],
        "geometry_review_candidate_ids":
            report["geometry_review_candidate_ids"],
        "cross_audit_integrity_passed":
            report["cross_audit_integrity_passed"],
        "scientific_processing_approved": False,
    }, indent=2))


if __name__ == "__main__":
    main()
