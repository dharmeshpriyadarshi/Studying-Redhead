"""Conservative, offline screening of NASA CTX observation quality."""

import json
from pathlib import Path

from src.pipeline import ctx_pds3_label_audit as labels


OUTPUT = Path("artifacts/ctx_ode/ctx_observation_screen.json")

SAFETY_FLAGS = (
    "image_georegistration_verified",
    "ctx_mola_alignment_verified",
    "scientific_processing_approved",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def screen_report(report):
    """Screen a validated PDS3 report without approving imagery."""

    require(isinstance(report, dict), "Invalid source report.")

    require(
        report.get("audit_kind") == "ctx_pds3_label_provenance",
        "Unexpected source audit kind.",
    )

    require(
        report.get("label_metadata_integrity_passed") is True,
        "Label metadata integrity has not passed.",
    )

    expected = labels.EXPECTED

    require(
        report.get("products_checked") == len(expected),
        "Unexpected product count.",
    )

    for flag in SAFETY_FLAGS:
        require(
            report.get(flag) is False,
            f"Unsafe source approval state: {flag}",
        )

    products = report.get("products")

    require(
        isinstance(products, list)
        and len(products) == len(expected)
        and all(isinstance(p, dict) for p in products),
        "Invalid product inventory.",
    )

    identifiers = [p.get("product_id") for p in products]

    require(
        all(isinstance(i, str) for i in identifiers),
        "Invalid product identifier.",
    )

    require(
        len(set(identifiers)) == len(identifiers)
        and set(identifiers) == set(expected),
        "Missing, duplicate, or unexpected CTX products.",
    )

    reported_warnings = report.get("quality_warning_products")

    require(
        isinstance(reported_warnings, list)
        and all(isinstance(i, str) for i in reported_warnings)
        and len(reported_warnings) == len(set(reported_warnings)),
        "Invalid quality warning inventory.",
    )

    screened = []
    holds = []
    candidates = []

    for product in sorted(
        products, key=lambda item: item["product_id"]
    ):
        identifier = product["product_id"]
        pinned = expected[identifier]

        require(
            product.get("label_sha256") == pinned["sha256"],
            f"Pinned label hash mismatch: {identifier}",
        )

        for flag in SAFETY_FLAGS:
            require(
                product.get(flag) is False,
                f"Unsafe product approval state: {identifier}",
            )

        quality = product.get("data_quality_desc")

        require(
            quality in {"OK", "ERROR"},
            f"Unsupported archived quality flag: {identifier}",
        )

        require(
            quality == pinned["quality"],
            f"Pinned quality flag mismatch: {identifier}",
        )

        needs_review = quality == "ERROR"

        require(
            product.get("quality_review_required")
            is needs_review,
            f"Inconsistent quality review flag: {identifier}",
        )

        if needs_review:
            disposition = "hold_for_quality_review"
            next_action = (
                "Investigate missing fragments, image gaps, "
                "and archived quality documentation."
            )
            holds.append(identifier)
        else:
            disposition = "candidate_for_geometry_review"
            next_action = (
                "Review IMG integrity, camera geometry, "
                "SPICE provenance, and coordinate compatibility."
            )
            candidates.append(identifier)

        screened.append({
            "product_id": identifier,
            "archived_data_quality": quality,
            "screening_disposition": disposition,
            "quality_review_required": needs_review,
            "recommended_next_action": next_action,
            "image_pixel_integrity_verified": False,
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "ready_for_scientific_processing": False,
            "scientific_processing_approved": False,
        })

    require(
        set(reported_warnings) == set(holds),
        "Reported quality warnings disagree with product labels.",
    )

    require(
        report.get("all_products_data_quality_ok")
        is (len(holds) == 0),
        "Global quality summary disagrees with product labels.",
    )

    return {
        "audit_kind": "ctx_observation_quality_screen",
        "source_audit_kind": "ctx_pds3_label_provenance",
        "screening_policy_version": 1,
        "products_checked": len(screened),
        "metadata_integrity_source_passed": True,
        "quality_hold_product_ids": holds,
        "geometry_review_candidate_ids": candidates,
        "quality_screening_complete": True,
        "image_pixel_integrity_verified": False,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": screened,
    }


def main():
    # Revalidate archived label fingerprints and discovery provenance.
    source_report = labels.build_report()

    report = screen_report(source_report)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    temporary = OUTPUT.with_suffix(".json.tmp")

    temporary.write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )

    temporary.replace(OUTPUT)

    print(json.dumps({
        "products_checked": report["products_checked"],
        "quality_hold_product_ids":
            report["quality_hold_product_ids"],
        "geometry_review_candidate_ids":
            report["geometry_review_candidate_ids"],
        "scientific_processing_approved": False,
    }, indent=2))


if __name__ == "__main__":
    main()
