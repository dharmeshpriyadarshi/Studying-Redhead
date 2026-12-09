"""Offline tests for conservative CTX quality screening."""

from copy import deepcopy

import pytest

from src.pipeline import ctx_pds3_label_audit as labels
from src.pipeline import ctx_observation_screen as screen


P02 = "P02_001754_2021_XI_22N281W"
P03 = "P03_002176_2024_XI_22N283W"
T01 = "T01_000883_2006_XI_20N281W"


def valid_report():
    products = []

    for identifier, pinned in labels.EXPECTED.items():
        quality = pinned["quality"]

        products.append({
            "product_id": identifier,
            "label_sha256": pinned["sha256"],
            "data_quality_desc": quality,
            "quality_review_required": quality != "OK",
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        })

    return {
        "audit_kind": "ctx_pds3_label_provenance",
        "products_checked": len(products),
        "label_metadata_integrity_passed": True,
        "quality_warning_products": [P02],
        "all_products_data_quality_ok": False,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": products,
    }


def test_screening_preserves_quality_holds():
    result = screen.screen_report(valid_report())

    assert result["products_checked"] == 3
    assert result["quality_hold_product_ids"] == [P02]
    assert result["geometry_review_candidate_ids"] == [
        P03, T01
    ]

    decisions = {
        p["product_id"]: p
        for p in result["products"]
    }

    assert decisions[P02]["screening_disposition"] == (
        "hold_for_quality_review"
    )

    for identifier in (P03, T01):
        assert decisions[identifier]["screening_disposition"] == (
            "candidate_for_geometry_review"
        )

    for product in result["products"]:
        assert product["ready_for_scientific_processing"] is False
        assert product["scientific_processing_approved"] is False
        assert product["image_pixel_integrity_verified"] is False

    assert result["scientific_processing_approved"] is False


def test_rejects_wrong_source_audit():
    report = valid_report()
    report["audit_kind"] = "incorrect"

    with pytest.raises(ValueError, match="source audit kind"):
        screen.screen_report(report)


def test_rejects_failed_metadata_integrity():
    report = valid_report()
    report["label_metadata_integrity_passed"] = False

    with pytest.raises(ValueError, match="integrity"):
        screen.screen_report(report)


@pytest.mark.parametrize(
    "flag",
    [
        "scientific_processing_approved",
        "image_georegistration_verified",
        "ctx_mola_alignment_verified",
    ],
)
def test_rejects_unsafe_global_state(flag):
    report = valid_report()
    report[flag] = True

    with pytest.raises(ValueError, match="Unsafe source"):
        screen.screen_report(report)


def test_rejects_missing_product():
    report = valid_report()
    report["products"].pop()

    with pytest.raises(ValueError, match="inventory"):
        screen.screen_report(report)


def test_rejects_duplicate_product():
    report = valid_report()
    report["products"][1] = deepcopy(report["products"][0])

    with pytest.raises(ValueError, match="duplicate"):
        screen.screen_report(report)


def test_rejects_modified_label_hash():
    report = valid_report()
    report["products"][0]["label_sha256"] = "0" * 64

    with pytest.raises(ValueError, match="Pinned label hash"):
        screen.screen_report(report)


def test_rejects_unknown_quality():
    report = valid_report()
    report["products"][0]["data_quality_desc"] = "UNKNOWN"

    with pytest.raises(ValueError, match="Unsupported archived"):
        screen.screen_report(report)


def test_rejects_changed_pinned_quality():
    report = valid_report()
    report["products"][0]["data_quality_desc"] = "OK"

    with pytest.raises(ValueError, match="Pinned quality flag"):
        screen.screen_report(report)


def test_rejects_inconsistent_quality_review_flag():
    report = valid_report()
    report["products"][0]["quality_review_required"] = False

    with pytest.raises(ValueError, match="Inconsistent quality"):
        screen.screen_report(report)


def test_rejects_quality_warning_disagreement():
    report = valid_report()
    report["quality_warning_products"] = []

    with pytest.raises(ValueError, match="quality warnings"):
        screen.screen_report(report)


def test_rejects_misleading_global_ok_flag():
    report = valid_report()
    report["all_products_data_quality_ok"] = True

    with pytest.raises(ValueError, match="Global quality"):
        screen.screen_report(report)


def test_rejects_unsafe_individual_product():
    report = valid_report()
    report["products"][0]["scientific_processing_approved"] = True

    with pytest.raises(ValueError, match="Unsafe product"):
        screen.screen_report(report)
