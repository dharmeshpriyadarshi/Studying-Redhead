"""Synthetic consistency tests for CTX cross-audit evidence."""

from copy import deepcopy
from itertools import combinations

import pytest

from src.pipeline import ctx_cross_audit as cross
from src.pipeline import ctx_observation_screen as screen
from src.pipeline import ctx_pds3_label_audit as labels


P02 = "P02_001754_2021_XI_22N281W"


def reports():
    label_products = []
    footprint_products = []

    for identifier, pinned in labels.EXPECTED.items():
        quality = pinned["quality"]

        label_products.append({
            "product_id": identifier,
            "volume_id": pinned["volume"],
            "label_sha256": pinned["sha256"],
            "data_quality_desc": quality,
            "quality_review_required": quality == "ERROR",
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        })

        footprint_products.append({
            "product_id": identifier,
            "volume_id": pinned["volume"],
            "polygon_valid": True,
            "variant_geometries_equal": True,
            "centre_inside_polygon": True,
            "intersects_search_window": True,
        })

    label_report = {
        "audit_kind": "ctx_pds3_label_provenance",
        "products_checked": 3,
        "label_metadata_integrity_passed": True,
        "quality_warning_products": [P02],
        "all_products_data_quality_ok": False,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": label_products,
    }

    pair_records = [
        {
            "first": first,
            "second": second,
            "intersects": False,
            "planar_overlap_square_degrees": 0.0,
        }
        for first, second in combinations(
            sorted(labels.EXPECTED), 2
        )
    ]

    footprint_report = {
        "audit_kind": "ctx_footprint_integrity",
        "ode_polygon_integrity_passed": True,
        "footprint_derivation_method_verified": False,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": footprint_products,
        "pairs": pair_records,
    }

    screen_report = screen.screen_report(label_report)

    return label_report, footprint_report, screen_report


def evaluate(parts):
    return cross.reconcile_reports(*parts)


def test_valid_cross_audit():
    result = evaluate(reports())

    assert result["cross_audit_integrity_passed"] is True
    assert result["products_checked"] == 3
    assert result["footprint_pairs_checked"] == 3
    assert result["overlapping_footprint_pairs"] == 0
    assert result["quality_hold_product_ids"] == [P02]
    assert len(result["geometry_review_candidate_ids"]) == 2

    assert result["scientific_processing_approved"] is False
    assert result["image_georegistration_verified"] is False
    assert result["ctx_mola_alignment_verified"] is False

    for product in result["products"]:
        assert product["ready_for_scientific_processing"] is False


@pytest.mark.parametrize("source_index", [0, 1, 2])
def test_rejects_wrong_source_kind(source_index):
    parts = list(reports())
    parts[source_index]["audit_kind"] = "incorrect"

    with pytest.raises(ValueError, match="audit kind"):
        evaluate(parts)


@pytest.mark.parametrize("source_index", [0, 1, 2])
def test_rejects_unsafe_source_approval(source_index):
    parts = list(reports())
    parts[source_index]["scientific_processing_approved"] = True

    with pytest.raises(ValueError, match="Unsafe"):
        evaluate(parts)


@pytest.mark.parametrize("source_index", [0, 1, 2])
def test_rejects_missing_product(source_index):
    parts = list(reports())
    parts[source_index]["products"].pop()

    with pytest.raises(ValueError, match="product count"):
        evaluate(parts)


def test_rejects_duplicate_footprint():
    parts = list(reports())

    footprints = parts[1]["products"]
    footprints[1] = deepcopy(footprints[0])

    with pytest.raises(ValueError, match="Duplicate footprint"):
        evaluate(parts)


def test_rejects_volume_disagreement():
    parts = list(reports())
    parts[1]["products"][0]["volume_id"] = "MROX_WRONG"

    with pytest.raises(ValueError, match="Volume disagreement"):
        evaluate(parts)


def test_rejects_quality_disagreement():
    parts = list(reports())
    parts[2]["products"][0]["archived_data_quality"] = "OK"

    with pytest.raises(ValueError, match="Quality disagreement"):
        evaluate(parts)


def test_rejects_screening_disposition_disagreement():
    parts = list(reports())

    parts[2]["products"][0]["screening_disposition"] = (
        "candidate_for_geometry_review"
    )

    with pytest.raises(
        ValueError, match="Screening disposition disagreement"
    ):
        evaluate(parts)


def test_rejects_incomplete_footprint_evidence():
    parts = list(reports())
    parts[1]["products"][0]["centre_inside_polygon"] = False

    with pytest.raises(ValueError, match="Footprint evidence"):
        evaluate(parts)


def test_rejects_unsafe_product_readiness():
    parts = list(reports())
    parts[2]["products"][0]["ready_for_scientific_processing"] = True

    with pytest.raises(ValueError, match="Unsafe product state"):
        evaluate(parts)


def test_rejects_incorrect_quality_hold_inventory():
    parts = list(reports())
    parts[2]["quality_hold_product_ids"] = []

    with pytest.raises(ValueError, match="Quality hold inventory"):
        evaluate(parts)


def test_rejects_incorrect_footprint_pair_count():
    parts = list(reports())
    parts[1]["pairs"].pop()

    with pytest.raises(ValueError, match="pair count"):
        evaluate(parts)


def test_rejects_duplicate_footprint_pair():
    parts = list(reports())
    parts[1]["pairs"][1] = deepcopy(parts[1]["pairs"][0])

    with pytest.raises(ValueError, match="duplicate footprint pair"):
        evaluate(parts)


@pytest.mark.parametrize(
    "invalid_area", [-1.0, float("nan"), True]
)
def test_rejects_invalid_overlap_value(invalid_area):
    parts = list(reports())
    parts[1]["pairs"][0]["planar_overlap_square_degrees"] = (
        invalid_area
    )

    with pytest.raises(ValueError, match="overlap measurement"):
        evaluate(parts)


def test_build_report_uses_offline_auditors(tmp_path, monkeypatch):
    from src.pipeline import ctx_footprint_audit as footprints

    parts = reports()

    monkeypatch.setattr(
        labels, "build_report",
        lambda root: parts[0],
    )

    monkeypatch.setattr(
        footprints, "audit_saved_footprints",
        lambda root: parts[1],
    )

    monkeypatch.setattr(
        screen, "screen_report",
        lambda report: parts[2],
    )

    result = cross.build_report(tmp_path)

    assert result["cross_audit_integrity_passed"] is True
    assert result["scientific_processing_approved"] is False
