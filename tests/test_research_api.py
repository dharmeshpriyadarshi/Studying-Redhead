
"""Offline HTTP regression tests for the research metadata API."""

import json
import shutil
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

from src.api.app import (
    AUDIT_FILES,
    MAX_AUDIT_BYTES,
    create_app,
)


@pytest.fixture
def api_root(tmp_path):
    source = (
        Path(__file__).resolve().parents[1]
        / "configs"
        / "planetary_sources.yaml"
    )

    destination = (
        tmp_path / "configs" / "planetary_sources.yaml"
    )

    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, destination)

    return tmp_path


@pytest.fixture
def client(api_root):
    with TestClient(create_app(api_root)) as test_client:
        yield test_client


def write_audit(root, audit_id, payload):
    path = root / AUDIT_FILES[audit_id]
    path.parent.mkdir(parents=True, exist_ok=True)

    path.write_text(
        json.dumps(payload),
        encoding="utf-8",
    )

    return path


def test_health(client):
    response = client.get("/api/v1/health")

    assert response.status_code == 200
    assert response.json()["status"] == "ok"


def test_capabilities(client):
    response = client.get("/api/v1/capabilities")

    assert response.status_code == 200

    data = response.json()

    assert data["research_target"] == "Mars"
    assert data["scientific_processing_approved"] is False
    assert "anomaly_detection_inference" in data["not_available"]


def test_source_catalog(client):
    response = client.get("/api/v1/sources")

    assert response.status_code == 200

    payload = response.json()

    assert payload["scientific_processing_approved"] is False
    assert len(payload["records"]) == 2

    assert {
        record["instrument"]
        for record in payload["records"]
    } == {"CTX", "MOLA"}

    assert all(
        record["status"] == "source_candidate"
        for record in payload["records"]
    )


def test_sources_are_deterministic(client):
    first = client.get("/api/v1/sources").json()
    second = client.get("/api/v1/sources").json()

    assert first == second


def test_missing_catalog_returns_503(client, api_root):
    path = api_root / "configs" / "planetary_sources.yaml"
    path.unlink()

    assert client.get("/api/v1/sources").status_code == 503


def test_unknown_audit_returns_404(client):
    assert client.get(
        "/api/v1/audits/not_allowed"
    ).status_code == 404


def test_missing_audit_returns_404(client):
    assert client.get(
        "/api/v1/audits/ctx_discovery"
    ).status_code == 404


def test_ctx_audit(client, api_root):
    write_audit(
        api_root,
        "ctx_discovery",
        {
            "returned_products": 3,
            "scientific_processing_approved": False,
        },
    )

    response = client.get(
        "/api/v1/audits/ctx_discovery"
    )

    assert response.status_code == 200
    assert response.json()["data"]["returned_products"] == 3


def test_mola_nested_review_status(client, api_root):
    write_audit(
        api_root,
        "mola_scientific",
        {
            "review": {
                "scientific_processing_approved": False,
            }
        },
    )

    response = client.get(
        "/api/v1/audits/mola_scientific"
    )

    assert response.status_code == 200
    assert response.json()["scientific_processing_approved"] is False


@pytest.mark.parametrize("payload", [
    {"scientific_processing_approved": True},
    {"returned_products": 3},
    {"scientific_processing_approved": "false"},
    {
        "scientific_processing_approved": False,
        "review": {
            "scientific_processing_approved": True,
        },
    },
])
def test_invalid_approval_states_rejected(
    client, api_root, payload
):
    write_audit(api_root, "ctx_discovery", payload)

    response = client.get(
        "/api/v1/audits/ctx_discovery"
    )

    assert response.status_code == 503


def test_invalid_json_rejected(client, api_root):
    path = write_audit(
        api_root,
        "ctx_discovery",
        {"scientific_processing_approved": False},
    )

    path.write_text("{broken", encoding="utf-8")

    response = client.get(
        "/api/v1/audits/ctx_discovery"
    )

    assert response.status_code == 503


def test_oversized_audit_rejected(client, api_root):
    path = write_audit(
        api_root,
        "ctx_discovery",
        {"scientific_processing_approved": False},
    )

    path.write_bytes(
        b"x" * (MAX_AUDIT_BYTES + 1)
    )

    response = client.get(
        "/api/v1/audits/ctx_discovery"
    )

    assert response.status_code == 503


def test_mutation_endpoint_not_available(client):
    response = client.post(
        "/api/v1/sources",
        json={"records": []},
    )

    assert response.status_code == 405



def test_footprint_audit_available(client, api_root):
    write_audit(
        api_root,
        "ctx_footprint",
        {
            "audit_kind": "ctx_footprint_integrity",
            "ode_polygon_integrity_passed": True,
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        },
    )

    response = client.get(
        "/api/v1/audits/ctx_footprint"
    )

    assert response.status_code == 200
    payload = response.json()

    assert payload["audit_id"] == "ctx_footprint"
    assert payload["scientific_processing_approved"] is False
    assert (
        payload["data"]["image_georegistration_verified"]
        is False
    )


def test_footprint_audit_missing_returns_404(client):
    response = client.get(
        "/api/v1/audits/ctx_footprint"
    )

    assert response.status_code == 404

def test_pds3_label_audit_available(client, api_root):
    write_audit(
        api_root,
        "ctx_pds3_label",
        {
            "audit_kind": "ctx_pds3_label_provenance",
            "products_checked": 3,
            "label_metadata_integrity_passed": True,
            "quality_warning_products": [
                "P02_001754_2021_XI_22N281W",
            ],
            "all_products_data_quality_ok": False,
            "image_georegistration_verified": False,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        },
    )

    response = client.get(
        "/api/v1/audits/ctx_pds3_label"
    )

    assert response.status_code == 200

    payload = response.json()

    assert payload["audit_id"] == "ctx_pds3_label"
    assert payload["scientific_processing_approved"] is False

    data = payload["data"]

    assert data["products_checked"] == 3
    assert data["label_metadata_integrity_passed"] is True
    assert data["all_products_data_quality_ok"] is False
    assert data["quality_warning_products"] == [
        "P02_001754_2021_XI_22N281W"
    ]
    assert data["image_georegistration_verified"] is False
    assert data["ctx_mola_alignment_verified"] is False


def test_pds3_label_audit_missing_returns_404(client):
    response = client.get(
        "/api/v1/audits/ctx_pds3_label"
    )

    assert response.status_code == 404


def test_pds3_label_audit_rejects_approval(client, api_root):
    write_audit(
        api_root,
        "ctx_pds3_label",
        {
            "audit_kind": "ctx_pds3_label_provenance",
            "scientific_processing_approved": True,
        },
    )

    response = client.get(
        "/api/v1/audits/ctx_pds3_label"
    )

    assert response.status_code == 503
