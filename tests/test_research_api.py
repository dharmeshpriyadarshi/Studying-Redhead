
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

NEW_CTX_AUDITS = [
    (
        "ctx_observation_screen",
        "ctx_observation_quality_screen",
    ),
    (
        "ctx_cross_audit",
        "ctx_cross_audit_consistency",
    ),
]


@pytest.mark.parametrize(
    ("audit_id", "kind"), NEW_CTX_AUDITS
)
def test_additional_ctx_audit_available(
    client, api_root, audit_id, kind
):
    payload = {
        "audit_kind": kind,
        "products_checked": 3,
        "quality_hold_product_ids": [
            "P02_001754_2021_XI_22N281W"
        ],
        "geometry_review_candidate_ids": [
            "P03_002176_2024_XI_22N283W",
            "T01_000883_2006_XI_20N281W",
        ],
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }

    if audit_id == "ctx_cross_audit":
        payload["cross_audit_integrity_passed"] = True
    else:
        payload["quality_screening_complete"] = True

    write_audit(api_root, audit_id, payload)

    response = client.get(
        f"/api/v1/audits/{audit_id}"
    )

    assert response.status_code == 200

    result = response.json()

    assert result["audit_id"] == audit_id
    assert result["scientific_processing_approved"] is False
    assert result["data"]["audit_kind"] == kind
    assert result["data"]["products_checked"] == 3
    assert result["data"]["quality_hold_product_ids"] == [
        "P02_001754_2021_XI_22N281W"
    ]
    assert result["data"]["image_georegistration_verified"] is False
    assert result["data"]["ctx_mola_alignment_verified"] is False


@pytest.mark.parametrize(
    ("audit_id", "kind"), NEW_CTX_AUDITS
)
def test_additional_ctx_audit_missing(
    client, audit_id, kind
):
    response = client.get(
        f"/api/v1/audits/{audit_id}"
    )

    assert response.status_code == 404


@pytest.mark.parametrize(
    ("audit_id", "kind"), NEW_CTX_AUDITS
)
def test_additional_ctx_audit_rejects_approval(
    client, api_root, audit_id, kind
):
    write_audit(
        api_root,
        audit_id,
        {
            "audit_kind": kind,
            "scientific_processing_approved": True,
        },
    )

    response = client.get(
        f"/api/v1/audits/{audit_id}"
    )

    assert response.status_code == 503


@pytest.mark.parametrize(
    ("audit_id", "kind"), NEW_CTX_AUDITS
)
def test_additional_ctx_audit_requires_approval_flag(
    client, api_root, audit_id, kind
):
    write_audit(
        api_root,
        audit_id,
        {
            "audit_kind": kind,
            "products_checked": 3,
        },
    )

    response = client.get(
        f"/api/v1/audits/{audit_id}"
    )

    assert response.status_code == 503


# --- Frontend routes, static assets, and alignment audit tests ---


@pytest.mark.parametrize(
    ("route", "expected_snippet"),
    [
        ("/", "01 The Problem"),
        ("/workbench", "02 The Workbench"),
        ("/guide", "03 Field Guide"),
    ],
)
def test_editorial_html_routes_served(client, route, expected_snippet):
    response = client.get(route)

    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/html")
    body = response.text
    assert expected_snippet in body
    assert 'href="/static/styles.css?v=7"' in body
    assert 'src="/static/orbiter-bg.js?v=7"' in body


@pytest.mark.parametrize(
    ("url", "expected_type"),
    [
        ("/static/styles.css", "text/css"),
        ("/static/app.js", "application/javascript"),
        ("/static/problem.js", "application/javascript"),
        ("/static/guide.js", "application/javascript"),
        ("/static/orbiter-bg.js", "application/javascript"),
        ("/workbench/assets/styles.css", "text/css"),
    ],
)
def test_allowlisted_static_assets_served(client, url, expected_type):
    response = client.get(url)

    assert response.status_code == 200
    assert response.headers["content-type"].startswith(expected_type)
    assert len(response.content) > 0


@pytest.mark.parametrize(
    "url",
    [
        "/static/unknown.js",
        "/static/mars-hero.jpg",
        "/workbench/assets/app.py",
    ],
)
def test_unknown_static_asset_returns_404(client, url):
    response = client.get(url)

    assert response.status_code == 404


def test_missing_static_file_on_disk_returns_404(client, monkeypatch, tmp_path):
    from src.api import app as api_module

    monkeypatch.setattr(api_module, "STATIC_DIR", tmp_path)
    response = client.get("/static/styles.css")

    assert response.status_code == 404


def test_ctx_mola_alignment_audit_available(client, api_root):
    write_audit(
        api_root,
        "ctx_mola_alignment",
        {
            "audit_kind": "mro_ctx_mola_alignment_diagnostic",
            "product_id": "T01_000883_2006_XI_20N281W",
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        },
    )

    response = client.get("/api/v1/audits/ctx_mola_alignment")

    assert response.status_code == 200
    body = response.json()
    assert body["audit_id"] == "ctx_mola_alignment"
    assert body["scientific_processing_approved"] is False
    assert body["data"]["ctx_mola_alignment_verified"] is False


def test_ctx_mola_alignment_audit_missing_and_approval_guard(client, api_root):
    assert client.get("/api/v1/audits/ctx_mola_alignment").status_code == 404

    write_audit(
        api_root,
        "ctx_mola_alignment",
        {
            "audit_kind": "mro_ctx_mola_alignment_diagnostic",
            "scientific_processing_approved": True,
        },
    )
    assert client.get("/api/v1/audits/ctx_mola_alignment").status_code == 503

def test_workbench_includes_projection_toggle_and_warped_audit_option(client):
    response = client.get("/workbench")

    assert response.status_code == 200
    assert 'data-projection="warped"' in response.text
    assert 'value="ctx_warped_alignment"' in response.text

    js_resp = client.get("/static/app.js")
    assert js_resp.status_code == 200
    assert "applyProjection(btn.dataset.projection)" in js_resp.text


def test_ctx_warped_alignment_audit_available_and_guards(client, api_root):
    assert client.get("/api/v1/audits/ctx_warped_alignment").status_code == 404

    write_audit(
        api_root,
        "ctx_warped_alignment",
        {
            "audit_kind": "mro_spice_ctx_t01_warped_alignment_audit",
            "product_id": "T01_000883_2006_XI_20N281W",
            "spice_dem_zero_shift_peak_achieved": True,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        },
    )
    ok = client.get("/api/v1/audits/ctx_warped_alignment")
    assert ok.status_code == 200
    body = ok.json()
    assert body["audit_id"] == "ctx_warped_alignment"
    assert body["scientific_processing_approved"] is False
    assert body["data"]["ctx_mola_alignment_verified"] is False

    write_audit(
        api_root,
        "ctx_warped_alignment",
        {
            "audit_kind": "mro_spice_ctx_t01_warped_alignment_audit",
            "scientific_processing_approved": True,
        },
    )
    assert client.get("/api/v1/audits/ctx_warped_alignment").status_code == 503

def test_ctx_multiscene_alignment_audit_available_and_guards(client, api_root):
    assert client.get("/api/v1/audits/ctx_multiscene_alignment").status_code == 404

    write_audit(
        api_root,
        "ctx_multiscene_alignment",
        {
            "audit_kind": "mro_spice_ctx_multiscene_alignment_audit",
            "scenes_evaluated": 2,
            "multiscene_zero_shift_reproduced": True,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        },
    )
    ok = client.get("/api/v1/audits/ctx_multiscene_alignment")
    assert ok.status_code == 200
    body = ok.json()
    assert body["audit_id"] == "ctx_multiscene_alignment"
    assert body["scientific_processing_approved"] is False
    assert body["data"]["scenes_evaluated"] == 2

    write_audit(
        api_root,
        "ctx_multiscene_alignment",
        {
            "audit_kind": "mro_spice_ctx_multiscene_alignment_audit",
            "scientific_processing_approved": True,
        },
    )
    assert client.get("/api/v1/audits/ctx_multiscene_alignment").status_code == 503

def test_workbench_html_includes_multiscene_selector(client):
    resp = client.get("/workbench")
    assert resp.status_code == 200
    assert 'id="select-scene"' in resp.text
    assert 'value="ctx_multiscene_alignment"' in resp.text

def test_mola_mosaic_seam_audit_endpoint_and_guards(tmp_path):
    from fastapi.testclient import TestClient
    from src.api.app import create_app

    local_client = TestClient(create_app(project_root=tmp_path))
    assert local_client.get("/api/v1/audits/mola_mosaic_seam").status_code == 404

    audit_path = tmp_path / "artifacts" / "mola_meg128" / "mola_mosaic_seam_audit.json"
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "audit_kind": "mola_meg128_mosaic_seam_audit",
        "tile_count": 2,
        "adjacent_seams_audited": 1,
        "all_audited_seams_consistent": True,
        "scientific_processing_approved": False,
    }
    audit_path.write_text(json.dumps(payload), encoding="utf-8")
    resp = local_client.get("/api/v1/audits/mola_mosaic_seam")
    assert resp.status_code == 200
    assert resp.json()["scientific_processing_approved"] is False
    assert resp.json()["data"]["tile_count"] == 2

    # Fail closed if approval flag is tampered to True
    payload["scientific_processing_approved"] = True
    audit_path.write_text(json.dumps(payload), encoding="utf-8")
    assert local_client.get("/api/v1/audits/mola_mosaic_seam").status_code == 503

    # Workbench HTML lists the mola_mosaic_seam audit option
    wb = local_client.get("/workbench")
    assert wb.status_code == 200
    assert 'value="mola_mosaic_seam"' in wb.text

def test_ctx_stereo_alignment_audit_endpoint_and_guards(tmp_path):
    from fastapi.testclient import TestClient
    from src.api.app import create_app

    local_client = TestClient(create_app(project_root=tmp_path))
    assert local_client.get("/api/v1/audits/ctx_stereo_alignment").status_code == 404

    audit_path = tmp_path / "artifacts" / "ctx_ode" / "ctx_stereo_alignment_audit.json"
    audit_path.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "audit_kind": "mro_spice_ctx_stereo_alignment_audit",
        "stereo_parallax_collapse_observed": True,
        "native_scale_cross_orbit_subpixel_closed": False,
        "scientific_processing_approved": False,
    }
    audit_path.write_text(json.dumps(payload), encoding="utf-8")
    resp = local_client.get("/api/v1/audits/ctx_stereo_alignment")
    assert resp.status_code == 200
    assert resp.json()["scientific_processing_approved"] is False
    assert resp.json()["data"]["stereo_parallax_collapse_observed"] is True

    # Fail closed if approval flag is tampered to True
    payload["scientific_processing_approved"] = True
    audit_path.write_text(json.dumps(payload), encoding="utf-8")
    assert local_client.get("/api/v1/audits/ctx_stereo_alignment").status_code == 503

    wb = local_client.get("/workbench")
    assert wb.status_code == 200
    assert 'value="ctx_stereo_alignment"' in wb.text