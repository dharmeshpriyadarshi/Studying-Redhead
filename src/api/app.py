"""Read-only HTTP access to Studying Redhead research metadata.

This API does not download planetary data, run scientific
pipelines, transform planetary coordinates, or execute models.
"""

import json
from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse

from src.exception import CustomException
from src.pipeline.dataset_catalog import load_catalog


PROJECT_ROOT = Path(__file__).resolve().parents[2]
STATIC_DIR = Path(__file__).resolve().parent / "static"

STATIC_ASSETS = {
    "styles.css": "text/css; charset=utf-8",
    "app.js": "application/javascript; charset=utf-8",
    "problem.js": "application/javascript; charset=utf-8",
    "guide.js": "application/javascript; charset=utf-8",
    "orbiter-bg.js": "application/javascript; charset=utf-8",
}

MEDIA_ASSETS = {
    "mars-hero.jpg": "image/jpeg",
    "mars-hero.png": "image/png",
    "mars-hero.webp": "image/webp",
}

AUDIT_FILES = {
    "mola_scientific": Path(
        "artifacts/pds_archive/mola_scientific_label_audit.json"
    ),
    "ctx_discovery": Path(
        "artifacts/ctx_ode/ctx_discovery_audit.json"
    ),
    "ctx_footprint": Path(
        "artifacts/ctx_ode/ctx_footprint_audit.json"
    ),
    "ctx_pds3_label": Path(
        "artifacts/ctx_ode/ctx_pds3_label_audit.json"
    ),
    "ctx_observation_screen": Path(
        "artifacts/ctx_ode/ctx_observation_screen.json"
    ),
    "ctx_cross_audit": Path(
        "artifacts/ctx_ode/ctx_cross_audit.json"
    ),
    "ctx_mola_alignment": Path(
        "artifacts/ctx_ode/ctx_mola_alignment_diagnostic.json"
    ),
}

MAX_AUDIT_BYTES = 1_000_000


def _serve_workbench_file(
    relative_path: str, media_type: str
) -> FileResponse:
    base = STATIC_DIR.resolve()
    target = (base / relative_path).resolve()
    if not target.is_relative_to(base) or not target.is_file():
        raise HTTPException(
            status_code=404,
            detail="Workbench asset not found.",
        )
    return FileResponse(target, media_type=media_type)


def create_app(project_root=None):
    """Build the app with an explicit project root for testing."""

    root = (
        PROJECT_ROOT
        if project_root is None
        else Path(project_root).resolve()
    )

    app = FastAPI(
        title="Studying Redhead Research API",
        version="0.1.0",
        description=(
            "Read-only planetary research metadata. "
            "No scientific inference is available."
        ),
    )

    @app.get("/", include_in_schema=False)
    def problem_brief():
        return _serve_workbench_file(
            "problem.html", "text/html; charset=utf-8"
        )

    @app.get("/workbench", include_in_schema=False)
    def workbench():
        return _serve_workbench_file(
            "workbench.html", "text/html; charset=utf-8"
        )

    @app.get("/guide", include_in_schema=False)
    def field_guide():
        return _serve_workbench_file(
            "guide.html", "text/html; charset=utf-8"
        )

    @app.get("/static/{asset_name}", include_in_schema=False)
    @app.get("/workbench/assets/{asset_name}", include_in_schema=False)
    def workbench_asset(asset_name: str):
        media_type = STATIC_ASSETS.get(asset_name)
        if media_type is None:
            raise HTTPException(
                status_code=404,
                detail="Unknown workbench asset.",
            )
        return _serve_workbench_file(asset_name, media_type)

    @app.get("/static/assets/{asset_name}", include_in_schema=False)
    def static_media_asset(asset_name: str):
        media_type = MEDIA_ASSETS.get(asset_name)
        if media_type is None:
            raise HTTPException(
                status_code=404,
                detail="Unknown media asset.",
            )
        return _serve_workbench_file(f"assets/{asset_name}", media_type)

    @app.get("/api/v1/health")
    def health():
        return {
            "status": "ok",
            "service": "studying-redhead",
        }

    @app.get("/api/v1/capabilities")
    def capabilities():
        return {
            "research_target": "Mars",
            "implemented": [
                "planetary_source_catalog",
                "mola_label_acquisition",
                "mola_scientific_label_audit",
                "ctx_observation_discovery",
                "spatial_split_safeguards",
            ],
            "not_available": [
                "planetary_reprojection",
                "validated_planetary_terrain_tiles",
                "anomaly_detection_inference",
                "model_training",
                "scientific_product_approval",
            ],
            "scientific_processing_approved": False,
        }

    @app.get("/api/v1/sources")
    def sources():
        try:
            records = load_catalog(
                root / "configs" / "planetary_sources.yaml"
            )
        except (OSError, ValueError, CustomException) as exc:
            raise HTTPException(
                status_code=503,
                detail="Research source catalog unavailable.",
            ) from exc

        selected = [
            {
                "record_id": record["record_id"],
                "target_body": record["target_body"],
                "mission": record["mission"],
                "instrument": record["instrument"],
                "status": record["status"],
                "landing_page": record["landing_page"],
                "product_identifier": record["product_identifier"],
            }
            for record in records
        ]

        return {
            "records": sorted(
                selected,
                key=lambda record: record["record_id"],
            ),
            "scientific_processing_approved": False,
        }

    @app.get("/api/v1/audits/{audit_id}")
    def audit(audit_id: str):
        relative = AUDIT_FILES.get(audit_id)

        if relative is None:
            raise HTTPException(
                status_code=404,
                detail="Unknown research audit.",
            )

        path = (root / relative).resolve()

        if not path.is_relative_to(root):
            raise HTTPException(
                status_code=503,
                detail="Audit path is outside the research root.",
            )

        try:
            if path.stat().st_size > MAX_AUDIT_BYTES:
                raise HTTPException(
                    status_code=503,
                    detail="Research audit exceeds size limit.",
                )

            raw = path.read_bytes()

        except FileNotFoundError as exc:
            raise HTTPException(
                status_code=404,
                detail="Research audit not generated.",
            ) from exc

        except OSError as exc:
            raise HTTPException(
                status_code=503,
                detail="Research audit unavailable.",
            ) from exc

        if len(raw) > MAX_AUDIT_BYTES:
            raise HTTPException(
                status_code=503,
                detail="Research audit exceeds size limit.",
            )

        try:
            payload = json.loads(raw)
        except (ValueError, UnicodeDecodeError) as exc:
            raise HTTPException(
                status_code=503,
                detail="Invalid research audit JSON.",
            ) from exc

        if not isinstance(payload, dict):
            raise HTTPException(
                status_code=503,
                detail="Unexpected research audit structure.",
            )

        approval_flags = []

        if "scientific_processing_approved" in payload:
            approval_flags.append(
                payload["scientific_processing_approved"]
            )

        review = payload.get("review")

        if (
            isinstance(review, dict)
            and "scientific_processing_approved" in review
        ):
            approval_flags.append(
                review["scientific_processing_approved"]
            )

        if (
            not approval_flags
            or any(flag is not False for flag in approval_flags)
        ):
            raise HTTPException(
                status_code=503,
                detail="Research approval state is not valid.",
            )

        return {
            "audit_id": audit_id,
            "scientific_processing_approved": False,
            "data": payload,
        }

    return app


app = create_app()