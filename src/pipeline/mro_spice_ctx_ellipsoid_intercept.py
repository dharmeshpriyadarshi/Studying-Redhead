"""Per-line MRO CTX triaxial Mars ellipsoid intersection and aberration audit.

Extends Commit 30's 8-kernel Mars body-center (499) bridge to compute
SPICE triaxial ellipsoid surface intercepts via sincpt("ELLIPSOID",
"MARS", et, "IAU_MARS", ...) for product T01_000883_2006_XI_20N281W.

Cross-checks geometric ("NONE") intercepts across all sampled lines and
science pixels against an independent closed-form quadratic ray-ellipsoid
solver, computes planetocentric coordinates and swath/along-track chords,
and audits light-time / stellar-aberration sensitivity (NONE, LT, LT+S,
CN, CN+S) at the scene center.

Does not incorporate Mars terrain/DEM topography, certify independent
NASA checksums, verify archived PDS3 footprint parity, establish ISIS
campt parity, or approve scientific processing.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_ctx_mars_body_center as body_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION as GEOMETRIC_ABCORR,
    CTXInertialLineGeometry,
    OBSERVER_BODY as BARYCENTER_BODY,
    ROOT,
    TARGET_BODY,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    ROTATION_TOLERANCE,
    TARGET_FRAME as INERTIAL_FRAME,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import (
    CTXMarsBodyCenterAuditError,
    CTXMarsBodyCenterBridge,
    EXPECTED_SPK_KERNEL_COUNT,
    KERNELS,
    MARS_BODY_CENTER_ID,
    MARS_BODY_CENTER_NAME,
    MAR_SPK_BYTES,
    MAR_SPK_NAME,
    MAR_SPK_SHA256,
)
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import (
    CTXMarsFixedBridgeAuditError,
    CTXMarsFixedFrameBridge,
    EXPECTED_FRAME_IDS,
    EXPECTED_TEXT_KERNEL_COUNT,
    MARS_BODY_NAME,
    MARS_FIXED_FRAME,
    MARS_FIXED_FRAME_ID,
    PCK_BYTES,
    PCK_NAME,
    PCK_SHA256,
)


ELLIPSOID_METHOD = "ELLIPSOID"
SUPPORTED_ABERRATION_MODES = ("NONE", "LT", "LT+S", "CN", "CN+S")
ELLIPSOID_RESIDUAL_TOLERANCE = 1e-10
ANALYTIC_CLOSURE_TOLERANCE_M = 1e-3
NONE_EPOCH_TOLERANCE_S = 1e-9


class CTXEllipsoidInterceptAuditError(RuntimeError):
    """Invalid ellipsoid intercept inputs, solver outputs, kernels, or pool state."""


def _analytic_ellipsoid_intercept(
    origin_km: np.ndarray,
    ray_unit: np.ndarray,
    radii_km: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Solve nearest forward intersection of ray origin + t * dir with triaxial ellipsoid."""
    origin = np.asarray(origin_km, dtype=float)
    direction = np.asarray(ray_unit, dtype=float)
    radii = np.asarray(radii_km, dtype=float)

    if origin.shape != (3,) or not np.all(np.isfinite(origin)):
        raise CTXEllipsoidInterceptAuditError("Invalid 3-element ray origin vector")
    if direction.shape != (3,) or not np.all(np.isfinite(direction)):
        raise CTXEllipsoidInterceptAuditError("Invalid 3-element ray direction vector")
    if abs(float(np.linalg.norm(direction)) - 1.0) > ROTATION_TOLERANCE:
        raise CTXEllipsoidInterceptAuditError("Ray direction must be unit-normalized")
    if radii.shape != (3,) or not np.all(np.isfinite(radii)) or np.any(radii <= 0.0):
        raise CTXEllipsoidInterceptAuditError("Invalid triaxial ellipsoid radii")

    inv_r2 = 1.0 / (radii * radii)
    a = float(np.sum((direction * direction) * inv_r2))
    b = 2.0 * float(np.sum(origin * direction * inv_r2))
    c = float(np.sum((origin * origin) * inv_r2)) - 1.0
    if a <= 0.0:
        raise CTXEllipsoidInterceptAuditError("Degenerate quadratic coefficient")

    disc = b * b - 4.0 * a * c
    if disc < 0.0:
        raise CTXEllipsoidInterceptAuditError(
            "Ray does not intersect triaxial ellipsoid"
        )

    t_near = (-b - math.sqrt(disc)) / (2.0 * a)
    if not math.isfinite(t_near) or t_near <= 0.0:
        raise CTXEllipsoidInterceptAuditError(
            f"Ellipsoid intercept is not strictly forward along ray (t={t_near})"
        )

    return origin + t_near * direction, t_near


def _validated_sincpt(
    raw_result, label: str
) -> tuple[np.ndarray, float, np.ndarray]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 3:
        raise CTXEllipsoidInterceptAuditError(
            f"{label}: expected (spoint, trgepc, srfvec) triple from sincpt"
        )

    raw_spoint, raw_trgepc, raw_srfvec = raw_result
    spoint = np.asarray(raw_spoint, dtype=float)
    srfvec = np.asarray(raw_srfvec, dtype=float)

    if spoint.shape != (3,) or not np.all(np.isfinite(spoint)):
        raise CTXEllipsoidInterceptAuditError(f"{label}: invalid spoint vector")
    if float(np.linalg.norm(spoint)) <= 0.0:
        raise CTXEllipsoidInterceptAuditError(f"{label}: zero spoint magnitude")

    if srfvec.shape != (3,) or not np.all(np.isfinite(srfvec)):
        raise CTXEllipsoidInterceptAuditError(f"{label}: invalid srfvec vector")
    if float(np.linalg.norm(srfvec)) <= 0.0:
        raise CTXEllipsoidInterceptAuditError(f"{label}: zero srfvec magnitude")

    if isinstance(raw_trgepc, bool):
        raise CTXEllipsoidInterceptAuditError(f"{label}: invalid target epoch type")
    try:
        trgepc = float(raw_trgepc)
    except (TypeError, ValueError) as exc:
        raise CTXEllipsoidInterceptAuditError(
            f"{label}: non-numeric target epoch"
        ) from exc
    if not math.isfinite(trgepc):
        raise CTXEllipsoidInterceptAuditError(f"{label}: non-finite target epoch")

    return spoint, trgepc, srfvec


def _validated_reclat(
    raw_result, label: str
) -> tuple[float, float, float, float]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 3:
        raise CTXEllipsoidInterceptAuditError(
            f"{label}: expected (radius, lon, lat) triple from reclat"
        )

    vals = []
    for item in raw_result:
        if isinstance(item, bool):
            raise CTXEllipsoidInterceptAuditError(
                f"{label}: invalid boolean value from reclat"
            )
        try:
            num = float(item)
        except (TypeError, ValueError) as exc:
            raise CTXEllipsoidInterceptAuditError(
                f"{label}: non-numeric value from reclat"
            ) from exc
        if not math.isfinite(num):
            raise CTXEllipsoidInterceptAuditError(
                f"{label}: non-finite value from reclat"
            )
        vals.append(num)

    radius_km, lon_rad, lat_rad = vals
    if radius_km <= 0.0:
        raise CTXEllipsoidInterceptAuditError(f"{label}: non-positive surface radius")

    lat_deg = math.degrees(lat_rad)
    east_lon_deg = math.degrees(lon_rad) % 360.0
    west_lon_deg = (360.0 - east_lon_deg) % 360.0
    return lat_deg, east_lon_deg, west_lon_deg, radius_km


@dataclass(frozen=True)
class CTXEllipsoidIntersector:
    """Computes and cross-checks Mars triaxial ellipsoid intercepts atop Commit 30."""

    body_bridge: CTXMarsBodyCenterBridge
    method: str = ELLIPSOID_METHOD

    def __post_init__(self):
        if not isinstance(self.body_bridge, CTXMarsBodyCenterBridge):
            raise CTXEllipsoidInterceptAuditError(
                "Invalid CTX Mars body-center bridge instance"
            )
        spice_api = self.body_bridge.bridge.geometry.propagator.spice_api
        for method_name in ("sincpt", "reclat"):
            if not callable(getattr(spice_api, method_name, None)):
                raise CTXEllipsoidInterceptAuditError(
                    f"SPICE API must expose {method_name}"
                )
        if self.method != ELLIPSOID_METHOD:
            raise CTXEllipsoidInterceptAuditError(
                "Only ELLIPSOID method is permitted in this audit layer"
            )

    def intersect_line_sample(
        self,
        line_index: int,
        science_index: int,
        *,
        abcorr: str = GEOMETRIC_ABCORR,
        matrices: dict | None = None,
        bary_j2000_state: dict | None = None,
        bary_iau_state: dict | None = None,
        body_center_state: dict | None = None,
        radii_km: np.ndarray | None = None,
    ) -> dict:
        """Compute one Mars triaxial ellipsoid intercept and verify closure."""
        if abcorr not in SUPPORTED_ABERRATION_MODES:
            raise CTXEllipsoidInterceptAuditError(
                f"Unsupported aberration correction mode: {abcorr}"
            )

        try:
            radii = (
                np.asarray(radii_km, dtype=float)
                if radii_km is not None
                else np.asarray(self.body_bridge.bridge.mars_radii_km(), dtype=float)
            )
            sample = self.body_bridge.sample_line_body_center(
                line_index,
                science_index,
                matrices=matrices,
                bary_j2000_state=bary_j2000_state,
                bary_iau_state=bary_iau_state,
                body_center_state=body_center_state,
            )
        except (CTXMarsFixedBridgeAuditError, CTXMarsBodyCenterAuditError) as exc:
            raise CTXEllipsoidInterceptAuditError(str(exc)) from exc

        geom = self.body_bridge.bridge.geometry
        spice_api = geom.propagator.spice_api
        epoch_et = sample["epoch_et_tdb_seconds"]
        source_frame = sample["source_frame"]
        mars_fixed_frame = sample["mars_fixed_frame"]
        ray_ctx = np.asarray(sample["ray_mro_ctx"], dtype=float)

        raw_intercept = spice_api.sincpt(
            self.method,
            MARS_BODY_NAME,
            epoch_et,
            mars_fixed_frame,
            abcorr,
            geom.target_body,
            source_frame,
            ray_ctx,
        )
        spoint, trgepc, srfvec = _validated_sincpt(
            raw_intercept,
            f"sincpt(line={line_index}, sci={science_index}, abcorr={abcorr})",
        )

        ellip_residual = abs(float(np.sum((spoint / radii) ** 2)) - 1.0)
        if ellip_residual > ELLIPSOID_RESIDUAL_TOLERANCE:
            raise CTXEllipsoidInterceptAuditError(
                f"Intercept does not lie on triaxial ellipsoid (residual={ellip_residual})"
            )

        lat_deg, east_lon_deg, west_lon_deg, surf_radius_km = _validated_reclat(
            spice_api.reclat(spoint),
            f"reclat(line={line_index}, sci={science_index}, abcorr={abcorr})",
        )
        slant_range_km = float(np.linalg.norm(srfvec))
        target_lt_ms = (epoch_et - trgepc) * 1000.0

        record = {
            "line_index": sample["line_index"],
            "science_index": sample["science_index"],
            "timing_convention": sample["timing_convention"],
            "offset_seconds": sample["offset_seconds"],
            "epoch_et_tdb_seconds": epoch_et,
            "target_epoch_et_tdb_seconds": trgepc,
            "target_light_time_ms": target_lt_ms,
            "aberration_correction": abcorr,
            "surface_method": self.method,
            "mars_fixed_frame": mars_fixed_frame,
            "observer_body": sample["observer_body"],
            "ray_origin_iau_mars_499_km": sample["ray_origin_iau_mars_499_km"],
            "ray_iau_mars": sample["ray_iau_mars"],
            "spoint_iau_mars_km": [float(c) for c in spoint],
            "srfvec_iau_mars_km": [float(c) for c in srfvec],
            "slant_range_km": slant_range_km,
            "surface_radius_km": surf_radius_km,
            "planetocentric_lat_deg": lat_deg,
            "east_lon_deg": east_lon_deg,
            "west_lon_deg": west_lon_deg,
            "ellipsoid_surface_residual": ellip_residual,
            "angle_from_mars_body_center_nadir_iau_mars_deg": sample[
                "angle_from_mars_body_center_nadir_iau_mars_deg"
            ],
        }

        if abcorr == GEOMETRIC_ABCORR:
            if abs(trgepc - epoch_et) > NONE_EPOCH_TOLERANCE_S:
                raise CTXEllipsoidInterceptAuditError(
                    f"Unexpected target epoch shift under abcorr='NONE' at line {line_index}"
                )
            origin_iau = np.asarray(
                sample["ray_origin_iau_mars_499_km"], dtype=float
            )
            ray_iau = np.asarray(sample["ray_iau_mars"], dtype=float)
            analytic_pt, analytic_slant_km = _analytic_ellipsoid_intercept(
                origin_iau, ray_iau, radii
            )
            analytic_diff_m = float(np.linalg.norm(spoint - analytic_pt)) * 1000.0
            srfvec_closure_m = (
                float(np.linalg.norm((origin_iau + srfvec) - spoint)) * 1000.0
            )
            slant_diff_m = abs(slant_range_km - analytic_slant_km) * 1000.0

            if analytic_diff_m > ANALYTIC_CLOSURE_TOLERANCE_M:
                raise CTXEllipsoidInterceptAuditError(
                    f"sincpt vs analytic ellipsoid mismatch at line {line_index}: {analytic_diff_m} m"
                )
            if srfvec_closure_m > ANALYTIC_CLOSURE_TOLERANCE_M:
                raise CTXEllipsoidInterceptAuditError(
                    f"srfvec closure mismatch at line {line_index}: {srfvec_closure_m} m"
                )

            record["analytic_vs_sincpt_diff_m"] = analytic_diff_m
            record["srfvec_closure_error_m"] = srfvec_closure_m
            record["slant_range_diff_m"] = slant_diff_m

        return record

    def audit_aberration_modes(
        self,
        line_index: int,
        science_index: int,
        *,
        aberration_modes: tuple[str, ...] = SUPPORTED_ABERRATION_MODES,
        matrices: dict | None = None,
        bary_j2000_state: dict | None = None,
        bary_iau_state: dict | None = None,
        body_center_state: dict | None = None,
        radii_km: np.ndarray | None = None,
    ) -> list[dict]:
        """Compare ellipsoid intercepts across SPICE aberration correction modes."""
        if (
            not isinstance(aberration_modes, (tuple, list))
            or len(aberration_modes) == 0
            or any(mode not in SUPPORTED_ABERRATION_MODES for mode in aberration_modes)
        ):
            raise CTXEllipsoidInterceptAuditError(
                "aberration_modes must be a non-empty sequence of supported modes"
            )
        if GEOMETRIC_ABCORR not in aberration_modes:
            raise CTXEllipsoidInterceptAuditError(
                "aberration_modes must include 'NONE' as the geometric baseline"
            )

        results_by_mode = {}
        for mode in aberration_modes:
            results_by_mode[mode] = self.intersect_line_sample(
                line_index,
                science_index,
                abcorr=mode,
                matrices=matrices,
                bary_j2000_state=bary_j2000_state,
                bary_iau_state=bary_iau_state,
                body_center_state=body_center_state,
                radii_km=radii_km,
            )

        ref_pt = np.asarray(
            results_by_mode[GEOMETRIC_ABCORR]["spoint_iau_mars_km"], dtype=float
        )
        sensitivity = []
        for mode in aberration_modes:
            rec = results_by_mode[mode]
            sp = np.asarray(rec["spoint_iau_mars_km"], dtype=float)
            shift_m = float(np.linalg.norm(sp - ref_pt)) * 1000.0
            sensitivity.append(
                {
                    "aberration_correction": mode,
                    "line_index": rec["line_index"],
                    "science_index": rec["science_index"],
                    "epoch_et_tdb_seconds": rec["epoch_et_tdb_seconds"],
                    "target_epoch_et_tdb_seconds": rec["target_epoch_et_tdb_seconds"],
                    "target_light_time_ms": rec["target_light_time_ms"],
                    "spoint_iau_mars_km": rec["spoint_iau_mars_km"],
                    "slant_range_km": rec["slant_range_km"],
                    "planetocentric_lat_deg": rec["planetocentric_lat_deg"],
                    "east_lon_deg": rec["east_lon_deg"],
                    "west_lon_deg": rec["west_lon_deg"],
                    "ellipsoid_surface_residual": rec["ellipsoid_surface_residual"],
                    "shift_vs_none_m": shift_m,
                }
            )
        return sensitivity

    def summarize_lines(
        self,
        science_indices: tuple[int, ...] = (0, 2499, 4999),
        aberration_modes: tuple[str, ...] = SUPPORTED_ABERRATION_MODES,
    ) -> dict:
        """Build a full T01 triaxial ellipsoid intersection and aberration audit."""
        if (
            not isinstance(science_indices, (tuple, list))
            or len(science_indices) < 2
            or any(type(idx) is not int for idx in science_indices)
        ):
            raise CTXEllipsoidInterceptAuditError(
                "science_indices must contain at least two integer indices"
            )

        try:
            radii_list = self.body_bridge.bridge.mars_radii_km()
        except CTXMarsFixedBridgeAuditError as exc:
            raise CTXEllipsoidInterceptAuditError(str(exc)) from exc
        radii = np.asarray(radii_list, dtype=float)
        flattening_ac = (radii_list[0] - radii_list[2]) / radii_list[0]

        geom = self.body_bridge.bridge.geometry
        line_count = geom.propagator.integrator.timing.line_count
        sampled_lines = (0, line_count // 2 - 1, line_count - 1)
        mid_line_idx = sampled_lines[1]
        mid_sci_idx = science_indices[len(science_indices) // 2]

        samples = []
        points_map = {}
        max_analytic_diff_m = 0.0
        max_srfvec_closure_m = 0.0
        max_ellip_residual = 0.0
        aberration_report = None

        for line_idx in sampled_lines:
            try:
                mats = self.body_bridge.bridge.frame_matrices_for_line(line_idx)
                bary_j2000 = geom.spacecraft_state_for_line(line_idx)
                bary_iau = self.body_bridge.bridge.position_iau_mars_for_line(
                    line_idx,
                    j2000_state=bary_j2000,
                    r_j2000_to_iau=mats["r_j2000_to_iau"],
                )
                body_state = self.body_bridge.body_center_state_for_line(
                    line_idx,
                    matrices=mats,
                    bary_j2000_state=bary_j2000,
                    bary_iau_state=bary_iau,
                )
            except (
                CTXMarsFixedBridgeAuditError,
                CTXMarsBodyCenterAuditError,
            ) as exc:
                raise CTXEllipsoidInterceptAuditError(str(exc)) from exc

            for sci_idx in science_indices:
                rec = self.intersect_line_sample(
                    line_idx,
                    sci_idx,
                    abcorr=GEOMETRIC_ABCORR,
                    matrices=mats,
                    bary_j2000_state=bary_j2000,
                    bary_iau_state=bary_iau,
                    body_center_state=body_state,
                    radii_km=radii,
                )
                samples.append(rec)
                points_map[(line_idx, sci_idx)] = np.asarray(
                    rec["spoint_iau_mars_km"], dtype=float
                )
                max_analytic_diff_m = max(
                    max_analytic_diff_m, rec["analytic_vs_sincpt_diff_m"]
                )
                max_srfvec_closure_m = max(
                    max_srfvec_closure_m, rec["srfvec_closure_error_m"]
                )
                max_ellip_residual = max(
                    max_ellip_residual, rec["ellipsoid_surface_residual"]
                )

            if line_idx == mid_line_idx:
                aberration_report = self.audit_aberration_modes(
                    line_idx,
                    mid_sci_idx,
                    aberration_modes=aberration_modes,
                    matrices=mats,
                    bary_j2000_state=bary_j2000,
                    bary_iau_state=bary_iau,
                    body_center_state=body_state,
                    radii_km=radii,
                )

        mid_swath_km = float(
            np.linalg.norm(
                points_map[(mid_line_idx, science_indices[-1])]
                - points_map[(mid_line_idx, science_indices[0])]
            )
        )
        along_track_km = float(
            np.linalg.norm(
                points_map[(sampled_lines[2], mid_sci_idx)]
                - points_map[(sampled_lines[0], mid_sci_idx)]
            )
        )
        lats = [rec["planetocentric_lat_deg"] for rec in samples]
        elons = [rec["east_lon_deg"] for rec in samples]
        wlons = [rec["west_lon_deg"] for rec in samples]
        slants = [rec["slant_range_km"] for rec in samples]

        return {
            "audit_kind": "mro_ctx_t01_triaxial_ellipsoid_intercept",
            "product_id": "T01_000883_2006_XI_20N281W",
            "timing_convention": geom.propagator.integrator.timing_convention,
            "source_frame": geom.propagator.integrator.ray_model.frame_name,
            "inertial_frame": geom.propagator.target_frame,
            "mars_fixed_frame": self.body_bridge.bridge.mars_fixed_frame,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "target_body": geom.target_body,
            "observer_body": self.body_bridge.body_center_body,
            "observer_name": self.body_bridge.body_center_name,
            "surface_method": self.method,
            "baseline_aberration_correction": GEOMETRIC_ABCORR,
            "mar_spk_kernel": {
                "filename": MAR_SPK_NAME,
                "bytes": MAR_SPK_BYTES,
                "local_sha256": MAR_SPK_SHA256,
            },
            "pck_kernel": {
                "filename": PCK_NAME,
                "bytes": PCK_BYTES,
                "local_sha256": PCK_SHA256,
            },
            "mars_ellipsoid": {
                "body": MARS_BODY_NAME,
                "radii_km": radii_list,
                "polar_flattening_ac": flattening_ac,
            },
            "line_count": line_count,
            "science_samples": geom.propagator.integrator.ray_model.optical_model.layout.science_samples,
            "sampled_lines": list(sampled_lines),
            "sampled_science_indices": list(science_indices),
            "max_analytic_vs_sincpt_diff_m": max_analytic_diff_m,
            "max_srfvec_closure_error_m": max_srfvec_closure_m,
            "max_ellipsoid_surface_residual": max_ellip_residual,
            "mid_line_chord_swath_km": mid_swath_km,
            "center_along_track_chord_km": along_track_km,
            "slant_range_min_km": min(slants),
            "slant_range_max_km": max(slants),
            "planetocentric_lat_bounds_deg": [min(lats), max(lats)],
            "east_lon_bounds_deg": [min(elons), max(elons)],
            "west_lon_bounds_deg": [min(wlons), max(wlons)],
            "samples_geometric_none": samples,
            "center_aberration_sensitivity": aberration_report,
            "mar063_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "mars_triaxial_radii_loaded": True,
            "mars_body_center_499_resolved": True,
            "triaxial_ellipsoid_intersection_completed": True,
            "analytic_vs_sincpt_closure_verified": True,
            "aberration_sensitivity_audited": True,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "dem_terrain_intersection_completed": False,
            "archived_footprint_parity_verified": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_ellipsoid_intercept(
    root=ROOT,
    *,
    timing_convention: str = "modeled_center",
    science_indices: tuple[int, ...] = (0, 2499, 4999),
    aberration_modes: tuple[str, ...] = SUPPORTED_ABERRATION_MODES,
    spice_api=None,
) -> dict:
    """Load 8 verified T01 kernels, compute ellipsoid intercepts, restore kernel pool."""
    if spice_api is None:
        import spiceypy as spice_api

    root = Path(root)
    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXEllipsoidInterceptAuditError(
                "Symbolic-link kernel not permitted"
            )
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXEllipsoidInterceptAuditError(str(exc)) from exc
        paths.append(path)

    try:
        integrator = _default_t01_integrator(timing_convention=timing_convention)
    except CTXInertialRayAuditError as exc:
        raise CTXEllipsoidInterceptAuditError(str(exc)) from exc

    loaded = []
    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(KERNELS)
            or spice_api.ktotal("CK") != 1
            or spice_api.ktotal("SPK") != EXPECTED_SPK_KERNEL_COUNT
            or spice_api.ktotal("TEXT") != EXPECTED_TEXT_KERNEL_COUNT
        ):
            raise CTXEllipsoidInterceptAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXEllipsoidInterceptAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        propagator = CTXInertialRayPropagator(
            integrator=integrator,
            spice_api=spice_api,
            target_frame=INERTIAL_FRAME,
        )
        geometry = CTXInertialLineGeometry(
            propagator=propagator,
            target_body=TARGET_BODY,
            observer_body=BARYCENTER_BODY,
            aberration_correction=GEOMETRIC_ABCORR,
        )
        fixed_bridge = CTXMarsFixedFrameBridge(
            geometry=geometry,
            mars_fixed_frame=MARS_FIXED_FRAME,
        )
        body_bridge = CTXMarsBodyCenterBridge(
            bridge=fixed_bridge,
            body_center_body=MARS_BODY_CENTER_ID,
            body_center_name=MARS_BODY_CENTER_NAME,
        )
        intersector = CTXEllipsoidIntersector(
            body_bridge=body_bridge,
            method=ELLIPSOID_METHOD,
        )
        summary = intersector.summarize_lines(
            science_indices=science_indices,
            aberration_modes=aberration_modes,
        )
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXEllipsoidInterceptAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_ellipsoid_intercept(), indent=2))


if __name__ == "__main__":
    main()