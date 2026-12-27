"""Per-line MRO CTX solar illumination, seasonal longitude, and DBF angle audit.

Extends Commits 31 and 32 atop the 8-kernel SPICE environment to evaluate
SPICE ilumin("ELLIPSOID", "MARS", et, "IAU_MARS", ...) and lspcn("MARS",
et, ...) for product T01_000883_2006_XI_20N281W, comparing center-pixel
emission, incidence, phase, and solar longitude (L_s) against the locally
archived c0a.dbf attributes (EmAngle, InAngle, PhAngle, SolLong).

Cross-checks geometric ("NONE") ilumin() angles independently against
analytic ellipsoid-normal vectors built from spkpos("SUN", et, "IAU_MARS",
"NONE", "499"), verifies sincpt() vs. ilumin() target epoch and surface-
vector consistency across all five aberration modes (NONE, LT, LT+S, CN,
CN+S), records corner illumination ranges, and logs CTX detector layout
provenance (stored_samples=5056 vs. detector_samples=5000).

Does not certify archived illumination derivation parity, compare
de421.bsp planetary ephemerides, incorporate DEM terrain slope or
shadowing, verify independent NASA kernel checksums, establish ISIS
campt parity, or approve scientific processing.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import (
    CTXEllipsoidInterceptAuditError,
    CTXEllipsoidIntersector,
    ELLIPSOID_METHOD,
    KERNELS,
    MARS_BODY_CENTER_ID,
    MARS_BODY_CENTER_NAME,
    MAR_SPK_BYTES,
    MAR_SPK_NAME,
    MAR_SPK_SHA256,
    SUPPORTED_ABERRATION_MODES,
)
from src.pipeline.mro_spice_ctx_footprint_comparison import (
    ARCHIVED_KML_BYTES,
    ARCHIVED_KML_SHA256,
    ARCHIVED_ZIP_BYTES,
    ARCHIVED_ZIP_SHA256,
    CTXFootprintComparisonAuditError,
    ODE_ROOT,
    PRODUCT_ID,
    _load_archived_footprint,
)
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
    TARGET_FRAME as INERTIAL_FRAME,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import (
    CTXMarsBodyCenterBridge,
    EXPECTED_SPK_KERNEL_COUNT,
)
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import (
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


SUN_BODY_NAME = "SUN"
CENTER_AUDIT_CONFIGS = (
    ("modeled_center", "NONE"),
    ("modeled_center", "LT"),
    ("modeled_center", "LT+S"),
    ("modeled_center", "CN"),
    ("modeled_center", "CN+S"),
    ("nominal", "NONE"),
    ("nominal", "LT+S"),
)

ANALYTIC_ANGLE_TOLERANCE_DEG = 1e-6
SINCPT_ILUMIN_TRGEPC_TOLERANCE_S = 1e-6
SINCPT_ILUMIN_SRFVEC_TOLERANCE_BY_MODE_M = {
    "NONE": 1e-6,
    "CN": 1e-3,
    "CN+S": 1e-3,
    "LT": 5e-2,
    "LT+S": 5e-2,
}

MAX_EMISSION_DIFF_DEG = 0.5
MAX_INCIDENCE_DIFF_DEG = 0.5
MAX_PHASE_DIFF_DEG = 0.5
MAX_SOL_LONG_DIFF_DEG = 0.1


class CTXIlluminationAuditError(RuntimeError):
    """Invalid illumination inputs, SPICE outputs, kernel inventory, or pool state."""


def _validated_scalar_float(raw_value, label: str) -> float:
    if isinstance(raw_value, bool):
        raise CTXIlluminationAuditError(f"{label}: invalid boolean value")
    try:
        value = float(raw_value)
    except (TypeError, ValueError) as exc:
        raise CTXIlluminationAuditError(f"{label}: non-numeric value") from exc
    if not math.isfinite(value):
        raise CTXIlluminationAuditError(f"{label}: non-finite value")
    return value


def _validated_angle_deg(raw_rad, label: str) -> float:
    rad = _validated_scalar_float(raw_rad, label)
    if rad < -1e-12 or rad > math.pi + 1e-12:
        raise CTXIlluminationAuditError(
            f"{label}: angle out of [0, pi] radians range ({rad})"
        )
    return math.degrees(max(0.0, min(math.pi, rad)))


def _validated_ilumin(
    raw_result, label: str
) -> tuple[float, np.ndarray, float, float, float]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 5:
        raise CTXIlluminationAuditError(
            f"{label}: expected (trgepc, srfvec, phase, incdnc, emissn) 5-tuple"
        )
    raw_trgepc, raw_srfvec, raw_phase, raw_incdnc, raw_emissn = raw_result
    trgepc = _validated_scalar_float(raw_trgepc, f"{label}.trgepc")
    srfvec = np.asarray(raw_srfvec, dtype=float)
    if srfvec.shape != (3,) or not np.all(np.isfinite(srfvec)):
        raise CTXIlluminationAuditError(f"{label}: invalid srfvec vector")
    if float(np.linalg.norm(srfvec)) <= 0.0:
        raise CTXIlluminationAuditError(f"{label}: zero srfvec magnitude")

    phase_deg = _validated_angle_deg(raw_phase, f"{label}.phase")
    inc_deg = _validated_angle_deg(raw_incdnc, f"{label}.incdnc")
    em_deg = _validated_angle_deg(raw_emissn, f"{label}.emissn")
    return trgepc, srfvec, phase_deg, inc_deg, em_deg


def _validated_sun_position(raw_result, label: str) -> np.ndarray:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 2:
        raise CTXIlluminationAuditError(
            f"{label}: expected (pos, lt) pair from spkpos"
        )
    pos = np.asarray(raw_result[0], dtype=float)
    if pos.shape != (3,) or not np.all(np.isfinite(pos)):
        raise CTXIlluminationAuditError(f"{label}: invalid Sun position vector")
    if float(np.linalg.norm(pos)) <= 0.0:
        raise CTXIlluminationAuditError(f"{label}: zero Sun position magnitude")
    return pos


def _analytic_illumination_deg(
    spoint_km: np.ndarray,
    origin_km: np.ndarray,
    sun_pos_km: np.ndarray,
    radii_km: np.ndarray,
) -> tuple[float, float, float]:
    """Compute geometric (phase, incidence, emission) angles on triaxial ellipsoid."""
    sp = np.asarray(spoint_km, dtype=float)
    orig = np.asarray(origin_km, dtype=float)
    sun = np.asarray(sun_pos_km, dtype=float)
    radii = np.asarray(radii_km, dtype=float)

    if radii.shape != (3,) or not np.all(np.isfinite(radii)) or np.any(radii <= 0.0):
        raise CTXIlluminationAuditError("Invalid triaxial ellipsoid radii")

    normal = sp / (radii * radii)
    to_obs = orig - sp
    to_sun = sun - sp

    for vec, label in (
        (normal, "surface normal"),
        (to_obs, "surface-to-observer vector"),
        (to_sun, "surface-to-Sun vector"),
    ):
        norm = float(np.linalg.norm(vec))
        if not math.isfinite(norm) or norm <= 0.0:
            raise CTXIlluminationAuditError(f"Degenerate {label}")

    u_n = normal / float(np.linalg.norm(normal))
    u_obs = to_obs / float(np.linalg.norm(to_obs))
    u_sun = to_sun / float(np.linalg.norm(to_sun))

    def _deg(a: np.ndarray, b: np.ndarray) -> float:
        return math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(a, b))))))

    return _deg(u_obs, u_sun), _deg(u_n, u_sun), _deg(u_n, u_obs)


def _wrap_diff_deg_180(computed_deg: float, archived_deg: float) -> float:
    return ((computed_deg - archived_deg + 180.0) % 360.0) - 180.0


@dataclass(frozen=True)
class CTXIlluminationAuditor:
    """Audits T01 solar illumination, L_s, corner ranges, and detector layout."""

    spice_api: object
    archived_footprint: dict

    def __post_init__(self):
        if not isinstance(self.archived_footprint, dict):
            raise CTXIlluminationAuditError("Invalid archived footprint record")
        for key in ("em_angle_deg", "in_angle_deg", "ph_angle_deg", "sol_long_deg"):
            if key not in self.archived_footprint:
                raise CTXIlluminationAuditError(
                    f"Missing archived DBF angle field: {key}"
                )
        for method_name in ("ilumin", "lspcn", "spkpos"):
            if not callable(getattr(self.spice_api, method_name, None)):
                raise CTXIlluminationAuditError(
                    f"SPICE API must expose {method_name}"
                )

    def _build_intersector(self, timing_convention: str) -> CTXEllipsoidIntersector:
        try:
            integrator = _default_t01_integrator(timing_convention=timing_convention)
            propagator = CTXInertialRayPropagator(
                integrator=integrator,
                spice_api=self.spice_api,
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
            return CTXEllipsoidIntersector(
                body_bridge=body_bridge,
                method=ELLIPSOID_METHOD,
            )
        except (CTXInertialRayAuditError, CTXEllipsoidInterceptAuditError) as exc:
            raise CTXIlluminationAuditError(str(exc)) from exc

    def _evaluate_point(
        self,
        intersector: CTXEllipsoidIntersector,
        line_index: int,
        science_index: int,
        abcorr: str,
        radii: np.ndarray,
    ) -> dict:
        if abcorr not in SUPPORTED_ABERRATION_MODES:
            raise CTXIlluminationAuditError(
                f"Unsupported aberration correction mode: {abcorr}"
            )
        try:
            intercept = intersector.intersect_line_sample(
                line_index, science_index, abcorr=abcorr, radii_km=radii
            )
        except CTXEllipsoidInterceptAuditError as exc:
            raise CTXIlluminationAuditError(str(exc)) from exc

        epoch_et = intercept["epoch_et_tdb_seconds"]
        spoint = np.asarray(intercept["spoint_iau_mars_km"], dtype=float)
        sincpt_srfvec = np.asarray(intercept["srfvec_iau_mars_km"], dtype=float)
        sincpt_trgepc = intercept["target_epoch_et_tdb_seconds"]

        label = f"ilumin(line={line_index}, sci={science_index}, abcorr={abcorr})"
        il_trgepc, il_srfvec, ph_deg, inc_deg, em_deg = _validated_ilumin(
            self.spice_api.ilumin(
                ELLIPSOID_METHOD,
                MARS_BODY_NAME,
                epoch_et,
                MARS_FIXED_FRAME,
                abcorr,
                TARGET_BODY,
                spoint,
            ),
            label,
        )

        trgepc_diff_s = abs(il_trgepc - sincpt_trgepc)
        srfvec_diff_m = float(np.linalg.norm(il_srfvec - sincpt_srfvec)) * 1000.0
        if trgepc_diff_s > SINCPT_ILUMIN_TRGEPC_TOLERANCE_S:
            raise CTXIlluminationAuditError(
                f"{label}: trgepc mismatch vs sincpt ({trgepc_diff_s} s)"
            )
        srfvec_tol_m = SINCPT_ILUMIN_SRFVEC_TOLERANCE_BY_MODE_M[abcorr]
        if srfvec_diff_m > srfvec_tol_m:
            raise CTXIlluminationAuditError(
                f"{label}: srfvec mismatch vs sincpt ({srfvec_diff_m} m > {srfvec_tol_m} m)"
            )

        ls_rad = _validated_scalar_float(
            self.spice_api.lspcn(MARS_BODY_NAME, epoch_et, abcorr),
            f"lspcn(line={line_index}, abcorr={abcorr})",
        )
        sol_long_deg = math.degrees(ls_rad) % 360.0

        record = {
            "line_index": line_index,
            "science_index": science_index,
            "timing_convention": intercept["timing_convention"],
            "aberration_correction": abcorr,
            "epoch_et_tdb_seconds": epoch_et,
            "target_epoch_et_tdb_seconds": il_trgepc,
            "planetocentric_lat_deg": intercept["planetocentric_lat_deg"],
            "east_lon_deg": intercept["east_lon_deg"],
            "emission_angle_deg": em_deg,
            "incidence_angle_deg": inc_deg,
            "phase_angle_deg": ph_deg,
            "solar_longitude_ls_deg": sol_long_deg,
            "sincpt_vs_ilumin_trgepc_diff_s": trgepc_diff_s,
            "sincpt_vs_ilumin_srfvec_diff_m": srfvec_diff_m,
        }

        if abcorr == GEOMETRIC_ABCORR:
            sun_pos = _validated_sun_position(
                self.spice_api.spkpos(
                    SUN_BODY_NAME,
                    epoch_et,
                    MARS_FIXED_FRAME,
                    GEOMETRIC_ABCORR,
                    MARS_BODY_CENTER_ID,
                ),
                f"spkpos(SUN, line={line_index})",
            )
            origin_iau = np.asarray(
                intercept["ray_origin_iau_mars_499_km"], dtype=float
            )
            a_ph, a_inc, a_em = _analytic_illumination_deg(
                spoint, origin_iau, sun_pos, radii
            )
            ph_err = abs(ph_deg - a_ph)
            inc_err = abs(inc_deg - a_inc)
            em_err = abs(em_deg - a_em)
            if (
                ph_err > ANALYTIC_ANGLE_TOLERANCE_DEG
                or inc_err > ANALYTIC_ANGLE_TOLERANCE_DEG
                or em_err > ANALYTIC_ANGLE_TOLERANCE_DEG
            ):
                raise CTXIlluminationAuditError(
                    f"{label}: analytic vs ilumin mismatch "
                    f"(ph={ph_err}, inc={inc_err}, em={em_err} deg)"
                )
            record["sun_distance_km"] = float(np.linalg.norm(sun_pos))
            record["analytic_vs_ilumin_phase_diff_deg"] = ph_err
            record["analytic_vs_ilumin_incidence_diff_deg"] = inc_err
            record["analytic_vs_ilumin_emission_diff_deg"] = em_err

        return record

    def summarize(
        self,
        configs: tuple[tuple[str, str], ...] = CENTER_AUDIT_CONFIGS,
    ) -> dict:
        """Audit center illumination/L_s against c0a.dbf and corner ranges."""
        if (
            not isinstance(configs, (tuple, list))
            or len(configs) == 0
            or any(
                not isinstance(item, (tuple, list)) or len(item) != 2
                for item in configs
            )
        ):
            raise CTXIlluminationAuditError(
                "configs must be a non-empty sequence of (timing_convention, abcorr) pairs"
            )

        intersectors: dict[str, CTXEllipsoidIntersector] = {}
        for conv, _abcorr in configs:
            if conv not in intersectors:
                intersectors[conv] = self._build_intersector(conv)
        if "modeled_center" not in intersectors:
            intersectors["modeled_center"] = self._build_intersector("modeled_center")

        base_intersector = intersectors["modeled_center"]
        try:
            radii_list = base_intersector.body_bridge.bridge.mars_radii_km()
        except Exception as exc:
            raise CTXIlluminationAuditError(str(exc)) from exc
        radii = np.asarray(radii_list, dtype=float)

        geom = base_intersector.body_bridge.bridge.geometry
        layout = geom.propagator.integrator.ray_model.optical_model.layout
        line_count = geom.propagator.integrator.timing.line_count
        science_samples = layout.science_samples
        mid_line = line_count // 2 - 1
        mid_sample = science_samples // 2 - 1

        arch_em = float(self.archived_footprint["em_angle_deg"])
        arch_in = float(self.archived_footprint["in_angle_deg"])
        arch_ph = float(self.archived_footprint["ph_angle_deg"])
        arch_ls = float(self.archived_footprint["sol_long_deg"])

        center_comparisons = []
        max_analytic_err_deg = 0.0
        max_trgepc_diff_s = 0.0
        max_srfvec_diff_m = 0.0

        for conv, abcorr in configs:
            rec = self._evaluate_point(
                intersectors[conv], mid_line, mid_sample, abcorr, radii
            )
            em_diff = rec["emission_angle_deg"] - arch_em
            in_diff = rec["incidence_angle_deg"] - arch_in
            ph_diff = rec["phase_angle_deg"] - arch_ph
            ls_diff = _wrap_diff_deg_180(rec["solar_longitude_ls_deg"], arch_ls)

            if (
                abs(em_diff) > MAX_EMISSION_DIFF_DEG
                or abs(in_diff) > MAX_INCIDENCE_DIFF_DEG
                or abs(ph_diff) > MAX_PHASE_DIFF_DEG
                or abs(ls_diff) > MAX_SOL_LONG_DIFF_DEG
            ):
                raise CTXIlluminationAuditError(
                    f"Center DBF illumination angle diff exceeds sanity limit for "
                    f"({conv}, {abcorr}): em={em_diff}, in={in_diff}, ph={ph_diff}, ls={ls_diff}"
                )

            max_trgepc_diff_s = max(
                max_trgepc_diff_s, rec["sincpt_vs_ilumin_trgepc_diff_s"]
            )
            max_srfvec_diff_m = max(
                max_srfvec_diff_m, rec["sincpt_vs_ilumin_srfvec_diff_m"]
            )
            if abcorr == GEOMETRIC_ABCORR:
                max_analytic_err_deg = max(
                    max_analytic_err_deg,
                    rec["analytic_vs_ilumin_phase_diff_deg"],
                    rec["analytic_vs_ilumin_incidence_diff_deg"],
                    rec["analytic_vs_ilumin_emission_diff_deg"],
                )

            rec["diff_vs_dbf_deg"] = {
                "emission": em_diff,
                "incidence": in_diff,
                "phase": ph_diff,
                "solar_longitude_ls": ls_diff,
            }
            rec["all_within_0p005_deg"] = all(
                abs(v) <= 0.005 for v in (em_diff, in_diff, ph_diff, ls_diff)
            )
            center_comparisons.append(rec)

        corner_specs = (
            ("L0_S0", 0, 0),
            (f"L0_S{science_samples - 1}", 0, science_samples - 1),
            (
                f"L{line_count - 1}_S{science_samples - 1}",
                line_count - 1,
                science_samples - 1,
            ),
            (f"L{line_count - 1}_S0", line_count - 1, 0),
        )
        corner_samples = []
        for label, li, si in corner_specs:
            crec = self._evaluate_point(
                base_intersector, li, si, GEOMETRIC_ABCORR, radii
            )
            crec["corner_label"] = label
            corner_samples.append(crec)
            max_trgepc_diff_s = max(
                max_trgepc_diff_s, crec["sincpt_vs_ilumin_trgepc_diff_s"]
            )
            max_srfvec_diff_m = max(
                max_srfvec_diff_m, crec["sincpt_vs_ilumin_srfvec_diff_m"]
            )
            max_analytic_err_deg = max(
                max_analytic_err_deg,
                crec["analytic_vs_ilumin_phase_diff_deg"],
                crec["analytic_vs_ilumin_incidence_diff_deg"],
                crec["analytic_vs_ilumin_emission_diff_deg"],
            )

        corner_em = [c["emission_angle_deg"] for c in corner_samples]
        corner_in = [c["incidence_angle_deg"] for c in corner_samples]
        corner_ph = [c["phase_angle_deg"] for c in corner_samples]

        return {
            "audit_kind": "mro_ctx_t01_illumination_and_seasonal_audit",
            "product_id": PRODUCT_ID,
            "source_frame": "MRO_CTX",
            "inertial_frame": INERTIAL_FRAME,
            "mars_fixed_frame": MARS_FIXED_FRAME,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "observer_body": MARS_BODY_CENTER_ID,
            "observer_name": MARS_BODY_CENTER_NAME,
            "sun_body": SUN_BODY_NAME,
            "surface_method": ELLIPSOID_METHOD,
            "detector_layout": {
                "stored_samples": int(layout.stored_samples),
                "sampling_factor": int(layout.sampling_factor),
                "sample_first_pixel": int(layout.sample_first_pixel),
                "detector_samples": int(layout.detector_samples),
                "detector_lines": int(layout.detector_lines),
                "science_samples_modeled": int(science_samples),
                "extra_stored_columns": int(layout.stored_samples) - int(science_samples),
            },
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
            "archived_ode_fingerprints": {
                "zip_bytes": ARCHIVED_ZIP_BYTES,
                "zip_local_sha256": ARCHIVED_ZIP_SHA256,
                "kml_bytes": ARCHIVED_KML_BYTES,
                "kml_local_sha256": ARCHIVED_KML_SHA256,
            },
            "archived_dbf_angles_deg": {
                "emission": arch_em,
                "incidence": arch_in,
                "phase": arch_ph,
                "solar_longitude_ls": arch_ls,
            },
            "max_analytic_vs_ilumin_angle_diff_deg": max_analytic_err_deg,
            "max_sincpt_vs_ilumin_trgepc_diff_s": max_trgepc_diff_s,
            "max_sincpt_vs_ilumin_srfvec_diff_m": max_srfvec_diff_m,
            "corner_angle_ranges_none_deg": {
                "emission": [min(corner_em), max(corner_em)],
                "incidence": [min(corner_in), max(corner_in)],
                "phase": [min(corner_ph), max(corner_ph)],
            },
            "center_comparisons": center_comparisons,
            "corner_samples_modeled_center_none": corner_samples,
            "mar063_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "archived_ode_footprint_fingerprints_verified": True,
            "mars_triaxial_radii_loaded": True,
            "mars_body_center_499_resolved": True,
            "triaxial_ellipsoid_intersection_completed": True,
            "solar_ephemeris_sun_to_mars_resolved": True,
            "center_illumination_audit_completed": True,
            "analytic_vs_ilumin_closure_verified": True,
            "archived_dbf_angles_compared": True,
            "archived_illumination_parity_verified": False,
            "archived_footprint_parity_verified": False,
            "archived_ga_variant_planetographic_verified": False,
            "archived_derivation_method_verified": False,
            "de421_planetary_ephemeris_compared": False,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "dem_terrain_intersection_completed": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_illumination(
    spice_root=ROOT,
    ode_root=ODE_ROOT,
    *,
    configs: tuple[tuple[str, str], ...] = CENTER_AUDIT_CONFIGS,
    spice_api=None,
) -> dict:
    """Load 8 verified SPICE kernels and c0a.dbf metadata, audit angles, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    try:
        archived = _load_archived_footprint(Path(ode_root))
    except CTXFootprintComparisonAuditError as exc:
        raise CTXIlluminationAuditError(str(exc)) from exc

    spice_root = Path(spice_root)
    kernel_root = spice_root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXIlluminationAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXIlluminationAuditError(str(exc)) from exc
        paths.append(path)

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
            raise CTXIlluminationAuditError("Unexpected furnished kernel inventory")

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXIlluminationAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        auditor = CTXIlluminationAuditor(
            spice_api=spice_api,
            archived_footprint=archived,
        )
        summary = auditor.summarize(configs=configs)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXIlluminationAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_illumination(), indent=2))


if __name__ == "__main__":
    main()