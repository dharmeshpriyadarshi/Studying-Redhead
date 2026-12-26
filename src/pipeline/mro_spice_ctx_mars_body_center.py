"""Per-line MRO CTX Mars body-center (499) geometry and barycenter-bridge audit.

Extends the Commit 29 instantaneous IAU_MARS frame bridge with mar063.bsp
to resolve MRO (-74) ray origins relative to Mars body center 499 (MARS)
in both J2000 and instantaneous IAU_MARS (abcorr="NONE"), cross-check
vector closure against observer 4 (MARS BARYCENTER), verify frame rotation
consistency, and quantify the 4 <-> 499 offset and off-nadir shift.

Does not apply light-time or stellar aberration corrections, certify
independent NASA checksums, establish ISIS parity, or perform Mars
surface intersection.
"""

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_ctx_mars_fixed_bridge as bridge_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION,
    CTXInertialGeometryAuditError,
    CTXInertialLineGeometry,
    OBSERVER_BODY as BARYCENTER_BODY,
    OBSERVER_NAME as BARYCENTER_NAME,
    ROOT,
    TARGET_BODY,
    _validated_state,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    ROTATION_TOLERANCE,
    TARGET_FRAME as INERTIAL_FRAME,
    _angle_deg,
    _default_t01_integrator,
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
    POSITION_CONSISTENCY_TOLERANCE_KM,
    _validated_position,
)


MAR_SPK_NAME = "mar063.bsp"
MAR_SPK_BYTES = 74976256
MAR_SPK_SHA256 = (
    "57de9b0969f42756cb63b9a19300e58d"
    "5ab96afeed1ea89e6e20a3a1cadbdfb1"
)

MARS_BODY_CENTER_ID = "499"
MARS_BODY_CENTER_NAME = "MARS"
BARYCENTER_CLOSURE_TOLERANCE_KM = 1e-6

KERNELS = bridge_mod.KERNELS + (
    ("spk", MAR_SPK_NAME, MAR_SPK_BYTES, MAR_SPK_SHA256),
)

EXPECTED_SPK_KERNEL_COUNT = 2


class CTXMarsBodyCenterAuditError(RuntimeError):
    """Invalid Mars body-center (499) bridge inputs, states, kernels, or pool state."""


@dataclass(frozen=True)
class CTXMarsBodyCenterBridge:
    """Resolves MRO (-74) states relative to Mars body center (499) atop Commit 29."""

    bridge: CTXMarsFixedFrameBridge
    body_center_body: str = MARS_BODY_CENTER_ID
    body_center_name: str = MARS_BODY_CENTER_NAME

    def __post_init__(self):
        if not isinstance(self.bridge, CTXMarsFixedFrameBridge):
            raise CTXMarsBodyCenterAuditError(
                "Invalid CTX Mars-fixed frame bridge instance"
            )
        if (
            not isinstance(self.body_center_body, str)
            or not self.body_center_body.strip()
        ):
            raise CTXMarsBodyCenterAuditError("Invalid Mars body-center identifier")
        if (
            not isinstance(self.body_center_name, str)
            or not self.body_center_name.strip()
        ):
            raise CTXMarsBodyCenterAuditError("Invalid Mars body-center name")

    def body_center_state_for_line(
        self,
        line_index: int,
        *,
        matrices: dict | None = None,
        bary_j2000_state: dict | None = None,
        bary_iau_state: dict | None = None,
    ) -> dict:
        """Query MRO state relative to Mars (499) and verify 4 <-> 499 vector closure."""
        try:
            mats = (
                matrices
                if matrices is not None
                else self.bridge.frame_matrices_for_line(line_index)
            )
            bary_j2000 = (
                bary_j2000_state
                if bary_j2000_state is not None
                else self.bridge.geometry.spacecraft_state_for_line(line_index)
            )
            bary_iau = (
                bary_iau_state
                if bary_iau_state is not None
                else self.bridge.position_iau_mars_for_line(
                    line_index,
                    j2000_state=bary_j2000,
                    r_j2000_to_iau=mats["r_j2000_to_iau"],
                )
            )
        except (CTXInertialGeometryAuditError, CTXMarsFixedBridgeAuditError) as exc:
            raise CTXMarsBodyCenterAuditError(str(exc)) from exc

        epoch_et = bary_j2000["epoch_et_tdb_seconds"]
        geom = self.bridge.geometry
        spice_api = geom.propagator.spice_api
        inertial_frame = geom.propagator.target_frame
        mars_fixed_frame = self.bridge.mars_fixed_frame
        abcorr = geom.aberration_correction
        r_j2000_to_iau = mats["r_j2000_to_iau"]

        try:
            pos_j2000_499, vel_j2000_499, lt_j2000_499 = _validated_state(
                spice_api.spkezr(
                    geom.target_body,
                    epoch_et,
                    inertial_frame,
                    abcorr,
                    self.body_center_body,
                ),
                f"spkezr({geom.target_body}, {inertial_frame}, line={line_index}, obs={self.body_center_body})",
            )
            pos_iau_499, lt_iau_499 = _validated_position(
                spice_api.spkpos(
                    geom.target_body,
                    epoch_et,
                    mars_fixed_frame,
                    abcorr,
                    self.body_center_body,
                ),
                f"spkpos({geom.target_body}, {mars_fixed_frame}, line={line_index}, obs={self.body_center_body})",
            )
            offset_j2000, _ = _validated_position(
                spice_api.spkpos(
                    self.body_center_body,
                    epoch_et,
                    inertial_frame,
                    abcorr,
                    geom.observer_body,
                ),
                f"spkpos({self.body_center_body}, {inertial_frame}, line={line_index}, obs={geom.observer_body})",
            )
            offset_iau, _ = _validated_position(
                spice_api.spkpos(
                    self.body_center_body,
                    epoch_et,
                    mars_fixed_frame,
                    abcorr,
                    geom.observer_body,
                ),
                f"spkpos({self.body_center_body}, {mars_fixed_frame}, line={line_index}, obs={geom.observer_body})",
            )
        except (CTXInertialGeometryAuditError, CTXMarsFixedBridgeAuditError) as exc:
            raise CTXMarsBodyCenterAuditError(str(exc)) from exc

        pos_rot_err_km = float(
            np.linalg.norm((r_j2000_to_iau @ pos_j2000_499) - pos_iau_499)
        )
        if pos_rot_err_km > POSITION_CONSISTENCY_TOLERANCE_KM:
            raise CTXMarsBodyCenterAuditError(
                f"Body-center IAU_MARS position rotation mismatch at line {line_index}: {pos_rot_err_km} km"
            )

        offset_rot_err_km = float(
            np.linalg.norm((r_j2000_to_iau @ offset_j2000) - offset_iau)
        )
        if offset_rot_err_km > POSITION_CONSISTENCY_TOLERANCE_KM:
            raise CTXMarsBodyCenterAuditError(
                f"499-wrt-4 offset rotation mismatch at line {line_index}: {offset_rot_err_km} km"
            )

        pos_j2000_4 = np.asarray(bary_j2000["position_j2000_km"], dtype=float)
        pos_iau_4 = np.asarray(bary_iau["position_iau_mars_km"], dtype=float)

        closure_j2000_km = float(
            np.linalg.norm((pos_j2000_4 - offset_j2000) - pos_j2000_499)
        )
        if closure_j2000_km > BARYCENTER_CLOSURE_TOLERANCE_KM:
            raise CTXMarsBodyCenterAuditError(
                f"J2000 4<->499 vector closure mismatch at line {line_index}: {closure_j2000_km} km"
            )

        closure_iau_km = float(
            np.linalg.norm((pos_iau_4 - offset_iau) - pos_iau_499)
        )
        if closure_iau_km > BARYCENTER_CLOSURE_TOLERANCE_KM:
            raise CTXMarsBodyCenterAuditError(
                f"IAU_MARS 4<->499 vector closure mismatch at line {line_index}: {closure_iau_km} km"
            )

        radius_499_km = float(np.linalg.norm(pos_j2000_499))
        speed_499_km_s = float(np.linalg.norm(vel_j2000_499))
        barycenter_offset_m = float(np.linalg.norm(offset_iau)) * 1000.0
        radius_delta_m = (radius_499_km - bary_j2000["radius_km"]) * 1000.0

        inward_j2000_499 = -pos_j2000_499 / radius_499_km
        inward_iau_499 = -pos_iau_499 / float(np.linalg.norm(pos_iau_499))

        return {
            "line_index": line_index,
            "epoch_et_tdb_seconds": epoch_et,
            "target_body": geom.target_body,
            "observer_body": self.body_center_body,
            "observer_name": self.body_center_name,
            "barycenter_body": geom.observer_body,
            "aberration_correction": abcorr,
            "position_j2000_499_km": [float(c) for c in pos_j2000_499],
            "velocity_j2000_499_km_s": [float(c) for c in vel_j2000_499],
            "position_iau_mars_499_km": [float(c) for c in pos_iau_499],
            "radius_499_km": radius_499_km,
            "radius_delta_from_barycenter_m": radius_delta_m,
            "speed_499_km_s": speed_499_km_s,
            "light_time_j2000_seconds": lt_j2000_499,
            "light_time_iau_mars_seconds": lt_iau_499,
            "mars_499_wrt_4_j2000_km": [float(c) for c in offset_j2000],
            "mars_499_wrt_4_iau_mars_km": [float(c) for c in offset_iau],
            "barycenter_offset_magnitude_m": barycenter_offset_m,
            "position_rotation_consistency_km": pos_rot_err_km,
            "offset_rotation_consistency_km": offset_rot_err_km,
            "barycenter_closure_error_j2000_km": closure_j2000_km,
            "barycenter_closure_error_iau_mars_km": closure_iau_km,
            "frame_composition_error": mats["composition_error"],
            "inward_body_center_unit_j2000": [float(c) for c in inward_j2000_499],
            "inward_body_center_unit_iau_mars": [float(c) for c in inward_iau_499],
        }

    def sample_line_body_center(
        self,
        line_index: int,
        science_index: int,
        *,
        matrices: dict | None = None,
        bary_j2000_state: dict | None = None,
        bary_iau_state: dict | None = None,
        body_center_state: dict | None = None,
    ) -> dict:
        """Pair Mars-body-centered (499) ray origin with propagated J2000/IAU_MARS rays."""
        try:
            mats = (
                matrices
                if matrices is not None
                else self.bridge.frame_matrices_for_line(line_index)
            )
            fixed_sample = self.bridge.sample_line_mars_fixed(
                line_index,
                science_index,
                matrices=mats,
                j2000_state=bary_j2000_state,
                iau_state=bary_iau_state,
            )
        except CTXMarsFixedBridgeAuditError as exc:
            raise CTXMarsBodyCenterAuditError(str(exc)) from exc

        body_state = (
            body_center_state
            if body_center_state is not None
            else self.body_center_state_for_line(
                line_index,
                matrices=mats,
                bary_j2000_state=bary_j2000_state,
                bary_iau_state=bary_iau_state,
            )
        )

        ray_j2000 = np.asarray(fixed_sample["ray_j2000"], dtype=float)
        ray_iau = np.asarray(fixed_sample["ray_iau_mars"], dtype=float)
        inward_j2000_499 = np.asarray(
            body_state["inward_body_center_unit_j2000"], dtype=float
        )
        inward_iau_499 = np.asarray(
            body_state["inward_body_center_unit_iau_mars"], dtype=float
        )

        nadir_499_j2000_deg = _angle_deg(ray_j2000, inward_j2000_499)
        nadir_499_iau_deg = _angle_deg(ray_iau, inward_iau_499)
        invariance_err_deg = abs(nadir_499_iau_deg - nadir_499_j2000_deg)
        if invariance_err_deg > ROTATION_TOLERANCE:
            raise CTXMarsBodyCenterAuditError(
                f"Body-center off-nadir angle not preserved across IAU_MARS rotation at line {line_index}"
            )

        nadir_shift_deg = (
            nadir_499_iau_deg
            - fixed_sample["angle_from_barycenter_nadir_iau_mars_deg"]
        )

        return {
            "line_index": fixed_sample["line_index"],
            "science_index": fixed_sample["science_index"],
            "timing_convention": fixed_sample["timing_convention"],
            "offset_seconds": fixed_sample["offset_seconds"],
            "epoch_et_tdb_seconds": fixed_sample["epoch_et_tdb_seconds"],
            "source_frame": fixed_sample["source_frame"],
            "inertial_frame": fixed_sample["inertial_frame"],
            "mars_fixed_frame": fixed_sample["mars_fixed_frame"],
            "observer_body": body_state["observer_body"],
            "observer_name": body_state["observer_name"],
            "aberration_correction": body_state["aberration_correction"],
            "ray_origin_j2000_499_km": body_state["position_j2000_499_km"],
            "ray_origin_iau_mars_499_km": body_state["position_iau_mars_499_km"],
            "ray_mro_ctx": fixed_sample["ray_mro_ctx"],
            "ray_j2000": fixed_sample["ray_j2000"],
            "ray_iau_mars": fixed_sample["ray_iau_mars"],
            "ray_iau_mars_norm_error": fixed_sample["ray_iau_mars_norm_error"],
            "angle_from_boresight_deg": fixed_sample["angle_from_boresight_deg"],
            "angle_from_barycenter_nadir_iau_mars_deg": fixed_sample[
                "angle_from_barycenter_nadir_iau_mars_deg"
            ],
            "angle_from_mars_body_center_nadir_j2000_deg": nadir_499_j2000_deg,
            "angle_from_mars_body_center_nadir_iau_mars_deg": nadir_499_iau_deg,
            "body_center_nadir_invariance_error_deg": invariance_err_deg,
            "barycenter_to_body_center_nadir_shift_deg": nadir_shift_deg,
        }

    def summarize_lines(
        self,
        science_indices: tuple[int, ...] = (0, 2499, 4999),
    ) -> dict:
        """Build a full T01 Mars body-center (499) and 4 <-> 499 closure audit."""
        if (
            not isinstance(science_indices, (tuple, list))
            or len(science_indices) < 2
            or any(type(idx) is not int for idx in science_indices)
        ):
            raise CTXMarsBodyCenterAuditError(
                "science_indices must contain at least two integer indices"
            )

        try:
            radii_km = self.bridge.mars_radii_km()
        except CTXMarsFixedBridgeAuditError as exc:
            raise CTXMarsBodyCenterAuditError(str(exc)) from exc
        flattening_ac = (radii_km[0] - radii_km[2]) / radii_km[0]

        geom = self.bridge.geometry
        line_count = geom.propagator.integrator.timing.line_count
        sampled_lines = (0, line_count // 2 - 1, line_count - 1)
        mid_sci_idx = science_indices[len(science_indices) // 2]

        line_states_499 = []
        samples = []
        positions_j2000_499 = {}
        positions_iau_499 = {}
        center_rays_iau = {}
        offset_magnitudes_m = []

        max_comp_err = 0.0
        max_pos_rot_err_km = 0.0
        max_offset_rot_err_km = 0.0
        max_closure_j2000_km = 0.0
        max_closure_iau_km = 0.0
        max_norm_err = 0.0
        max_fov_err_deg = 0.0
        max_nadir_inv_err_deg = 0.0

        for line_idx in sampled_lines:
            try:
                mats = self.bridge.frame_matrices_for_line(line_idx)
                bary_j2000 = geom.spacecraft_state_for_line(line_idx)
                bary_iau = self.bridge.position_iau_mars_for_line(
                    line_idx,
                    j2000_state=bary_j2000,
                    r_j2000_to_iau=mats["r_j2000_to_iau"],
                )
            except (CTXInertialGeometryAuditError, CTXMarsFixedBridgeAuditError) as exc:
                raise CTXMarsBodyCenterAuditError(str(exc)) from exc

            body_state = self.body_center_state_for_line(
                line_idx,
                matrices=mats,
                bary_j2000_state=bary_j2000,
                bary_iau_state=bary_iau,
            )
            line_states_499.append(body_state)

            positions_j2000_499[line_idx] = np.asarray(
                body_state["position_j2000_499_km"], dtype=float
            )
            positions_iau_499[line_idx] = np.asarray(
                body_state["position_iau_mars_499_km"], dtype=float
            )
            offset_magnitudes_m.append(body_state["barycenter_offset_magnitude_m"])

            max_comp_err = max(max_comp_err, body_state["frame_composition_error"])
            max_pos_rot_err_km = max(
                max_pos_rot_err_km, body_state["position_rotation_consistency_km"]
            )
            max_offset_rot_err_km = max(
                max_offset_rot_err_km, body_state["offset_rotation_consistency_km"]
            )
            max_closure_j2000_km = max(
                max_closure_j2000_km, body_state["barycenter_closure_error_j2000_km"]
            )
            max_closure_iau_km = max(
                max_closure_iau_km, body_state["barycenter_closure_error_iau_mars_km"]
            )

            line_records = {}
            for sci_idx in science_indices:
                rec = self.sample_line_body_center(
                    line_idx,
                    sci_idx,
                    matrices=mats,
                    bary_j2000_state=bary_j2000,
                    bary_iau_state=bary_iau,
                    body_center_state=body_state,
                )
                samples.append(rec)
                line_records[sci_idx] = rec
                max_norm_err = max(max_norm_err, rec["ray_iau_mars_norm_error"])
                max_nadir_inv_err_deg = max(
                    max_nadir_inv_err_deg,
                    rec["body_center_nadir_invariance_error_deg"],
                )

            left_rec = line_records[science_indices[0]]
            right_rec = line_records[science_indices[-1]]
            fov_ctx = _angle_deg(
                np.asarray(left_rec["ray_mro_ctx"], dtype=float),
                np.asarray(right_rec["ray_mro_ctx"], dtype=float),
            )
            fov_iau = _angle_deg(
                np.asarray(left_rec["ray_iau_mars"], dtype=float),
                np.asarray(right_rec["ray_iau_mars"], dtype=float),
            )
            fov_diff = abs(fov_iau - fov_ctx)
            if fov_diff > ROTATION_TOLERANCE:
                raise CTXMarsBodyCenterAuditError(
                    f"Cross-track FOV angle not preserved in IAU_MARS at line {line_idx}"
                )
            max_fov_err_deg = max(max_fov_err_deg, fov_diff)
            center_rays_iau[line_idx] = np.asarray(
                line_records[mid_sci_idx]["ray_iau_mars"], dtype=float
            )

        p0_j2000 = positions_j2000_499[sampled_lines[0]]
        pe_j2000 = positions_j2000_499[sampled_lines[2]]
        orbital_arc_j2000_499_deg = _angle_deg(
            p0_j2000 / np.linalg.norm(p0_j2000),
            pe_j2000 / np.linalg.norm(pe_j2000),
        )

        p0_iau = positions_iau_499[sampled_lines[0]]
        pm_iau = positions_iau_499[sampled_lines[1]]
        pe_iau = positions_iau_499[sampled_lines[2]]
        disp_mid_iau_km = float(np.linalg.norm(pm_iau - p0_iau))
        disp_end_iau_km = float(np.linalg.norm(pe_iau - p0_iau))

        drift_mid_deg = _angle_deg(
            center_rays_iau[sampled_lines[0]],
            center_rays_iau[sampled_lines[1]],
        )
        drift_end_deg = _angle_deg(
            center_rays_iau[sampled_lines[0]],
            center_rays_iau[sampled_lines[2]],
        )

        return {
            "audit_kind": "mro_ctx_t01_mars_body_center_499_geometry",
            "product_id": "T01_000883_2006_XI_20N281W",
            "timing_convention": geom.propagator.integrator.timing_convention,
            "source_frame": geom.propagator.integrator.ray_model.frame_name,
            "inertial_frame": geom.propagator.target_frame,
            "mars_fixed_frame": self.bridge.mars_fixed_frame,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "target_body": geom.target_body,
            "observer_body": self.body_center_body,
            "observer_name": self.body_center_name,
            "barycenter_body": geom.observer_body,
            "barycenter_name": BARYCENTER_NAME,
            "aberration_correction": geom.aberration_correction,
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
                "radii_km": radii_km,
                "polar_flattening_ac": flattening_ac,
            },
            "line_count": line_count,
            "science_samples": geom.propagator.integrator.ray_model.optical_model.layout.science_samples,
            "sampled_lines": list(sampled_lines),
            "sampled_science_indices": list(science_indices),
            "min_barycenter_offset_m": min(offset_magnitudes_m),
            "max_barycenter_offset_m": max(offset_magnitudes_m),
            "max_frame_composition_error": max_comp_err,
            "max_position_rotation_consistency_km": max_pos_rot_err_km,
            "max_offset_rotation_consistency_km": max_offset_rot_err_km,
            "max_barycenter_closure_error_j2000_km": max_closure_j2000_km,
            "max_barycenter_closure_error_iau_mars_km": max_closure_iau_km,
            "max_unit_norm_error": max_norm_err,
            "max_fov_preservation_error_deg": max_fov_err_deg,
            "max_body_center_nadir_invariance_error_deg": max_nadir_inv_err_deg,
            "orbital_arc_j2000_499_start_to_end_deg": orbital_arc_j2000_499_deg,
            "displacement_iau_mars_499_start_to_mid_km": disp_mid_iau_km,
            "displacement_iau_mars_499_start_to_end_km": disp_end_iau_km,
            "center_ray_science_index": mid_sci_idx,
            "center_ray_iau_mars_drift_start_to_mid_deg": drift_mid_deg,
            "center_ray_iau_mars_drift_start_to_end_deg": drift_end_deg,
            "line_states_499": line_states_499,
            "samples": samples,
            "mar063_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "mars_triaxial_radii_loaded": True,
            "mars_body_center_499_resolved": True,
            "barycenter_vector_closure_verified": True,
            "instantaneous_iau_mars_rotation_applied": True,
            "frame_composition_consistent": True,
            "rigid_rotation_invariance_verified": True,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "light_time_and_aberration_applied": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "surface_intersection_completed": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_mars_body_center(
    root=ROOT,
    *,
    timing_convention: str = "modeled_center",
    science_indices: tuple[int, ...] = (0, 2499, 4999),
    spice_api=None,
) -> dict:
    """Load 8 verified T01 kernels (with mar063.bsp), audit 499 bridge, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    root = Path(root)
    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXMarsBodyCenterAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXMarsBodyCenterAuditError(str(exc)) from exc
        paths.append(path)

    try:
        integrator = _default_t01_integrator(timing_convention=timing_convention)
    except CTXInertialRayAuditError as exc:
        raise CTXMarsBodyCenterAuditError(str(exc)) from exc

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
            raise CTXMarsBodyCenterAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXMarsBodyCenterAuditError(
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
            aberration_correction=ABERRATION_CORRECTION,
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
        summary = body_bridge.summarize_lines(science_indices=science_indices)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXMarsBodyCenterAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_mars_body_center(), indent=2))


if __name__ == "__main__":
    main()