"""Per-line MRO CTX inertial (J2000) ray-origin and state geometry audit.

Pairs per-line MRO (-74) inertial position and velocity vectors from
mro_psp1.bsp (relative to its native SPK center 4 / MARS BARYCENTER,
abcorr="NONE") with per-line J2000 camera rays from
CTXInertialRayPropagator.

Does not resolve Mars body center (499), Mars-fixed (IAU_MARS)
orientation, light-time or aberration corrections, independent
trajectory/pointing accuracy, ISIS parity, or surface intersection.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_ctx_inertial_rays as inertial
from src.pipeline import mro_spice_ctx_pointing as pointing
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline import mro_spice_t01_navigation as navigation
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    EXPECTED_FRAME_IDS,
    ROTATION_TOLERANCE,
    TARGET_FRAME,
    _angle_deg,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_ray_timing import CTXRayTimingAuditError


ROOT = pointing.ROOT
TARGET_BODY = str(navigation.SPK_ID)
OBSERVER_BODY = "4"
OBSERVER_NAME = "MARS BARYCENTER"
ABERRATION_CORRECTION = "NONE"

KERNELS = pointing.KERNELS + (
    (
        "spk",
        navigation.SPK_NAME,
        navigation.SPK_BYTES,
        navigation.SPK_SHA256,
    ),
)


class CTXInertialGeometryAuditError(RuntimeError):
    """Invalid CTX inertial geometry inputs, states, kernels, or pool state."""


def _validated_state(raw_result, label: str) -> tuple[np.ndarray, np.ndarray, float]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 2:
        raise CTXInertialGeometryAuditError(
            f"{label}: expected (state, light_time) pair from spkezr"
        )

    raw_state, raw_lt = raw_result
    state = np.asarray(raw_state, dtype=float)
    if state.shape != (6,) or not np.all(np.isfinite(state)):
        raise CTXInertialGeometryAuditError(f"{label}: invalid 6-element state vector")

    if isinstance(raw_lt, bool):
        raise CTXInertialGeometryAuditError(f"{label}: invalid light-time type")
    try:
        light_time = float(raw_lt)
    except (TypeError, ValueError) as exc:
        raise CTXInertialGeometryAuditError(
            f"{label}: non-numeric light-time value"
        ) from exc
    if not math.isfinite(light_time) or light_time < 0.0:
        raise CTXInertialGeometryAuditError(f"{label}: invalid light-time value")

    pos = state[:3]
    vel = state[3:]
    if float(np.linalg.norm(pos)) <= 0.0:
        raise CTXInertialGeometryAuditError(f"{label}: zero position magnitude")
    if float(np.linalg.norm(vel)) <= 0.0:
        raise CTXInertialGeometryAuditError(f"{label}: zero velocity magnitude")

    return pos, vel, light_time


@dataclass(frozen=True)
class CTXInertialLineGeometry:
    """Pairs J2000 MRO spacecraft state vectors with propagated CTX rays."""

    propagator: CTXInertialRayPropagator
    target_body: str = TARGET_BODY
    observer_body: str = OBSERVER_BODY
    aberration_correction: str = ABERRATION_CORRECTION

    def __post_init__(self):
        if not isinstance(self.propagator, CTXInertialRayPropagator):
            raise CTXInertialGeometryAuditError(
                "Invalid CTX inertial-ray propagator"
            )
        if not callable(getattr(self.propagator.spice_api, "spkezr", None)):
            raise CTXInertialGeometryAuditError("SPICE API must expose spkezr")
        if not isinstance(self.target_body, str) or not self.target_body.strip():
            raise CTXInertialGeometryAuditError("Invalid target body identifier")
        if not isinstance(self.observer_body, str) or not self.observer_body.strip():
            raise CTXInertialGeometryAuditError("Invalid observer body identifier")
        if self.aberration_correction != ABERRATION_CORRECTION:
            raise CTXInertialGeometryAuditError(
                "Only geometric abcorr='NONE' is permitted in this audit layer"
            )

    def spacecraft_state_for_line(self, line_index: int) -> dict:
        """Query and validate the MRO J2000 state at a zero-based line epoch."""
        try:
            epoch_et = self.propagator.integrator.epoch_et_for_line(line_index)
        except CTXRayTimingAuditError as exc:
            raise CTXInertialGeometryAuditError(str(exc)) from exc

        raw = self.propagator.spice_api.spkezr(
            self.target_body,
            epoch_et,
            self.propagator.target_frame,
            self.aberration_correction,
            self.observer_body,
        )
        pos, vel, light_time = _validated_state(
            raw,
            f"spkezr({self.target_body}, line={line_index}, obs={self.observer_body})",
        )
        radius_km = float(np.linalg.norm(pos))
        speed_km_s = float(np.linalg.norm(vel))
        inward_unit = -pos / radius_km

        return {
            "line_index": line_index,
            "epoch_et_tdb_seconds": epoch_et,
            "target_body": self.target_body,
            "observer_body": self.observer_body,
            "frame": self.propagator.target_frame,
            "aberration_correction": self.aberration_correction,
            "position_j2000_km": [float(c) for c in pos],
            "velocity_j2000_km_s": [float(c) for c in vel],
            "radius_km": radius_km,
            "speed_km_s": speed_km_s,
            "light_time_seconds": light_time,
            "inward_barycenter_unit_j2000": [float(c) for c in inward_unit],
        }

    def sample_line_geometry(
        self,
        line_index: int,
        science_index: int,
        *,
        rotation_matrix: np.ndarray | None = None,
        state_record: dict | None = None,
    ) -> dict:
        """Pair a line's spacecraft state with a propagated J2000 camera ray."""
        try:
            ray_rec = self.propagator.propagate_line_ray(
                line_index,
                science_index,
                rotation_matrix=rotation_matrix,
            )
        except CTXInertialRayAuditError as exc:
            raise CTXInertialGeometryAuditError(str(exc)) from exc

        state = (
            state_record
            if state_record is not None
            else self.spacecraft_state_for_line(line_index)
        )
        ray_j2000 = np.asarray(ray_rec["ray_j2000"], dtype=float)
        inward_unit = np.asarray(state["inward_barycenter_unit_j2000"], dtype=float)
        off_bary_nadir_deg = _angle_deg(ray_j2000, inward_unit)

        return {
            "line_index": ray_rec["line_index"],
            "science_index": ray_rec["science_index"],
            "timing_convention": ray_rec["timing_convention"],
            "offset_seconds": ray_rec["offset_seconds"],
            "epoch_et_tdb_seconds": ray_rec["epoch_et_tdb_seconds"],
            "source_frame": ray_rec["source_frame"],
            "target_frame": ray_rec["target_frame"],
            "observer_body": state["observer_body"],
            "aberration_correction": state["aberration_correction"],
            "ray_origin_j2000_km": state["position_j2000_km"],
            "spacecraft_velocity_j2000_km_s": state["velocity_j2000_km_s"],
            "radius_km": state["radius_km"],
            "speed_km_s": state["speed_km_s"],
            "ray_mro_ctx": ray_rec["ray_mro_ctx"],
            "ray_j2000": ray_rec["ray_j2000"],
            "ray_j2000_norm_error": ray_rec["ray_j2000_norm_error"],
            "angle_from_boresight_deg": ray_rec["angle_from_boresight_deg"],
            "angle_from_barycenter_nadir_deg": off_bary_nadir_deg,
        }

    def summarize_lines(
        self,
        science_indices: tuple[int, ...] = (0, 2499, 4999),
    ) -> dict:
        """Build a paired T01 inertial ray-origin and ray-direction audit."""
        if (
            not isinstance(science_indices, (tuple, list))
            or len(science_indices) < 2
            or any(type(idx) is not int for idx in science_indices)
        ):
            raise CTXInertialGeometryAuditError(
                "science_indices must contain at least two integer indices"
            )

        line_count = self.propagator.integrator.timing.line_count
        sampled_lines = (0, line_count // 2 - 1, line_count - 1)
        mid_sci_idx = science_indices[len(science_indices) // 2]

        line_states = []
        samples = []
        positions = {}
        center_rays = {}
        max_norm_error = 0.0
        max_fov_error_deg = 0.0

        for line_idx in sampled_lines:
            try:
                rot = self.propagator.rotation_matrix_for_line(line_idx)
            except CTXInertialRayAuditError as exc:
                raise CTXInertialGeometryAuditError(str(exc)) from exc

            state = self.spacecraft_state_for_line(line_idx)
            line_states.append(state)
            positions[line_idx] = np.asarray(state["position_j2000_km"], dtype=float)

            line_records = {}
            for sci_idx in science_indices:
                rec = self.sample_line_geometry(
                    line_idx,
                    sci_idx,
                    rotation_matrix=rot,
                    state_record=state,
                )
                samples.append(rec)
                line_records[sci_idx] = rec
                max_norm_error = max(max_norm_error, rec["ray_j2000_norm_error"])

            left_rec = line_records[science_indices[0]]
            right_rec = line_records[science_indices[-1]]
            fov_ctx = _angle_deg(
                np.asarray(left_rec["ray_mro_ctx"], dtype=float),
                np.asarray(right_rec["ray_mro_ctx"], dtype=float),
            )
            fov_j2000 = _angle_deg(
                np.asarray(left_rec["ray_j2000"], dtype=float),
                np.asarray(right_rec["ray_j2000"], dtype=float),
            )
            fov_diff = abs(fov_j2000 - fov_ctx)
            if fov_diff > ROTATION_TOLERANCE:
                raise CTXInertialGeometryAuditError(
                    f"Cross-track FOV angle not preserved at line {line_idx}"
                )
            max_fov_error_deg = max(max_fov_error_deg, fov_diff)
            center_rays[line_idx] = np.asarray(
                line_records[mid_sci_idx]["ray_j2000"], dtype=float
            )

        p0 = positions[sampled_lines[0]]
        pm = positions[sampled_lines[1]]
        pe = positions[sampled_lines[2]]
        disp_mid_km = float(np.linalg.norm(pm - p0))
        disp_end_km = float(np.linalg.norm(pe - p0))
        orbital_arc_deg = _angle_deg(
            p0 / np.linalg.norm(p0),
            pe / np.linalg.norm(pe),
        )
        drift_mid_deg = _angle_deg(
            center_rays[sampled_lines[0]],
            center_rays[sampled_lines[1]],
        )
        drift_end_deg = _angle_deg(
            center_rays[sampled_lines[0]],
            center_rays[sampled_lines[2]],
        )

        return {
            "audit_kind": "mro_ctx_t01_inertial_ray_geometry",
            "product_id": "T01_000883_2006_XI_20N281W",
            "timing_convention": self.propagator.integrator.timing_convention,
            "source_frame": self.propagator.integrator.ray_model.frame_name,
            "target_frame": self.propagator.target_frame,
            "target_body": self.target_body,
            "observer_body": self.observer_body,
            "observer_name": OBSERVER_NAME,
            "aberration_correction": self.aberration_correction,
            "line_count": line_count,
            "science_samples": self.propagator.integrator.ray_model.optical_model.layout.science_samples,
            "sampled_lines": list(sampled_lines),
            "sampled_science_indices": list(science_indices),
            "max_unit_norm_error": max_norm_error,
            "max_fov_preservation_error_deg": max_fov_error_deg,
            "displacement_start_to_mid_km": disp_mid_km,
            "displacement_start_to_end_km": disp_end_km,
            "orbital_arc_start_to_end_deg": orbital_arc_deg,
            "center_ray_science_index": mid_sci_idx,
            "center_ray_drift_start_to_mid_deg": drift_mid_deg,
            "center_ray_drift_start_to_end_deg": drift_end_deg,
            "line_states": line_states,
            "samples": samples,
            "per_line_j2000_state_queried": True,
            "per_line_j2000_rotation_applied": True,
            "rigid_rotation_invariance_verified": True,
            "mars_body_center_499_resolved": False,
            "mars_fixed_geometry_verified": False,
            "light_time_and_aberration_applied": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "surface_intersection_completed": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_inertial_geometry(
    root=ROOT,
    *,
    timing_convention: str = "modeled_center",
    science_indices: tuple[int, ...] = (0, 2499, 4999),
    spice_api=None,
) -> dict:
    """Load verified T01 CK/SPK/meta kernels, pair inertial state+rays, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    root = Path(root)
    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXInertialGeometryAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXInertialGeometryAuditError(str(exc)) from exc
        paths.append(path)

    try:
        integrator = _default_t01_integrator(timing_convention=timing_convention)
    except CTXInertialRayAuditError as exc:
        raise CTXInertialGeometryAuditError(str(exc)) from exc

    loaded = []
    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(KERNELS)
            or spice_api.ktotal("CK") != 1
            or spice_api.ktotal("SPK") != 1
        ):
            raise CTXInertialGeometryAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXInertialGeometryAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        propagator = CTXInertialRayPropagator(
            integrator=integrator,
            spice_api=spice_api,
            target_frame=TARGET_FRAME,
        )
        geometry = CTXInertialLineGeometry(propagator=propagator)
        summary = geometry.summarize_lines(science_indices=science_indices)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXInertialGeometryAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_inertial_geometry(), indent=2))


if __name__ == "__main__":
    main()