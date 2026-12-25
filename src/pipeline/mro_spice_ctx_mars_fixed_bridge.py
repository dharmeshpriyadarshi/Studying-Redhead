"""Per-line MRO CTX instantaneous IAU_MARS frame-bridge and PCK radii audit.

Extends the Commit 28 J2000 inertial ray-origin geometry layer with the
local text PCK (pck00008.tpc) to evaluate instantaneous MRO_CTX -> J2000
-> IAU_MARS rotations, verify frame composition and position rotation
consistency relative to observer 4 (MARS BARYCENTER, abcorr="NONE"), and
read Mars triaxial ellipsoid radii via bodvrd("MARS", "RADII", 3).

Does not resolve Mars body center (499), apply light-time or stellar
aberration corrections, certify independent NASA checksums, establish
ISIS parity, or perform Mars surface intersection.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_ctx_inertial_geometry as inertial_geom
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION,
    CTXInertialGeometryAuditError,
    CTXInertialLineGeometry,
    OBSERVER_BODY,
    OBSERVER_NAME,
    ROOT,
    TARGET_BODY,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    EXPECTED_FRAME_IDS as INERTIAL_FRAME_IDS,
    ROTATION_TOLERANCE,
    TARGET_FRAME as INERTIAL_FRAME,
    _angle_deg,
    _default_t01_integrator,
    _validated_rotation,
)
from src.pipeline.mro_spice_ctx_ray_timing import CTXRayTimingAuditError


PCK_NAME = "pck00008.tpc"
PCK_BYTES = 112892
PCK_SHA256 = (
    "2e47f98fbe0d82804ee642e0792bd58e"
    "6e30fae4649b7ef26601fc1c3732cc2b"
)

MARS_FIXED_FRAME = "IAU_MARS"
MARS_FIXED_FRAME_ID = 10014
MARS_BODY_NAME = "MARS"
POSITION_CONSISTENCY_TOLERANCE_KM = 1e-6

KERNELS = inertial_geom.KERNELS + (
    ("pck", PCK_NAME, PCK_BYTES, PCK_SHA256),
)

EXPECTED_FRAME_IDS = {
    **INERTIAL_FRAME_IDS,
    MARS_FIXED_FRAME: MARS_FIXED_FRAME_ID,
}

# CSPICE counts text kernels (LSK, SCLK, FK, IK, text PCK) under ktotal("TEXT").
EXPECTED_TEXT_KERNEL_COUNT = 5


class CTXMarsFixedBridgeAuditError(RuntimeError):
    """Invalid IAU_MARS frame-bridge inputs, PCK constants, kernels, or pool state."""


def _validated_position(raw_result, label: str) -> tuple[np.ndarray, float]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 2:
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: expected (position, light_time) pair from spkpos"
        )

    raw_pos, raw_lt = raw_result
    pos = np.asarray(raw_pos, dtype=float)
    if pos.shape != (3,) or not np.all(np.isfinite(pos)):
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: invalid 3-element position vector"
        )
    if float(np.linalg.norm(pos)) <= 0.0:
        raise CTXMarsFixedBridgeAuditError(f"{label}: zero position magnitude")

    if isinstance(raw_lt, bool):
        raise CTXMarsFixedBridgeAuditError(f"{label}: invalid light-time type")
    try:
        light_time = float(raw_lt)
    except (TypeError, ValueError) as exc:
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: non-numeric light-time value"
        ) from exc
    if not math.isfinite(light_time) or light_time < 0.0:
        raise CTXMarsFixedBridgeAuditError(f"{label}: invalid light-time value")

    return pos, light_time


def _validated_radii(raw_result, label: str) -> list[float]:
    if not isinstance(raw_result, (tuple, list)) or len(raw_result) != 2:
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: expected (dim, values) pair from bodvrd"
        )

    raw_dim, raw_values = raw_result
    if isinstance(raw_dim, bool):
        raise CTXMarsFixedBridgeAuditError(f"{label}: invalid dimension type")
    try:
        dim = int(raw_dim)
    except (TypeError, ValueError) as exc:
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: non-integer dimension"
        ) from exc

    radii = np.asarray(raw_values, dtype=float)
    if dim != 3 or radii.shape != (3,) or not np.all(np.isfinite(radii)):
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: expected 3 finite Mars radii"
        )
    if np.any(radii <= 0.0):
        raise CTXMarsFixedBridgeAuditError(
            f"{label}: Mars radii must be strictly positive"
        )

    return [float(r) for r in radii]


@dataclass(frozen=True)
class CTXMarsFixedFrameBridge:
    """Evaluates instantaneous IAU_MARS rotations and PCK radii atop Commit 28."""

    geometry: CTXInertialLineGeometry
    mars_fixed_frame: str = MARS_FIXED_FRAME

    def __post_init__(self):
        if not isinstance(self.geometry, CTXInertialLineGeometry):
            raise CTXMarsFixedBridgeAuditError(
                "Invalid CTX inertial line geometry instance"
            )
        spice_api = self.geometry.propagator.spice_api
        for method_name in ("pxform", "spkpos", "bodvrd"):
            if not callable(getattr(spice_api, method_name, None)):
                raise CTXMarsFixedBridgeAuditError(
                    f"SPICE API must expose {method_name}"
                )
        if (
            not isinstance(self.mars_fixed_frame, str)
            or not self.mars_fixed_frame.strip()
        ):
            raise CTXMarsFixedBridgeAuditError("Invalid Mars-fixed frame name")

    def mars_radii_km(self) -> list[float]:
        """Read and validate Mars triaxial ellipsoid radii from loaded PCK."""
        spice_api = self.geometry.propagator.spice_api
        raw = spice_api.bodvrd(MARS_BODY_NAME, "RADII", 3)
        return _validated_radii(raw, f"bodvrd({MARS_BODY_NAME}, RADII)")

    def frame_matrices_for_line(self, line_index: int) -> dict:
        """Fetch and cross-check MRO_CTX -> J2000 -> IAU_MARS rotations."""
        propagator = self.geometry.propagator
        try:
            epoch_et = propagator.integrator.epoch_et_for_line(line_index)
            r_ctx_to_j2000 = propagator.rotation_matrix_for_line(line_index)
        except (CTXRayTimingAuditError, CTXInertialRayAuditError) as exc:
            raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

        spice_api = propagator.spice_api
        source_frame = propagator.integrator.ray_model.frame_name
        inertial_frame = propagator.target_frame

        try:
            r_j2000_to_iau = _validated_rotation(
                spice_api.pxform(inertial_frame, self.mars_fixed_frame, epoch_et),
                f"pxform({inertial_frame}->{self.mars_fixed_frame}, line={line_index})",
            )
            r_ctx_to_iau = _validated_rotation(
                spice_api.pxform(source_frame, self.mars_fixed_frame, epoch_et),
                f"pxform({source_frame}->{self.mars_fixed_frame}, line={line_index})",
            )
        except CTXInertialRayAuditError as exc:
            raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

        composed = r_j2000_to_iau @ r_ctx_to_j2000
        composition_error = float(np.max(np.abs(composed - r_ctx_to_iau)))
        if composition_error > ROTATION_TOLERANCE:
            raise CTXMarsFixedBridgeAuditError(
                f"Frame composition mismatch at line {line_index}: {composition_error}"
            )

        return {
            "line_index": line_index,
            "epoch_et_tdb_seconds": epoch_et,
            "r_ctx_to_j2000": r_ctx_to_j2000,
            "r_j2000_to_iau": r_j2000_to_iau,
            "r_ctx_to_iau": r_ctx_to_iau,
            "composition_error": composition_error,
        }

    def position_iau_mars_for_line(
        self,
        line_index: int,
        *,
        j2000_state: dict | None = None,
        r_j2000_to_iau: np.ndarray | None = None,
    ) -> dict:
        """Query instantaneous IAU_MARS position (observer 4) and check rotation match."""
        try:
            state = (
                j2000_state
                if j2000_state is not None
                else self.geometry.spacecraft_state_for_line(line_index)
            )
        except CTXInertialGeometryAuditError as exc:
            raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

        epoch_et = state["epoch_et_tdb_seconds"]
        spice_api = self.geometry.propagator.spice_api

        if r_j2000_to_iau is None:
            r_j2000_to_iau = self.frame_matrices_for_line(line_index)["r_j2000_to_iau"]
        else:
            try:
                r_j2000_to_iau = _validated_rotation(
                    r_j2000_to_iau,
                    f"r_j2000_to_iau_override(line={line_index})",
                )
            except CTXInertialRayAuditError as exc:
                raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

        raw_pos = spice_api.spkpos(
            self.geometry.target_body,
            epoch_et,
            self.mars_fixed_frame,
            self.geometry.aberration_correction,
            self.geometry.observer_body,
        )
        pos_iau, light_time = _validated_position(
            raw_pos,
            f"spkpos({self.geometry.target_body}, {self.mars_fixed_frame}, line={line_index})",
        )

        pos_j2000 = np.asarray(state["position_j2000_km"], dtype=float)
        rotated_pos = r_j2000_to_iau @ pos_j2000
        consistency_err_km = float(np.linalg.norm(rotated_pos - pos_iau))
        if consistency_err_km > POSITION_CONSISTENCY_TOLERANCE_KM:
            raise CTXMarsFixedBridgeAuditError(
                f"IAU_MARS position rotation mismatch at line {line_index}: {consistency_err_km} km"
            )

        radius_km = float(np.linalg.norm(pos_iau))
        inward_unit = -pos_iau / radius_km

        return {
            "line_index": line_index,
            "epoch_et_tdb_seconds": epoch_et,
            "target_body": self.geometry.target_body,
            "observer_body": self.geometry.observer_body,
            "frame": self.mars_fixed_frame,
            "aberration_correction": self.geometry.aberration_correction,
            "position_iau_mars_km": [float(c) for c in pos_iau],
            "radius_km": radius_km,
            "light_time_seconds": light_time,
            "position_rotation_consistency_km": consistency_err_km,
            "inward_barycenter_unit_iau_mars": [float(c) for c in inward_unit],
        }

    def sample_line_mars_fixed(
        self,
        line_index: int,
        science_index: int,
        *,
        matrices: dict | None = None,
        j2000_state: dict | None = None,
        iau_state: dict | None = None,
    ) -> dict:
        """Rotate a single line/sample ray into instantaneous IAU_MARS and verify invariance."""
        mats = (
            matrices
            if matrices is not None
            else self.frame_matrices_for_line(line_index)
        )
        try:
            inertial_sample = self.geometry.sample_line_geometry(
                line_index,
                science_index,
                rotation_matrix=mats["r_ctx_to_j2000"],
                state_record=j2000_state,
            )
        except CTXInertialGeometryAuditError as exc:
            raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

        iau_pos = (
            iau_state
            if iau_state is not None
            else self.position_iau_mars_for_line(
                line_index,
                j2000_state=j2000_state,
                r_j2000_to_iau=mats["r_j2000_to_iau"],
            )
        )

        v_ctx = np.asarray(inertial_sample["ray_mro_ctx"], dtype=float)
        v_iau = mats["r_ctx_to_iau"] @ v_ctx
        if not np.all(np.isfinite(v_iau)):
            raise CTXMarsFixedBridgeAuditError("Non-finite IAU_MARS ray")

        norm_error = abs(float(np.linalg.norm(v_iau)) - 1.0)
        if norm_error > ROTATION_TOLERANCE:
            raise CTXMarsFixedBridgeAuditError("Propagated IAU_MARS ray lost unit norm")

        inward_iau = np.asarray(
            iau_pos["inward_barycenter_unit_iau_mars"], dtype=float
        )
        off_nadir_iau_deg = _angle_deg(v_iau, inward_iau)
        nadir_diff_deg = abs(
            off_nadir_iau_deg - inertial_sample["angle_from_barycenter_nadir_deg"]
        )
        if nadir_diff_deg > ROTATION_TOLERANCE:
            raise CTXMarsFixedBridgeAuditError(
                f"Off-barycenter-nadir angle not preserved across IAU_MARS rotation at line {line_index}"
            )

        return {
            "line_index": inertial_sample["line_index"],
            "science_index": inertial_sample["science_index"],
            "timing_convention": inertial_sample["timing_convention"],
            "offset_seconds": inertial_sample["offset_seconds"],
            "epoch_et_tdb_seconds": inertial_sample["epoch_et_tdb_seconds"],
            "source_frame": inertial_sample["source_frame"],
            "inertial_frame": inertial_sample["target_frame"],
            "mars_fixed_frame": self.mars_fixed_frame,
            "observer_body": iau_pos["observer_body"],
            "aberration_correction": iau_pos["aberration_correction"],
            "ray_origin_iau_mars_km": iau_pos["position_iau_mars_km"],
            "ray_mro_ctx": inertial_sample["ray_mro_ctx"],
            "ray_j2000": inertial_sample["ray_j2000"],
            "ray_iau_mars": [float(c) for c in v_iau],
            "ray_iau_mars_norm_error": norm_error,
            "angle_from_boresight_deg": inertial_sample["angle_from_boresight_deg"],
            "angle_from_barycenter_nadir_j2000_deg": inertial_sample[
                "angle_from_barycenter_nadir_deg"
            ],
            "angle_from_barycenter_nadir_iau_mars_deg": off_nadir_iau_deg,
            "nadir_angle_invariance_error_deg": nadir_diff_deg,
        }

    def summarize_lines(
        self,
        science_indices: tuple[int, ...] = (0, 2499, 4999),
    ) -> dict:
        """Build an instantaneous IAU_MARS frame-bridge and PCK radii audit."""
        if (
            not isinstance(science_indices, (tuple, list))
            or len(science_indices) < 2
            or any(type(idx) is not int for idx in science_indices)
        ):
            raise CTXMarsFixedBridgeAuditError(
                "science_indices must contain at least two integer indices"
            )

        radii_km = self.mars_radii_km()
        flattening_ac = (radii_km[0] - radii_km[2]) / radii_km[0]

        line_count = self.geometry.propagator.integrator.timing.line_count
        sampled_lines = (0, line_count // 2 - 1, line_count - 1)
        mid_sci_idx = science_indices[len(science_indices) // 2]

        line_states_iau = []
        samples = []
        positions_iau = {}
        center_rays_iau = {}
        max_comp_err = 0.0
        max_pos_err_km = 0.0
        max_norm_err = 0.0
        max_fov_err_deg = 0.0
        max_nadir_err_deg = 0.0

        for line_idx in sampled_lines:
            mats = self.frame_matrices_for_line(line_idx)
            max_comp_err = max(max_comp_err, mats["composition_error"])

            try:
                j2000_state = self.geometry.spacecraft_state_for_line(line_idx)
            except CTXInertialGeometryAuditError as exc:
                raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

            iau_state = self.position_iau_mars_for_line(
                line_idx,
                j2000_state=j2000_state,
                r_j2000_to_iau=mats["r_j2000_to_iau"],
            )
            iau_state["frame_composition_error"] = mats["composition_error"]
            line_states_iau.append(iau_state)
            positions_iau[line_idx] = np.asarray(
                iau_state["position_iau_mars_km"], dtype=float
            )
            max_pos_err_km = max(
                max_pos_err_km, iau_state["position_rotation_consistency_km"]
            )

            line_records = {}
            for sci_idx in science_indices:
                rec = self.sample_line_mars_fixed(
                    line_idx,
                    sci_idx,
                    matrices=mats,
                    j2000_state=j2000_state,
                    iau_state=iau_state,
                )
                samples.append(rec)
                line_records[sci_idx] = rec
                max_norm_err = max(max_norm_err, rec["ray_iau_mars_norm_error"])
                max_nadir_err_deg = max(
                    max_nadir_err_deg, rec["nadir_angle_invariance_error_deg"]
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
                raise CTXMarsFixedBridgeAuditError(
                    f"Cross-track FOV angle not preserved in IAU_MARS at line {line_idx}"
                )
            max_fov_err_deg = max(max_fov_err_deg, fov_diff)
            center_rays_iau[line_idx] = np.asarray(
                line_records[mid_sci_idx]["ray_iau_mars"], dtype=float
            )

        p0 = positions_iau[sampled_lines[0]]
        pm = positions_iau[sampled_lines[1]]
        pe = positions_iau[sampled_lines[2]]
        disp_mid_km = float(np.linalg.norm(pm - p0))
        disp_end_km = float(np.linalg.norm(pe - p0))
        drift_mid_deg = _angle_deg(
            center_rays_iau[sampled_lines[0]],
            center_rays_iau[sampled_lines[1]],
        )
        drift_end_deg = _angle_deg(
            center_rays_iau[sampled_lines[0]],
            center_rays_iau[sampled_lines[2]],
        )

        return {
            "audit_kind": "mro_ctx_t01_instantaneous_iau_mars_bridge",
            "product_id": "T01_000883_2006_XI_20N281W",
            "timing_convention": self.geometry.propagator.integrator.timing_convention,
            "source_frame": self.geometry.propagator.integrator.ray_model.frame_name,
            "inertial_frame": self.geometry.propagator.target_frame,
            "mars_fixed_frame": self.mars_fixed_frame,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "target_body": self.geometry.target_body,
            "observer_body": self.geometry.observer_body,
            "observer_name": OBSERVER_NAME,
            "aberration_correction": self.geometry.aberration_correction,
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
            "science_samples": self.geometry.propagator.integrator.ray_model.optical_model.layout.science_samples,
            "sampled_lines": list(sampled_lines),
            "sampled_science_indices": list(science_indices),
            "max_frame_composition_error": max_comp_err,
            "max_position_rotation_consistency_km": max_pos_err_km,
            "max_unit_norm_error": max_norm_err,
            "max_fov_preservation_error_deg": max_fov_err_deg,
            "max_nadir_angle_invariance_error_deg": max_nadir_err_deg,
            "displacement_iau_mars_start_to_mid_km": disp_mid_km,
            "displacement_iau_mars_start_to_end_km": disp_end_km,
            "center_ray_science_index": mid_sci_idx,
            "center_ray_iau_mars_drift_start_to_mid_deg": drift_mid_deg,
            "center_ray_iau_mars_drift_start_to_end_deg": drift_end_deg,
            "line_states_iau_mars": line_states_iau,
            "samples": samples,
            "pck_local_fingerprint_verified": True,
            "mars_triaxial_radii_loaded": True,
            "instantaneous_iau_mars_rotation_applied": True,
            "frame_composition_consistent": True,
            "rigid_rotation_invariance_verified": True,
            "independent_nasa_pck_checksum_verified": False,
            "mars_body_center_499_resolved": False,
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


def audit_ctx_mars_fixed_bridge(
    root=ROOT,
    *,
    timing_convention: str = "modeled_center",
    science_indices: tuple[int, ...] = (0, 2499, 4999),
    spice_api=None,
) -> dict:
    """Load 7 verified T01 kernels (with pck00008.tpc), audit IAU_MARS bridge, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    root = Path(root)
    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXMarsFixedBridgeAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXMarsFixedBridgeAuditError(str(exc)) from exc
        paths.append(path)

    try:
        integrator = _default_t01_integrator(timing_convention=timing_convention)
    except CTXInertialRayAuditError as exc:
        raise CTXMarsFixedBridgeAuditError(str(exc)) from exc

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
            or spice_api.ktotal("TEXT") != EXPECTED_TEXT_KERNEL_COUNT
        ):
            raise CTXMarsFixedBridgeAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXMarsFixedBridgeAuditError(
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
            observer_body=OBSERVER_BODY,
            aberration_correction=ABERRATION_CORRECTION,
        )
        bridge = CTXMarsFixedFrameBridge(
            geometry=geometry,
            mars_fixed_frame=MARS_FIXED_FRAME,
        )
        summary = bridge.summarize_lines(science_indices=science_indices)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXMarsFixedBridgeAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_mars_fixed_bridge(), indent=2))


if __name__ == "__main__":
    main()