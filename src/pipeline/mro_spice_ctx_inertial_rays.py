"""Per-line MRO CTX inertial (J2000) camera-ray propagation audit.

Rotates per-line MRO_CTX instrument-frame camera rays from
CTXLineRayIntegrator into the inertial J2000 frame using verified
local reconstructed CK/FK/SCLK/LSK/IK kernels.

Does not certify pointing accuracy, physical timing, light-time or
aberration corrections, Mars-fixed geometry, ISIS parity, or surface
intersection.
"""

import json
import math
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_ctx_optics as optics
from src.pipeline import mro_spice_ctx_pointing as pointing
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ray_timing import (
    CTXLineRayIntegrator,
    CTXRayTimingAuditError,
)
from src.pipeline.mro_spice_ctx_rays import CTXCameraRayModel
from src.pipeline.mro_spice_ctx_timing import CTXLineTiming


ROOT = pointing.ROOT
TARGET_FRAME = "J2000"
EXPECTED_FRAME_IDS = {
    "MRO_CTX": -74021,
    "J2000": 1,
}
ROTATION_TOLERANCE = 1e-8


class CTXInertialRayAuditError(RuntimeError):
    """Invalid CTX inertial-ray propagation inputs, kernels, or rotations."""


def _validated_rotation(value, label: str) -> np.ndarray:
    matrix = np.asarray(value, dtype=float)
    if matrix.shape != (3, 3):
        raise CTXInertialRayAuditError(f"{label}: invalid matrix dimensions")
    if not np.all(np.isfinite(matrix)):
        raise CTXInertialRayAuditError(f"{label}: nonfinite matrix")

    ortho_error = float(np.max(np.abs(matrix @ matrix.T - np.eye(3))))
    determinant = float(np.linalg.det(matrix))
    if (
        ortho_error > ROTATION_TOLERANCE
        or abs(determinant - 1.0) > ROTATION_TOLERANCE
    ):
        raise CTXInertialRayAuditError(f"{label}: invalid rotation matrix")

    return matrix


def _angle_deg(vec_a: np.ndarray, vec_b: np.ndarray) -> float:
    dot = float(np.dot(vec_a, vec_b))
    clamped = max(-1.0, min(1.0, dot))
    return float(math.degrees(math.acos(clamped)))


def _default_t01_integrator(
    timing_convention: str = "modeled_center",
) -> CTXLineRayIntegrator:
    layout = optics.T01DetectorLayout(5056, 1, 0, 5000, 1)
    optical_model = optics.T01OpticalModel(
        layout=layout,
        boresight_sample=2543.46099,
        boresight_line=0.430442527,
        pixel_pitch_mm=0.007,
        focal_length_mm=352.9271664,
        od_k=(
            -0.0073433925920054505,
            2.8375878636241697e-05,
            1.2841989124027099e-08,
        ),
        transx=(0.0, 0.0, 0.007),
        transy=(0.0, 0.007, 0.0),
        itranss=(0.0, 0.0, 142.85714285714),
        itransl=(0.0, 142.85714285714, 0.0),
    )
    timing = CTXLineTiming(
        line_count=7168,
        exposure_ms=Decimal("1.877"),
        sampling_factor=1,
    )
    try:
        return CTXLineRayIntegrator(
            timing=timing,
            ray_model=CTXCameraRayModel(optical_model=optical_model),
            start_et_tdb_seconds=213219206.26134333,
            timing_convention=timing_convention,
        )
    except CTXRayTimingAuditError as exc:
        raise CTXInertialRayAuditError(str(exc)) from exc


@dataclass(frozen=True)
class CTXInertialRayPropagator:
    """Propagates paired T01 line rays from MRO_CTX into J2000."""

    integrator: CTXLineRayIntegrator
    spice_api: object
    target_frame: str = TARGET_FRAME

    def __post_init__(self):
        if not isinstance(self.integrator, CTXLineRayIntegrator):
            raise CTXInertialRayAuditError("Invalid CTX line-ray integrator")
        if not callable(getattr(self.spice_api, "pxform", None)):
            raise CTXInertialRayAuditError("SPICE API must expose pxform")
        if not isinstance(self.target_frame, str) or not self.target_frame.strip():
            raise CTXInertialRayAuditError("Invalid target inertial frame")

    def rotation_matrix_for_line(self, line_index: int) -> np.ndarray:
        """Fetch and validate the MRO_CTX -> target_frame matrix at a line epoch."""
        try:
            epoch_et = self.integrator.epoch_et_for_line(line_index)
        except CTXRayTimingAuditError as exc:
            raise CTXInertialRayAuditError(str(exc)) from exc

        source_frame = self.integrator.ray_model.frame_name
        raw_matrix = self.spice_api.pxform(source_frame, self.target_frame, epoch_et)
        return _validated_rotation(
            raw_matrix,
            f"pxform({source_frame}->{self.target_frame}, line={line_index})",
        )

    def propagate_line_ray(
        self,
        line_index: int,
        science_index: int,
        *,
        rotation_matrix: np.ndarray | None = None,
    ) -> dict:
        """Rotate a single line/sample ray into the target inertial frame."""
        try:
            sample = self.integrator.sample_line_ray(line_index, science_index)
        except CTXRayTimingAuditError as exc:
            raise CTXInertialRayAuditError(str(exc)) from exc

        rot = (
            _validated_rotation(rotation_matrix, f"line_{line_index}_override")
            if rotation_matrix is not None
            else self.rotation_matrix_for_line(line_index)
        )
        v_ctx = np.asarray(sample["ray_mro_ctx"], dtype=float)
        v_j2000 = rot @ v_ctx

        if not np.all(np.isfinite(v_j2000)):
            raise CTXInertialRayAuditError("Non-finite propagated J2000 ray")

        norm_error = abs(float(np.linalg.norm(v_j2000)) - 1.0)
        if norm_error > ROTATION_TOLERANCE:
            raise CTXInertialRayAuditError("Propagated J2000 ray lost unit norm")

        return {
            "line_index": sample["line_index"],
            "science_index": sample["science_index"],
            "timing_convention": sample["timing_convention"],
            "offset_seconds": sample["offset_seconds"],
            "epoch_et_tdb_seconds": sample["epoch_et_tdb_seconds"],
            "source_frame": sample["frame_name"],
            "target_frame": self.target_frame,
            "ray_mro_ctx": sample["ray_mro_ctx"],
            "ray_j2000": [float(c) for c in v_j2000],
            "ray_j2000_norm_error": norm_error,
            "angle_from_boresight_deg": sample["angle_from_boresight_deg"],
        }

    def summarize_lines(
        self,
        science_indices: tuple[int, ...] = (0, 2499, 4999),
    ) -> dict:
        """Propagate sampled T01 lines and verify rigid-rotation invariance."""
        if (
            not isinstance(science_indices, (tuple, list))
            or len(science_indices) < 2
            or any(type(idx) is not int for idx in science_indices)
        ):
            raise CTXInertialRayAuditError(
                "science_indices must contain at least two integer indices"
            )

        line_count = self.integrator.timing.line_count
        sampled_lines = (0, line_count // 2 - 1, line_count - 1)
        mid_sci_idx = science_indices[len(science_indices) // 2]

        samples = []
        center_rays_j2000 = {}
        max_norm_error = 0.0
        max_fov_error_deg = 0.0

        for line_idx in sampled_lines:
            rot = self.rotation_matrix_for_line(line_idx)
            line_records = {}
            for sci_idx in science_indices:
                record = self.propagate_line_ray(
                    line_idx, sci_idx, rotation_matrix=rot
                )
                samples.append(record)
                line_records[sci_idx] = record
                max_norm_error = max(
                    max_norm_error, record["ray_j2000_norm_error"]
                )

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
                raise CTXInertialRayAuditError(
                    f"Cross-track FOV angle not preserved at line {line_idx}"
                )
            max_fov_error_deg = max(max_fov_error_deg, fov_diff)
            center_rays_j2000[line_idx] = np.asarray(
                line_records[mid_sci_idx]["ray_j2000"], dtype=float
            )

        drift_start_to_mid = _angle_deg(
            center_rays_j2000[sampled_lines[0]],
            center_rays_j2000[sampled_lines[1]],
        )
        drift_start_to_end = _angle_deg(
            center_rays_j2000[sampled_lines[0]],
            center_rays_j2000[sampled_lines[2]],
        )

        return {
            "audit_kind": "mro_ctx_t01_inertial_ray_propagation",
            "product_id": "T01_000883_2006_XI_20N281W",
            "timing_convention": self.integrator.timing_convention,
            "source_frame": self.integrator.ray_model.frame_name,
            "target_frame": self.target_frame,
            "line_count": line_count,
            "science_samples": self.integrator.ray_model.optical_model.layout.science_samples,
            "sampled_lines": list(sampled_lines),
            "sampled_science_indices": list(science_indices),
            "max_unit_norm_error": max_norm_error,
            "max_fov_preservation_error_deg": max_fov_error_deg,
            "center_ray_science_index": mid_sci_idx,
            "center_ray_drift_start_to_mid_deg": drift_start_to_mid,
            "center_ray_drift_start_to_end_deg": drift_start_to_end,
            "samples": samples,
            "per_line_j2000_rotation_applied": True,
            "rigid_rotation_invariance_verified": True,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "light_time_and_aberration_applied": False,
            "mars_fixed_geometry_verified": False,
            "surface_intersection_completed": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_inertial_rays(
    root=ROOT,
    *,
    timing_convention: str = "modeled_center",
    science_indices: tuple[int, ...] = (0, 2499, 4999),
    spice_api=None,
) -> dict:
    """Load verified T01 kernels, propagate rays to J2000, and restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    root = Path(root)
    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in pointing.KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXInertialRayAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXInertialRayAuditError(str(exc)) from exc
        paths.append(path)

    integrator = _default_t01_integrator(timing_convention=timing_convention)
    loaded = []

    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(pointing.KERNELS)
            or spice_api.ktotal("CK") != 1
        ):
            raise CTXInertialRayAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXInertialRayAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        propagator = CTXInertialRayPropagator(
            integrator=integrator,
            spice_api=spice_api,
            target_frame=TARGET_FRAME,
        )
        summary = propagator.summarize_lines(science_indices=science_indices)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXInertialRayAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_inertial_rays(), indent=2))


if __name__ == "__main__":
    main()