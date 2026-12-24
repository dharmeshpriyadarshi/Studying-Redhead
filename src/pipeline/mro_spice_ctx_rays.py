"""Observation-specific MRO CTX camera-ray reconstruction.

Maps T01 undistorted focal-plane coordinates (xu, yu) and archived
focal length into normalized line-of-sight vectors in MRO_CTX.

Does not certify physical calibration, ISIS parity, or geolocation.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

from src.pipeline import mro_spice_ctx_optics as optics


class CTXRayAuditError(RuntimeError):
    """Invalid CTX camera-ray model, inputs, or direction vectors."""


@dataclass(frozen=True)
class CTXCameraRayModel:
    """Modeled instrument-frame camera rays for T01 science samples."""

    optical_model: optics.T01OpticalModel
    frame_name: str = "MRO_CTX"
    frame_id: int = -74021
    boresight_axis: tuple[float, float, float] = (0.0, 0.0, 1.0)

    def __post_init__(self):
        if not isinstance(self.optical_model, optics.T01OpticalModel):
            raise CTXRayAuditError("Invalid T01 optical model")
        if self.frame_name != "MRO_CTX" or type(self.frame_id) is not int or self.frame_id != -74021:
            raise CTXRayAuditError("Unsupported CTX instrument frame")
        if len(self.boresight_axis) != 3 or not all(
            optics._finite_number(v) for v in self.boresight_axis
        ):
            raise CTXRayAuditError("Invalid boresight axis")
        norm = math.sqrt(sum(float(v) * float(v) for v in self.boresight_axis))
        if not math.isclose(norm, 1.0, rel_tol=0.0, abs_tol=1e-12):
            raise CTXRayAuditError("Boresight axis must be unit length")

    def ray_vector_from_undistorted(self, ux: float, uy: float) -> tuple[float, float, float]:
        """Convert undistorted focal-plane coordinates (mm) to unit MRO_CTX ray."""
        if not (optics._finite_number(ux) and optics._finite_number(uy)):
            raise CTXRayAuditError("Non-finite undistorted focal-plane coordinates")

        focal_length = float(self.optical_model.focal_length_mm)
        raw = (float(ux), float(uy), focal_length)
        magnitude = math.sqrt(raw[0] * raw[0] + raw[1] * raw[1] + raw[2] * raw[2])
        if not math.isfinite(magnitude) or magnitude <= 0.0:
            raise CTXRayAuditError("Invalid camera-ray magnitude")

        unit = (raw[0] / magnitude, raw[1] / magnitude, raw[2] / magnitude)
        if not all(math.isfinite(c) for c in unit):
            raise CTXRayAuditError("Non-finite normalized camera ray")
        return unit

    def ray_vector_for_science_index(self, science_index: int) -> tuple[float, float, float]:
        """Reconstruct a normalized MRO_CTX ray for a zero-based science index."""
        try:
            x, y = self.optical_model.distorted_focal_plane(science_index)
            ux, uy = self.optical_model.undistort(x, y)
        except optics.CTXOpticalAuditError as exc:
            raise CTXRayAuditError(str(exc)) from exc
        return self.ray_vector_from_undistorted(ux, uy)

    def angular_separation_from_boresight_deg(self, science_index: int) -> float:
        """Compute angle in degrees between reconstructed ray and boresight_axis."""
        ray = self.ray_vector_for_science_index(science_index)
        dot = sum(a * float(b) for a, b in zip(ray, self.boresight_axis))
        clamped = max(-1.0, min(1.0, dot))
        return math.degrees(math.acos(clamped))


def audit_ctx_rays(optical_model: optics.T01OpticalModel) -> dict:
    """Summarize T01 camera-ray reconstruction and unresolved limitations."""
    model = CTXCameraRayModel(optical_model=optical_model)
    count = model.optical_model.layout.science_samples
    sample_indices = (0, count // 2 - 1, count - 1)

    samples = []
    for idx in sample_indices:
        ray = model.ray_vector_for_science_index(idx)
        samples.append(
            {
                "science_index": idx,
                "ray_mro_ctx": list(ray),
                "angle_from_boresight_deg": model.angular_separation_from_boresight_deg(idx),
            }
        )

    return {
        "audit_kind": "mro_ctx_t01_camera_rays",
        "product_id": "T01_000883_2006_XI_20N281W",
        "frame_name": model.frame_name,
        "frame_id": model.frame_id,
        "focal_length_mm": model.optical_model.focal_length_mm,
        "ray_convention": "normalized_[xu, yu, focal_length]_in_MRO_CTX",
        "science_samples_evaluated": count,
        "sampled_rays": samples,
        "physical_accuracy_validated": False,
        "isis_execution_verified": False,
        "historical_calibration_validated": False,
        "surface_intersection_completed": False,
    }


def main() -> None:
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
    print(json.dumps(audit_ctx_rays(optical_model), indent=2))


if __name__ == "__main__":
    main()