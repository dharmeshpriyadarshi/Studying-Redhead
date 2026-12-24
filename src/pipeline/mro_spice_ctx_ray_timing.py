"""Integration of MRO CTX line-timing epochs with instrument-frame rays.

Pairs zero-based line timing offsets (nominal or modeled line-center)
from CTXLineTiming with normalized MRO_CTX rays from CTXCameraRayModel.

Does not certify per-line pointing, ISIS parity, or surface intersection.
"""

import json
import math
from dataclasses import dataclass
from decimal import Decimal

from src.pipeline import mro_spice_ctx_optics as optics
from src.pipeline.mro_spice_ctx_rays import CTXCameraRayModel, CTXRayAuditError
from src.pipeline.mro_spice_ctx_timing import CTXLineTiming, CTXTimingAuditError


VALID_TIMING_CONVENTIONS = ("nominal", "modeled_center")


class CTXRayTimingAuditError(RuntimeError):
    """Invalid CTX ray-timing integration inputs or sampled epochs."""


@dataclass(frozen=True)
class CTXLineRayIntegrator:
    """Pairs T01 line epochs with MRO_CTX instrument-frame camera rays."""

    timing: CTXLineTiming
    ray_model: CTXCameraRayModel
    start_et_tdb_seconds: float
    timing_convention: str = "modeled_center"

    def __post_init__(self):
        if not isinstance(self.timing, CTXLineTiming):
            raise CTXRayTimingAuditError("Invalid CTX line-timing model")
        if not isinstance(self.ray_model, CTXCameraRayModel):
            raise CTXRayTimingAuditError("Invalid CTX camera-ray model")
        if not optics._finite_number(self.start_et_tdb_seconds):
            raise CTXRayTimingAuditError("Invalid observation start ET")
        if self.timing_convention not in VALID_TIMING_CONVENTIONS:
            raise CTXRayTimingAuditError("Unsupported timing convention")

    def offset_seconds_for_line(self, line_index: int) -> Decimal:
        """Return the Decimal offset for a zero-based image line index."""
        if type(line_index) is not int or line_index < 0 or line_index >= self.timing.line_count:
            raise CTXRayTimingAuditError("Line index out of range")
        try:
            if self.timing_convention == "nominal":
                return self.timing.nominal_offset_seconds(line_index)
            return self.timing.modeled_center_offset_seconds(line_index)
        except CTXTimingAuditError as exc:
            raise CTXRayTimingAuditError(str(exc)) from exc

    def epoch_et_for_line(self, line_index: int) -> float:
        """Compute modeled TDB ephemeris time (seconds past J2000) for a line."""
        offset_seconds = float(self.offset_seconds_for_line(line_index))
        epoch_et = float(self.start_et_tdb_seconds) + offset_seconds
        if not math.isfinite(epoch_et):
            raise CTXRayTimingAuditError("Non-finite line epoch ET")
        return epoch_et

    def sample_line_ray(self, line_index: int, science_index: int) -> dict:
        """Pair a line's modeled epoch with a normalized MRO_CTX ray."""
        offset_dec = self.offset_seconds_for_line(line_index)
        epoch_et = self.epoch_et_for_line(line_index)
        try:
            ray = self.ray_model.ray_vector_for_science_index(science_index)
            angle_deg = self.ray_model.angular_separation_from_boresight_deg(science_index)
        except CTXRayAuditError as exc:
            raise CTXRayTimingAuditError(str(exc)) from exc

        return {
            "line_index": line_index,
            "science_index": science_index,
            "timing_convention": self.timing_convention,
            "offset_seconds": str(offset_dec),
            "epoch_et_tdb_seconds": epoch_et,
            "frame_name": self.ray_model.frame_name,
            "ray_mro_ctx": list(ray),
            "angle_from_boresight_deg": angle_deg,
        }


def audit_ctx_ray_timing(
    integrator: CTXLineRayIntegrator,
    science_indices: tuple[int, ...] = (0, 2499, 4999),
) -> dict:
    """Summarize paired T01 line epochs and MRO_CTX rays with limitation flags."""
    if not isinstance(integrator, CTXLineRayIntegrator):
        raise CTXRayTimingAuditError("Invalid CTX line-ray integrator")

    line_count = integrator.timing.line_count
    sampled_lines = (0, line_count // 2 - 1, line_count - 1)
    samples = [
        integrator.sample_line_ray(line_idx, sci_idx)
        for line_idx in sampled_lines
        for sci_idx in science_indices
    ]

    return {
        "audit_kind": "mro_ctx_t01_ray_timing_integration",
        "product_id": "T01_000883_2006_XI_20N281W",
        "timing_convention": integrator.timing_convention,
        "line_count": line_count,
        "science_samples": integrator.ray_model.optical_model.layout.science_samples,
        "samples": samples,
        "per_line_pointing_propagated": False,
        "physical_timing_validated": False,
        "isis_execution_verified": False,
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
    timing = CTXLineTiming(
        line_count=7168,
        exposure_ms=Decimal("1.877"),
        sampling_factor=1,
    )
    integrator = CTXLineRayIntegrator(
        timing=timing,
        ray_model=CTXCameraRayModel(optical_model=optical_model),
        start_et_tdb_seconds=213219206.26134333,
        timing_convention="modeled_center",
    )
    print(json.dumps(audit_ctx_ray_timing(integrator), indent=2))


if __name__ == "__main__":
    main()