import math
import pytest

from src.pipeline import mro_spice_ctx_optics as optics
from src.pipeline.mro_spice_ctx_rays import (
    CTXCameraRayModel,
    CTXRayAuditError,
    audit_ctx_rays,
)


def _sample_optical_model() -> optics.T01OpticalModel:
    layout = optics.T01DetectorLayout(5056, 1, 0, 5000, 1)
    return optics.T01OpticalModel(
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


def test_rays_are_unit_length_and_ordered_cross_track():
    model = CTXCameraRayModel(optical_model=_sample_optical_model())
    rays = [model.ray_vector_for_science_index(i) for i in (0, 1250, 2499, 3750, 4999)]

    for ray in rays:
        assert len(ray) == 3
        norm = math.sqrt(sum(c * c for c in ray))
        assert math.isclose(norm, 1.0, rel_tol=0.0, abs_tol=1e-12)
        assert ray[2] > 0.99

    assert rays[0][1] < rays[2][1] < rays[4][1]


def test_angular_separation_matches_expected_bounds():
    model = CTXCameraRayModel(optical_model=_sample_optical_model())
    ang_start = model.angular_separation_from_boresight_deg(0)
    ang_mid = model.angular_separation_from_boresight_deg(2499)
    ang_end = model.angular_separation_from_boresight_deg(4999)

    assert 2.87 < ang_start < 2.89
    assert 0.0 < ang_mid < 0.1
    assert 2.77 < ang_end < 2.80


def test_audit_ctx_rays_preserves_unvalidated_flags():
    report = audit_ctx_rays(_sample_optical_model())
    assert report["audit_kind"] == "mro_ctx_t01_camera_rays"
    assert report["product_id"] == "T01_000883_2006_XI_20N281W"
    assert report["frame_name"] == "MRO_CTX"
    assert report["frame_id"] == -74021
    assert report["science_samples_evaluated"] == 5000
    assert len(report["sampled_rays"]) == 3
    assert report["physical_accuracy_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["historical_calibration_validated"] is False
    assert report["surface_intersection_completed"] is False


def test_rejects_invalid_model_frame_and_coordinates():
    opt = _sample_optical_model()

    with pytest.raises(CTXRayAuditError):
        CTXCameraRayModel(optical_model="not_a_model")  # type: ignore[arg-type]

    with pytest.raises(CTXRayAuditError):
        CTXCameraRayModel(optical_model=opt, frame_id=-74000)

    with pytest.raises(CTXRayAuditError):
        CTXCameraRayModel(optical_model=opt, boresight_axis=(1.0, 1.0, 0.0))

    model = CTXCameraRayModel(optical_model=opt)
    with pytest.raises(CTXRayAuditError):
        model.ray_vector_from_undistorted(float("nan"), 0.0)

    with pytest.raises(CTXRayAuditError):
        model.ray_vector_for_science_index(-1)

    with pytest.raises(CTXRayAuditError):
        model.ray_vector_for_science_index(5000)