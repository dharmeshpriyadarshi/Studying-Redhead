import math
from decimal import Decimal
import pytest

from src.pipeline import mro_spice_ctx_optics as optics
from src.pipeline.mro_spice_ctx_rays import CTXCameraRayModel
from src.pipeline.mro_spice_ctx_timing import CTXLineTiming
from src.pipeline.mro_spice_ctx_ray_timing import (
    CTXLineRayIntegrator,
    CTXRayTimingAuditError,
    audit_ctx_ray_timing,
)


def _sample_ray_model() -> CTXCameraRayModel:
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
    return CTXCameraRayModel(optical_model=optical_model)


def _sample_timing() -> CTXLineTiming:
    return CTXLineTiming(
        line_count=7168,
        exposure_ms=Decimal("1.877"),
        sampling_factor=1,
    )


def test_nominal_vs_modeled_center_offset_separation():
    timing = _sample_timing()
    ray_model = _sample_ray_model()
    start_et = 213219206.26134333

    nominal = CTXLineRayIntegrator(
        timing=timing,
        ray_model=ray_model,
        start_et_tdb_seconds=start_et,
        timing_convention="nominal",
    )
    centered = CTXLineRayIntegrator(
        timing=timing,
        ray_model=ray_model,
        start_et_tdb_seconds=start_et,
        timing_convention="modeled_center",
    )

    for line_idx in (0, 3583, 7167):
        nom_off = nominal.offset_seconds_for_line(line_idx)
        ctr_off = centered.offset_seconds_for_line(line_idx)
        assert ctr_off - nom_off == timing.half_line_period_seconds
        assert centered.epoch_et_for_line(line_idx) > nominal.epoch_et_for_line(line_idx)


def test_sample_line_ray_preserves_unit_rays_and_monotonic_epochs():
    integrator = CTXLineRayIntegrator(
        timing=_sample_timing(),
        ray_model=_sample_ray_model(),
        start_et_tdb_seconds=213219206.26134333,
        timing_convention="modeled_center",
    )

    first = integrator.sample_line_ray(0, 2499)
    mid = integrator.sample_line_ray(3583, 2499)
    last = integrator.sample_line_ray(7167, 2499)

    assert first["epoch_et_tdb_seconds"] < mid["epoch_et_tdb_seconds"] < last["epoch_et_tdb_seconds"]
    assert first["ray_mro_ctx"] == mid["ray_mro_ctx"] == last["ray_mro_ctx"]
    assert first["frame_name"] == "MRO_CTX"

    norm = math.sqrt(sum(c * c for c in first["ray_mro_ctx"]))
    assert math.isclose(norm, 1.0, rel_tol=0.0, abs_tol=1e-12)


def test_audit_ctx_ray_timing_structure_and_unvalidated_flags():
    integrator = CTXLineRayIntegrator(
        timing=_sample_timing(),
        ray_model=_sample_ray_model(),
        start_et_tdb_seconds=213219206.26134333,
    )
    report = audit_ctx_ray_timing(integrator)

    assert report["audit_kind"] == "mro_ctx_t01_ray_timing_integration"
    assert report["product_id"] == "T01_000883_2006_XI_20N281W"
    assert report["timing_convention"] == "modeled_center"
    assert report["line_count"] == 7168
    assert report["science_samples"] == 5000
    assert len(report["samples"]) == 9
    assert report["per_line_pointing_propagated"] is False
    assert report["physical_timing_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["surface_intersection_completed"] is False


def test_rejects_invalid_integrator_inputs_and_indices():
    timing = _sample_timing()
    ray_model = _sample_ray_model()

    with pytest.raises(CTXRayTimingAuditError):
        CTXLineRayIntegrator(timing="bad", ray_model=ray_model, start_et_tdb_seconds=0.0)  # type: ignore[arg-type]

    with pytest.raises(CTXRayTimingAuditError):
        CTXLineRayIntegrator(timing=timing, ray_model="bad", start_et_tdb_seconds=0.0)  # type: ignore[arg-type]

    with pytest.raises(CTXRayTimingAuditError):
        CTXLineRayIntegrator(timing=timing, ray_model=ray_model, start_et_tdb_seconds=float("nan"))

    with pytest.raises(CTXRayTimingAuditError):
        CTXLineRayIntegrator(timing=timing, ray_model=ray_model, start_et_tdb_seconds=float("inf"))

    with pytest.raises(CTXRayTimingAuditError):
        CTXLineRayIntegrator(
            timing=timing,
            ray_model=ray_model,
            start_et_tdb_seconds=0.0,
            timing_convention="invalid_mode",
        )

    integrator = CTXLineRayIntegrator(
        timing=timing,
        ray_model=ray_model,
        start_et_tdb_seconds=213219206.26134333,
    )

    for bad_line in (-1, 7168, True, 1.5):
        with pytest.raises(CTXRayTimingAuditError):
            integrator.offset_seconds_for_line(bad_line)  # type: ignore[arg-type]

    with pytest.raises(CTXRayTimingAuditError):
        integrator.sample_line_ray(0, 5000)

    with pytest.raises(CTXRayTimingAuditError):
        audit_ctx_ray_timing("not_an_integrator")  # type: ignore[arg-type]