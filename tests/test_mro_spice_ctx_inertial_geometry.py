"""Offline tests for per-line MRO CTX inertial (J2000) ray-origin geometry."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_inertial_geometry as geom
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    CTXInertialGeometryAuditError,
    CTXInertialLineGeometry,
    _validated_state,
    audit_ctx_inertial_geometry,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayPropagator,
    _default_t01_integrator,
)


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
ORBIT_RATE_DEG_S = 0.05


def _circular_orbit_state(et: float) -> tuple[np.ndarray, float]:
    theta = math.radians((et - START_ET) * ORBIT_RATE_DEG_S)
    omega = math.radians(ORBIT_RATE_DEG_S)
    c = math.cos(theta)
    s = math.sin(theta)
    pos = np.array([ORBIT_RADIUS_KM * c, ORBIT_RADIUS_KM * s, 0.0], dtype=float)
    vel = np.array(
        [-ORBIT_RADIUS_KM * omega * s, ORBIT_RADIUS_KM * omega * c, 0.0],
        dtype=float,
    )
    lt = ORBIT_RADIUS_KM / 299792.458
    return np.concatenate([pos, vel]), lt


def _nadir_pointing_rotation(et: float) -> np.ndarray:
    """Proper rotation mapping MRO_CTX +Z onto exact inward barycenter nadir."""
    theta = math.radians((et - START_ET) * ORBIT_RATE_DEG_S)
    c = math.cos(theta)
    s = math.sin(theta)
    x_axis = np.array([-s, c, 0.0], dtype=float)
    y_axis = np.array([0.0, 0.0, -1.0], dtype=float)
    z_axis = np.array([-c, -s, 0.0], dtype=float)
    return np.column_stack([x_axis, y_axis, z_axis])


class _FakeSpice:
    def __init__(
        self,
        *,
        ck_count: int = 1,
        spk_count: int = 1,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        fail_spkezr: bool = False,
        fail_pxform: bool = False,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.pxform_epochs: list[float] = []
        self.spkezr_epochs: list[float] = []
        self.ck_count = ck_count
        self.spk_count = spk_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.fail_spkezr = fail_spkezr
        self.fail_pxform = fail_pxform

    def furnsh(self, path: str) -> None:
        self.loaded.append(path)
        self.furnished_order.append(path)

    def unload(self, path: str) -> None:
        self.unloaded.append(path)
        if not self.leak_on_unload and path in self.loaded:
            self.loaded.remove(path)

    def ktotal(self, kind: str) -> int:
        if kind == "ALL":
            return len(self.loaded) + self.extra_all
        if kind == "CK":
            return self.ck_count
        if kind == "SPK":
            return self.spk_count
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def namfrm(self, name: str) -> int:
        ids = {"MRO_CTX": -74021, "J2000": 1}
        if name == self.bad_frame:
            return 999
        return ids[name]

    def pxform(self, src: str, dst: str, et: float) -> np.ndarray:
        assert src == "MRO_CTX"
        assert dst == "J2000"
        self.pxform_epochs.append(et)
        if self.fail_pxform:
            raise RuntimeError("simulated pxform failure")
        return _nadir_pointing_rotation(et)

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "-74"
        assert ref == "J2000"
        assert abcorr == "NONE"
        assert obs == "4"
        self.spkezr_epochs.append(et)
        if self.fail_spkezr:
            raise RuntimeError("simulated spkezr failure")
        return _circular_orbit_state(et)


def _fake_kernel_root(tmp_path: Path, monkeypatch) -> list[Path]:
    verified: list[Path] = []
    kernel_root = tmp_path / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in geom.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")

    def _stub_verify(path, size, sha):
        verified.append(Path(path))

    monkeypatch.setattr(t01_audit, "verify_kernel", _stub_verify)
    return verified


def test_validated_state_accepts_valid_and_rejects_malformed():
    state, lt = _circular_orbit_state(START_ET)
    pos, vel, out_lt = _validated_state((state, lt), "ok")
    assert np.allclose(pos, state[:3])
    assert np.allclose(vel, state[3:])
    assert math.isclose(out_lt, lt)

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state([state], "bad_pair")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((np.zeros(5), 0.0), "bad_shape")

    bad_nan = state.copy()
    bad_nan[2] = float("nan")
    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((bad_nan, 0.0), "nonfinite")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((state, True), "bool_lt")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((state, "not_a_number"), "str_lt")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((state, -0.1), "neg_lt")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0]), 0.0), "zero_pos")

    with pytest.raises(CTXInertialGeometryAuditError):
        _validated_state((np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0), "zero_vel")


def test_geometry_pairs_states_with_rays_and_preserves_flags():
    integrator = _default_t01_integrator("modeled_center")
    fake_spice = _FakeSpice()
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)
    geometry = CTXInertialLineGeometry(propagator=propagator)

    summary = geometry.summarize_lines(science_indices=(0, 2499, 4999))

    assert summary["audit_kind"] == "mro_ctx_t01_inertial_ray_geometry"
    assert summary["product_id"] == "T01_000883_2006_XI_20N281W"
    assert summary["source_frame"] == "MRO_CTX"
    assert summary["target_frame"] == "J2000"
    assert summary["target_body"] == "-74"
    assert summary["observer_body"] == "4"
    assert summary["observer_name"] == "MARS BARYCENTER"
    assert summary["aberration_correction"] == "NONE"
    assert len(summary["line_states"]) == 3
    assert len(summary["samples"]) == 9
    assert summary["max_unit_norm_error"] < 1e-12
    assert summary["max_fov_preservation_error_deg"] < 1e-9

    dt_end = float(
        integrator.offset_seconds_for_line(7167) - integrator.offset_seconds_for_line(0)
    )
    expected_arc_deg = dt_end * ORBIT_RATE_DEG_S
    assert math.isclose(summary["orbital_arc_start_to_end_deg"], expected_arc_deg, abs_tol=1e-6)
    assert math.isclose(summary["center_ray_drift_start_to_end_deg"], expected_arc_deg, abs_tol=1e-6)
    assert summary["displacement_start_to_end_km"] > summary["displacement_start_to_mid_km"] > 0.0

    # Under exact nadir boresight pointing, ray off-nadir angle equals off-boresight angle
    for rec in summary["samples"]:
        assert math.isclose(
            rec["angle_from_barycenter_nadir_deg"],
            rec["angle_from_boresight_deg"],
            abs_tol=1e-6,
        )

    assert summary["per_line_j2000_state_queried"] is True
    assert summary["per_line_j2000_rotation_applied"] is True
    assert summary["rigid_rotation_invariance_verified"] is True
    assert summary["mars_body_center_499_resolved"] is False
    assert summary["mars_fixed_geometry_verified"] is False
    assert summary["light_time_and_aberration_applied"] is False
    assert summary["independent_trajectory_accuracy_verified"] is False
    assert summary["independent_pointing_accuracy_verified"] is False
    assert summary["physical_timing_validated"] is False
    assert summary["historical_calibration_validated"] is False
    assert summary["isis_execution_verified"] is False
    assert summary["surface_intersection_completed"] is False
    assert summary["scientific_processing_approved"] is False


def test_geometry_rejects_invalid_configuration_and_indices():
    integrator = _default_t01_integrator()
    fake_spice = _FakeSpice()
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)

    with pytest.raises(CTXInertialGeometryAuditError):
        CTXInertialLineGeometry(propagator="bad")  # type: ignore[arg-type]

    class _NoSpkezr:
        def pxform(self, src, dst, et):
            return np.eye(3)

    prop_no_spkezr = CTXInertialRayPropagator(integrator=integrator, spice_api=_NoSpkezr())
    with pytest.raises(CTXInertialGeometryAuditError, match="spkezr"):
        CTXInertialLineGeometry(propagator=prop_no_spkezr)

    with pytest.raises(CTXInertialGeometryAuditError):
        CTXInertialLineGeometry(propagator=propagator, target_body=" ")

    with pytest.raises(CTXInertialGeometryAuditError):
        CTXInertialLineGeometry(propagator=propagator, observer_body="")

    with pytest.raises(CTXInertialGeometryAuditError, match="NONE"):
        CTXInertialLineGeometry(propagator=propagator, aberration_correction="LT+S")

    geometry = CTXInertialLineGeometry(propagator=propagator)

    # Direct sample_line_geometry without overrides works
    direct = geometry.sample_line_geometry(0, 2499)
    assert direct["line_index"] == 0 and direct["science_index"] == 2499

    with pytest.raises(CTXInertialGeometryAuditError):
        geometry.spacecraft_state_for_line(7168)

    with pytest.raises(CTXInertialGeometryAuditError):
        geometry.sample_line_geometry(0, 5000)

    with pytest.raises(CTXInertialGeometryAuditError):
        geometry.summarize_lines(science_indices=(2499,))

    with pytest.raises(CTXInertialGeometryAuditError):
        geometry.summarize_lines(science_indices=(0, True))  # type: ignore[arg-type]


def test_audit_ctx_inertial_geometry_loads_unloads_and_separates_conventions(
    tmp_path, monkeypatch
):
    verified = _fake_kernel_root(tmp_path, monkeypatch)

    spice_nom = _FakeSpice()
    report_nom = audit_ctx_inertial_geometry(
        tmp_path, timing_convention="nominal", spice_api=spice_nom
    )
    assert len(verified) == len(geom.KERNELS) == 6
    assert spice_nom.unloaded == list(reversed(spice_nom.furnished_order))
    assert spice_nom.ktotal("ALL") == 0
    assert report_nom["timing_convention"] == "nominal"

    spice_ctr = _FakeSpice()
    report_ctr = audit_ctx_inertial_geometry(
        tmp_path, timing_convention="modeled_center", spice_api=spice_ctr
    )
    assert spice_ctr.unloaded == list(reversed(spice_ctr.furnished_order))
    assert report_ctr["timing_convention"] == "modeled_center"
    assert all(c > n for n, c in zip(spice_nom.pxform_epochs, spice_ctr.pxform_epochs))
    assert all(c > n for n, c in zip(spice_nom.spkezr_epochs, spice_ctr.spkezr_epochs))


def test_audit_ctx_inertial_geometry_defensive_kernel_and_pool_checks(
    tmp_path, monkeypatch
):
    _fake_kernel_root(tmp_path, monkeypatch)

    with pytest.raises(CTXInertialGeometryAuditError):
        audit_ctx_inertial_geometry(
            tmp_path, timing_convention="invalid", spice_api=_FakeSpice()
        )

    with pytest.raises(CTXInertialGeometryAuditError, match="Unexpected furnished kernel inventory"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice(extra_all=1))

    with pytest.raises(CTXInertialGeometryAuditError, match="Unexpected furnished kernel inventory"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice(ck_count=2))

    with pytest.raises(CTXInertialGeometryAuditError, match="Unexpected furnished kernel inventory"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice(spk_count=0))

    with pytest.raises(CTXInertialGeometryAuditError, match="Unexpected frame identifier"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice(bad_frame="J2000"))

    with pytest.raises(CTXInertialGeometryAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice(leak_on_unload=True))

    failing_spkezr = _FakeSpice(fail_spkezr=True)
    with pytest.raises(RuntimeError, match="simulated spkezr failure"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=failing_spkezr)
    assert failing_spkezr.unloaded == list(reversed(failing_spkezr.furnished_order))

    def _fail_verify(path, size, sha):
        raise ValueError("spk checksum mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(CTXInertialGeometryAuditError, match="spk checksum mismatch"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice())

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(CTXInertialGeometryAuditError, match="Symbolic-link kernel not permitted"):
        audit_ctx_inertial_geometry(tmp_path, spice_api=_FakeSpice())