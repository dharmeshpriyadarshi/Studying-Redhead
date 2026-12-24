"""Offline tests for per-line MRO CTX inertial (J2000) ray propagation."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_inertial_rays as inertial
from src.pipeline import mro_spice_ctx_pointing as pointing
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    _default_t01_integrator,
    _validated_rotation,
    audit_ctx_inertial_rays,
)


START_ET = 213219206.26134333


def _rot_x(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c = math.cos(rad)
    s = math.sin(rad)
    return np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, c, -s],
            [0.0, s, c],
        ],
        dtype=float,
    )


class _FakeSpice:
    def __init__(
        self,
        *,
        rot_fn=None,
        ck_count: int = 1,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        fail_pxform: bool = False,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.epochs_seen: list[float] = []
        self.rot_fn = rot_fn or (lambda et: _rot_x((et - START_ET) * 0.05))
        self.ck_count = ck_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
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
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def namfrm(self, name: str) -> int:
        ids = {"MRO_CTX": -74021, "J2000": 1}
        if name == self.bad_frame:
            return 999
        return ids[name]

    def pxform(self, src: str, dst: str, et: float) -> np.ndarray:
        assert src == "MRO_CTX"
        assert dst == "J2000"
        self.epochs_seen.append(et)
        if self.fail_pxform:
            raise RuntimeError("simulated pxform failure")
        return self.rot_fn(et)


def _fake_kernel_root(tmp_path: Path, monkeypatch) -> list[Path]:
    verified: list[Path] = []
    kernel_root = tmp_path / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in pointing.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")

    def _stub_verify(path, size, sha):
        verified.append(Path(path))

    monkeypatch.setattr(t01_audit, "verify_kernel", _stub_verify)
    return verified


def test_validated_rotation_accepts_proper_and_rejects_invalid():
    rot = _rot_x(12.5)
    assert np.allclose(_validated_rotation(rot, "ok"), rot)

    with pytest.raises(CTXInertialRayAuditError):
        _validated_rotation(np.eye(2), "wrong_shape")

    bad_nan = np.eye(3)
    bad_nan[0, 0] = float("nan")
    with pytest.raises(CTXInertialRayAuditError):
        _validated_rotation(bad_nan, "nonfinite")

    with pytest.raises(CTXInertialRayAuditError):
        _validated_rotation(np.eye(3) * 1.1, "non_orthogonal")

    reflection = np.diag([1.0, 1.0, -1.0])
    with pytest.raises(CTXInertialRayAuditError):
        _validated_rotation(reflection, "improper_det")


def test_propagator_preserves_invariance_and_tracks_slew_drift():
    integrator = _default_t01_integrator("modeled_center")
    fake_spice = _FakeSpice(rot_fn=lambda et: _rot_x((et - START_ET) * 0.1))
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)

    summary = propagator.summarize_lines(science_indices=(0, 2499, 4999))

    assert summary["audit_kind"] == "mro_ctx_t01_inertial_ray_propagation"
    assert summary["product_id"] == "T01_000883_2006_XI_20N281W"
    assert summary["source_frame"] == "MRO_CTX"
    assert summary["target_frame"] == "J2000"
    assert summary["timing_convention"] == "modeled_center"
    assert summary["sampled_lines"] == [0, 3583, 7167]
    assert len(summary["samples"]) == 9
    assert summary["max_unit_norm_error"] < 1e-12
    assert summary["max_fov_preservation_error_deg"] < 1e-9

    expected_mid_deg = float(integrator.offset_seconds_for_line(3583) - integrator.offset_seconds_for_line(0)) * 0.1
    expected_end_deg = float(integrator.offset_seconds_for_line(7167) - integrator.offset_seconds_for_line(0)) * 0.1
    assert math.isclose(summary["center_ray_drift_start_to_mid_deg"], expected_mid_deg, abs_tol=1e-6)
    assert math.isclose(summary["center_ray_drift_start_to_end_deg"], expected_end_deg, abs_tol=1e-6)

    assert summary["per_line_j2000_rotation_applied"] is True
    assert summary["rigid_rotation_invariance_verified"] is True
    assert summary["independent_pointing_accuracy_verified"] is False
    assert summary["physical_timing_validated"] is False
    assert summary["historical_calibration_validated"] is False
    assert summary["isis_execution_verified"] is False
    assert summary["light_time_and_aberration_applied"] is False
    assert summary["mars_fixed_geometry_verified"] is False
    assert summary["surface_intersection_completed"] is False
    assert summary["scientific_processing_approved"] is False


def test_propagator_rejects_invalid_inputs():
    integrator = _default_t01_integrator()
    fake_spice = _FakeSpice()

    with pytest.raises(CTXInertialRayAuditError):
        CTXInertialRayPropagator(integrator="bad", spice_api=fake_spice)  # type: ignore[arg-type]

    with pytest.raises(CTXInertialRayAuditError):
        CTXInertialRayPropagator(integrator=integrator, spice_api=object())

    with pytest.raises(CTXInertialRayAuditError):
        CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice, target_frame="   ")

    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)

    with pytest.raises(CTXInertialRayAuditError):
        propagator.rotation_matrix_for_line(7168)

    with pytest.raises(CTXInertialRayAuditError):
        propagator.propagate_line_ray(0, 5000)

    with pytest.raises(CTXInertialRayAuditError):
        propagator.summarize_lines(science_indices=(2499,))

    with pytest.raises(CTXInertialRayAuditError):
        propagator.summarize_lines(science_indices=(0, True))  # type: ignore[arg-type]


def test_audit_ctx_inertial_rays_loads_unloads_and_separates_conventions(tmp_path, monkeypatch):
    verified = _fake_kernel_root(tmp_path, monkeypatch)

    spice_nom = _FakeSpice()
    report_nom = audit_ctx_inertial_rays(
        tmp_path, timing_convention="nominal", spice_api=spice_nom
    )
    assert len(verified) == len(pointing.KERNELS)
    assert spice_nom.unloaded == list(reversed(spice_nom.furnished_order))
    assert spice_nom.ktotal("ALL") == 0
    assert report_nom["timing_convention"] == "nominal"

    spice_ctr = _FakeSpice()
    report_ctr = audit_ctx_inertial_rays(
        tmp_path, timing_convention="modeled_center", spice_api=spice_ctr
    )
    assert spice_ctr.unloaded == list(reversed(spice_ctr.furnished_order))
    assert report_ctr["timing_convention"] == "modeled_center"
    assert all(c > n for n, c in zip(spice_nom.epochs_seen, spice_ctr.epochs_seen))


def test_audit_ctx_inertial_rays_defensive_kernel_and_pool_checks(tmp_path, monkeypatch):
    _fake_kernel_root(tmp_path, monkeypatch)

    # Unexpected kernel inventory
    with pytest.raises(CTXInertialRayAuditError, match="Unexpected furnished kernel inventory"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice(extra_all=1))

    with pytest.raises(CTXInertialRayAuditError, match="Unexpected furnished kernel inventory"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice(ck_count=2))

    # Unexpected frame identifier
    with pytest.raises(CTXInertialRayAuditError, match="Unexpected frame identifier"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice(bad_frame="MRO_CTX"))

    # Pool not restored after unload
    with pytest.raises(CTXInertialRayAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice(leak_on_unload=True))

    # Unload still runs in reverse order if pxform raises
    failing_spice = _FakeSpice(fail_pxform=True)
    with pytest.raises(RuntimeError, match="simulated pxform failure"):
        audit_ctx_inertial_rays(tmp_path, spice_api=failing_spice)
    assert failing_spice.unloaded == list(reversed(failing_spice.furnished_order))

    # Kernel verification failure wrapped cleanly
    def _fail_verify(path, size, sha):
        raise ValueError("sha mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(CTXInertialRayAuditError, match="sha mismatch"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice())

    # Symlink rejection (mocked to avoid Windows symlink privileges)
    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(CTXInertialRayAuditError, match="Symbolic-link kernel not permitted"):
        audit_ctx_inertial_rays(tmp_path, spice_api=_FakeSpice())