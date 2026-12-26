"""Offline tests for MRO CTX Mars body-center (499) and 4 <-> 499 bridge audit."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_mars_body_center as body_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import CTXInertialLineGeometry
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayPropagator,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import (
    CTXMarsBodyCenterAuditError,
    CTXMarsBodyCenterBridge,
    audit_ctx_mars_body_center,
)
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import CTXMarsFixedFrameBridge


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
ORBIT_RATE_DEG_S = 0.05
MARS_SPIN_RATE_DEG_S = 0.004
MARS_RADII_KM = np.array([3396.19, 3396.19, 3376.2], dtype=float)
BARY_TO_MARS_J2000_KM = np.array([-0.0026, -0.00165, 0.0006], dtype=float)
C_KM_S = 299792.458


def _rot_z(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c = math.cos(rad)
    s = math.sin(rad)
    return np.array(
        [
            [c, -s, 0.0],
            [s, c, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=float,
    )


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
    lt = float(np.linalg.norm(pos)) / C_KM_S
    return np.concatenate([pos, vel]), lt


def _nadir_pointing_rotation(et: float) -> np.ndarray:
    theta = math.radians((et - START_ET) * ORBIT_RATE_DEG_S)
    c = math.cos(theta)
    s = math.sin(theta)
    x_axis = np.array([-s, c, 0.0], dtype=float)
    y_axis = np.array([0.0, 0.0, -1.0], dtype=float)
    z_axis = np.array([-c, -s, 0.0], dtype=float)
    return np.column_stack([x_axis, y_axis, z_axis])


def _j2000_to_iau_mars(et: float) -> np.ndarray:
    return _rot_z(25.0 + (et - START_ET) * MARS_SPIN_RATE_DEG_S)


class _FakeSpice:
    def __init__(
        self,
        *,
        ck_count: int = 1,
        spk_count: int = 2,
        text_count: int = 5,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        bad_radii: bool = False,
        bad_499_state: bool = False,
        perturb_pos_499_iau_km: float = 0.0,
        perturb_offset_iau_km: float = 0.0,
        perturb_closure_499_km: float = 0.0,
        fail_spkezr_499: bool = False,
        fail_spkpos_499: bool = False,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.pxform_epochs: list[float] = []
        self.spkezr_epochs: list[float] = []
        self.spkpos_epochs: list[float] = []
        self.ck_count = ck_count
        self.spk_count = spk_count
        self.text_count = text_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.bad_radii = bad_radii
        self.bad_499_state = bad_499_state
        self.perturb_pos_499_iau_km = perturb_pos_499_iau_km
        self.perturb_offset_iau_km = perturb_offset_iau_km
        self.perturb_closure_499_km = perturb_closure_499_km
        self.fail_spkezr_499 = fail_spkezr_499
        self.fail_spkpos_499 = fail_spkpos_499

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
        if kind == "TEXT":
            return self.text_count
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def namfrm(self, name: str) -> int:
        ids = {"MRO_CTX": -74021, "J2000": 1, "IAU_MARS": 10014}
        if name == self.bad_frame:
            return 999
        return ids[name]

    def bodvrd(self, body: str, item: str, maxn: int):
        assert body == "MARS"
        assert item == "RADII"
        assert maxn == 3
        if self.bad_radii:
            return 2, np.array([3396.19, 3376.2], dtype=float)
        return 3, MARS_RADII_KM.copy()

    def pxform(self, src: str, dst: str, et: float) -> np.ndarray:
        self.pxform_epochs.append(et)
        if src == "MRO_CTX" and dst == "J2000":
            return _nadir_pointing_rotation(et)
        if src == "J2000" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et)
        if src == "MRO_CTX" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et) @ _nadir_pointing_rotation(et)
        raise AssertionError(f"Unexpected pxform({src}->{dst})")

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "-74"
        assert ref == "J2000"
        assert abcorr == "NONE"
        self.spkezr_epochs.append(et)
        state_4, lt_4 = _circular_orbit_state(et)
        if obs == "4":
            return state_4, lt_4
        if obs == "499":
            if self.fail_spkezr_499:
                raise RuntimeError("simulated spkezr 499 failure")
            if self.bad_499_state:
                return np.zeros(6, dtype=float), 0.0
            pos_499 = state_4[:3] - BARY_TO_MARS_J2000_KM
            if self.perturb_closure_499_km != 0.0:
                pos_499 = pos_499 + np.array([self.perturb_closure_499_km, 0.0, 0.0])
            st_499 = np.concatenate([pos_499, state_4[3:]])
            return st_499, float(np.linalg.norm(pos_499)) / C_KM_S
        raise AssertionError(f"Unexpected spkezr observer: {obs}")

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert abcorr == "NONE"
        self.spkpos_epochs.append(et)
        rot = _j2000_to_iau_mars(et)
        if targ == "-74" and obs == "4" and ref == "IAU_MARS":
            state_4, lt_4 = _circular_orbit_state(et)
            return rot @ state_4[:3], lt_4
        if targ == "-74" and obs == "499" and ref == "IAU_MARS":
            if self.fail_spkpos_499:
                raise RuntimeError("simulated spkpos 499 failure")
            state_4, _ = _circular_orbit_state(et)
            pos_j2000_499 = state_4[:3] - BARY_TO_MARS_J2000_KM
            if self.perturb_closure_499_km != 0.0:
                pos_j2000_499 = pos_j2000_499 + np.array(
                    [self.perturb_closure_499_km, 0.0, 0.0]
                )
            pos_iau = rot @ pos_j2000_499
            if self.perturb_pos_499_iau_km != 0.0:
                pos_iau = pos_iau + np.array([self.perturb_pos_499_iau_km, 0.0, 0.0])
            return pos_iau, float(np.linalg.norm(pos_iau)) / C_KM_S
        if targ == "499" and obs == "4" and ref == "J2000":
            return BARY_TO_MARS_J2000_KM.copy(), float(
                np.linalg.norm(BARY_TO_MARS_J2000_KM)
            ) / C_KM_S
        if targ == "499" and obs == "4" and ref == "IAU_MARS":
            off_iau = rot @ BARY_TO_MARS_J2000_KM
            if self.perturb_offset_iau_km != 0.0:
                off_iau = off_iau + np.array([self.perturb_offset_iau_km, 0.0, 0.0])
            return off_iau, float(np.linalg.norm(off_iau)) / C_KM_S
        raise AssertionError(f"Unexpected spkpos({targ}, {ref}, {obs})")


def _fake_kernel_root(tmp_path: Path, monkeypatch) -> list[Path]:
    verified: list[Path] = []
    kernel_root = tmp_path / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in body_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")

    def _stub_verify(path, size, sha):
        verified.append(Path(path))

    monkeypatch.setattr(t01_audit, "verify_kernel", _stub_verify)
    return verified


def _make_body_bridge(fake_spice: _FakeSpice, convention: str = "modeled_center"):
    integrator = _default_t01_integrator(convention)
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)
    geometry = CTXInertialLineGeometry(propagator=propagator)
    fixed_bridge = CTXMarsFixedFrameBridge(geometry=geometry)
    return CTXMarsBodyCenterBridge(bridge=fixed_bridge)


def test_body_center_bridge_summarizes_closure_invariance_and_flags():
    fake_spice = _FakeSpice()
    body_bridge = _make_body_bridge(fake_spice)

    summary = body_bridge.summarize_lines(science_indices=(0, 2499, 4999))

    expected_offset_m = float(np.linalg.norm(BARY_TO_MARS_J2000_KM)) * 1000.0
    assert summary["audit_kind"] == "mro_ctx_t01_mars_body_center_499_geometry"
    assert summary["product_id"] == "T01_000883_2006_XI_20N281W"
    assert summary["observer_body"] == "499"
    assert summary["observer_name"] == "MARS"
    assert summary["barycenter_body"] == "4"
    assert summary["barycenter_name"] == "MARS BARYCENTER"
    assert summary["aberration_correction"] == "NONE"
    assert summary["mar_spk_kernel"]["filename"] == "mar063.bsp"
    assert summary["mar_spk_kernel"]["bytes"] == 74976256
    assert summary["mars_ellipsoid"]["radii_km"] == [3396.19, 3396.19, 3376.2]
    assert math.isclose(summary["min_barycenter_offset_m"], expected_offset_m, rel_tol=1e-12)
    assert math.isclose(summary["max_barycenter_offset_m"], expected_offset_m, rel_tol=1e-12)
    assert len(summary["line_states_499"]) == 3
    assert len(summary["samples"]) == 9
    assert summary["max_frame_composition_error"] < 1e-12
    assert summary["max_position_rotation_consistency_km"] < 1e-9
    assert summary["max_offset_rotation_consistency_km"] < 1e-12
    assert summary["max_barycenter_closure_error_j2000_km"] < 1e-9
    assert summary["max_barycenter_closure_error_iau_mars_km"] < 1e-9
    assert summary["max_unit_norm_error"] < 1e-12
    assert summary["max_fov_preservation_error_deg"] < 1e-9
    assert summary["max_body_center_nadir_invariance_error_deg"] < 1e-9
    assert (
        summary["displacement_iau_mars_499_start_to_end_km"]
        > summary["displacement_iau_mars_499_start_to_mid_km"]
        > 0.0
    )
    assert summary["orbital_arc_j2000_499_start_to_end_deg"] > 0.0

    assert summary["mar063_local_fingerprint_verified"] is True
    assert summary["pck_local_fingerprint_verified"] is True
    assert summary["mars_triaxial_radii_loaded"] is True
    assert summary["mars_body_center_499_resolved"] is True
    assert summary["barycenter_vector_closure_verified"] is True
    assert summary["instantaneous_iau_mars_rotation_applied"] is True
    assert summary["frame_composition_consistent"] is True
    assert summary["rigid_rotation_invariance_verified"] is True

    assert summary["independent_nasa_spk_checksum_verified"] is False
    assert summary["independent_nasa_pck_checksum_verified"] is False
    assert summary["light_time_and_aberration_applied"] is False
    assert summary["mars_fixed_geometry_verified"] is False
    assert summary["independent_trajectory_accuracy_verified"] is False
    assert summary["independent_pointing_accuracy_verified"] is False
    assert summary["physical_timing_validated"] is False
    assert summary["historical_calibration_validated"] is False
    assert summary["isis_execution_verified"] is False
    assert summary["surface_intersection_completed"] is False
    assert summary["scientific_processing_approved"] is False


def test_body_center_bridge_direct_calls_and_defensive_validation():
    fake_spice = _FakeSpice()
    body_bridge = _make_body_bridge(fake_spice)

    # Direct calls without precomputed overrides work cleanly
    state_rec = body_bridge.body_center_state_for_line(0)
    assert state_rec["line_index"] == 0 and state_rec["observer_body"] == "499"
    sample_rec = body_bridge.sample_line_body_center(0, 2499)
    assert sample_rec["line_index"] == 0 and sample_rec["science_index"] == 2499

    # Constructor validation
    with pytest.raises(CTXMarsBodyCenterAuditError):
        CTXMarsBodyCenterBridge(bridge="bad")  # type: ignore[arg-type]

    with pytest.raises(CTXMarsBodyCenterAuditError):
        CTXMarsBodyCenterBridge(bridge=body_bridge.bridge, body_center_body=" ")

    with pytest.raises(CTXMarsBodyCenterAuditError):
        CTXMarsBodyCenterBridge(bridge=body_bridge.bridge, body_center_name="")

    # Line/sample/index validation
    with pytest.raises(CTXMarsBodyCenterAuditError):
        body_bridge.body_center_state_for_line(7168)

    with pytest.raises(CTXMarsBodyCenterAuditError):
        body_bridge.sample_line_body_center(0, 5000)

    with pytest.raises(CTXMarsBodyCenterAuditError):
        body_bridge.summarize_lines(science_indices=(2499,))

    with pytest.raises(CTXMarsBodyCenterAuditError):
        body_bridge.summarize_lines(science_indices=(0, True))  # type: ignore[arg-type]

    # Bad PCK radii and malformed 499 state wrapped cleanly
    with pytest.raises(CTXMarsBodyCenterAuditError):
        _make_body_bridge(_FakeSpice(bad_radii=True)).summarize_lines()

    with pytest.raises(CTXMarsBodyCenterAuditError):
        _make_body_bridge(_FakeSpice(bad_499_state=True)).body_center_state_for_line(0)

    # Rotation & closure mismatch guards
    with pytest.raises(
        CTXMarsBodyCenterAuditError, match="Body-center IAU_MARS position rotation mismatch"
    ):
        _make_body_bridge(
            _FakeSpice(perturb_pos_499_iau_km=1.0)
        ).body_center_state_for_line(0)

    with pytest.raises(
        CTXMarsBodyCenterAuditError, match="499-wrt-4 offset rotation mismatch"
    ):
        _make_body_bridge(
            _FakeSpice(perturb_offset_iau_km=1.0)
        ).body_center_state_for_line(0)

    with pytest.raises(
        CTXMarsBodyCenterAuditError, match="J2000 4<->499 vector closure mismatch"
    ):
        _make_body_bridge(
            _FakeSpice(perturb_closure_499_km=1.0)
        ).body_center_state_for_line(0)

    # Trigger IAU_MARS-only closure mismatch via perturbed bary_iau_state override
    bary_iau = body_bridge.bridge.position_iau_mars_for_line(0)
    bad_bary_iau = {
        **bary_iau,
        "position_iau_mars_km": [
            bary_iau["position_iau_mars_km"][0] + 1.0,
            bary_iau["position_iau_mars_km"][1],
            bary_iau["position_iau_mars_km"][2],
        ],
    }
    with pytest.raises(
        CTXMarsBodyCenterAuditError, match="IAU_MARS 4<->499 vector closure mismatch"
    ):
        body_bridge.body_center_state_for_line(0, bary_iau_state=bad_bary_iau)

    # Trigger body-center off-nadir invariance mismatch via perturbed state override
    bad_body_state = {
        **state_rec,
        "inward_body_center_unit_iau_mars": [0.0, 0.0, 1.0],
    }
    with pytest.raises(
        CTXMarsBodyCenterAuditError,
        match="Body-center off-nadir angle not preserved across IAU_MARS rotation",
    ):
        body_bridge.sample_line_body_center(0, 2499, body_center_state=bad_body_state)


def test_audit_ctx_mars_body_center_loads_unloads_and_separates_conventions(
    tmp_path, monkeypatch
):
    verified = _fake_kernel_root(tmp_path, monkeypatch)

    spice_nom = _FakeSpice()
    report_nom = audit_ctx_mars_body_center(
        tmp_path, timing_convention="nominal", spice_api=spice_nom
    )
    assert len(verified) == len(body_mod.KERNELS) == 8
    assert spice_nom.unloaded == list(reversed(spice_nom.furnished_order))
    assert spice_nom.ktotal("ALL") == 0
    assert report_nom["timing_convention"] == "nominal"

    spice_ctr = _FakeSpice()
    report_ctr = audit_ctx_mars_body_center(
        tmp_path, timing_convention="modeled_center", spice_api=spice_ctr
    )
    assert spice_ctr.unloaded == list(reversed(spice_ctr.furnished_order))
    assert report_ctr["timing_convention"] == "modeled_center"
    assert all(c > n for n, c in zip(spice_nom.pxform_epochs, spice_ctr.pxform_epochs))
    assert all(c > n for n, c in zip(spice_nom.spkezr_epochs, spice_ctr.spkezr_epochs))
    assert all(c > n for n, c in zip(spice_nom.spkpos_epochs, spice_ctr.spkpos_epochs))


def test_audit_ctx_mars_body_center_defensive_kernel_and_pool_checks(
    tmp_path, monkeypatch
):
    _fake_kernel_root(tmp_path, monkeypatch)

    with pytest.raises(CTXMarsBodyCenterAuditError):
        audit_ctx_mars_body_center(
            tmp_path, timing_convention="invalid", spice_api=_FakeSpice()
        )

    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXMarsBodyCenterAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_mars_body_center(tmp_path, spice_api=bad_spice)

    with pytest.raises(CTXMarsBodyCenterAuditError, match="Unexpected frame identifier"):
        audit_ctx_mars_body_center(
            tmp_path, spice_api=_FakeSpice(bad_frame="IAU_MARS")
        )

    with pytest.raises(CTXMarsBodyCenterAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_mars_body_center(
            tmp_path, spice_api=_FakeSpice(leak_on_unload=True)
        )

    failing_spkezr = _FakeSpice(fail_spkezr_499=True)
    with pytest.raises(RuntimeError, match="simulated spkezr 499 failure"):
        audit_ctx_mars_body_center(tmp_path, spice_api=failing_spkezr)
    assert failing_spkezr.unloaded == list(reversed(failing_spkezr.furnished_order))

    failing_spkpos = _FakeSpice(fail_spkpos_499=True)
    with pytest.raises(RuntimeError, match="simulated spkpos 499 failure"):
        audit_ctx_mars_body_center(tmp_path, spice_api=failing_spkpos)
    assert failing_spkpos.unloaded == list(reversed(failing_spkpos.furnished_order))

    def _fail_verify(path, size, sha):
        raise ValueError("mar063 checksum mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(CTXMarsBodyCenterAuditError, match="mar063 checksum mismatch"):
        audit_ctx_mars_body_center(tmp_path, spice_api=_FakeSpice())

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(
        CTXMarsBodyCenterAuditError, match="Symbolic-link kernel not permitted"
    ):
        audit_ctx_mars_body_center(tmp_path, spice_api=_FakeSpice())