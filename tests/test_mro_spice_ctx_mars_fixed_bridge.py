"""Offline tests for MRO CTX instantaneous IAU_MARS frame-bridge and PCK radii audit."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_mars_fixed_bridge as bridge_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_inertial_geometry import CTXInertialLineGeometry
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayPropagator,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import (
    CTXMarsFixedBridgeAuditError,
    CTXMarsFixedFrameBridge,
    _validated_position,
    _validated_radii,
    audit_ctx_mars_fixed_bridge,
)


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
ORBIT_RATE_DEG_S = 0.05
MARS_SPIN_RATE_DEG_S = 0.004
MARS_RADII_KM = np.array([3396.19, 3396.19, 3376.2], dtype=float)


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
    lt = ORBIT_RADIUS_KM / 299792.458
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
        spk_count: int = 1,
        text_count: int = 5,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        perturb_composition_deg: float = 0.0,
        perturb_pos_km: float = 0.0,
        fail_bodvrd: bool = False,
        fail_spkpos: bool = False,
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
        self.perturb_composition_deg = perturb_composition_deg
        self.perturb_pos_km = perturb_pos_km
        self.fail_bodvrd = fail_bodvrd
        self.fail_spkpos = fail_spkpos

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
        if self.fail_bodvrd:
            raise RuntimeError("simulated bodvrd failure")
        return 3, MARS_RADII_KM.copy()

    def pxform(self, src: str, dst: str, et: float) -> np.ndarray:
        self.pxform_epochs.append(et)
        if src == "MRO_CTX" and dst == "J2000":
            return _nadir_pointing_rotation(et)
        if src == "J2000" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et)
        if src == "MRO_CTX" and dst == "IAU_MARS":
            base = _j2000_to_iau_mars(et) @ _nadir_pointing_rotation(et)
            if self.perturb_composition_deg != 0.0:
                return _rot_z(self.perturb_composition_deg) @ base
            return base
        raise AssertionError(f"Unexpected pxform({src}->{dst})")

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "-74"
        assert ref == "J2000"
        assert abcorr == "NONE"
        assert obs == "4"
        self.spkezr_epochs.append(et)
        return _circular_orbit_state(et)

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "-74"
        assert ref == "IAU_MARS"
        assert abcorr == "NONE"
        assert obs == "4"
        self.spkpos_epochs.append(et)
        if self.fail_spkpos:
            raise RuntimeError("simulated spkpos failure")
        state, lt = _circular_orbit_state(et)
        pos_iau = _j2000_to_iau_mars(et) @ state[:3]
        if self.perturb_pos_km != 0.0:
            pos_iau = pos_iau + np.array([self.perturb_pos_km, 0.0, 0.0])
        return pos_iau, lt


def _fake_kernel_root(tmp_path: Path, monkeypatch) -> list[Path]:
    verified: list[Path] = []
    kernel_root = tmp_path / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in bridge_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")

    def _stub_verify(path, size, sha):
        verified.append(Path(path))

    monkeypatch.setattr(t01_audit, "verify_kernel", _stub_verify)
    return verified


def _make_bridge(fake_spice: _FakeSpice, convention: str = "modeled_center"):
    integrator = _default_t01_integrator(convention)
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)
    geometry = CTXInertialLineGeometry(propagator=propagator)
    return CTXMarsFixedFrameBridge(geometry=geometry)


def test_validated_position_and_radii_validators():
    pos, lt = _validated_position((np.array([1.0, 2.0, 3.0]), 0.012), "ok")
    assert np.allclose(pos, [1.0, 2.0, 3.0])
    assert math.isclose(lt, 0.012)

    for bad_pos in (
        [np.ones(3)],
        (np.ones(2), 0.0),
        (np.array([1.0, float("nan"), 0.0]), 0.0),
        (np.zeros(3), 0.0),
        (np.ones(3), True),
        (np.ones(3), "bad"),
        (np.ones(3), -0.5),
    ):
        with pytest.raises(CTXMarsFixedBridgeAuditError):
            _validated_position(bad_pos, "bad_pos")

    radii = _validated_radii((3, MARS_RADII_KM), "ok_radii")
    assert radii == [3396.19, 3396.19, 3376.2]

    for bad_radii in (
        [MARS_RADII_KM],
        (True, MARS_RADII_KM),
        ("three", MARS_RADII_KM),
        (2, MARS_RADII_KM),
        (3, np.array([3396.19, 3376.2])),
        (3, np.array([3396.19, float("nan"), 3376.2])),
        (3, np.array([3396.19, 0.0, 3376.2])),
    ):
        with pytest.raises(CTXMarsFixedBridgeAuditError):
            _validated_radii(bad_radii, "bad_radii")


def test_bridge_summarizes_iau_mars_invariance_and_flags():
    fake_spice = _FakeSpice()
    bridge = _make_bridge(fake_spice)

    summary = bridge.summarize_lines(science_indices=(0, 2499, 4999))

    assert summary["audit_kind"] == "mro_ctx_t01_instantaneous_iau_mars_bridge"
    assert summary["product_id"] == "T01_000883_2006_XI_20N281W"
    assert summary["source_frame"] == "MRO_CTX"
    assert summary["inertial_frame"] == "J2000"
    assert summary["mars_fixed_frame"] == "IAU_MARS"
    assert summary["mars_fixed_frame_id"] == 10014
    assert summary["observer_body"] == "4"
    assert summary["aberration_correction"] == "NONE"
    assert summary["mars_ellipsoid"]["radii_km"] == [3396.19, 3396.19, 3376.2]
    assert math.isclose(
        summary["mars_ellipsoid"]["polar_flattening_ac"],
        (3396.19 - 3376.2) / 3396.19,
        rel_tol=1e-12,
    )
    assert len(summary["line_states_iau_mars"]) == 3
    assert len(summary["samples"]) == 9
    assert summary["max_frame_composition_error"] < 1e-12
    assert summary["max_position_rotation_consistency_km"] < 1e-9
    assert summary["max_unit_norm_error"] < 1e-12
    assert summary["max_fov_preservation_error_deg"] < 1e-9
    assert summary["max_nadir_angle_invariance_error_deg"] < 1e-9
    assert (
        summary["displacement_iau_mars_start_to_end_km"]
        > summary["displacement_iau_mars_start_to_mid_km"]
        > 0.0
    )
    assert (
        summary["center_ray_iau_mars_drift_start_to_end_deg"]
        > summary["center_ray_iau_mars_drift_start_to_mid_deg"]
        > 0.0
    )

    assert summary["pck_local_fingerprint_verified"] is True
    assert summary["mars_triaxial_radii_loaded"] is True
    assert summary["instantaneous_iau_mars_rotation_applied"] is True
    assert summary["frame_composition_consistent"] is True
    assert summary["rigid_rotation_invariance_verified"] is True

    assert summary["independent_nasa_pck_checksum_verified"] is False
    assert summary["mars_body_center_499_resolved"] is False
    assert summary["light_time_and_aberration_applied"] is False
    assert summary["mars_fixed_geometry_verified"] is False
    assert summary["independent_trajectory_accuracy_verified"] is False
    assert summary["independent_pointing_accuracy_verified"] is False
    assert summary["physical_timing_validated"] is False
    assert summary["historical_calibration_validated"] is False
    assert summary["isis_execution_verified"] is False
    assert summary["surface_intersection_completed"] is False
    assert summary["scientific_processing_approved"] is False


def test_bridge_direct_calls_and_defensive_validation():
    fake_spice = _FakeSpice()
    bridge = _make_bridge(fake_spice)

    # Direct calls without precomputed overrides work cleanly
    assert bridge.mars_radii_km() == [3396.19, 3396.19, 3376.2]
    pos_rec = bridge.position_iau_mars_for_line(0)
    assert pos_rec["line_index"] == 0
    sample_rec = bridge.sample_line_mars_fixed(0, 2499)
    assert sample_rec["line_index"] == 0 and sample_rec["science_index"] == 2499

    # Constructor guards
    with pytest.raises(CTXMarsFixedBridgeAuditError):
        CTXMarsFixedFrameBridge(geometry="bad")  # type: ignore[arg-type]

    class _MissingSpkpos:
        def pxform(self, src, dst, et):
            return np.eye(3)

        def spkezr(self, targ, et, ref, abcorr, obs):
            return _circular_orbit_state(et)

    geom_missing = CTXInertialLineGeometry(
        propagator=CTXInertialRayPropagator(
            integrator=_default_t01_integrator(), spice_api=_MissingSpkpos()
        )
    )
    with pytest.raises(CTXMarsFixedBridgeAuditError, match="spkpos"):
        CTXMarsFixedFrameBridge(geometry=geom_missing)

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        CTXMarsFixedFrameBridge(geometry=bridge.geometry, mars_fixed_frame="  ")

    # Line/sample/override validation
    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.frame_matrices_for_line(7168)

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.position_iau_mars_for_line(7168)

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.position_iau_mars_for_line(0, r_j2000_to_iau=np.eye(2))

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.sample_line_mars_fixed(0, 5000)

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.summarize_lines(science_indices=(2499,))

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        bridge.summarize_lines(science_indices=(0, True))  # type: ignore[arg-type]

    # Composition mismatch & position rotation mismatch guards
    bad_comp_bridge = _make_bridge(_FakeSpice(perturb_composition_deg=0.5))
    with pytest.raises(CTXMarsFixedBridgeAuditError, match="Frame composition mismatch"):
        bad_comp_bridge.frame_matrices_for_line(0)

    bad_pos_bridge = _make_bridge(_FakeSpice(perturb_pos_km=1.0))
    with pytest.raises(
        CTXMarsFixedBridgeAuditError, match="IAU_MARS position rotation mismatch"
    ):
        bad_pos_bridge.position_iau_mars_for_line(0)


def test_audit_ctx_mars_fixed_bridge_loads_unloads_and_separates_conventions(
    tmp_path, monkeypatch
):
    verified = _fake_kernel_root(tmp_path, monkeypatch)

    spice_nom = _FakeSpice()
    report_nom = audit_ctx_mars_fixed_bridge(
        tmp_path, timing_convention="nominal", spice_api=spice_nom
    )
    assert len(verified) == len(bridge_mod.KERNELS) == 7
    assert spice_nom.unloaded == list(reversed(spice_nom.furnished_order))
    assert spice_nom.ktotal("ALL") == 0
    assert report_nom["timing_convention"] == "nominal"

    spice_ctr = _FakeSpice()
    report_ctr = audit_ctx_mars_fixed_bridge(
        tmp_path, timing_convention="modeled_center", spice_api=spice_ctr
    )
    assert spice_ctr.unloaded == list(reversed(spice_ctr.furnished_order))
    assert report_ctr["timing_convention"] == "modeled_center"
    assert all(c > n for n, c in zip(spice_nom.pxform_epochs, spice_ctr.pxform_epochs))
    assert all(c > n for n, c in zip(spice_nom.spkezr_epochs, spice_ctr.spkezr_epochs))
    assert all(c > n for n, c in zip(spice_nom.spkpos_epochs, spice_ctr.spkpos_epochs))


def test_audit_ctx_mars_fixed_bridge_defensive_kernel_and_pool_checks(
    tmp_path, monkeypatch
):
    _fake_kernel_root(tmp_path, monkeypatch)

    with pytest.raises(CTXMarsFixedBridgeAuditError):
        audit_ctx_mars_fixed_bridge(
            tmp_path, timing_convention="invalid", spice_api=_FakeSpice()
        )

    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=0),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXMarsFixedBridgeAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_mars_fixed_bridge(tmp_path, spice_api=bad_spice)

    with pytest.raises(CTXMarsFixedBridgeAuditError, match="Unexpected frame identifier"):
        audit_ctx_mars_fixed_bridge(
            tmp_path, spice_api=_FakeSpice(bad_frame="IAU_MARS")
        )

    with pytest.raises(CTXMarsFixedBridgeAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_mars_fixed_bridge(
            tmp_path, spice_api=_FakeSpice(leak_on_unload=True)
        )

    failing_bodvrd = _FakeSpice(fail_bodvrd=True)
    with pytest.raises(RuntimeError, match="simulated bodvrd failure"):
        audit_ctx_mars_fixed_bridge(tmp_path, spice_api=failing_bodvrd)
    assert failing_bodvrd.unloaded == list(reversed(failing_bodvrd.furnished_order))

    failing_spkpos = _FakeSpice(fail_spkpos=True)
    with pytest.raises(RuntimeError, match="simulated spkpos failure"):
        audit_ctx_mars_fixed_bridge(tmp_path, spice_api=failing_spkpos)
    assert failing_spkpos.unloaded == list(reversed(failing_spkpos.furnished_order))

    def _fail_verify(path, size, sha):
        raise ValueError("pck checksum mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(CTXMarsFixedBridgeAuditError, match="pck checksum mismatch"):
        audit_ctx_mars_fixed_bridge(tmp_path, spice_api=_FakeSpice())

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(
        CTXMarsFixedBridgeAuditError, match="Symbolic-link kernel not permitted"
    ):
        audit_ctx_mars_fixed_bridge(tmp_path, spice_api=_FakeSpice())