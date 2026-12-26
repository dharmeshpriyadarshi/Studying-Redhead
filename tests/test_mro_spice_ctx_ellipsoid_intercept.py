"""Offline tests for MRO CTX triaxial Mars ellipsoid intersection and aberration audit."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import (
    CTXEllipsoidInterceptAuditError,
    CTXEllipsoidIntersector,
    _analytic_ellipsoid_intercept,
    _validated_reclat,
    _validated_sincpt,
    audit_ctx_ellipsoid_intercept,
)
from src.pipeline.mro_spice_ctx_inertial_geometry import CTXInertialLineGeometry
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayPropagator,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import CTXMarsBodyCenterBridge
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
        fail_sincpt: bool = False,
        perturb_spoint_off_ellipsoid_km: float = 0.0,
        perturb_spoint_on_ellipsoid_deg: float = 0.0,
        perturb_srfvec_km: float = 0.0,
        perturb_none_trgepc_s: float = 0.0,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.sincpt_epochs: list[float] = []
        self.ck_count = ck_count
        self.spk_count = spk_count
        self.text_count = text_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.bad_radii = bad_radii
        self.fail_sincpt = fail_sincpt
        self.perturb_spoint_off_ellipsoid_km = perturb_spoint_off_ellipsoid_km
        self.perturb_spoint_on_ellipsoid_deg = perturb_spoint_on_ellipsoid_deg
        self.perturb_srfvec_km = perturb_srfvec_km
        self.perturb_none_trgepc_s = perturb_none_trgepc_s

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
        state_4, lt_4 = _circular_orbit_state(et)
        if obs == "4":
            return state_4, lt_4
        if obs == "499":
            pos_499 = state_4[:3] - BARY_TO_MARS_J2000_KM
            return np.concatenate([pos_499, state_4[3:]]), float(
                np.linalg.norm(pos_499)
            ) / C_KM_S
        raise AssertionError(f"Unexpected spkezr observer: {obs}")

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert abcorr == "NONE"
        rot = _j2000_to_iau_mars(et)
        if targ == "-74" and obs == "4" and ref == "IAU_MARS":
            state_4, lt_4 = _circular_orbit_state(et)
            return rot @ state_4[:3], lt_4
        if targ == "-74" and obs == "499" and ref == "IAU_MARS":
            state_4, _ = _circular_orbit_state(et)
            pos_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
            return pos_iau, float(np.linalg.norm(pos_iau)) / C_KM_S
        if targ == "499" and obs == "4" and ref == "J2000":
            return BARY_TO_MARS_J2000_KM.copy(), float(
                np.linalg.norm(BARY_TO_MARS_J2000_KM)
            ) / C_KM_S
        if targ == "499" and obs == "4" and ref == "IAU_MARS":
            off_iau = rot @ BARY_TO_MARS_J2000_KM
            return off_iau, float(np.linalg.norm(off_iau)) / C_KM_S
        raise AssertionError(f"Unexpected spkpos({targ}, {ref}, {obs})")

    def sincpt(
        self,
        method: str,
        target: str,
        et: float,
        fixref: str,
        abcorr: str,
        obsrvr: str,
        dref: str,
        dvec,
    ):
        assert method == "ELLIPSOID"
        assert target == "MARS"
        assert fixref == "IAU_MARS"
        assert obsrvr == "-74"
        assert dref == "MRO_CTX"
        self.sincpt_epochs.append(et)
        if self.fail_sincpt:
            raise RuntimeError("simulated sincpt failure")

        rot = _j2000_to_iau_mars(et)
        state_4, _ = _circular_orbit_state(et)
        origin_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
        ray_iau = (rot @ _nadir_pointing_rotation(et)) @ np.asarray(dvec, dtype=float)
        ray_iau = ray_iau / np.linalg.norm(ray_iau)

        mode_rot_deg = {
            "NONE": self.perturb_spoint_on_ellipsoid_deg,
            "LT": 0.0030,
            "LT+S": 0.0006,
            "CN": 0.00302,
            "CN+S": 0.00059,
        }[abcorr]
        if mode_rot_deg != 0.0:
            ray_iau = _rot_z(mode_rot_deg) @ ray_iau
            ray_iau = ray_iau / np.linalg.norm(ray_iau)

        spoint, slant_km = _analytic_ellipsoid_intercept(
            origin_iau, ray_iau, MARS_RADII_KM
        )
        srfvec = spoint - origin_iau
        if abcorr == "NONE":
            trgepc = et - self.perturb_none_trgepc_s
        else:
            trgepc = et - (slant_km / C_KM_S)

        if self.perturb_spoint_off_ellipsoid_km != 0.0:
            spoint = spoint + np.array([self.perturb_spoint_off_ellipsoid_km, 0.0, 0.0])
        if self.perturb_srfvec_km != 0.0:
            srfvec = srfvec + np.array([self.perturb_srfvec_km, 0.0, 0.0])

        return spoint, trgepc, srfvec

    def reclat(self, rectan):
        x, y, z = [float(c) for c in rectan]
        r = math.sqrt(x * x + y * y + z * z)
        lon = math.atan2(y, x)
        lat = math.asin(max(-1.0, min(1.0, z / r)))
        return r, lon, lat


def _fake_kernel_root(tmp_path: Path, monkeypatch) -> list[Path]:
    verified: list[Path] = []
    kernel_root = tmp_path / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in ellip_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")

    def _stub_verify(path, size, sha):
        verified.append(Path(path))

    monkeypatch.setattr(t01_audit, "verify_kernel", _stub_verify)
    return verified


def _make_intersector(fake_spice: _FakeSpice, convention: str = "modeled_center"):
    integrator = _default_t01_integrator(convention)
    propagator = CTXInertialRayPropagator(integrator=integrator, spice_api=fake_spice)
    geometry = CTXInertialLineGeometry(propagator=propagator)
    fixed_bridge = CTXMarsFixedFrameBridge(geometry=geometry)
    body_bridge = CTXMarsBodyCenterBridge(bridge=fixed_bridge)
    return CTXEllipsoidIntersector(body_bridge=body_bridge)


def test_analytic_solver_and_validators():
    pt, t = _analytic_ellipsoid_intercept(
        np.array([3672.0, 0.0, 0.0]),
        np.array([-1.0, 0.0, 0.0]),
        MARS_RADII_KM,
    )
    assert np.allclose(pt, [3396.19, 0.0, 0.0])
    assert math.isclose(t, 3672.0 - 3396.19, rel_tol=1e-12)

    # Analytic solver rejection cases
    with pytest.raises(CTXEllipsoidInterceptAuditError):
        _analytic_ellipsoid_intercept(np.ones(2), np.array([-1.0, 0.0, 0.0]), MARS_RADII_KM)
    with pytest.raises(CTXEllipsoidInterceptAuditError):
        _analytic_ellipsoid_intercept(np.array([3672.0, 0.0, 0.0]), np.ones(2), MARS_RADII_KM)
    with pytest.raises(CTXEllipsoidInterceptAuditError, match="unit-normalized"):
        _analytic_ellipsoid_intercept(
            np.array([3672.0, 0.0, 0.0]), np.array([-2.0, 0.0, 0.0]), MARS_RADII_KM
        )
    with pytest.raises(CTXEllipsoidInterceptAuditError, match="radii"):
        _analytic_ellipsoid_intercept(
            np.array([3672.0, 0.0, 0.0]),
            np.array([-1.0, 0.0, 0.0]),
            np.array([3396.19, 0.0, 3376.2]),
        )
    with pytest.raises(CTXEllipsoidInterceptAuditError, match="does not intersect"):
        _analytic_ellipsoid_intercept(
            np.array([3672.0, 0.0, 0.0]),
            np.array([0.0, 1.0, 0.0]),
            MARS_RADII_KM,
        )
    with pytest.raises(CTXEllipsoidInterceptAuditError, match="strictly forward"):
        _analytic_ellipsoid_intercept(
            np.array([3672.0, 0.0, 0.0]),
            np.array([1.0, 0.0, 0.0]),
            MARS_RADII_KM,
        )

    # _validated_sincpt checks
    sp, te, sv = _validated_sincpt(
        (np.array([1.0, 0.0, 0.0]), 100.0, np.array([0.0, -1.0, 0.0])), "ok"
    )
    assert np.allclose(sp, [1.0, 0.0, 0.0]) and te == 100.0 and np.allclose(sv, [0.0, -1.0, 0.0])

    for bad_sc in (
        (np.ones(3), 1.0),
        (np.ones(2), 1.0, np.ones(3)),
        (np.zeros(3), 1.0, np.ones(3)),
        (np.ones(3), 1.0, np.ones(2)),
        (np.ones(3), 1.0, np.zeros(3)),
        (np.ones(3), True, np.ones(3)),
        (np.ones(3), "bad", np.ones(3)),
        (np.ones(3), float("nan"), np.ones(3)),
    ):
        with pytest.raises(CTXEllipsoidInterceptAuditError):
            _validated_sincpt(bad_sc, "bad")

    # _validated_reclat checks (negative east lon wraps to [0, 360))
    lat, elon, wlon, rad = _validated_reclat(
        (3396.19, math.radians(-90.0), math.radians(20.0)), "ok"
    )
    assert math.isclose(lat, 20.0, abs_tol=1e-12)
    assert math.isclose(elon, 270.0, abs_tol=1e-12)
    assert math.isclose(wlon, 90.0, abs_tol=1e-12)
    assert math.isclose(rad, 3396.19, abs_tol=1e-12)

    for bad_rc in (
        (3396.19, 0.0),
        (True, 0.0, 0.0),
        ("r", 0.0, 0.0),
        (float("inf"), 0.0, 0.0),
        (0.0, 0.0, 0.0),
    ):
        with pytest.raises(CTXEllipsoidInterceptAuditError):
            _validated_reclat(bad_rc, "bad")


def test_intersector_summarizes_intercepts_aberration_and_flags():
    fake_spice = _FakeSpice()
    intersector = _make_intersector(fake_spice)

    summary = intersector.summarize_lines(science_indices=(0, 2499, 4999))

    assert summary["audit_kind"] == "mro_ctx_t01_triaxial_ellipsoid_intercept"
    assert summary["product_id"] == "T01_000883_2006_XI_20N281W"
    assert summary["surface_method"] == "ELLIPSOID"
    assert summary["baseline_aberration_correction"] == "NONE"
    assert summary["mars_ellipsoid"]["radii_km"] == [3396.19, 3396.19, 3376.2]
    assert len(summary["samples_geometric_none"]) == 9
    assert len(summary["center_aberration_sensitivity"]) == 5
    assert summary["max_analytic_vs_sincpt_diff_m"] < 1e-6
    assert summary["max_srfvec_closure_error_m"] < 1e-6
    assert summary["max_ellipsoid_surface_residual"] < 1e-12
    assert summary["mid_line_chord_swath_km"] > 20.0
    assert summary["center_along_track_chord_km"] > 30.0
    assert summary["slant_range_max_km"] >= summary["slant_range_min_km"] > 200.0

    by_mode = {
        row["aberration_correction"]: row
        for row in summary["center_aberration_sensitivity"]
    }
    assert by_mode["NONE"]["shift_vs_none_m"] == 0.0
    assert by_mode["NONE"]["target_light_time_ms"] == 0.0
    assert by_mode["LT"]["shift_vs_none_m"] > by_mode["LT+S"]["shift_vs_none_m"] > 0.0
    assert by_mode["LT"]["target_light_time_ms"] > 0.5
    assert by_mode["CN"]["shift_vs_none_m"] > by_mode["CN+S"]["shift_vs_none_m"] > 0.0

    assert summary["mar063_local_fingerprint_verified"] is True
    assert summary["pck_local_fingerprint_verified"] is True
    assert summary["mars_triaxial_radii_loaded"] is True
    assert summary["mars_body_center_499_resolved"] is True
    assert summary["triaxial_ellipsoid_intersection_completed"] is True
    assert summary["analytic_vs_sincpt_closure_verified"] is True
    assert summary["aberration_sensitivity_audited"] is True

    assert summary["independent_nasa_spk_checksum_verified"] is False
    assert summary["independent_nasa_pck_checksum_verified"] is False
    assert summary["dem_terrain_intersection_completed"] is False
    assert summary["archived_footprint_parity_verified"] is False
    assert summary["mars_fixed_geometry_verified"] is False
    assert summary["independent_trajectory_accuracy_verified"] is False
    assert summary["independent_pointing_accuracy_verified"] is False
    assert summary["physical_timing_validated"] is False
    assert summary["historical_calibration_validated"] is False
    assert summary["isis_execution_verified"] is False
    assert summary["scientific_processing_approved"] is False


def test_intersector_direct_calls_and_defensive_validation():
    fake_spice = _FakeSpice()
    intersector = _make_intersector(fake_spice)

    # Direct calls without precomputed overrides work cleanly
    rec = intersector.intersect_line_sample(0, 2499)
    assert rec["line_index"] == 0 and rec["science_index"] == 2499
    sens = intersector.audit_aberration_modes(3583, 2499, aberration_modes=("NONE", "LT+S"))
    assert len(sens) == 2 and sens[0]["shift_vs_none_m"] == 0.0 and sens[1]["shift_vs_none_m"] > 0.0

    # Constructor guards
    with pytest.raises(CTXEllipsoidInterceptAuditError):
        CTXEllipsoidIntersector(body_bridge="bad")  # type: ignore[arg-type]

    class _MissingSincpt(_FakeSpice):
        sincpt = None  # type: ignore[assignment]

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="sincpt"):
        _make_intersector(_MissingSincpt())

    class _MissingReclat(_FakeSpice):
        reclat = None  # type: ignore[assignment]

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="reclat"):
        _make_intersector(_MissingReclat())

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="ELLIPSOID"):
        CTXEllipsoidIntersector(body_bridge=intersector.body_bridge, method="DSK/UNPRIORITIZED")

    # Input & solver error paths
    with pytest.raises(CTXEllipsoidInterceptAuditError, match="Unsupported aberration"):
        intersector.intersect_line_sample(0, 2499, abcorr="XLT")

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        intersector.intersect_line_sample(7168, 2499)

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        intersector.audit_aberration_modes(0, 2499, aberration_modes=())

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        intersector.audit_aberration_modes(0, 2499, aberration_modes=("LT",))

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        intersector.summarize_lines(science_indices=(2499,))

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        intersector.summarize_lines(science_indices=(0, True))  # type: ignore[arg-type]

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        _make_intersector(_FakeSpice(bad_radii=True)).summarize_lines()

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="triaxial ellipsoid"):
        _make_intersector(
            _FakeSpice(perturb_spoint_off_ellipsoid_km=1.0)
        ).intersect_line_sample(0, 2499)

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="Unexpected target epoch shift"):
        _make_intersector(
            _FakeSpice(perturb_none_trgepc_s=0.001)
        ).intersect_line_sample(0, 2499)

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="sincpt vs analytic"):
        _make_intersector(
            _FakeSpice(perturb_spoint_on_ellipsoid_deg=0.05)
        ).intersect_line_sample(0, 2499)

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="srfvec closure mismatch"):
        _make_intersector(
            _FakeSpice(perturb_srfvec_km=0.1)
        ).intersect_line_sample(0, 2499)


def test_audit_ctx_ellipsoid_intercept_loads_unloads_and_separates_conventions(
    tmp_path, monkeypatch
):
    verified = _fake_kernel_root(tmp_path, monkeypatch)

    spice_nom = _FakeSpice()
    report_nom = audit_ctx_ellipsoid_intercept(
        tmp_path, timing_convention="nominal", spice_api=spice_nom
    )
    assert len(verified) == len(ellip_mod.KERNELS) == 8
    assert spice_nom.unloaded == list(reversed(spice_nom.furnished_order))
    assert spice_nom.ktotal("ALL") == 0
    assert report_nom["timing_convention"] == "nominal"

    spice_ctr = _FakeSpice()
    report_ctr = audit_ctx_ellipsoid_intercept(
        tmp_path, timing_convention="modeled_center", spice_api=spice_ctr
    )
    assert spice_ctr.unloaded == list(reversed(spice_ctr.furnished_order))
    assert report_ctr["timing_convention"] == "modeled_center"
    assert all(c > n for n, c in zip(spice_nom.sincpt_epochs, spice_ctr.sincpt_epochs))


def test_audit_ctx_ellipsoid_intercept_defensive_kernel_and_pool_checks(
    tmp_path, monkeypatch
):
    _fake_kernel_root(tmp_path, monkeypatch)

    with pytest.raises(CTXEllipsoidInterceptAuditError):
        audit_ctx_ellipsoid_intercept(
            tmp_path, timing_convention="invalid", spice_api=_FakeSpice()
        )

    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXEllipsoidInterceptAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_ellipsoid_intercept(tmp_path, spice_api=bad_spice)

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="Unexpected frame identifier"):
        audit_ctx_ellipsoid_intercept(
            tmp_path, spice_api=_FakeSpice(bad_frame="IAU_MARS")
        )

    with pytest.raises(CTXEllipsoidInterceptAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_ellipsoid_intercept(
            tmp_path, spice_api=_FakeSpice(leak_on_unload=True)
        )

    failing_sincpt = _FakeSpice(fail_sincpt=True)
    with pytest.raises(RuntimeError, match="simulated sincpt failure"):
        audit_ctx_ellipsoid_intercept(tmp_path, spice_api=failing_sincpt)
    assert failing_sincpt.unloaded == list(reversed(failing_sincpt.furnished_order))

    def _fail_verify(path, size, sha):
        raise ValueError("ellipsoid kernel checksum mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(
        CTXEllipsoidInterceptAuditError, match="ellipsoid kernel checksum mismatch"
    ):
        audit_ctx_ellipsoid_intercept(tmp_path, spice_api=_FakeSpice())

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(
        CTXEllipsoidInterceptAuditError, match="Symbolic-link kernel not permitted"
    ):
        audit_ctx_ellipsoid_intercept(tmp_path, spice_api=_FakeSpice())