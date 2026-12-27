"""Offline tests for MRO CTX solar illumination, seasonal longitude, and DBF angle audit."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_illumination_audit as illum_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import _analytic_ellipsoid_intercept
from src.pipeline.mro_spice_ctx_footprint_comparison import (
    CTXFootprintComparisonAuditError,
)
from src.pipeline.mro_spice_ctx_illumination_audit import (
    CTXIlluminationAuditError,
    CTXIlluminationAuditor,
    _analytic_illumination_deg,
    _validated_angle_deg,
    _validated_ilumin,
    _validated_scalar_float,
    _validated_sun_position,
    _wrap_diff_deg_180,
    audit_ctx_illumination,
)


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
BASE_LAT_DEG = 20.0
BASE_LON_DEG = 78.504
LAT_RATE_DEG_S = 0.056
MARS_SPIN_RATE_DEG_S = 0.004
MARS_RADII_KM = np.array([3396.19, 3396.19, 3376.2], dtype=float)
BARY_TO_MARS_J2000_KM = np.array([-0.0026, -0.00165, 0.0006], dtype=float)
C_KM_S = 299792.458

_SUN_LAT = math.radians(20.0)
_SUN_LON = math.radians(125.0)
SUN_J2000_KM = 2.42e8 * np.array(
    [
        math.cos(_SUN_LAT) * math.cos(_SUN_LON),
        math.cos(_SUN_LAT) * math.sin(_SUN_LON),
        math.sin(_SUN_LAT),
    ],
    dtype=float,
)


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


def _polar_basis(et: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lat = math.radians(BASE_LAT_DEG + (et - START_ET) * LAT_RATE_DEG_S)
    phi = math.radians(BASE_LON_DEG)
    u_r = np.array(
        [math.cos(lat) * math.cos(phi), math.cos(lat) * math.sin(phi), math.sin(lat)],
        dtype=float,
    )
    u_n = np.array(
        [-math.sin(lat) * math.cos(phi), -math.sin(lat) * math.sin(phi), math.cos(lat)],
        dtype=float,
    )
    u_e = np.array([-math.sin(phi), math.cos(phi), 0.0], dtype=float)
    return u_r, u_n, u_e


def _polar_orbit_state(et: float) -> tuple[np.ndarray, float]:
    u_r, u_n, _u_e = _polar_basis(et)
    omega = math.radians(LAT_RATE_DEG_S)
    pos = ORBIT_RADIUS_KM * u_r
    vel = ORBIT_RADIUS_KM * omega * u_n
    return np.concatenate([pos, vel]), float(np.linalg.norm(pos)) / C_KM_S


def _nadir_pointing_rotation(et: float) -> np.ndarray:
    u_r, u_n, u_e = _polar_basis(et)
    return np.column_stack([u_n, u_e, -u_r])


def _j2000_to_iau_mars(et: float) -> np.ndarray:
    return _rot_z(-(et - START_ET) * MARS_SPIN_RATE_DEG_S)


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
        fail_ilumin: bool = False,
        perturb_ilumin_trgepc_s: float = 0.0,
        perturb_ilumin_srfvec_m: float = 0.0,
        perturb_ilumin_angle_deg: float = 0.0,
        lt_srfvec_jitter_m: float = 0.0134,
        cn_srfvec_jitter_m: float = 1e-5,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.ck_count = ck_count
        self.spk_count = spk_count
        self.text_count = text_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.bad_radii = bad_radii
        self.fail_ilumin = fail_ilumin
        self.perturb_ilumin_trgepc_s = perturb_ilumin_trgepc_s
        self.perturb_ilumin_srfvec_m = perturb_ilumin_srfvec_m
        self.perturb_ilumin_angle_deg = perturb_ilumin_angle_deg
        self.lt_srfvec_jitter_m = lt_srfvec_jitter_m
        self.cn_srfvec_jitter_m = cn_srfvec_jitter_m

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
        assert body == "MARS" and item == "RADII" and maxn == 3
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
        assert targ == "-74" and ref == "J2000" and abcorr == "NONE"
        state_4, lt_4 = _polar_orbit_state(et)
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
            state_4, lt_4 = _polar_orbit_state(et)
            return rot @ state_4[:3], lt_4
        if targ == "-74" and obs == "499" and ref == "IAU_MARS":
            state_4, _ = _polar_orbit_state(et)
            pos_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
            return pos_iau, float(np.linalg.norm(pos_iau)) / C_KM_S
        if targ == "499" and obs == "4" and ref == "J2000":
            return BARY_TO_MARS_J2000_KM.copy(), float(
                np.linalg.norm(BARY_TO_MARS_J2000_KM)
            ) / C_KM_S
        if targ == "499" and obs == "4" and ref == "IAU_MARS":
            off_iau = rot @ BARY_TO_MARS_J2000_KM
            return off_iau, float(np.linalg.norm(off_iau)) / C_KM_S
        if targ == "SUN" and obs == "499" and ref == "IAU_MARS":
            sun_iau = rot @ SUN_J2000_KM
            return sun_iau, float(np.linalg.norm(sun_iau)) / C_KM_S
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
        rot = _j2000_to_iau_mars(et)
        state_4, _ = _polar_orbit_state(et)
        origin_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
        ray_iau = (rot @ _nadir_pointing_rotation(et)) @ np.asarray(dvec, dtype=float)
        ray_iau = ray_iau / np.linalg.norm(ray_iau)

        mode_rot_deg = {
            "NONE": 0.0,
            "LT": 0.0002,
            "LT+S": 0.00005,
            "CN": 0.00021,
            "CN+S": 0.00004,
        }[abcorr]
        if mode_rot_deg != 0.0:
            ray_iau = _rot_z(mode_rot_deg) @ ray_iau
            ray_iau = ray_iau / np.linalg.norm(ray_iau)

        spoint, slant_km = _analytic_ellipsoid_intercept(
            origin_iau, ray_iau, MARS_RADII_KM
        )
        srfvec = spoint - origin_iau
        trgepc = et if abcorr == "NONE" else et - (slant_km / C_KM_S)
        return spoint, trgepc, srfvec

    def reclat(self, rectan):
        x, y, z = [float(c) for c in rectan]
        r = math.sqrt(x * x + y * y + z * z)
        lon = math.atan2(y, x)
        lat = math.asin(max(-1.0, min(1.0, z / r)))
        return r, lon, lat

    def ilumin(
        self,
        method: str,
        target: str,
        et: float,
        fixref: str,
        abcorr: str,
        obsrvr: str,
        spoint,
    ):
        assert method == "ELLIPSOID" and target == "MARS" and fixref == "IAU_MARS"
        assert obsrvr == "-74"
        if self.fail_ilumin:
            raise RuntimeError("simulated ilumin failure")

        rot = _j2000_to_iau_mars(et)
        state_4, _ = _polar_orbit_state(et)
        origin_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
        sun_iau = rot @ SUN_J2000_KM
        sp = np.asarray(spoint, dtype=float)
        srfvec = sp - origin_iau
        slant_km = float(np.linalg.norm(srfvec))
        trgepc = et if abcorr == "NONE" else et - (slant_km / C_KM_S)

        if abcorr in ("LT", "LT+S") and self.lt_srfvec_jitter_m != 0.0:
            srfvec = srfvec + np.array([self.lt_srfvec_jitter_m / 1000.0, 0.0, 0.0])
        elif abcorr in ("CN", "CN+S") and self.cn_srfvec_jitter_m != 0.0:
            srfvec = srfvec + np.array([self.cn_srfvec_jitter_m / 1000.0, 0.0, 0.0])

        if self.perturb_ilumin_trgepc_s != 0.0:
            trgepc += self.perturb_ilumin_trgepc_s
        if self.perturb_ilumin_srfvec_m != 0.0:
            srfvec = srfvec + np.array([self.perturb_ilumin_srfvec_m / 1000.0, 0.0, 0.0])

        ph_deg, inc_deg, em_deg = _analytic_illumination_deg(
            sp, origin_iau, sun_iau, MARS_RADII_KM
        )
        if abcorr in ("LT+S", "CN+S"):
            inc_deg += 0.004
            ph_deg += 0.004
        if self.perturb_ilumin_angle_deg != 0.0:
            ph_deg += self.perturb_ilumin_angle_deg

        return (
            trgepc,
            srfvec,
            math.radians(ph_deg),
            math.radians(inc_deg),
            math.radians(em_deg),
        )

    def lspcn(self, body: str, et: float, abcorr: str) -> float:
        assert body == "MARS"
        deg = 115.7064 if abcorr in ("LT+S", "CN+S") else 115.7107
        return math.radians(deg)


def _baseline_archived_dbf(fake_spice: _FakeSpice) -> dict:
    dummy = {
        "em_angle_deg": 0.0,
        "in_angle_deg": 0.0,
        "ph_angle_deg": 0.0,
        "sol_long_deg": 115.71,
    }
    auditor = CTXIlluminationAuditor(spice_api=fake_spice, archived_footprint=dummy)
    intersector = auditor._build_intersector("modeled_center")
    rec = auditor._evaluate_point(intersector, 3583, 2499, "NONE", MARS_RADII_KM)
    return {
        "em_angle_deg": rec["emission_angle_deg"] + 0.012,
        "in_angle_deg": rec["incidence_angle_deg"] + 0.003,
        "ph_angle_deg": rec["phase_angle_deg"] + 0.008,
        "sol_long_deg": 115.71,
    }


def _setup_fake_kernels(tmp_path: Path, monkeypatch, archived_dict: dict) -> Path:
    spice_root = tmp_path / "spice"
    kernel_root = spice_root / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in illum_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    monkeypatch.setattr(
        illum_mod, "_load_archived_footprint", lambda ode_root: archived_dict
    )
    return spice_root


def test_validators_analytic_geometry_and_angle_wrap():
    assert _validated_scalar_float(1.5, "ok") == 1.5
    for bad in (True, "x", float("nan"), float("inf")):
        with pytest.raises(CTXIlluminationAuditError):
            _validated_scalar_float(bad, "bad")

    assert math.isclose(_validated_angle_deg(0.0, "zero"), 0.0)
    assert math.isclose(_validated_angle_deg(-1e-15, "clamp"), 0.0)
    assert math.isclose(_validated_angle_deg(math.pi, "pi"), 180.0)
    for bad_rad in (-0.01, math.pi + 0.01):
        with pytest.raises(CTXIlluminationAuditError, match="range"):
            _validated_angle_deg(bad_rad, "oob")

    trgepc, srfvec, ph, inc, em = _validated_ilumin(
        (10.0, np.array([1.0, 0.0, 0.0]), 0.5, 0.4, 0.1), "ok"
    )
    assert trgepc == 10.0 and np.allclose(srfvec, [1.0, 0.0, 0.0])
    assert math.isclose(ph, math.degrees(0.5))
    assert math.isclose(inc, math.degrees(0.4))
    assert math.isclose(em, math.degrees(0.1))

    for bad_il in (
        (10.0, np.ones(3), 0.1, 0.2),
        (10.0, np.ones(2), 0.1, 0.2, 0.3),
        (10.0, np.zeros(3), 0.1, 0.2, 0.3),
        (10.0, np.ones(3), -1.0, 0.2, 0.3),
    ):
        with pytest.raises(CTXIlluminationAuditError):
            _validated_ilumin(bad_il, "bad")

    pos = _validated_sun_position((np.array([1.0, 2.0, 3.0]), 800.0), "sun")
    assert np.allclose(pos, [1.0, 2.0, 3.0])
    for bad_sun in (
        (np.ones(3),),
        (np.ones(2), 1.0),
        (np.zeros(3), 1.0),
    ):
        with pytest.raises(CTXIlluminationAuditError):
            _validated_sun_position(bad_sun, "bad")

    # Analytic illumination: observer and sun both directly above surface point -> all 0 deg
    ph0, inc0, em0 = _analytic_illumination_deg(
        np.array([3396.19, 0.0, 0.0]),
        np.array([3672.0, 0.0, 0.0]),
        np.array([2.4e8, 0.0, 0.0]),
        MARS_RADII_KM,
    )
    assert ph0 == 0.0 and inc0 == 0.0 and em0 == 0.0

    with pytest.raises(CTXIlluminationAuditError, match="radii"):
        _analytic_illumination_deg(
            np.array([1.0, 0.0, 0.0]),
            np.array([2.0, 0.0, 0.0]),
            np.array([3.0, 0.0, 0.0]),
            np.array([3396.19, 0.0, 3376.2]),
        )
    with pytest.raises(CTXIlluminationAuditError, match="Degenerate"):
        _analytic_illumination_deg(
            np.zeros(3),
            np.array([2.0, 0.0, 0.0]),
            np.array([3.0, 0.0, 0.0]),
            MARS_RADII_KM,
        )
    with pytest.raises(CTXIlluminationAuditError, match="Degenerate"):
        _analytic_illumination_deg(
            np.array([3396.19, 0.0, 0.0]),
            np.array([3396.19, 0.0, 0.0]),
            np.array([2.4e8, 0.0, 0.0]),
            MARS_RADII_KM,
        )

    assert math.isclose(_wrap_diff_deg_180(0.1, 359.9), 0.2, abs_tol=1e-12)
    assert math.isclose(_wrap_diff_deg_180(359.9, 0.1), -0.2, abs_tol=1e-12)


def test_audit_ctx_illumination_end_to_end_and_flags(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    archived = _baseline_archived_dbf(fake_spice)
    spice_root = _setup_fake_kernels(tmp_path, monkeypatch, archived)

    report = audit_ctx_illumination(
        spice_root=spice_root, ode_root=tmp_path, spice_api=fake_spice
    )

    assert fake_spice.unloaded == list(reversed(fake_spice.furnished_order))
    assert fake_spice.ktotal("ALL") == 0
    assert report["audit_kind"] == "mro_ctx_t01_illumination_and_seasonal_audit"
    assert report["product_id"] == illum_mod.PRODUCT_ID
    assert report["detector_layout"]["stored_samples"] == 5056
    assert report["detector_layout"]["detector_samples"] == 5000
    assert report["detector_layout"]["extra_stored_columns"] == 56
    assert len(report["center_comparisons"]) == 7
    assert len(report["corner_samples_modeled_center_none"]) == 4
    assert report["max_analytic_vs_ilumin_angle_diff_deg"] < 1e-10
    assert report["max_sincpt_vs_ilumin_trgepc_diff_s"] < 1e-12
    assert math.isclose(report["max_sincpt_vs_ilumin_srfvec_diff_m"], 0.0134, rel_tol=1e-6)

    by_cfg = {
        (c["timing_convention"], c["aberration_correction"]): c
        for c in report["center_comparisons"]
    }
    assert by_cfg[("modeled_center", "NONE")]["sincpt_vs_ilumin_srfvec_diff_m"] == 0.0
    assert by_cfg[("modeled_center", "CN")]["sincpt_vs_ilumin_srfvec_diff_m"] < 1e-4
    assert by_cfg[("modeled_center", "LT")]["sincpt_vs_ilumin_srfvec_diff_m"] > 0.01
    assert by_cfg[("modeled_center", "NONE")]["all_within_0p005_deg"] is False

    # Nominal-only config list still resolves modeled_center for corner baseline
    nom_spice = _FakeSpice()
    nom_report = audit_ctx_illumination(
        spice_root=spice_root,
        ode_root=tmp_path,
        configs=(("nominal", "NONE"),),
        spice_api=nom_spice,
    )
    assert len(nom_report["center_comparisons"]) == 1
    assert len(nom_report["corner_samples_modeled_center_none"]) == 4

    assert report["mar063_local_fingerprint_verified"] is True
    assert report["pck_local_fingerprint_verified"] is True
    assert report["archived_ode_footprint_fingerprints_verified"] is True
    assert report["mars_triaxial_radii_loaded"] is True
    assert report["mars_body_center_499_resolved"] is True
    assert report["triaxial_ellipsoid_intersection_completed"] is True
    assert report["solar_ephemeris_sun_to_mars_resolved"] is True
    assert report["center_illumination_audit_completed"] is True
    assert report["analytic_vs_ilumin_closure_verified"] is True
    assert report["archived_dbf_angles_compared"] is True

    assert report["archived_illumination_parity_verified"] is False
    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["de421_planetary_ephemeris_compared"] is False
    assert report["independent_nasa_spk_checksum_verified"] is False
    assert report["independent_nasa_pck_checksum_verified"] is False
    assert report["dem_terrain_intersection_completed"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False


def test_auditor_defensive_validation_and_mode_tolerances():
    fake_spice = _FakeSpice()
    archived = _baseline_archived_dbf(fake_spice)
    auditor = CTXIlluminationAuditor(spice_api=fake_spice, archived_footprint=archived)

    with pytest.raises(CTXIlluminationAuditError, match="Invalid archived footprint"):
        CTXIlluminationAuditor(spice_api=fake_spice, archived_footprint="bad")  # type: ignore[arg-type]
    with pytest.raises(CTXIlluminationAuditError, match="Missing archived DBF angle"):
        CTXIlluminationAuditor(spice_api=fake_spice, archived_footprint={"em_angle_deg": 8.0})

    class _MissingIlumin(_FakeSpice):
        ilumin = None  # type: ignore[assignment]

    with pytest.raises(CTXIlluminationAuditError, match="ilumin"):
        CTXIlluminationAuditor(spice_api=_MissingIlumin(), archived_footprint=archived)

    with pytest.raises(CTXIlluminationAuditError, match="non-empty sequence"):
        auditor.summarize(configs=())
    with pytest.raises(CTXIlluminationAuditError):
        auditor.summarize(configs=(("invalid", "NONE"),))
    with pytest.raises(CTXIlluminationAuditError, match="Unsupported aberration"):
        auditor.summarize(configs=(("modeled_center", "XLT"),))
    with pytest.raises(CTXIlluminationAuditError):
        CTXIlluminationAuditor(
            spice_api=_FakeSpice(bad_radii=True), archived_footprint=archived
        ).summarize(configs=(("modeled_center", "NONE"),))

    intersector = auditor._build_intersector("modeled_center")
    with pytest.raises(CTXIlluminationAuditError):
        auditor._evaluate_point(intersector, 7168, 2499, "NONE", MARS_RADII_KM)

    # trgepc mismatch
    with pytest.raises(CTXIlluminationAuditError, match="trgepc mismatch"):
        CTXIlluminationAuditor(
            spice_api=_FakeSpice(perturb_ilumin_trgepc_s=1e-3),
            archived_footprint=archived,
        ).summarize(configs=(("modeled_center", "NONE"),))

    # Mode-aware srfvec tolerances: 1e-4 m fails NONE (tol 1e-6 m), passes CN (tol 1e-3 m)
    strict_none = CTXIlluminationAuditor(
        spice_api=_FakeSpice(perturb_ilumin_srfvec_m=1e-4),
        archived_footprint=archived,
    )
    with pytest.raises(CTXIlluminationAuditError, match="srfvec mismatch"):
        strict_none.summarize(configs=(("modeled_center", "NONE"),))

    # 0.1 m exceeds LT tolerance (5e-2 m)
    with pytest.raises(CTXIlluminationAuditError, match="srfvec mismatch"):
        CTXIlluminationAuditor(
            spice_api=_FakeSpice(lt_srfvec_jitter_m=0.1),
            archived_footprint=archived,
        ).summarize(configs=(("modeled_center", "LT"),))

    # Analytic vs ilumin mismatch under NONE
    with pytest.raises(CTXIlluminationAuditError, match="analytic vs ilumin mismatch"):
        CTXIlluminationAuditor(
            spice_api=_FakeSpice(perturb_ilumin_angle_deg=0.01),
            archived_footprint=archived,
        ).summarize(configs=(("modeled_center", "NONE"),))

    # DBF angle sanity limit exceeded
    bad_dbf = {**archived, "em_angle_deg": archived["em_angle_deg"] + 2.0}
    with pytest.raises(CTXIlluminationAuditError, match="exceeds sanity limit"):
        CTXIlluminationAuditor(
            spice_api=fake_spice, archived_footprint=bad_dbf
        ).summarize(configs=(("modeled_center", "NONE"),))


def test_audit_ctx_illumination_kernel_pool_and_archive_errors(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    archived = _baseline_archived_dbf(fake_spice)
    spice_root = _setup_fake_kernels(tmp_path, monkeypatch, archived)

    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXIlluminationAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_illumination(
                spice_root=spice_root, ode_root=tmp_path, spice_api=bad_spice
            )

    with pytest.raises(CTXIlluminationAuditError, match="Unexpected frame identifier"):
        audit_ctx_illumination(
            spice_root=spice_root,
            ode_root=tmp_path,
            spice_api=_FakeSpice(bad_frame="IAU_MARS"),
        )

    with pytest.raises(CTXIlluminationAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_illumination(
            spice_root=spice_root,
            ode_root=tmp_path,
            spice_api=_FakeSpice(leak_on_unload=True),
        )

    failing = _FakeSpice(fail_ilumin=True)
    with pytest.raises(RuntimeError, match="simulated ilumin failure"):
        audit_ctx_illumination(
            spice_root=spice_root, ode_root=tmp_path, spice_api=failing
        )
    assert failing.unloaded == list(reversed(failing.furnished_order))

    monkeypatch.setattr(
        t01_audit,
        "verify_kernel",
        lambda path, size, sha: (_ for _ in ()).throw(ValueError("bad kernel sha")),
    )
    with pytest.raises(CTXIlluminationAuditError, match="bad kernel sha"):
        audit_ctx_illumination(
            spice_root=spice_root, ode_root=tmp_path, spice_api=_FakeSpice()
        )

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(CTXIlluminationAuditError, match="Symbolic-link"):
        audit_ctx_illumination(
            spice_root=spice_root, ode_root=tmp_path, spice_api=_FakeSpice()
        )

    monkeypatch.setattr(
        illum_mod,
        "_load_archived_footprint",
        lambda ode_root: (_ for _ in ()).throw(
            CTXFootprintComparisonAuditError("broken ode archive")
        ),
    )
    with pytest.raises(CTXIlluminationAuditError, match="broken ode archive"):
        audit_ctx_illumination(
            spice_root=spice_root, ode_root=tmp_path, spice_api=_FakeSpice()
        )