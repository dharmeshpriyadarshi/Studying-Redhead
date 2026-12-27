"""Offline tests for mar063.bsp vs. NAIF de421.bsp planetary ephemeris parity audit."""

import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_de421_ephemeris_audit as de_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_de421_ephemeris_audit import (
    CTXDe421EphemerisAuditError,
    CTXDe421EphemerisAuditor,
    _inspect_spk_metadata,
    _state_delta_metrics,
    _validate_vector,
    _vector_angle_arcsec,
    _wrap_angle_diff_deg,
    audit_ctx_de421_ephemeris,
)
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import _analytic_ellipsoid_intercept


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
BASE_LAT_DEG = 20.0
BASE_LON_DEG = 78.504
LAT_RATE_DEG_S = 0.056
MARS_SPIN_RATE_DEG_S = 0.004
MARS_RADII_KM = np.array([3396.19, 3396.19, 3376.2], dtype=float)
C_KM_S = 299792.458
ROLL_DEG = 8.0

MAR063_499_WRT_4 = np.array(
    [-0.0026, -0.00165, 0.0006, 6.0e-9, -7.0e-9, 5.5e-9], dtype=float
)
MAR063_4_WRT_0 = np.array(
    [1.80e8, 1.50e8, 3.0e7, -15.0, 18.0, 0.5], dtype=float
)
MAR063_10_WRT_0 = np.array(
    [5.0e5, -4.0e5, 1.0e5, 0.01, -0.01, 0.001], dtype=float
)
DE421_4_SHIFT = np.array([5.5, -5.5, 0.5, 2.0e-9, -3.0e-9, 1.0e-9], dtype=float)
DE421_10_SHIFT = np.array([5.45, -5.45, 0.45, 3.0e-9, -4.0e-9, 1.5e-9], dtype=float)


def _rot_z(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c, s = math.cos(rad), math.sin(rad)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=float)


def _rot_x(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c, s = math.cos(rad), math.sin(rad)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], dtype=float)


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


def _polar_orbit_state(et: float) -> np.ndarray:
    u_r, u_n, _u_e = _polar_basis(et)
    omega = math.radians(LAT_RATE_DEG_S)
    return np.concatenate([ORBIT_RADIUS_KM * u_r, ORBIT_RADIUS_KM * omega * u_n])


def _j2000_to_iau_mars(et: float) -> np.ndarray:
    return _rot_z(-(et - START_ET) * MARS_SPIN_RATE_DEG_S)


def _pointing_rotation(et: float) -> np.ndarray:
    u_r, u_n, u_e = _polar_basis(et)
    return np.column_stack([u_n, u_e, -u_r]) @ _rot_x(ROLL_DEG)


class _FakeSpice:
    def __init__(
        self,
        *,
        ck_count: int = 1,
        spk_delta: int = 0,
        text_count: int = 5,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        fail_spkobj: bool = False,
        missing_body: int | None = None,
        fail_dafopr: bool = False,
        fail_dafgs: bool = False,
        bad_coverage_target: int | None = None,
        nan_lspcn: bool = False,
        nan_ilumin: bool = False,
        shift_mro_bary: bool = False,
        diverge_swap: bool = False,
        fail_mid_eval: bool = False,
    ):
        self.loaded: list[str] = []
        self.passes_furnished: list[list[str]] = []
        self.passes_unloaded: list[list[str]] = []
        self._cur_furnished: list[str] = []
        self._cur_unloaded: list[str] = []
        self.daf_open_handles: set[int] = set()
        self.daf_closed_handles: list[int] = []
        self._next_handle = 100
        self._daf_cursor: dict[int, tuple[list[tuple[list[float], list[int]]], int]] = {}

        self.ck_count = ck_count
        self.spk_delta = spk_delta
        self.text_count = text_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.fail_spkobj = fail_spkobj
        self.missing_body = missing_body
        self.fail_dafopr = fail_dafopr
        self.fail_dafgs = fail_dafgs
        self.bad_coverage_target = bad_coverage_target
        self.nan_lspcn = nan_lspcn
        self.nan_ilumin = nan_ilumin
        self.shift_mro_bary = shift_mro_bary
        self.diverge_swap = diverge_swap
        self.fail_mid_eval = fail_mid_eval

    def _active_planetary_spk(self) -> str:
        for path in reversed(self.loaded):
            name = Path(path).name
            if name in ("mar063.bsp", "de421.bsp"):
                return name
        raise AssertionError("No planetary SPK furnished")

    def _is_swap_only(self) -> bool:
        names = {Path(p).name for p in self.loaded}
        return "de421.bsp" in names and "mar063.bsp" not in names

    def furnsh(self, path: str) -> None:
        if not self._cur_furnished and self._cur_unloaded:
            self._cur_unloaded = []
        self.loaded.append(path)
        self._cur_furnished.append(path)

    def unload(self, path: str) -> None:
        self._cur_unloaded.append(path)
        if not self.leak_on_unload and path in self.loaded:
            self.loaded.remove(path)
        if not self.loaded and self._cur_furnished:
            self.passes_furnished.append(list(self._cur_furnished))
            self.passes_unloaded.append(list(self._cur_unloaded))
            self._cur_furnished = []
            self._cur_unloaded = []

    def ktotal(self, kind: str) -> int:
        if kind == "ALL":
            return len(self.loaded) + self.extra_all
        if kind == "CK":
            return self.ck_count
        if kind == "SPK":
            spk_loaded = sum(1 for p in self.loaded if Path(p).suffix == ".bsp")
            return spk_loaded + self.spk_delta
        if kind == "TEXT":
            return self.text_count
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def namfrm(self, name: str) -> int:
        ids = {"MRO_CTX": -74021, "J2000": 1, "IAU_MARS": 10014}
        if name == self.bad_frame:
            return 999
        return ids[name]

    def spkobj(self, path: str):
        if self.fail_spkobj:
            raise RuntimeError("simulated spkobj failure")
        name = Path(path).name
        if name == "mar063.bsp":
            ids = [3, 4, 10, 399, 401, 402, 499]
        else:
            ids = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 199, 299, 301, 399, 499]
        if self.missing_body is not None and name == "de421.bsp":
            ids = [i for i in ids if i != self.missing_body]
        return ids

    def dafopr(self, path: str) -> int:
        if self.fail_dafopr:
            raise RuntimeError("simulated dafopr failure")
        handle = self._next_handle
        self._next_handle += 1
        self.daf_open_handles.add(handle)
        name = Path(path).name
        is_mar = name == "mar063.bsp"
        t0, t1 = (-1.17e9, 7.88e8) if is_mar else (-3.16e9, 1.69e9)
        segs = [
            ([t0, t1], [3, 0, 1, 2, 0, 0]),  # non-required body to cover False branch
            ([t0, t1], [4, 0, 1, 2, 0, 0]),
            ([t0, t1], [10, 0, 1, 2, 0, 0]),
            ([t0, t1], [499, 4, 1, 3 if is_mar else 2, 0, 0]),
        ]
        if self.bad_coverage_target is not None and not is_mar:
            segs = [
                ([0.0, 10.0], ic) if ic[0] == self.bad_coverage_target else (dc, ic)
                for dc, ic in segs
            ]
        self._daf_cursor[handle] = (segs, -1)
        return handle

    def dafbfs(self, handle: int) -> None:
        self._active_handle = handle

    def daffna(self) -> bool:
        segs, idx = self._daf_cursor[self._active_handle]
        idx += 1
        self._daf_cursor[self._active_handle] = (segs, idx)
        return idx < len(segs)

    def dafgs(self, size: int):
        assert size == 5
        if self.fail_dafgs:
            raise RuntimeError("simulated dafgs failure")
        segs, idx = self._daf_cursor[self._active_handle]
        return segs[idx]

    def dafus(self, summary, nd: int, ni: int):
        assert nd == 2 and ni == 6
        return summary[0], summary[1]

    def dafcls(self, handle: int) -> None:
        self.daf_open_handles.discard(handle)
        self.daf_closed_handles.append(handle)

    def _state_dict(self, et: float) -> dict[tuple[str, str], np.ndarray]:
        active = self._active_planetary_spk()
        if active == "mar063.bsp":
            st_4_0 = MAR063_4_WRT_0.copy()
            st_10_0 = MAR063_10_WRT_0.copy()
            st_499_4 = MAR063_499_WRT_4.copy()
        else:
            st_4_0 = MAR063_4_WRT_0 + DE421_4_SHIFT
            st_10_0 = MAR063_10_WRT_0 + DE421_10_SHIFT
            st_499_4 = np.zeros(6, dtype=float)
        st_499_0 = st_4_0 + st_499_4
        st_10_499 = st_10_0 - st_499_0
        st_mro_4 = _polar_orbit_state(et)
        if self.shift_mro_bary and active == "de421.bsp":
            st_mro_4 = st_mro_4 + np.array([0.01, 0.0, 0.0, 0.0, 0.0, 0.0])
        st_mro_499 = st_mro_4 - st_499_4
        return {
            ("4", "0"): st_4_0,
            ("499", "4"): st_499_4,
            ("499", "0"): st_499_0,
            ("10", "0"): st_10_0,
            ("10", "499"): st_10_499,
            ("-74", "4"): st_mro_4,
            ("-74", "499"): st_mro_499,
        }

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        if self.fail_mid_eval:
            raise RuntimeError("simulated spkezr failure")
        assert ref == "J2000" and abcorr == "NONE"
        st = self._state_dict(et)[(targ, obs)]
        return st, float(np.linalg.norm(st[:3])) / C_KM_S

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "10" and obs == "499" and ref == "IAU_MARS" and abcorr == "NONE"
        st_10_499 = self._state_dict(et)[("10", "499")]
        pos = _j2000_to_iau_mars(et) @ st_10_499[:3]
        return pos, float(np.linalg.norm(pos)) / C_KM_S

    def lspcn(self, body: str, et: float, abcorr: str) -> float:
        assert body == "MARS"
        if self.nan_lspcn:
            return float("nan")
        base_deg = 115.71071103025605 if abcorr == "NONE" else 115.70638704318307
        if self._active_planetary_spk() == "de421.bsp":
            base_deg += 0.000131455 / 3600.0
        return math.radians(base_deg)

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
        st_mro_499 = self._state_dict(et)[("-74", "499")]
        origin_iau = rot @ st_mro_499[:3]
        if self.diverge_swap and self._is_swap_only():
            origin_iau = origin_iau + np.array([0.05, 0.0, 0.0])
        ray_iau = (rot @ _pointing_rotation(et)) @ np.asarray(dvec, dtype=float)
        ray_iau = ray_iau / np.linalg.norm(ray_iau)
        if abcorr != "NONE":
            ray_iau = _rot_z(0.0001) @ ray_iau
            ray_iau = ray_iau / np.linalg.norm(ray_iau)
        spoint, slant_km = _analytic_ellipsoid_intercept(
            origin_iau, ray_iau, MARS_RADII_KM
        )
        srfvec = spoint - origin_iau
        trgepc = et if abcorr == "NONE" else et - (slant_km / C_KM_S)
        return spoint, trgepc, srfvec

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
        if self.nan_ilumin:
            return et, np.zeros(3), float("nan"), 0.8, 0.14
        rot = _j2000_to_iau_mars(et)
        origin_iau = rot @ self._state_dict(et)[("-74", "499")][:3]
        sun_iau = rot @ self._state_dict(et)[("10", "499")][:3]
        sp = np.asarray(spoint, dtype=float)
        srfvec = sp - origin_iau
        u_obs = -srfvec / float(np.linalg.norm(srfvec))
        u_sun = (sun_iau - sp) / float(np.linalg.norm(sun_iau - sp))
        n_el = sp / (MARS_RADII_KM * MARS_RADII_KM)
        u_n = n_el / float(np.linalg.norm(n_el))
        ph = math.acos(max(-1.0, min(1.0, float(np.dot(u_obs, u_sun)))))
        inc = math.acos(max(-1.0, min(1.0, float(np.dot(u_n, u_sun)))))
        em = math.acos(max(-1.0, min(1.0, float(np.dot(u_n, u_obs)))))
        trgepc = et if abcorr == "NONE" else et - float(np.linalg.norm(srfvec)) / C_KM_S
        return trgepc, srfvec, ph, inc, em


def _setup_fake_kernels(tmp_path: Path, monkeypatch) -> Path:
    spice_root = tmp_path / "spice"
    kernel_root = spice_root / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in de_mod.KERNELS:
        p = kernel_root / kind / filename
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"offline-kernel")
    de421 = kernel_root / de_mod.DE421_SPK_KIND / de_mod.DE421_SPK_NAME
    de421.parent.mkdir(parents=True, exist_ok=True)
    de421.write_bytes(b"offline-de421")
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    return spice_root


def test_vector_angle_wrap_and_state_delta_helpers():
    v = _validate_vector([1.0, 2.0, 3.0], 3, "test")
    assert v.shape == (3,)
    with pytest.raises(CTXDe421EphemerisAuditError, match="Invalid 3-vector"):
        _validate_vector([1.0, 2.0], 3, "short")
    with pytest.raises(CTXDe421EphemerisAuditError, match="Invalid 3-vector"):
        _validate_vector([1.0, float("nan"), 3.0], 3, "nan")

    assert math.isclose(
        _vector_angle_arcsec(np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])),
        90.0 * 3600.0,
    )
    with pytest.raises(CTXDe421EphemerisAuditError, match="Zero or non-finite"):
        _vector_angle_arcsec(np.zeros(3), np.array([1.0, 0.0, 0.0]))
    with pytest.raises(CTXDe421EphemerisAuditError, match="Zero or non-finite"):
        _vector_angle_arcsec(np.array([1.0, 0.0, 0.0]), np.array([float("nan"), 0.0, 0.0]))

    assert math.isclose(_wrap_angle_diff_deg(0.1, 359.9), 0.2, abs_tol=1e-12)
    assert math.isclose(_wrap_angle_diff_deg(359.9, 0.1), -0.2, abs_tol=1e-12)

    delta = _state_delta_metrics(
        np.array([1.0, 2.0, 3.0, 0.0, 0.0, 0.0]),
        np.array([1.003, 2.004, 3.0, 3e-6, 4e-6, 0.0]),
    )
    assert math.isclose(delta["pos_diff_m"], 5.0, abs_tol=1e-9)
    assert math.isclose(delta["vel_diff_mm_s"], 5.0, abs_tol=1e-9)


def test_inspect_spk_metadata_and_error_paths(tmp_path):
    de421 = tmp_path / "de421.bsp"
    de421.write_bytes(b"stub")

    fake_ok = _FakeSpice()
    meta = _inspect_spk_metadata(de421, fake_ok, START_ET, START_ET + 14.0)
    assert meta["filename"] == "de421.bsp"
    assert len(meta["inspected_segments"]) == 3
    assert all(s["covers_t01_window"] for s in meta["inspected_segments"])
    assert not fake_ok.daf_open_handles

    with pytest.raises(CTXDe421EphemerisAuditError, match="Failed to read spkobj"):
        _inspect_spk_metadata(de421, _FakeSpice(fail_spkobj=True), START_ET, START_ET + 14.0)

    with pytest.raises(CTXDe421EphemerisAuditError, match="missing required body IDs"):
        _inspect_spk_metadata(de421, _FakeSpice(missing_body=499), START_ET, START_ET + 14.0)

    with pytest.raises(CTXDe421EphemerisAuditError, match="Failed to inspect DAF"):
        _inspect_spk_metadata(de421, _FakeSpice(fail_dafopr=True), START_ET, START_ET + 14.0)

    fake_gs = _FakeSpice(fail_dafgs=True)
    with pytest.raises(CTXDe421EphemerisAuditError, match="Failed to inspect DAF"):
        _inspect_spk_metadata(de421, fake_gs, START_ET, START_ET + 14.0)
    assert not fake_gs.daf_open_handles
    assert len(fake_gs.daf_closed_handles) == 1

    with pytest.raises(CTXDe421EphemerisAuditError, match="lacks T01 coverage"):
        _inspect_spk_metadata(
            de421, _FakeSpice(bad_coverage_target=499), START_ET, START_ET + 14.0
        )


def test_audit_ctx_de421_ephemeris_end_to_end_and_flags(tmp_path, monkeypatch):
    spice_root = _setup_fake_kernels(tmp_path, monkeypatch)
    fake = _FakeSpice()

    report = audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=fake)

    # All 3 isolated passes unloaded cleanly in reverse order
    assert fake.ktotal("ALL") == 0
    assert len(fake.passes_furnished) == 3
    for furnished, unloaded in zip(fake.passes_furnished, fake.passes_unloaded):
        assert unloaded == list(reversed(furnished))

    assert report["audit_kind"] == "mro_ctx_t01_de421_ephemeris_parity_audit"
    assert report["product_id"] == de_mod.PRODUCT_ID
    assert report["de421_spk_kernel"]["bytes"] == de_mod.DE421_SPK_BYTES
    assert [m["mode"] for m in report["modes"]] == [
        "mar063_only",
        "mar063_plus_de421",
        "de421_only",
    ]
    assert report["modes"][0]["center_mars_barycenter_offset_m"] > 3.0
    assert report["modes"][1]["center_mars_barycenter_offset_m"] == 0.0
    assert report["modes"][2]["center_mars_barycenter_offset_m"] == 0.0

    cmp_ov = report["comparisons"]["mar063_plus_de421_vs_mar063_only"]
    cmp_sw = report["comparisons"]["de421_only_vs_mar063_only"]
    cmp_eq = report["comparisons"]["de421_only_vs_mar063_plus_de421"]

    assert cmp_ov["center_state_deltas"]["-74_wrt_4"]["pos_diff_m"] == 0.0
    assert cmp_ov["center_state_deltas"]["499_wrt_4"]["pos_diff_m"] > 3.0
    assert cmp_ov["center_state_deltas"]["4_wrt_0"]["pos_diff_m"] > 7000.0
    assert cmp_ov["center_state_deltas"]["10_wrt_499_j2000"]["pos_diff_m"] < 500.0
    assert abs(cmp_ov["center_ls_diff_arcsec"]["NONE"]) < 0.01
    assert cmp_ov["intercept_and_illumination_deltas"]["NONE"]["max_spoint_diff_m"] > 2.0
    assert cmp_sw["intercept_and_illumination_deltas"]["NONE"]["max_spoint_diff_m"] == pytest.approx(
        cmp_ov["intercept_and_illumination_deltas"]["NONE"]["max_spoint_diff_m"]
    )
    assert cmp_eq["intercept_and_illumination_deltas"]["NONE"]["max_spoint_diff_m"] == 0.0
    assert cmp_eq["intercept_and_illumination_deltas"]["LT+S"]["max_spoint_diff_m"] == 0.0

    # 9 True software/comparison flags
    assert report["mar063_local_fingerprint_verified"] is True
    assert report["de421_local_fingerprint_verified"] is True
    assert report["pck_local_fingerprint_verified"] is True
    assert report["de421_spk_coverage_verified"] is True
    assert report["de421_planetary_ephemeris_compared"] is True
    assert report["de421_zero_barycenter_offset_quantified"] is True
    assert report["de421_overlay_equals_swap_verified"] is True
    assert report["triaxial_ellipsoid_intersection_compared"] is True
    assert report["illumination_and_ls_compared"] is True

    # 15 False unverified scientific/checksum/parity/alignment/ISIS/approval flags
    assert report["independent_nasa_de421_checksum_verified"] is False
    assert report["independent_nasa_spk_checksum_verified"] is False
    assert report["independent_nasa_pck_checksum_verified"] is False
    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_illumination_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["ctx_mola_alignment_verified"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False


def test_auditor_and_runner_defensive_errors(tmp_path, monkeypatch):
    spice_root = _setup_fake_kernels(tmp_path, monkeypatch)
    kernel_root = spice_root / "mro_spice" / "kernels"
    baseline_paths = tuple(
        kernel_root / kind / filename for kind, filename, _s, _h in de_mod.KERNELS
    )
    mar063_path = kernel_root / "spk" / de_mod.MAR_SPK_NAME
    de421_path = kernel_root / "spk" / de_mod.DE421_SPK_NAME

    class _MissingMethod(_FakeSpice):
        lspcn = None  # type: ignore[assignment]

    with pytest.raises(CTXDe421EphemerisAuditError, match="missing required method"):
        CTXDe421EphemerisAuditor(
            spice_api=_MissingMethod(),
            baseline_kernel_paths=baseline_paths,
            mar063_path=mar063_path,
            de421_path=de421_path,
        )
    with pytest.raises(CTXDe421EphemerisAuditError, match="non-empty"):
        CTXDe421EphemerisAuditor(
            spice_api=_FakeSpice(),
            baseline_kernel_paths=(),
            mar063_path=mar063_path,
            de421_path=de421_path,
        )

    auditor = CTXDe421EphemerisAuditor(
        spice_api=_FakeSpice(),
        baseline_kernel_paths=baseline_paths,
        mar063_path=mar063_path,
        de421_path=de421_path,
    )
    with pytest.raises(CTXDe421EphemerisAuditError, match="abcorr_modes"):
        auditor.summarize(abcorr_modes=())
    with pytest.raises(CTXDe421EphemerisAuditError, match="Unsupported aberration"):
        auditor.summarize(abcorr_modes=("XLT",))

    with pytest.raises(CTXDe421EphemerisAuditError):
        CTXDe421EphemerisAuditor(
            spice_api=_FakeSpice(),
            baseline_kernel_paths=baseline_paths,
            mar063_path=mar063_path,
            de421_path=de421_path,
            timing_convention="bad_conv",
        ).summarize()

    without_mar = tuple(p for p in baseline_paths if p.name != de_mod.MAR_SPK_NAME)
    with pytest.raises(CTXDe421EphemerisAuditError, match="did not contain mar063.bsp"):
        CTXDe421EphemerisAuditor(
            spice_api=_FakeSpice(),
            baseline_kernel_paths=without_mar,
            mar063_path=mar063_path,
            de421_path=de421_path,
        ).summarize()

    # Pool/inventory/frame/numeric guards
    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_delta=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXDe421EphemerisAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=bad_spice)

    with pytest.raises(CTXDe421EphemerisAuditError, match="Unexpected frame identifier"):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(bad_frame="IAU_MARS")
        )

    with pytest.raises(CTXDe421EphemerisAuditError, match="Non-finite lspcn"):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(nan_lspcn=True)
        )

    with pytest.raises(CTXDe421EphemerisAuditError, match="Non-finite ilumin"):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(nan_ilumin=True)
        )

    with pytest.raises(CTXDe421EphemerisAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(leak_on_unload=True)
        )

    failing_mid = _FakeSpice(fail_mid_eval=True)
    with pytest.raises(RuntimeError, match="simulated spkezr failure"):
        audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=failing_mid)
    assert failing_mid.ktotal("ALL") == 0

    with pytest.raises(
        CTXDe421EphemerisAuditError, match="Unexpected MRO-vs-Mars-barycenter shift"
    ):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(shift_mro_bary=True)
        )

    with pytest.raises(
        CTXDe421EphemerisAuditError, match="de421_only diverged from mar063_plus_de421"
    ):
        audit_ctx_de421_ephemeris(
            spice_root=spice_root, spice_api=_FakeSpice(diverge_swap=True)
        )

    # Verification & symlink guards on baseline kernels and de421.bsp
    def fail_on_mar(path, size, sha):
        if Path(path).name == de_mod.MAR_SPK_NAME:
            raise ValueError("bad mar063 sha")

    monkeypatch.setattr(t01_audit, "verify_kernel", fail_on_mar)
    with pytest.raises(CTXDe421EphemerisAuditError, match="bad mar063 sha"):
        audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=_FakeSpice())

    def fail_on_de421(path, size, sha):
        if Path(path).name == de_mod.DE421_SPK_NAME:
            raise ValueError("bad de421 sha")

    monkeypatch.setattr(t01_audit, "verify_kernel", fail_on_de421)
    with pytest.raises(CTXDe421EphemerisAuditError, match="bad de421 sha"):
        audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=_FakeSpice())

    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)

    monkeypatch.setattr(
        Path, "is_symlink", lambda self: self.name == de_mod.MAR_SPK_NAME
    )
    with pytest.raises(CTXDe421EphemerisAuditError, match="Symbolic-link kernel"):
        audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=_FakeSpice())

    monkeypatch.setattr(
        Path, "is_symlink", lambda self: self.name == de_mod.DE421_SPK_NAME
    )
    with pytest.raises(CTXDe421EphemerisAuditError, match="Symbolic-link kernel"):
        audit_ctx_de421_ephemeris(spice_root=spice_root, spice_api=_FakeSpice())