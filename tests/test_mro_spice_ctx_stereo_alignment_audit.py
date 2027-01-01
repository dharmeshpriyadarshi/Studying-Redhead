"""Offline deterministic tests for native-scale cross-orbit CTX stereo alignment audit."""

import hashlib
import json
import math

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_multiscene_alignment_audit as multi_mod
from src.pipeline import mro_spice_ctx_stereo_alignment_audit as mod


class _SyntheticStereoSpiceAPI:
    """Deterministic SPICE stub modeling two orbits (off-nadir A vs nadir B) over 67.5N, 130.3E."""

    def __init__(
        self,
        *,
        roll_a_deg: float = 22.0,
        east_pointing_bias_m: float = 0.0,
        mid_dt_s: float = 0.36,
        boresight_sample: float = 228.5,
    ) -> None:
        self.roll_a_rad = math.radians(roll_a_deg)
        self.east_pointing_bias_m = float(east_pointing_bias_m)
        self.mid_dt_s = float(mid_dt_s)
        self.boresight_sample = float(boresight_sample)
        self.loaded: list[str] = []
        self.radii_km = np.array([3396.19, 3396.19, 3376.20], dtype=np.float64)
        self.lat0_deg = 67.50
        self.lon0_deg = 130.30
        self.alt_km = 280.0
        phi = math.radians(self.lat0_deg)
        lam = math.radians(self.lon0_deg)
        self.u_up = np.array([math.cos(phi) * math.cos(lam), math.cos(phi) * math.sin(lam), math.sin(phi)])
        self.u_east = np.array([-math.sin(lam), math.cos(lam), 0.0])
        self.u_north = np.cross(self.u_up, self.u_east)
        self.r_ellip_km = 1.0 / math.sqrt(
            (math.cos(phi) / self.radii_km[0]) ** 2 + (math.sin(phi) / self.radii_km[2]) ** 2
        )
        self.focal_mm = 352.9271664
        self.pitch_mm = 0.007

    def furnsh(self, path: str) -> None:
        self.loaded.append(path)

    def unload(self, path: str) -> None:
        if path in self.loaded:
            self.loaded.remove(path)

    def gdpool(self, name: str, start: int, room: int):
        table = {
            "INS-74021_BORESIGHT_SAMPLE": [self.boresight_sample],
            "INS-74021_BORESIGHT_LINE": [0.0],
            "INS-74021_FOCAL_LENGTH": [self.focal_mm],
            "INS-74021_OD_K": [0.0, 0.0, 0.0],
            "INS-74021_TRANSX": [0.0, self.pitch_mm, 0.0],
            "INS-74021_TRANSY": [0.0, 0.0, self.pitch_mm],
        }
        return table[name]

    def bodvrd(self, body: str, item: str, maxn: int):
        return (3, self.radii_km.copy())

    def scs2e(self, sc: int, sclk: str) -> float:
        return 1000.0 if sclk.startswith("084440") else 2000.0

    def _orbit_state(self, et: float):
        is_a = et < 1500.0
        dt = et - (1000.0 if is_a else 2000.0)
        y_km = (dt - self.mid_dt_s) * 3.2
        if is_a:
            x_shift_km = -self.alt_km * math.tan(self.roll_a_rad)
            origin = (
                (self.r_ellip_km + self.alt_km) * self.u_up
                + y_km * self.u_north
                + x_shift_km * self.u_east
            )
            bias_rad = (self.east_pointing_bias_m / 1000.0) / self.alt_km
            ang = self.roll_a_rad + bias_rad
            z_cam = -math.cos(ang) * self.u_up + math.sin(ang) * self.u_east
            x_cam = math.cos(ang) * self.u_east + math.sin(ang) * self.u_up
            y_cam = self.u_north
        else:
            origin = (self.r_ellip_km + self.alt_km) * self.u_up + y_km * self.u_north
            z_cam = -self.u_up
            x_cam = self.u_east
            y_cam = self.u_north
        rot = np.column_stack([x_cam, y_cam, z_cam])
        return origin, rot

    def spkpos(self, target: str, et: float, frame: str, abcorr: str, obs: str):
        origin, _ = self._orbit_state(et)
        return origin, 0.0

    def pxform(self, src: str, dst: str, et: float):
        _, rot = self._orbit_state(et)
        return rot


def _synthetic_texture(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Aperiodic deterministic multi-crater Martian texture (zero periodic aliasing)."""
    y = (lat_deg - 67.50) * 59000.0
    x = (lon_deg - 130.30) * 59000.0 * math.cos(math.radians(67.50))
    rng = np.random.default_rng(42)
    val = np.full_like(x, 110.0, dtype=np.float64)
    for _ in range(60):
        cx = float(rng.uniform(-1100.0, 1100.0))
        cy = float(rng.uniform(-1100.0, 1100.0))
        sig = float(rng.uniform(22.0, 65.0))
        amp = float(rng.choice([-1.0, 1.0]) * rng.uniform(18.0, 38.0))
        val += amp * np.exp(-((x - cx) ** 2 + (y - cy) ** 2) / (2.0 * sig ** 2))
    return val


def _synthesize_stereo_edr(
    spec: mod.StereoOrbitSpec,
    spice_api: _SyntheticStereoSpiceAPI,
    dem_fn,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
) -> np.ndarray:
    """Render an authentic-layout uint8 EDR from true ground DEM coordinates."""
    opt = multi_mod.CTXOpticalParameters(
        boresight_sample=spice_api.gdpool("INS-74021_BORESIGHT_SAMPLE", 0, 1)[0],
        boresight_line=0.0,
        focal_length_mm=spice_api.focal_mm,
        od_k=(0.0, 0.0, 0.0),
        transx=(0.0, spice_api.pitch_mm, 0.0),
        transy=(0.0, 0.0, spice_api.pitch_mm),
    )
    et0 = spice_api.scs2e(-74, spec.sclk_start)
    lines = np.arange(spec.lines, dtype=np.float64)
    active_cols = np.arange(spec.active_col_start, spec.active_col_end, dtype=np.float64)
    _, _, la_d, lo_d, _ = mod._raycast_grid(
        spice_api,
        opt,
        spice_api.radii_km,
        dem_fn,
        et0=et0,
        line_exposure_ms=spec.line_exposure_ms,
        line_coords=lines,
        col_coords=active_cols,
        bracket_half_km=5.0,
        bracket_steps=7,
        bisection_iters=24,
    )
    flat_mode = multi_mod._align_ctxflat_for_mode(
        flat_5056, samples=spec.samples, spatial_summing=1, sample_first_pixel=0
    )
    edr = np.full((spec.lines, spec.samples), 10, dtype=np.uint8)
    edr[:, 14] = 25
    active_flat = flat_mode[spec.active_col_start : spec.active_col_end]
    radiance = _synthetic_texture(la_d, lo_d) * active_flat[None, :] + 10.0
    edr[:, spec.active_col_start : spec.active_col_end] = np.clip(
        np.rint(radiance), 0, 255
    ).astype(np.uint8)
    return edr


def _make_synthetic_specs() -> tuple[mod.StereoOrbitSpec, mod.StereoOrbitSpec]:
    sp_a = mod.StereoOrbitSpec(
        product_id="SYN_000881_STEREO_A",
        edr_filename="SYN_A.IMG",
        orbit_number=881,
        sclk_start="0844401790:213",
        line_exposure_ms=1.877,
        lines=384,
        samples=512,
        label_records=1,
        expected_bytes=385 * 512,
        expected_sha256="a" * 64,
        expected_checksum=0,
        emission_angle_deg=22.0,
        incidence_angle_deg=54.9,
        sub_solar_azimuth_deg=155.0,
        active_col_start=38,
        active_col_end=494,
    )
    sp_b = mod.StereoOrbitSpec(
        product_id="SYN_000894_STEREO_B",
        edr_filename="SYN_B.IMG",
        orbit_number=894,
        sclk_start="0844489247:230",
        line_exposure_ms=1.877,
        lines=384,
        samples=512,
        label_records=1,
        expected_bytes=385 * 512,
        expected_sha256="b" * 64,
        expected_checksum=0,
        emission_angle_deg=0.1,
        incidence_angle_deg=53.3,
        sub_solar_azimuth_deg=154.3,
        active_col_start=38,
        active_col_end=494,
    )
    return sp_a, sp_b


def test_end_to_end_stereo_parallax_collapse_and_pointing_bias_offline():
    """Verify ellipsoid parallax collapses under DEM and 24 m pointing bias is detected."""
    spice_true = _SyntheticStereoSpiceAPI(roll_a_deg=22.0, east_pointing_bias_m=0.0)
    dem_fn = lambda lat, lon: np.full_like(
        np.asarray(lat, dtype=np.float64), spice_true.r_ellip_km - 1.2
    )
    dec_lut = np.arange(256, dtype=np.float64)
    flat_5056 = np.ones(5056, dtype=np.float64)

    sp_a, sp_b = _make_synthetic_specs()
    edr_a = _synthesize_stereo_edr(sp_a, spice_true, dem_fn, dec_lut, flat_5056)
    edr_b = _synthesize_stereo_edr(sp_b, spice_true, dem_fn, dec_lut, flat_5056)
    edrs = {sp_a.product_id: edr_a, sp_b.product_id: edr_b}

    # Re-project with a +24 m east pointing bias on Orbit A (mimicking raw SPK/CK residual)
    spice_obs = _SyntheticStereoSpiceAPI(roll_a_deg=22.0, east_pointing_bias_m=24.0)
    patches = (
        mod.StereoPatchSpec("south", 67.492, 130.30),
        mod.StereoPatchSpec("center", 67.500, 130.30),
        mod.StereoPatchSpec("north", 67.508, 130.30),
    )

    res = mod.audit_ctx_stereo_alignment(
        orbit_a=sp_a,
        orbit_b=sp_b,
        patch_specs=patches,
        control_patch_names=("south", "north"),
        run_pointing_bundle_adjustment=True,
        coarse_block_size=4,
        coarse_step_m=20.0,
        coarse_max_shift_px=30,
        native_step_m=8.0,
        native_patch_px=96,
        native_max_shift_px=8,
        spice_api=spice_obs,
        mola_radius_fn=dem_fn,
        calib_loader=lambda: (dec_lut, flat_5056),
        edr_loader=lambda sp: (edrs[sp.product_id], lambda: None, sp.expected_sha256),
        verify_kernels=False,
    )

    ellip_rad = res["coarse_full_overlap_48m"]["spice_ellipsoid"]["subpixel_offset_m"]["radial_m"]
    dem_rad = res["coarse_full_overlap_48m"]["spice_mola_dem"]["subpixel_offset_m"]["radial_m"]
    nat = res["native_scale_summary"]
    ba = res["pointing_bundle_adjustment"]

    assert 380.0 <= ellip_rad <= 580.0
    assert dem_rad < 45.0
    assert nat["patch_count"] == 3
    assert 15.0 <= nat["radial_median_m"] <= 35.0
    assert nat["peak_corr_median"] > 0.75
    assert nat["ellipsoid_to_dem_parallax_reduction_pct"] > 90.0
    assert res["stereo_parallax_collapse_observed"] is True
    assert res["native_scale_cross_orbit_subpixel_closed"] is False

    # Strictly held-out 2-DOF rigid attitude bundle adjustment closes center patch < 1 CTX px (< 6 m)
    assert res["bundle_adjustment_applied"] is True
    assert res["bundle_adjusted_held_out_subpixel_closed"] is True
    assert ba is not None
    assert ba["control_patches"] == ["south", "north"]
    assert ba["held_out_patches"] == ["center"]
    assert ba["held_out_summary"]["radial_max_m"] < 6.0
    assert ba["held_out_summary"]["unadjusted_to_adjusted_reduction_pct"] > 75.0
    assert ba["held_out_subpixel_closed"] is True

    assert res["ctx_mola_alignment_verified"] is False
    assert res["scientific_processing_approved"] is False
    assert spice_obs.loaded == []


def test_verify_edr_kernel_guards_and_error_branches(tmp_path, monkeypatch):
    """Exercise _verify_and_open_stereo_edr, kernel verification, FFT guards, writer, and main."""
    sp_a, sp_b = _make_synthetic_specs()
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="Missing stereo EDR"):
        mod._verify_and_open_stereo_edr(sp_a, tmp_path)

    edr_path = tmp_path / sp_a.edr_filename
    edr_path.write_bytes(b"short")
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="Unexpected size"):
        mod._verify_and_open_stereo_edr(sp_a, tmp_path)

    payload = bytes([12] * (sp_a.lines * sp_a.samples))
    header = bytes([0] * (sp_a.label_records * sp_a.samples))
    full_bytes = header + payload
    edr_path.write_bytes(full_bytes)
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="SHA-256 mismatch"):
        mod._verify_and_open_stereo_edr(sp_a, tmp_path)

    sha_ok = hashlib.sha256(full_bytes).hexdigest()
    bad_chk_spec = mod.StereoOrbitSpec(
        **{**sp_a.__dict__, "expected_sha256": sha_ok, "expected_checksum": 999999}
    )
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="CHECKSUM mismatch"):
        mod._verify_and_open_stereo_edr(bad_chk_spec, tmp_path)

    chk_ok = int(np.frombuffer(payload, dtype=np.uint8).sum(dtype=np.uint64) & np.uint64(0xFFFFFFFF))
    good_spec = mod.StereoOrbitSpec(
        **{**sp_a.__dict__, "expected_sha256": sha_ok, "expected_checksum": chk_ok}
    )
    mm, closer, digest = mod._verify_and_open_stereo_edr(good_spec, tmp_path)
    try:
        assert digest == sha_ok
        assert mm.shape == (sp_a.lines, sp_a.samples)
    finally:
        closer()

    # _fft_highpass_shift error guards
    z = np.zeros((32, 32), dtype=np.float64)
    m_false = np.zeros((32, 32), dtype=bool)
    m_true = np.ones((32, 32), dtype=bool)
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="No overlapping valid cells"):
        mod._fft_highpass_shift(z, m_false, z, m_true, step_m=8.0, max_shift_px=4)
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="too narrow"):
        mod._fft_highpass_shift(z, m_true, z, m_true, step_m=8.0, max_shift_px=4, inset_px=20)
    m_tiny = np.zeros((32, 32), dtype=bool)
    m_tiny[10:17, 10:17] = True
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="Insufficient overlapping"):
        mod._fft_highpass_shift(z, m_tiny, z, m_tiny, step_m=8.0, max_shift_px=2, inset_px=0)
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="Zero variance"):
        mod._fft_highpass_shift(z, m_true, z, m_true, step_m=8.0, max_shift_px=2, inset_px=2)

    # Empty patch_specs & verify_kernels guards
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="At least one StereoPatchSpec"):
        mod.audit_ctx_stereo_alignment(patch_specs=())

    dec_lut = np.arange(256, dtype=np.float64)
    flat_5056 = np.ones(5056, dtype=np.float64)
    spice_stub = _SyntheticStereoSpiceAPI()
    dem_fn = lambda lat, lon: np.full_like(
        np.asarray(lat, dtype=np.float64), spice_stub.r_ellip_km - 1.2
    )

    k_bytes = b"synthetic-kernel"
    k_sha = hashlib.sha256(k_bytes).hexdigest()
    monkeypatch.setattr(ellip_mod, "KERNELS", (("lsk", "dummy.tls", len(k_bytes), k_sha),))

    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="Missing SPICE kernel"):
        mod.audit_ctx_stereo_alignment(
            orbit_a=sp_a, orbit_b=sp_b, patch_specs=(mod.StereoPatchSpec("c", 67.5, 130.3),),
            spice_root=tmp_path, spice_api=spice_stub, mola_radius_fn=dem_fn,
            calib_loader=lambda: (dec_lut, flat_5056), verify_kernels=True,
        )

    k_file = tmp_path / "lsk" / "dummy.tls"
    k_file.parent.mkdir(parents=True, exist_ok=True)
    k_file.write_bytes(b"bad")
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="size mismatch"):
        mod.audit_ctx_stereo_alignment(
            orbit_a=sp_a, orbit_b=sp_b, patch_specs=(mod.StereoPatchSpec("c", 67.5, 130.3),),
            spice_root=tmp_path, spice_api=spice_stub, mola_radius_fn=dem_fn,
            calib_loader=lambda: (dec_lut, flat_5056), verify_kernels=True,
        )

    k_file.write_bytes(b"X" * len(k_bytes))
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="SHA-256 mismatch"):
        mod.audit_ctx_stereo_alignment(
            orbit_a=sp_a, orbit_b=sp_b, patch_specs=(mod.StereoPatchSpec("c", 67.5, 130.3),),
            spice_root=tmp_path, spice_api=spice_stub, mola_radius_fn=dem_fn,
            calib_loader=lambda: (dec_lut, flat_5056), verify_kernels=True,
        )

    # Valid kernel + out-of-swath patch guard
    k_file.write_bytes(k_bytes)
    edr_a = _synthesize_stereo_edr(sp_a, spice_stub, dem_fn, dec_lut, flat_5056)
    edr_b = _synthesize_stereo_edr(sp_b, spice_stub, dem_fn, dec_lut, flat_5056)
    edrs = {sp_a.product_id: edr_a, sp_b.product_id: edr_b}
    with pytest.raises(mod.CTXStereoAlignmentAuditError, match="outside projected swath"):
        mod.audit_ctx_stereo_alignment(
            orbit_a=sp_a, orbit_b=sp_b, patch_specs=(mod.StereoPatchSpec("far", 10.0, 10.0),),
            coarse_block_size=4, coarse_step_m=20.0, coarse_max_shift_px=30,
            spice_root=tmp_path, spice_api=spice_stub, mola_radius_fn=dem_fn,
            calib_loader=lambda: (dec_lut, flat_5056),
            edr_loader=lambda sp: (edrs[sp.product_id], lambda: None, sp.expected_sha256),
            verify_kernels=True,
        )

    # write_stereo_alignment_audit & main
    out_json = tmp_path / "nested" / "ctx_stereo_alignment_audit.json"
    written = mod.write_stereo_alignment_audit(
        output_path=out_json,
        orbit_a=sp_a, orbit_b=sp_b, patch_specs=(mod.StereoPatchSpec("center", 67.50, 130.30),),
        coarse_block_size=4, coarse_step_m=20.0, coarse_max_shift_px=30,
        native_step_m=8.0, native_patch_px=96, native_max_shift_px=8,
        spice_root=tmp_path, spice_api=spice_stub, mola_radius_fn=dem_fn,
        calib_loader=lambda: (dec_lut, flat_5056),
        edr_loader=lambda sp: (edrs[sp.product_id], lambda: None, sp.expected_sha256),
        verify_kernels=True,
    )
    assert written == out_json
    saved = json.loads(out_json.read_text(encoding="utf-8"))
    assert saved["scientific_processing_approved"] is False

    monkeypatch.setattr(mod, "audit_ctx_stereo_alignment", lambda: saved)
    mod.main()