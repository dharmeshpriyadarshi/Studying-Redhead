"""Offline deterministic tests for multi-scene MRO CTX SPICE/DEM alignment audit."""

import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_multiscene_alignment_audit as mod


MARS_RADII = np.array([3396.19, 3396.19, 3376.20], dtype=np.float64)


def _synthetic_dem_radius_km(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Smooth undulating Mars DEM with ~2.2 km local crater-like relief."""
    lat_a = np.asarray(lat_deg, dtype=np.float64)
    lon_a = np.asarray(lon_deg, dtype=np.float64)
    phi = np.radians(lat_a)
    r_ell = 1.0 / np.sqrt(
        (np.cos(phi) / MARS_RADII[0]) ** 2 + (np.sin(phi) / MARS_RADII[2]) ** 2
    )
    relief_km = (
        0.75 * np.sin(2.0 * np.pi * (lat_a - 10.0) / 0.23) * np.cos(2.0 * np.pi * (lon_a - 24.0) / 0.19)
        + 0.45 * np.cos(2.0 * np.pi * (lat_a - 10.0) / 0.11 + 2.0 * np.pi * (lon_a - 24.0) / 0.13)
        + 0.30 * np.sin(2.0 * np.pi * (lat_a - 10.0) / 0.07)
    )
    return r_ell + relief_km


class _FakeSpiceAPI:
    """Offline SPICE stub modeling two smooth off-nadir MRO orbital passes."""

    IK_POOL = {
        "INS-74021_BORESIGHT_SAMPLE": [2543.46099],
        "INS-74021_BORESIGHT_LINE": [0.430442527],
        "INS-74021_PIXEL_PITCH": [0.007],
        "INS-74021_FOCAL_LENGTH": [352.9271664],
        "INS-74021_OD_K": [-0.0073433925920054505, 2.8375878636241697e-05, 1.2841989124027099e-08],
        "INS-74021_TRANSX": [0.0, 0.0, 0.007],
        "INS-74021_TRANSY": [0.0, 0.007, 0.0],
        "INS-74021_ITRANSS": [0.0, 0.0, 142.85714285714],
        "INS-74021_ITRANSL": [0.0, 142.85714285714, 0.0],
    }

    def __init__(self, *, leak_pool: bool = False):
        self.loaded: list[str] = []
        self.leak_pool = leak_pool

    def furnsh(self, path: str) -> None:
        self.loaded.append(path)

    def unload(self, path: str) -> None:
        if path in self.loaded:
            self.loaded.remove(path)

    def ktotal(self, _kind: str) -> int:
        return 1 if self.leak_pool else len(self.loaded)

    def gdpool(self, key: str, _start: int, _n: int):
        return self.IK_POOL[key]

    def bodvrd(self, _body: str, _item: str, _n: int):
        return 3, MARS_RADII.copy()

    def scs2e(self, _sc: int, sclk: str) -> float:
        return 1000.0 if sclk == "SCENE_1" else 2000.0

    def spkpos(self, _target: str, et: float, _frame: str, _abcorr: str, _obs: str):
        # Oblique afternoon sun vector in IAU_MARS (~45 deg incidence over scenes)
        if et < 1500.0:
            sun = np.array([0.45, 0.72, 0.52], dtype=np.float64) * 2.4e8
        else:
            sun = np.array([0.82, 0.25, 0.51], dtype=np.float64) * 2.4e8
        return sun, 800.0

    def sincpt(self, _method, _target, et, _frame, _abcorr, _obs, _dref, dvec):
        # Scene 1 around (20.1N..20.7N, 78.4E), Scene 2 around (10.5N..11.1N, 24.6E)
        if et < 1500.0:
            dt = et - 1000.0
            lat_tgt = 20.05 + 0.025 * dt
            lon_tgt = 78.50 - 0.003 * dt
            off_nadir_lon = -0.65  # ~12 deg off-nadir
        else:
            dt = et - 2000.0
            lat_tgt = 10.45 + 0.025 * dt
            lon_tgt = 24.60 - 0.003 * dt
            off_nadir_lon = -0.95  # ~17 deg off-nadir

        lat_sc = lat_tgt
        lon_sc = lon_tgt + off_nadir_lon
        r_sc = 3676.0
        phi_s, lam_s = math.radians(lat_sc), math.radians(lon_sc)
        origin = r_sc * np.array(
            [math.cos(phi_s) * math.cos(lam_s), math.cos(phi_s) * math.sin(lam_s), math.sin(phi_s)],
            dtype=np.float64,
        )

        phi_t, lam_t = math.radians(lat_tgt), math.radians(lon_tgt)
        r_t = float(
            1.0 / math.sqrt((math.cos(phi_t) / MARS_RADII[0]) ** 2 + (math.sin(phi_t) / MARS_RADII[2]) ** 2)
        )
        p_t = r_t * np.array(
            [math.cos(phi_t) * math.cos(lam_t), math.cos(phi_t) * math.sin(lam_t), math.sin(phi_t)],
            dtype=np.float64,
        )
        e_z = p_t - origin
        e_z /= np.linalg.norm(e_z)
        e_east_approx = np.array([-math.sin(lam_t), math.cos(lam_t), 0.0], dtype=np.float64)
        e_x = np.cross(e_east_approx, e_z)
        e_x /= np.linalg.norm(e_x)
        e_y = np.cross(e_z, e_x)
        e_y /= np.linalg.norm(e_y)

        d = np.asarray(dvec, dtype=np.float64)
        ray_u = d[0] * e_x + d[1] * e_y + d[2] * e_z
        ray_u /= np.linalg.norm(ray_u)

        _, _, s_hit = mod._intersect_ellipsoid_vectorized(
            origin[None, :], ray_u[None, :], MARS_RADII
        )
        s = float(s_hit[0])
        srfvec = s * ray_u
        spoint = origin + srfvec
        return spoint, et, srfvec


def _build_synthetic_calib() -> tuple[np.ndarray, np.ndarray]:
    # Monotone quadratic SQROOT-like LUT [1..4080] and realistic vignetting dome
    dec_lut = np.rint(1.0 + 4079.0 * (np.arange(256, dtype=np.float64) / 255.0) ** 2)
    flat_5056 = np.zeros(5056, dtype=np.float64)
    x = np.linspace(-1.0, 1.0, 4999)
    flat_5056[39:5038] = 1.16 - 0.36 * (x ** 2)
    return dec_lut, flat_5056


def _synthesize_ctx_edr(
    spec: mod.CTXSceneSpec,
    spice_api: _FakeSpiceAPI,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
) -> tuple[np.ndarray, dict]:
    """Generate a synthetic CTX EDR whose calibrated brightness matches DEM Lambertian."""
    from src.pipeline import mro_spice_ctx_optics as optics_mod
    from src.pipeline import mro_spice_ctx_rays as rays_mod

    layout = optics_mod.T01DetectorLayout(5056, 1, 0, 5000, 1)
    optical = optics_mod.T01OpticalModel(
        layout=layout,
        boresight_sample=spice_api.IK_POOL["INS-74021_BORESIGHT_SAMPLE"][0],
        boresight_line=spice_api.IK_POOL["INS-74021_BORESIGHT_LINE"][0],
        pixel_pitch_mm=spice_api.IK_POOL["INS-74021_PIXEL_PITCH"][0],
        focal_length_mm=spice_api.IK_POOL["INS-74021_FOCAL_LENGTH"][0],
        od_k=tuple(spice_api.IK_POOL["INS-74021_OD_K"]),
        transx=tuple(spice_api.IK_POOL["INS-74021_TRANSX"]),
        transy=tuple(spice_api.IK_POOL["INS-74021_TRANSY"]),
        itranss=tuple(spice_api.IK_POOL["INS-74021_ITRANSS"]),
        itransl=tuple(spice_api.IK_POOL["INS-74021_ITRANSL"]),
    )
    ray_model = rays_mod.CTXCameraRayModel(optical_model=optical)
    et0 = spice_api.scs2e(mod.MRO_SC_ID, spec.sclk_start)
    exp_s = spec.line_exposure_ms * 1e-3

    # Evaluate DEM hits on block grid (32 x 310) using exact fake SPICE rays
    n_l_blk = spec.lines // mod.BLOCK_SIZE
    s_start = 38 + mod.EDGE_TRIM_PX
    n_s_blk = (5000 - 2 * mod.EDGE_TRIM_PX) // mod.BLOCK_SIZE
    blk_lines = np.arange(n_l_blk, dtype=np.float64) * mod.BLOCK_SIZE + (mod.BLOCK_SIZE - 1) / 2.0
    blk_samps = (
        mod.EDGE_TRIM_PX
        + np.arange(n_s_blk, dtype=np.float64) * mod.BLOCK_SIZE
        + (mod.BLOCK_SIZE - 1) / 2.0
    )

    lat_lines = np.linspace(0, spec.lines - 1, spec.lattice_rows).round().astype(int)
    lat_samps = np.linspace(0, 4999, spec.lattice_cols).round().astype(int)
    origins = np.empty((spec.lattice_rows, 3), dtype=np.float64)
    rays = np.empty((spec.lattice_rows, spec.lattice_cols, 3), dtype=np.float64)
    for i, li in enumerate(lat_lines):
        et = et0 + (li + 0.5) * exp_s
        for j, si in enumerate(lat_samps):
            rc = np.asarray(ray_model.ray_vector_for_science_index(int(si)), dtype=np.float64)
            sp, _, srf = spice_api.sincpt("Ellipsoid", "MARS", et, "IAU_MARS", "NONE", "MRO", "MRO_CTX", rc)
            if j == 0:
                origins[i] = sp - srf
            rays[i, j] = srf / np.linalg.norm(srf)

    from scipy.interpolate import CubicSpline, RectBivariateSpline

    cs_o = [CubicSpline(lat_lines, origins[:, k]) for k in range(3)]
    sp_r = [RectBivariateSpline(lat_lines, lat_samps, rays[:, :, k], kx=3, ky=3) for k in range(3)]
    o_blk = np.stack([cs_o[k](blk_lines) for k in range(3)], axis=-1)[:, None, :]
    r_blk = np.stack([sp_r[k](blk_lines, blk_samps) for k in range(3)], axis=-1)
    r_blk /= np.linalg.norm(r_blk, axis=-1, keepdims=True)
    _, _, se_blk = mod._intersect_ellipsoid_vectorized(o_blk, r_blk, MARS_RADII)
    lat_d, lon_d, _ = mod._intersect_dem_vectorized(o_blk, r_blk, se_blk, _synthetic_dem_radius_km)

    # Compute true Lambertian reflectance at each projected block center
    sun_pos, _ = spice_api.spkpos("SUN", et0 + 0.5 * spec.lines * exp_s, "IAU_MARS", "LT+S", "MARS")
    sun_u = sun_pos / np.linalg.norm(sun_pos)
    h_deg = 1.0 / mod.MOLA_PPD
    h_rad = math.radians(h_deg)
    r_c = _synthetic_dem_radius_km(lat_d, lon_d)
    dr_dphi = (_synthetic_dem_radius_km(lat_d + h_deg, lon_d) - _synthetic_dem_radius_km(lat_d - h_deg, lon_d)) / (2.0 * h_rad)
    dr_dlam = (_synthetic_dem_radius_km(lat_d, lon_d + h_deg) - _synthetic_dem_radius_km(lat_d, lon_d - h_deg)) / (2.0 * h_rad)
    phi, lam = np.radians(lat_d), np.radians(lon_d)
    er = np.stack([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)], axis=-1)
    ep = np.stack([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)], axis=-1)
    el = np.stack([-np.sin(lam), np.cos(lam), np.zeros_like(lam)], axis=-1)
    nvec = er - (dr_dphi / r_c)[..., None] * ep - (dr_dlam / (r_c * np.cos(phi)))[..., None] * el
    nvec /= np.linalg.norm(nvec, axis=-1, keepdims=True)
    lambert_blk = np.clip(np.sum(nvec * sun_u[None, None, :], axis=-1), 0.0, None)

    cal_full = np.full((spec.lines, 5056), 300.0, dtype=np.float64)
    cal_up = np.repeat(np.repeat(120.0 + 480.0 * lambert_blk, mod.BLOCK_SIZE, axis=0), mod.BLOCK_SIZE, axis=1)
    cal_full[:, s_start : s_start + n_s_blk * mod.BLOCK_SIZE] = cal_up

    # Apply forward vignetting (flat_5056) and even/odd dark offsets + hot column 14
    lin_dn = cal_full * flat_5056[None, :]
    lin_dn[:, 0::2] += 21.0
    lin_dn[:, 1::2] += 19.0
    lin_dn[:, 14] += 10.0  # hot column excluded from dark average

    u8 = np.clip(np.searchsorted(dec_lut, lin_dn), 0, 255).astype(np.uint8)
    return u8, {
        "edr_filename": spec.edr_filename,
        "bytes": (spec.lines + 1) * 5056,
        "sha256": "0" * 64,
        "pds3_checksum_hex": "0x00000000",
        "checksum_verified": True,
    }


def _make_two_synthetic_specs() -> tuple[mod.CTXSceneSpec, mod.CTXSceneSpec]:
    return (
        mod.CTXSceneSpec(
            product_id="SYNTH_SCENE_1",
            edr_filename="SYNTH_SCENE_1.IMG",
            expected_bytes=1537 * 5056,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=5056,
            sclk_start="SCENE_1",
            line_exposure_ms=10.0,
            lattice_rows=7,
            lattice_cols=7,
            held_out_points=((384, 1250), (1152, 3750)),
            rationale_desc="Synthetic Nili Fossae analog",
            archived_emission_deg=12.0,
            archived_incidence_deg=46.0,
        ),
        mod.CTXSceneSpec(
            product_id="SYNTH_SCENE_2",
            edr_filename="SYNTH_SCENE_2.IMG",
            expected_bytes=1537 * 5056,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=5056,
            sclk_start="SCENE_2",
            line_exposure_ms=10.0,
            lattice_rows=7,
            lattice_cols=7,
            held_out_points=((384, 1250), (1152, 3750)),
            rationale_desc="Synthetic Henry Crater analog",
            archived_emission_deg=17.0,
            archived_incidence_deg=49.0,
        ),
    )


def test_end_to_end_multiscene_audit_offline_zero_shift():
    spice = _FakeSpiceAPI()
    dec_lut, flat_5056 = _build_synthetic_calib()
    specs = _make_two_synthetic_specs()

    result = mod.audit_ctx_multiscene_alignment(
        scene_specs=specs,
        spice_api=spice,
        mola_radius_fn=_synthetic_dem_radius_km,
        calib_loader=lambda: (dec_lut, flat_5056),
        edr_loader=lambda sp: _synthesize_ctx_edr(sp, spice, dec_lut, flat_5056),
        verify_kernels=False,
    )

    assert result["audit_kind"] == "mro_spice_ctx_multiscene_alignment_audit"
    assert result["scenes_evaluated"] == 2
    assert result["scene_ids"] == ["SYNTH_SCENE_1", "SYNTH_SCENE_2"]
    assert result["generalization_summary"]["all_scenes_zero_shift_peak_achieved"] is True
    assert result["generalization_summary"]["all_scenes_dem_improves_lambertian"] is True
    assert result["generalization_summary"]["all_scenes_unrotated_orientation_confirmed"] is True
    assert result["generalization_summary"]["max_held_out_raycast_error_m"] < mod.MAX_RAYCAST_INTERP_ERROR_M
    assert result["multiscene_zero_shift_reproduced"] is True
    assert result["ctx_mola_alignment_verified"] is False
    assert result["native_ctx_pixel_registration_verified"] is False
    assert result["historical_calibration_validated"] is False
    assert result["isis_execution_verified"] is False
    assert result["scientific_processing_approved"] is False

    for scene in result["scenes"]:
        assert scene["ctx_mola_alignment_verified"] is False
        assert scene["scientific_processing_approved"] is False
        assert scene["comparisons"]["spice_dem_cal_vs_lambert"]["best_shift"]["dy"] == 0
        assert scene["comparisons"]["spice_dem_cal_vs_lambert"]["best_shift"]["dx"] == 0
        assert scene["comparisons"]["spice_dem_cal_vs_lambert"]["zero_shift_corr"] > 0.9


def test_calibration_table_loading_and_validation(tmp_path, monkeypatch):
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing calibration"):
        mod._load_verified_calibration_tables(tmp_path)

    dec_path = tmp_path / "ctxdec.txt"
    flat_path = tmp_path / "ctxflat.txt"
    dec_path.write_text("PDS_VERSION_ID = PDS3\nNo marker here\n", encoding="ascii")
    flat_path.write_text("END\n", encoding="ascii")
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing PDS3 END"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=False)

    # Valid END, wrong digest
    dec_lines = "END\n" + "\n".join(str(i + 1) for i in range(256)) + "\n"
    flat_lines = "END\n" + "\n".join(
        f"{i} {1.0 if 39 <= i <= 5037 else 0.0}" for i in range(5056)
    ) + "\n"
    dec_path.write_text(dec_lines, encoding="ascii")
    flat_path.write_text(flat_lines, encoding="ascii")

    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="ctxdec.txt SHA-256"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=True)

    monkeypatch.setattr(mod, "CTXDEC_SHA256", mod._sha256_file(dec_path))
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="ctxflat.txt SHA-256"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=True)

    monkeypatch.setattr(mod, "CTXFLAT_SHA256", mod._sha256_file(flat_path))
    dec_lut, flat_5056 = mod._load_verified_calibration_tables(tmp_path, verify_digests=True)
    assert dec_lut.shape == (256,)
    assert flat_5056.shape == (5056,)

    # Bad entry counts & non-positive active divisor
    dec_path.write_text("END\n1\n2\n", encoding="ascii")
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Expected 256"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=False)

    dec_path.write_text(dec_lines, encoding="ascii")
    flat_path.write_text("END\n0 1.0\n", encoding="ascii")
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Expected >=5056"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=False)

    bad_flat = "END\n" + "\n".join(
        f"{i} {0.0 if i == 100 else (1.0 if 39 <= i <= 5037 else 0.0)}"
        for i in range(5056)
    ) + "\n"
    flat_path.write_text(bad_flat, encoding="ascii")
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Non-positive flat-field"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=False)


def test_verify_and_open_edr_and_chunked_calibration_guards(tmp_path):
    samples = 5056
    lines = 16
    img_bytes = np.full((lines, samples), 42, dtype=np.uint8).tobytes()
    payload = b" " * samples + img_bytes
    edr_path = tmp_path / "TEST.IMG"
    edr_path.write_bytes(payload)
    sha = hashlib.sha256(payload).hexdigest()
    chk = f"0x{(lines * samples * 42) & 0xFFFFFFFF:08X}"

    spec = mod.CTXSceneSpec(
        product_id="TEST",
        edr_filename="TEST.IMG",
        expected_bytes=len(payload),
        expected_sha256=sha,
        expected_checksum_hex=chk,
        lines=lines,
        samples=samples,
        sclk_start="SCENE_1",
        line_exposure_ms=1.877,
        lattice_rows=5,
        lattice_cols=5,
        held_out_points=((8, 2500),),
        rationale_desc="Test",
        archived_emission_deg=8.0,
        archived_incidence_deg=45.0,
    )

    arr, meta = mod._verify_and_open_edr(tmp_path, spec)
    try:
        assert arr.shape == (lines, samples)
        assert meta["checksum_verified"] is True
    finally:
        arr._mmap.close()

    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing EDR"):
        mod._verify_and_open_edr(tmp_path / "missing", spec)

    bad_size = mod.CTXSceneSpec(**{**spec.__dict__, "expected_bytes": len(payload) + 1})
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="size mismatch"):
        mod._verify_and_open_edr(tmp_path, bad_size)

    bad_layout = mod.CTXSceneSpec(**{**spec.__dict__, "lines": lines + 1})
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="byte size"):
        mod._verify_and_open_edr(tmp_path, bad_layout)

    bad_sha = mod.CTXSceneSpec(**{**spec.__dict__, "expected_sha256": "f" * 64})
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SHA-256 mismatch"):
        mod._verify_and_open_edr(tmp_path, bad_sha)

    bad_chk = mod.CTXSceneSpec(**{**spec.__dict__, "expected_checksum_hex": "0x00000001"})
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="CHECKSUM mismatch"):
        mod._verify_and_open_edr(tmp_path, bad_chk)

    dec_lut, flat_5056 = _build_synthetic_calib()
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Expected"):
        mod._calibrate_chunked_blocks(np.zeros((16, 100), dtype=np.uint8), dec_lut, flat_5056)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="positive multiple"):
        mod._calibrate_chunked_blocks(np.zeros((10, 5056), dtype=np.uint8), dec_lut, flat_5056)


def test_meg128_radius_lookup_and_raycast_error_guards(tmp_path, monkeypatch):
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing MOLA"):
        mod._make_meg128_radius_fn(tmp_path / "missing.img")

    tiny_img = tmp_path / "tiny_mola.img"
    tiny_img.write_bytes(b"\x00" * 16)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Unexpected MOLA"):
        mod._make_meg128_radius_fn(tiny_img)

    # Monkeypatch tile geometry to a 4x4 big-endian int16 tile
    tile = np.full((4, 4), 1000, dtype=">i2")
    tiny_img.write_bytes(tile.tobytes())
    monkeypatch.setattr(mod, "MOLA_TILE_LINES", 4)
    monkeypatch.setattr(mod, "MOLA_TILE_SAMPLES", 4)
    monkeypatch.setattr(mod, "MOLA_TILE_BYTES", tile.nbytes)
    fn, close_fn = mod._make_meg128_radius_fn(tiny_img)
    try:
        r = fn(np.array([44.0 - 1.5 / 128.0]), np.array([1.5 / 128.0]))
        assert math.isclose(float(r[0]), 3397.0, rel_tol=0.0, abs_tol=1e-9)
        with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="outside MEGR44N000HB"):
            fn(np.array([0.0]), np.array([0.0]))
    finally:
        close_fn()

    # Ellipsoid ray misses and non-positive hit guards
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="missed"):
        mod._intersect_ellipsoid_vectorized(
            np.array([[4000.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]), MARS_RADII
        )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Non-positive"):
        mod._intersect_ellipsoid_vectorized(
            np.array([[4000.0, 0.0, 0.0]]), np.array([[1.0, 0.0, 0.0]]), MARS_RADII
        )

    # DEM unbracketed & residual-limit guards
    origin = np.array([[3676.0, 0.0, 0.0]])
    ray = np.array([[-1.0, 0.0, 0.0]])
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="failed to bracket"):
        mod._intersect_dem_vectorized(
            origin, ray, np.array([280.0]), lambda la, lo: np.full_like(la, 1000.0), bracket_half_km=1.0
        )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="radial residual"):
        mod._intersect_dem_vectorized(
            origin,
            ray,
            np.array([280.0]),
            lambda la, lo: np.full_like(la, 3396.3),
            bracket_half_km=10.0,
            bracket_steps=5,
            bisection_iters=0,
        )


def test_kernel_verification_held_out_guard_and_writer(tmp_path, monkeypatch):
    spice = _FakeSpiceAPI()
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="At least one"):
        mod.audit_ctx_multiscene_alignment(scene_specs=(), spice_api=spice, verify_kernels=False)

    # Build temporary verified kernels matching mocked KERNELS manifest
    kdir = tmp_path / "kernels"
    (kdir / "lsk").mkdir(parents=True)
    k1 = kdir / "lsk" / "k1.tls"
    k2 = kdir / "lsk" / "k2.tls"
    k1.write_bytes(b"kernel-one")
    k2.write_bytes(b"kernel-two")
    sha1 = hashlib.sha256(b"kernel-one").hexdigest()
    sha2 = hashlib.sha256(b"kernel-two").hexdigest()

    monkeypatch.setattr(
        ellip_mod,
        "KERNELS",
        (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", len(b"kernel-two"), sha2)),
    )
    loaded = mod._load_verified_kernels(spice, kdir)
    assert len(loaded) == 2 and len(spice.loaded) == 2
    for kp in reversed(loaded):
        spice.unload(kp)

    # Failure on second kernel unloads first cleanly
    monkeypatch.setattr(
        ellip_mod,
        "KERNELS",
        (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", 999, sha2)),
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="size mismatch"):
        mod._load_verified_kernels(spice, kdir)
    assert spice.loaded == []

    monkeypatch.setattr(
        ellip_mod,
        "KERNELS",
        (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", len(b"kernel-two"), "0" * 64)),
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SHA-256 mismatch"):
        mod._load_verified_kernels(spice, kdir)
    assert spice.loaded == []

    monkeypatch.setattr(
        ellip_mod,
        "KERNELS",
        (("lsk", "missing.tls", 1, sha1),),
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing kernel"):
        mod._load_verified_kernels(spice, kdir)

    # Held-out error tolerance guard + pool leak guard
    dec_lut, flat_5056 = _build_synthetic_calib()
    specs = _make_two_synthetic_specs()[:1]
    monkeypatch.setattr(mod, "MAX_RAYCAST_INTERP_ERROR_M", 1e-12)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="held-out raycast"):
        mod.audit_ctx_multiscene_alignment(
            scene_specs=specs,
            spice_api=spice,
            mola_radius_fn=_synthetic_dem_radius_km,
            calib_loader=lambda: (dec_lut, flat_5056),
            edr_loader=lambda sp: _synthesize_ctx_edr(sp, spice, dec_lut, flat_5056),
            verify_kernels=False,
        )

    monkeypatch.setattr(mod, "MAX_RAYCAST_INTERP_ERROR_M", 10.0)
    monkeypatch.setattr(
        ellip_mod, "KERNELS", (("lsk", "k1.tls", len(b"kernel-one"), sha1),)
    )
    leaking = _FakeSpiceAPI(leak_pool=True)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="pool not restored"):
        mod.audit_ctx_multiscene_alignment(
            scene_specs=specs,
            spice_root=tmp_path,
            spice_api=leaking,
            mola_radius_fn=_synthetic_dem_radius_km,
            calib_loader=lambda: (dec_lut, flat_5056),
            edr_loader=lambda sp: _synthesize_ctx_edr(sp, leaking, dec_lut, flat_5056),
            verify_kernels=True,
        )

    # write_multiscene_alignment_audit & main()
    stub = {"audit_kind": "mro_spice_ctx_multiscene_alignment_audit", "scientific_processing_approved": False}
    monkeypatch.setattr(mod, "audit_ctx_multiscene_alignment", lambda: stub)
    out_file = tmp_path / "nested" / "ctx_multiscene_alignment_audit.json"
    assert mod.write_multiscene_alignment_audit(output_path=out_file) == out_file
    assert json.loads(out_file.read_text(encoding="utf-8")) == stub
    mod.main()