"""Offline deterministic tests for multi-scene, multi-tile, multi-mode CTX SPICE/DEM audit."""

import hashlib
import json
import math

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_multiscene_alignment_audit as mod


MARS_RADII = np.array([3396.19, 3396.19, 3376.20], dtype=np.float64)


def _synthetic_dem_high_relief(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Undulating Mars DEM with ~2.2 km local relief."""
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


def _synthetic_dem_low_relief(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
    """Nearly flat Mars plain (< 0.12 km total relief) with crisp micro-ridges."""
    lat_a = np.asarray(lat_deg, dtype=np.float64)
    lon_a = np.asarray(lon_deg, dtype=np.float64)
    phi = np.radians(lat_a)
    r_ell = 1.0 / np.sqrt(
        (np.cos(phi) / MARS_RADII[0]) ** 2 + (np.sin(phi) / MARS_RADII[2]) ** 2
    )
    relief_km = (
        0.025 * np.sin(2.0 * np.pi * (lat_a - 20.0) / 0.09) * np.cos(2.0 * np.pi * (lon_a - 155.0) / 0.08)
        + 0.020 * np.cos(2.0 * np.pi * (lat_a - 20.0) / 0.06 + 2.0 * np.pi * (lon_a - 155.0) / 0.07)
    )
    return r_ell + relief_km


class _FakeSpiceAPI:
    """Offline SPICE stub modeling 4 orbital passes across 2 MOLA quadrants."""

    IK_POOL = {
        "INS-74021_BORESIGHT_SAMPLE": [2543.46099],
        "INS-74021_BORESIGHT_LINE": [0.430442527],
        "INS-74021_PIXEL_PITCH": [0.007],
        "INS-74021_FOCAL_LENGTH": [352.9271664],
        "INS-74021_OD_K": [-0.0073433925920054505, 2.8375878636241697e-05, 1.2841989124027099e-08],
        "INS-74021_TRANSX": [0.0, 0.0, 0.007],
        "INS-74021_TRANSY": [0.0, 0.007, 0.0],
    }

    SCLK_TO_ET = {
        "SCENE_1": 1000.0,
        "SCENE_2": 2000.0,
        "SCENE_3": 3000.0,
        "SCENE_4": 4000.0,
    }

    def __init__(self, *, leak_pool: bool = False, perturb_pxform_rad: float = 0.0):
        self.loaded: list[str] = []
        self.leak_pool = leak_pool
        self.perturb_pxform_rad = perturb_pxform_rad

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
        return self.SCLK_TO_ET[sclk]

    def _camera_state(self, et: float) -> tuple[np.ndarray, np.ndarray]:
        if et < 1500.0:
            dt = et - 1000.0
            lat_tgt, lon_tgt, off_lon = 20.05 + 0.025 * dt, 78.50 - 0.003 * dt, -0.65
        elif et < 2500.0:
            dt = et - 2000.0
            lat_tgt, lon_tgt, off_lon = 10.45 + 0.025 * dt, 24.60 - 0.003 * dt, -0.95
        elif et < 3500.0:
            dt = et - 3000.0
            lat_tgt, lon_tgt, off_lon = 20.30 + 0.025 * dt, 155.60 - 0.003 * dt, -0.10
        else:
            dt = et - 4000.0
            lat_tgt, lon_tgt, off_lon = 23.00 + 0.025 * dt, 160.50 - 0.003 * dt, -0.15

        r_sc = 3676.0
        phi_s, lam_s = math.radians(lat_tgt), math.radians(lon_tgt + off_lon)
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
        rot = np.column_stack([e_x, e_y, e_z])
        return origin, rot

    def spkpos(self, target: str, et: float, _frame: str, _abcorr: str, _obs: str):
        if target == "MRO":
            origin, _ = self._camera_state(et)
            return origin, 0.0
        if et < 1500.0:
            sun = np.array([0.65, 0.45, 0.61], dtype=np.float64) * 2.4e8
        elif et < 2500.0:
            sun = np.array([0.75, -0.35, 0.56], dtype=np.float64) * 2.4e8
        else:
            sun = np.array([-0.35, 0.75, 0.56], dtype=np.float64) * 2.4e8
        return sun, 800.0

    def pxform(self, _from_frame: str, _to_frame: str, et: float) -> np.ndarray:
        _, rot = self._camera_state(et)
        if self.perturb_pxform_rad != 0.0:
            c, s = math.cos(self.perturb_pxform_rad), math.sin(self.perturb_pxform_rad)
            rz = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=np.float64)
            rot = rz @ rot
        return rot

    def sincpt(self, _method, _target, et, _frame, _abcorr, _obs, _dref, dvec):
        origin, rot = self._camera_state(et)
        ray_u = rot @ np.asarray(dvec, dtype=np.float64)
        ray_u /= np.linalg.norm(ray_u)
        _, _, s_hit = mod._intersect_ellipsoid_vectorized(
            origin[None, :], ray_u[None, :], MARS_RADII
        )
        s = float(s_hit[0])
        srfvec = s * ray_u
        return origin + srfvec, et, srfvec


def _build_synthetic_calib() -> tuple[np.ndarray, np.ndarray]:
    dec_lut = np.rint(1.0 + 4079.0 * (np.arange(256, dtype=np.float64) / 255.0) ** 2)
    flat_5056 = np.zeros(5056, dtype=np.float64)
    x = np.linspace(-1.0, 1.0, 4999)
    flat_5056[39:5038] = 1.16 - 0.36 * (x ** 2)
    return dec_lut, flat_5056


def _synthesize_ctx_edr(
    spec: mod.CTXSceneSpec,
    spice_api: _FakeSpiceAPI,
    radius_fn,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
    *,
    zero_dark: bool = False,
    add_albedo_trend: bool = False,
) -> tuple[np.ndarray, dict]:
    """Generate a synthetic mode-accurate CTX EDR from exact spkpos+pxform+DEM."""
    opt = mod.CTXOpticalParameters(
        boresight_sample=spice_api.IK_POOL["INS-74021_BORESIGHT_SAMPLE"][0],
        boresight_line=spice_api.IK_POOL["INS-74021_BORESIGHT_LINE"][0],
        focal_length_mm=spice_api.IK_POOL["INS-74021_FOCAL_LENGTH"][0],
        od_k=tuple(spice_api.IK_POOL["INS-74021_OD_K"]),
        transx=tuple(spice_api.IK_POOL["INS-74021_TRANSX"]),
        transy=tuple(spice_api.IK_POOL["INS-74021_TRANSY"]),
    )
    et0 = spice_api.scs2e(mod.MRO_SC_ID, spec.sclk_start)
    period_s = spec.spatial_summing * spec.line_exposure_ms * 1e-3

    s_start = spec.active_col_start + spec.edge_trim_px
    n_s_blk = (spec.active_col_end - spec.active_col_start - 2 * spec.edge_trim_px) // spec.block_size
    n_l_blk = spec.lines // spec.block_size
    blk_lines = np.arange(n_l_blk, dtype=np.float64) * spec.block_size + (spec.block_size - 1) / 2.0
    blk_cols = s_start + np.arange(n_s_blk, dtype=np.float64) * spec.block_size + (spec.block_size - 1) / 2.0

    origins_l = np.empty((n_l_blk, 3), dtype=np.float64)
    rots_l = np.empty((n_l_blk, 3, 3), dtype=np.float64)
    for i, li in enumerate(blk_lines):
        et = et0 + (float(li) + 0.5) * period_s
        pos, _ = spice_api.spkpos("MRO", et, "IAU_MARS", "NONE", "MARS")
        origins_l[i] = pos
        rots_l[i] = spice_api.pxform("MRO_CTX", "IAU_MARS", et)

    rays_ctx = np.empty((n_s_blk, 3), dtype=np.float64)
    for j, sc in enumerate(blk_cols):
        ds = mod._detector_sample_for_stored_col(
            float(sc), spatial_summing=spec.spatial_summing, sample_first_pixel=spec.sample_first_pixel
        )
        rays_ctx[j] = opt.ray_vector_from_detector_sample(ds)

    o_blk = origins_l[:, None, :]
    r_blk = np.einsum("iab,jb->ija", rots_l, rays_ctx)
    r_blk /= np.linalg.norm(r_blk, axis=-1, keepdims=True)
    _, _, se_blk = mod._intersect_ellipsoid_vectorized(o_blk, r_blk, MARS_RADII)
    lat_d, lon_d, _ = mod._intersect_dem_vectorized(o_blk, r_blk, se_blk, radius_fn)

    sun_pos, _ = spice_api.spkpos("SUN", et0 + 0.5 * spec.lines * period_s, "IAU_MARS", "LT+S", "MARS")
    sun_u = sun_pos / np.linalg.norm(sun_pos)
    h_deg = 1.0 / mod.MOLA_PPD
    h_rad = math.radians(h_deg)
    r_c = radius_fn(lat_d, lon_d)
    dr_dphi = (radius_fn(lat_d + h_deg, lon_d) - radius_fn(lat_d - h_deg, lon_d)) / (2.0 * h_rad)
    dr_dlam = (radius_fn(lat_d, lon_d + h_deg) - radius_fn(lat_d, lon_d - h_deg)) / (2.0 * h_rad)
    phi, lam = np.radians(lat_d), np.radians(lon_d)
    er = np.stack([np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)], axis=-1)
    ep = np.stack([-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)], axis=-1)
    el = np.stack([-np.sin(lam), np.cos(lam), np.zeros_like(lam)], axis=-1)
    nvec = er - (dr_dphi / r_c)[..., None] * ep - (dr_dlam / (r_c * np.cos(phi)))[..., None] * el
    nvec /= np.linalg.norm(nvec, axis=-1, keepdims=True)
    lambert_blk = np.clip(np.sum(nvec * sun_u[None, None, :], axis=-1), 0.0, None)

    cal_blk = 120.0 + 480.0 * lambert_blk
    if add_albedo_trend:
        # Smooth regional albedo gradient dominating flat terrain (local contrast stays intact)
        albedo = np.linspace(180.0, 0.0, n_l_blk)[:, None] + np.linspace(120.0, 0.0, n_s_blk)[None, :]
        cal_blk = 80.0 + 1800.0 * (lambert_blk - lambert_blk.mean()) + albedo + 300.0

    cal_full = np.full((spec.lines, spec.samples), 300.0, dtype=np.float64)
    cal_up = np.repeat(np.repeat(cal_blk, spec.block_size, axis=0), spec.block_size, axis=1)
    cal_full[:, s_start : s_start + n_s_blk * spec.block_size] = cal_up

    flat_mode = mod._align_ctxflat_for_mode(
        flat_5056,
        samples=spec.samples,
        spatial_summing=spec.spatial_summing,
        sample_first_pixel=spec.sample_first_pixel,
    )
    lin_dn = cal_full * flat_mode[None, :]
    if not zero_dark:
        lin_dn[:, 0::2] += 21.0
        lin_dn[:, 1::2] += 19.0
        if spec.spatial_summing == 1:
            lin_dn[:, 14] += 10.0

    u8 = np.clip(np.searchsorted(dec_lut, lin_dn), 0, 255).astype(np.uint8)
    if zero_dark:
        u8[:, : (16 if spec.spatial_summing == 1 else 8)] = 0

    return u8, {
        "edr_filename": spec.edr_filename,
        "bytes": (spec.lines + spec.label_records) * spec.samples,
        "label_records": spec.label_records,
        "sha256": "0" * 64,
        "pds3_checksum_hex": "0x00000000",
        "checksum_verified": True,
    }


def _make_four_synthetic_specs() -> tuple[mod.CTXSceneSpec, ...]:
    return (
        mod.CTXSceneSpec(
            product_id="SYNTH_000883_SUM1_5056",
            edr_filename="S1.IMG",
            expected_bytes=1537 * 5056,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=5056,
            sclk_start="SCENE_1",
            line_exposure_ms=10.0,
            verification_points=((384, 1288), (1152, 3788)),
            rationale_desc="Synthetic Nili Fossae",
            archived_emission_deg=12.0,
            archived_incidence_deg=46.0,
            mola_tile="megr44n000hb.img",
        ),
        mod.CTXSceneSpec(
            product_id="SYNTH_000885_SUM1_5056",
            edr_filename="S2.IMG",
            expected_bytes=1537 * 5056,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=5056,
            sclk_start="SCENE_2",
            line_exposure_ms=10.0,
            verification_points=((384, 1288), (1152, 3788)),
            rationale_desc="Synthetic Henry Crater",
            archived_emission_deg=17.0,
            archived_incidence_deg=49.0,
            mola_tile="megr44n000hb.img",
        ),
        mod.CTXSceneSpec(
            product_id="SYNTH_000867_SUM1_4096_FLAT",
            edr_filename="S3.IMG",
            expected_bytes=1537 * 4096,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=4096,
            sclk_start="SCENE_3",
            line_exposure_ms=10.0,
            verification_points=((384, 1000), (1152, 3000)),
            rationale_desc="Synthetic Elysium Flat Plain",
            archived_emission_deg=0.6,
            archived_incidence_deg=47.0,
            mola_tile="megr44n090hb_flat.img",
            active_col_start=38,
            active_col_end=4096,
            edge_trim_px=16,
        ),
        mod.CTXSceneSpec(
            product_id="SYNTH_000880_SUM2_1280",
            edr_filename="S4.IMG",
            expected_bytes=1538 * 1280,
            expected_sha256="0" * 64,
            expected_checksum_hex="0x00000000",
            lines=1536,
            samples=1280,
            sclk_start="SCENE_4",
            line_exposure_ms=5.0,
            verification_points=((384, 320), (1152, 960)),
            rationale_desc="Synthetic N. Cerberus sum=2",
            archived_emission_deg=0.1,
            archived_incidence_deg=46.6,
            mola_tile="megr44n090hb.img",
            label_records=2,
            spatial_summing=2,
            sample_first_pixel=1248,
            active_col_start=8,
            active_col_end=1280,
            edge_trim_px=8,
        ),
    )


def test_end_to_end_four_scene_two_tile_three_mode_offline():
    spice = _FakeSpiceAPI()
    dec_lut, flat_5056 = _build_synthetic_calib()
    specs = _make_four_synthetic_specs()
    tiles = {
        **mod.DEFAULT_MOLA_TILES,
        "megr44n090hb_flat.img": mod.MolaTileSpec(
            filename="megr44n090hb_flat.img",
            expected_bytes=mod.MOLA_TILE_BYTES,
            expected_sha256=None,
            lines=mod.MOLA_TILE_LINES,
            samples=mod.MOLA_TILE_SAMPLES,
            north_lat_deg=44.0,
            west_lon_deg=90.0,
        ),
    }
    radius_fns = {
        "megr44n000hb.img": _synthetic_dem_high_relief,
        "megr44n090hb.img": _synthetic_dem_high_relief,
        "megr44n090hb_flat.img": _synthetic_dem_low_relief,
    }

    def loader(sp: mod.CTXSceneSpec):
        return _synthesize_ctx_edr(
            sp,
            spice,
            radius_fns[sp.mola_tile],
            dec_lut,
            flat_5056,
            zero_dark=(sp.spatial_summing == 2),
            add_albedo_trend=(sp.mola_tile == "megr44n090hb_flat.img"),
        )

    result = mod.audit_ctx_multiscene_alignment(
        scene_specs=specs,
        mola_tiles=tiles,
        spice_api=spice,
        mola_radius_fns=radius_fns,
        calib_loader=lambda: (dec_lut, flat_5056),
        edr_loader=loader,
        verify_kernels=False,
    )

    assert result["audit_kind"] == "mro_spice_ctx_multiscene_alignment_audit"
    assert result["scenes_evaluated"] == 4
    assert result["spatial_summings_evaluated"] == [1, 2]
    assert len(result["mola_tiles_evaluated"]) == 3
    gs = result["generalization_summary"]
    assert gs["all_scenes_zero_shift_local_contrast_achieved"] is True
    assert gs["high_relief_scenes_count"] == 3
    assert gs["all_high_relief_scenes_zero_shift_lambertian"] is True
    assert gs["all_high_relief_scenes_dem_improves_lambertian"] is True
    assert gs["all_scenes_unrotated_orientation_grad_confirmed"] is True
    assert gs["max_sincpt_closure_error_m"] < 1e-6

    # Check mode-specific properties
    s_flat = result["scenes"][2]
    s_sum2 = result["scenes"][3]
    assert s_flat["mola_patch_stats"]["low_topographic_relief_albedo_dominated"] is True
    assert s_flat["scene_checks"]["zero_shift_peak_local_contrast_metrics"] is True
    assert s_sum2["detector_mode"]["spatial_summing"] == 2
    assert s_sum2["detector_mode"]["sample_first_pixel"] == 1248
    assert s_sum2["detector_mode"]["dark_reference_mode"] == "skipped_zero_filled_dark_columns"

    # Workbench preview & 17x17 shift grids present and bounded for every scene
    for sc in result["scenes"]:
        wp = sc["workbench_preview"]
        assert 16 <= wp["rows"] <= mod.PREVIEW_MAX_DIM
        assert 16 <= wp["cols"] <= mod.PREVIEW_MAX_DIM
        assert set(wp["layers_u8_b64"].keys()) == {
            "ctx_warped_cal",
            "ctx_warped_mask",
            "mola_lambert",
            "mola_elevation",
            "ctx_warped_grad",
            "ctx_warped_grad_mask",
            "mola_lambert_grad",
        }
        assert len(sc["comparisons"]["spice_dem_cal_vs_lambert"]["grid"]) == 17
        assert len(sc["comparisons"]["spice_dem_cal_grad_vs_lam_grad"]["grid"]) == 17
        assert "south_lat_deg" in sc["bounds_east_north"]

    # Exercise downsampling branch directly (> PREVIEW_MAX_DIM)
    big = np.linspace(0.0, 1.0, 300 * 60, dtype=np.float64).reshape(300, 60)
    big_mask = np.ones((300, 60), dtype=bool)
    big_wp = mod._build_workbench_preview(
        ctx_dem_cal=big,
        m_dem=big_mask,
        cal_dem_grad=big,
        m_dem_g=big_mask,
        lambert=big,
        lam_grad=big,
        patch_km=3394.0 + big,
        max_dim=150,
    )
    assert big_wp["rows"] == 150 and big_wp["cols"] == 30 and big_wp["stride_y"] == 2.0

    # Strict scientific restraint flags remain False
    for flag in (
        "ctx_mola_alignment_verified",
        "native_ctx_pixel_registration_verified",
        "historical_calibration_validated",
        "isis_execution_verified",
        "scientific_processing_approved",
    ):
        assert result[flag] is False


def test_optical_params_and_flat_mode_alignment_guards():
    opt = mod.CTXOpticalParameters(
        boresight_sample=2543.46099,
        boresight_line=0.430442527,
        focal_length_mm=352.9271664,
        od_k=(-0.0073433925920054505, 2.8375878636241697e-05, 1.2841989124027099e-08),
        transx=(0.0, 0.0, 0.007),
        transy=(0.0, 0.007, 0.0),
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="CCD bounds"):
        opt.ray_vector_from_detector_sample(0.0)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="CCD bounds"):
        opt.ray_vector_from_detector_sample(float("nan"))

    _, flat_5056 = _build_synthetic_calib()
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SPATIAL_SUMMING"):
        mod._align_ctxflat_for_mode(flat_5056, samples=1280, spatial_summing=4, sample_first_pixel=0)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="negative SAMPLE_FIRST_PIXEL"):
        mod._align_ctxflat_for_mode(flat_5056, samples=1280, spatial_summing=1, sample_first_pixel=-1)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="negative flat start"):
        mod._align_ctxflat_for_mode(flat_5056, samples=1280, spatial_summing=1, sample_first_pixel=8)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="exceeds"):
        mod._align_ctxflat_for_mode(flat_5056, samples=4000, spatial_summing=2, sample_first_pixel=1248)

    # Check exact ConvA detector sample math for sum=1 and sum=2
    assert mod._detector_sample_for_stored_col(38, spatial_summing=1, sample_first_pixel=0) == 1.0
    assert mod._detector_sample_for_stored_col(8, spatial_summing=2, sample_first_pixel=1248) == 1211.5


def test_calibration_table_loading_and_validation(tmp_path, monkeypatch):
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing calibration"):
        mod._load_verified_calibration_tables(tmp_path)

    dec_path = tmp_path / "ctxdec.txt"
    flat_path = tmp_path / "ctxflat.txt"
    dec_path.write_text("PDS_VERSION_ID = PDS3\nNo marker\n", encoding="ascii")
    flat_path.write_text("END\n", encoding="ascii")
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing PDS3 END"):
        mod._load_verified_calibration_tables(tmp_path, verify_digests=False)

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
    assert dec_lut.shape == (256,) and flat_5056.shape == (5056,)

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


def test_edr_verification_and_chunked_calibration_guards(tmp_path):
    samples, lines, lbl_recs = 1280, 16, 2
    img_bytes = np.full((lines, samples), 42, dtype=np.uint8).tobytes()
    payload = b" " * (lbl_recs * samples) + img_bytes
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
        line_exposure_ms=1.884,
        verification_points=((8, 320),),
        rationale_desc="Test",
        archived_emission_deg=0.1,
        archived_incidence_deg=46.0,
        label_records=lbl_recs,
        spatial_summing=2,
        sample_first_pixel=1248,
        active_col_start=8,
        active_col_end=1280,
        edge_trim_px=8,
    )

    arr, meta = mod._verify_and_open_edr(tmp_path, spec)
    try:
        assert arr.shape == (lines, samples)
        assert meta["checksum_verified"] is True and meta["label_records"] == 2
    finally:
        arr._mmap.close()

    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing EDR"):
        mod._verify_and_open_edr(tmp_path / "missing", spec)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="size mismatch"):
        mod._verify_and_open_edr(tmp_path, mod.CTXSceneSpec(**{**spec.__dict__, "expected_bytes": len(payload) + 1}))
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="byte size"):
        mod._verify_and_open_edr(tmp_path, mod.CTXSceneSpec(**{**spec.__dict__, "lines": lines + 1}))
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SHA-256 mismatch"):
        mod._verify_and_open_edr(tmp_path, mod.CTXSceneSpec(**{**spec.__dict__, "expected_sha256": "f" * 64}))
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="CHECKSUM mismatch"):
        mod._verify_and_open_edr(tmp_path, mod.CTXSceneSpec(**{**spec.__dict__, "expected_checksum_hex": "0x00000001"}))

    dec_lut, flat_5056 = _build_synthetic_calib()
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="2D EDR"):
        mod._calibrate_chunked_blocks(np.zeros((16,), dtype=np.uint8), dec_lut, flat_5056)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="active column window"):
        mod._calibrate_chunked_blocks(np.zeros((16, 100), dtype=np.uint8), dec_lut, flat_5056)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="positive multiple"):
        mod._calibrate_chunked_blocks(np.zeros((10, 5056), dtype=np.uint8), dec_lut, flat_5056)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="No usable blocks"):
        mod._calibrate_chunked_blocks(
            np.zeros((16, 5056), dtype=np.uint8), dec_lut, flat_5056, active_col_start=38, active_col_end=70, edge_trim=16
        )
    bad_flat = flat_5056.copy()
    bad_flat[100] = 0.0
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Non-positive aligned flat"):
        mod._calibrate_chunked_blocks(np.zeros((16, 5056), dtype=np.uint8), dec_lut, bad_flat)


def test_meg128_tile_lookup_and_raycast_error_guards(tmp_path):
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing MOLA"):
        mod._make_meg128_radius_fn(tmp_path / "missing.img")

    tiny_img = tmp_path / "tiny_mola.img"
    tiny_img.write_bytes(b"\x00" * 16)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Unexpected MOLA"):
        mod._make_meg128_radius_fn(tiny_img)

    tile = np.full((4, 4), 1000, dtype=">i2")
    tiny_img.write_bytes(tile.tobytes())
    good_sha = hashlib.sha256(tile.tobytes()).hexdigest()
    bad_spec = mod.MolaTileSpec("tiny_mola.img", tile.nbytes, "0" * 64, 4, 4, 44.0, 90.0)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SHA-256 mismatch"):
        mod._make_meg128_radius_fn(tiny_img, tile_spec=bad_spec, verify_digest=True)

    ok_spec = mod.MolaTileSpec("tiny_mola.img", tile.nbytes, good_sha, 4, 4, 44.0, 90.0)
    fn, close_fn = mod._make_meg128_radius_fn(tiny_img, tile_spec=ok_spec, verify_digest=True)
    try:
        r = fn(np.array([44.0 - 1.5 / 128.0]), np.array([90.0 + 1.5 / 128.0]))
        assert math.isclose(float(r[0]), 3397.0, rel_tol=0.0, abs_tol=1e-9)
        with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="outside tiny_mola.img"):
            fn(np.array([0.0]), np.array([0.0]))
    finally:
        close_fn()

    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="missed"):
        mod._intersect_ellipsoid_vectorized(
            np.array([[4000.0, 0.0, 0.0]]), np.array([[0.0, 1.0, 0.0]]), MARS_RADII
        )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Non-positive"):
        mod._intersect_ellipsoid_vectorized(
            np.array([[4000.0, 0.0, 0.0]]), np.array([[1.0, 0.0, 0.0]]), MARS_RADII
        )

    origin = np.array([[3676.0, 0.0, 0.0]])
    ray = np.array([[-1.0, 0.0, 0.0]])
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="failed to bracket"):
        mod._intersect_dem_vectorized(
            origin, ray, np.array([280.0]), lambda la, lo: np.full_like(la, 1000.0), bracket_half_km=1.0
        )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="radial residual"):
        mod._intersect_dem_vectorized(
            origin, ray, np.array([280.0]), lambda la, lo: np.full_like(la, 3396.3),
            bracket_half_km=10.0, bracket_steps=5, bisection_iters=0,
        )


def test_kernels_unknown_tile_closure_guard_and_writer(tmp_path, monkeypatch):
    spice = _FakeSpiceAPI()
    dec_lut, flat_5056 = _build_synthetic_calib()
    specs = _make_four_synthetic_specs()[:1]

    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="At least one"):
        mod.audit_ctx_multiscene_alignment(scene_specs=(), spice_api=spice, verify_kernels=False)

    bad_tile_spec = (mod.CTXSceneSpec(**{**specs[0].__dict__, "mola_tile": "unknown.img"}),)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Unknown MOLA tile"):
        mod.audit_ctx_multiscene_alignment(
            scene_specs=bad_tile_spec, spice_api=spice, calib_loader=lambda: (dec_lut, flat_5056), verify_kernels=False
        )

    # Perturbed pxform triggers sincpt closure guard
    bad_spice = _FakeSpiceAPI(perturb_pxform_rad=1e-3)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="closure error"):
        mod.audit_ctx_multiscene_alignment(
            scene_specs=specs,
            spice_api=bad_spice,
            mola_radius_fn=_synthetic_dem_high_relief,
            calib_loader=lambda: (dec_lut, flat_5056),
            edr_loader=lambda sp: _synthesize_ctx_edr(sp, bad_spice, _synthetic_dem_high_relief, dec_lut, flat_5056),
            verify_kernels=False,
        )

    # Verified kernels + unload-on-failure + pool-leak guard
    kdir = tmp_path / "kernels"
    (kdir / "lsk").mkdir(parents=True)
    k1, k2 = kdir / "lsk" / "k1.tls", kdir / "lsk" / "k2.tls"
    k1.write_bytes(b"kernel-one")
    k2.write_bytes(b"kernel-two")
    sha1, sha2 = hashlib.sha256(b"kernel-one").hexdigest(), hashlib.sha256(b"kernel-two").hexdigest()

    monkeypatch.setattr(
        ellip_mod, "KERNELS", (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", len(b"kernel-two"), sha2))
    )
    loaded = mod._load_verified_kernels(spice, kdir)
    assert len(loaded) == 2
    for kp in reversed(loaded):
        spice.unload(kp)

    monkeypatch.setattr(
        ellip_mod, "KERNELS", (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", 999, sha2))
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="size mismatch"):
        mod._load_verified_kernels(spice, kdir)
    assert spice.loaded == []

    monkeypatch.setattr(
        ellip_mod, "KERNELS", (("lsk", "k1.tls", len(b"kernel-one"), sha1), ("lsk", "k2.tls", len(b"kernel-two"), "0" * 64))
    )
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="SHA-256 mismatch"):
        mod._load_verified_kernels(spice, kdir)
    assert spice.loaded == []

    monkeypatch.setattr(ellip_mod, "KERNELS", (("lsk", "missing.tls", 1, sha1),))
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="Missing kernel"):
        mod._load_verified_kernels(spice, kdir)

    monkeypatch.setattr(ellip_mod, "KERNELS", (("lsk", "k1.tls", len(b"kernel-one"), sha1),))
    leaking = _FakeSpiceAPI(leak_pool=True)
    with pytest.raises(mod.CTXMultiSceneAlignmentAuditError, match="pool not restored"):
        mod.audit_ctx_multiscene_alignment(
            scene_specs=specs,
            spice_root=tmp_path,
            spice_api=leaking,
            mola_radius_fn=_synthetic_dem_high_relief,
            calib_loader=lambda: (dec_lut, flat_5056),
            edr_loader=lambda sp: _synthesize_ctx_edr(sp, leaking, _synthetic_dem_high_relief, dec_lut, flat_5056),
            verify_kernels=True,
        )

    stub = {"audit_kind": "mro_spice_ctx_multiscene_alignment_audit", "scientific_processing_approved": False}
    monkeypatch.setattr(mod, "audit_ctx_multiscene_alignment", lambda: stub)
    out_file = tmp_path / "nested" / "ctx_multiscene_alignment_audit.json"
    assert mod.write_multiscene_alignment_audit(output_path=out_file) == out_file
    assert json.loads(out_file.read_text(encoding="utf-8")) == stub
    mod.main()

def test_multiscene_uses_mosaic_from_directory_when_no_radius_fn_injected(monkeypatch, tmp_path):
    """Ensure disk-backed canonical tile path opens and closes MolaMeg128Mosaic cleanly."""
    from src.pipeline import mola_meg128_mosaic as mosaic_mod

    spice = _FakeSpiceAPI()
    dec_lut, flat_5056 = _build_synthetic_calib()
    specs = _make_four_synthetic_specs()[:1]
    closed = {"flag": False}

    class _StubMosaic:
        def radius_km(self, lat_deg, lon_deg):
            return _synthetic_dem_high_relief(lat_deg, lon_deg)

        def close(self):
            closed["flag"] = True

    monkeypatch.setattr(
        mosaic_mod.MolaMeg128Mosaic,
        "from_directory",
        classmethod(lambda cls, mola_root, tile_filenames=None: _StubMosaic()),
    )

    res = mod.audit_ctx_multiscene_alignment(
        scene_specs=specs,
        mola_root=tmp_path,
        spice_api=spice,
        calib_loader=lambda: (dec_lut, flat_5056),
        edr_loader=lambda sp: _synthesize_ctx_edr(
            sp, spice, _synthetic_dem_high_relief, dec_lut, flat_5056
        ),
        verify_kernels=False,
    )
    assert res["scenes_evaluated"] == 1
    assert closed["flag"] is True