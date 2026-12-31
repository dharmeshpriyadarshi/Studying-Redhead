"""Offline deterministic tests for SPICE/DEM-warped T01 CTX-to-MOLA alignment."""

from __future__ import annotations

import base64
import json
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_ctx_mola_alignment_diagnostic as diag_mod
from src.pipeline import mro_spice_ctx_footprint_comparison as fp_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline import mro_spice_ctx_warped_alignment_audit as mod


def _synthetic_terrain(rows: int, cols: int) -> np.ndarray:
    yy, xx = np.meshgrid(
        np.linspace(-1.0, 1.0, rows),
        np.linspace(-1.0, 1.0, cols),
        indexing="ij",
    )
    hill_a = 1.10 * np.exp(-((yy - 0.25) ** 2 / 0.06 + (xx + 0.28) ** 2 / 0.05))
    hill_b = 0.75 * np.exp(-((yy + 0.35) ** 2 / 0.05 + (xx - 0.22) ** 2 / 0.07))
    crater = -0.60 * np.exp(-((yy + 0.05) ** 2 / 0.025 + (xx - 0.30) ** 2 / 0.025))
    ridge = 0.35 * np.sin(4.2 * yy + 1.8 * xx) * np.exp(-(yy**2 + xx**2))
    return 3392.0 + hill_a + hill_b + crater + ridge


def _build_synthetic_mola_grid(patch_km: np.ndarray):
    b = diag_mod.T01_BOUNDS_EAST_NORTH
    south, north = b["south_lat_deg"], b["north_lat_deg"]
    west, east = b["west_lon_deg"], b["east_lon_deg"]
    rows, cols = patch_km.shape

    dz_dlat_deg, dz_dlon_deg = np.gradient(
        patch_km,
        (north - south) / (rows - 1),
        (east - west) / (cols - 1),
    )

    class _FakeGrid:
        def __init__(self):
            self.closed = False

        def surface_normal_iau(self, lat_deg: float, lon_deg: float):
            ri = int(np.clip(np.rint((lat_deg - south) / (north - south) * (rows - 1)), 0, rows - 1))
            ci = int(np.clip(np.rint((lon_deg - west) / (east - west) * (cols - 1)), 0, cols - 1))
            r_km = float(patch_km[ri, ci])
            lat_r = np.radians(lat_deg)
            lon_r = np.radians(lon_deg)

            u_r = np.array([np.cos(lat_r) * np.cos(lon_r), np.cos(lat_r) * np.sin(lon_r), np.sin(lat_r)])
            u_e = np.array([-np.sin(lon_r), np.cos(lon_r), 0.0])
            u_n = np.array([-np.sin(lat_r) * np.cos(lon_r), -np.sin(lat_r) * np.sin(lon_r), np.cos(lat_r)])

            dr_dlat_rad = float(dz_dlat_deg[ri, ci]) * (180.0 / np.pi)
            dr_dlon_rad = float(dz_dlon_deg[ri, ci]) * (180.0 / np.pi)
            # Amplify gentle synthetic slopes slightly so Lambertian contrast is rich
            slope_scale = 8.0
            n_vec = (
                u_r
                - (slope_scale * dr_dlat_rad / r_km) * u_n
                - (slope_scale * dr_dlon_rad / (r_km * np.cos(lat_r))) * u_e
            )
            n_vec = n_vec / float(np.linalg.norm(n_vec))
            return n_vec, r_km

        def close(self):
            self.closed = True

    return _FakeGrid()


class _FakeSpice:
    def __init__(
        self,
        *,
        bad_ktotal: bool = False,
        bad_frame: bool = False,
        zero_sun: bool = False,
        leak_pool: bool = False,
    ):
        self.loaded: list[str] = []
        self.bad_ktotal = bad_ktotal
        self.bad_frame = bad_frame
        self.zero_sun = zero_sun
        self.leak_pool = leak_pool

    def furnsh(self, path: str):
        self.loaded.append(path)

    def unload(self, path: str):
        if path in self.loaded:
            self.loaded.remove(path)

    def ktotal(self, kind: str) -> int:
        if not self.loaded:
            return 1 if self.leak_pool else 0
        if self.bad_ktotal:
            return 99
        if kind == "ALL":
            return len(self.loaded)
        if kind == "CK":
            return 1
        if kind == "SPK":
            return dem_mod.EXPECTED_SPK_KERNEL_COUNT
        if kind == "TEXT":
            return dem_mod.EXPECTED_TEXT_KERNEL_COUNT
        return 0

    def namfrm(self, name: str) -> int:
        if self.bad_frame:
            return -1
        return dem_mod.EXPECTED_FRAME_IDS[name]

    def bodvrd(self, body: str, item: str, maxn: int):
        return 3, np.array([3396.19, 3396.19, 3376.2], dtype=float)

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        if self.zero_sun:
            return np.array([640.0, 3120.0, 1180.0], dtype=float), 0.0
        # Oblique sunlit vector in IAU_MARS matching T01 quadrant
        return np.array([-4.0e7, 1.9e8, 1.1e8], dtype=float), 700.0


def _skew_map_lat_lon(line_index: float, science_index: float, *, ellip_shift: bool = False):
    b = diag_mod.T01_BOUNDS_EAST_NORTH
    u = float(line_index) / 7167.0
    v = float(science_index) / 4999.0
    lat = b["south_lat_deg"] + 0.02 + 0.68 * u + 0.04 * v
    lon = b["west_lon_deg"] + 0.08 - 0.06 * u + 0.44 * v
    if ellip_shift:
        lon += 0.008  # ~1 MOLA px synthetic parallax offset on ellipsoid
        lat += 0.008
    return lat, lon


def _setup_fake_roots(tmp_path: Path):
    spice_root = tmp_path / "spice"
    ode_root = tmp_path / "ode"
    mola_root = tmp_path / "mola"
    mola_root.mkdir(parents=True)
    ode_root.mkdir(parents=True)
    for filename, _, _ in dem_mod.MOLA_FILES:
        (mola_root / filename).write_bytes(b"mola")
    for kind, filename, _, _ in dem_mod.KERNELS:
        p = spice_root / "mro_spice" / "kernels" / kind / filename
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"kernel")
    return spice_root, ode_root, mola_root


def test_math_helpers_and_shift_surface_boundaries():
    a = _synthetic_terrain(32, 28)
    mask = np.ones_like(a, dtype=bool)
    assert mod._masked_corr(a, a, mask) == pytest.approx(1.0)
    assert mod._masked_corr(a, -a, mask) == pytest.approx(-1.0)
    assert mod._masked_corr(np.ones_like(a), a, mask) == 0.0

    sparse_mask = np.zeros_like(a, dtype=bool)
    sparse_mask[:5, :5] = True
    assert mod._masked_corr(a, a, sparse_mask) == 0.0

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="max_shift"):
        mod._masked_shift_surface(a, mask, a, max_shift=0)

    # Shift recovery on known (dy=-2, dx=3) offset
    shifted = np.full_like(a, np.nan)
    shifted[:-2, 3:] = a[2:, :-3]
    s_mask = np.isfinite(shifted)
    surf = mod._masked_shift_surface(shifted, s_mask, a, max_shift=4)
    assert surf["best_shift"]["dy"] == -2
    assert surf["best_shift"]["dx"] == 3
    assert surf["best_shift"]["corr"] > 0.99
    assert surf["subpixel_peak"]["radial_m"] > 0.0

    # Tiny array triggers ys1 <= ys0 empty overlap branch cleanly
    tiny = np.ones((2, 2), dtype=np.float64)
    tiny_surf = mod._masked_shift_surface(tiny, np.ones((2, 2), dtype=bool), tiny, max_shift=3)
    assert tiny_surf["best_shift"]["corr"] == 0.0

    # High-pass, gradient, and empty forward-binning
    hp, hp_mask = mod._masked_highpass(a, mask, size=5)
    assert hp.shape == a.shape
    assert int(hp_mask.sum()) > 0

    gmag, g_mask = mod._grad_mag_masked(a, mask)
    assert gmag.shape == a.shape
    assert int(g_mask.sum()) == (32 - 2) * (28 - 2)

    empty_out, empty_mask = mod._forward_bin_to_grid(
        np.array([np.nan]),
        np.array([99.0]),
        np.array([99.0]),
        np.linspace(20.0, 21.0, 5),
        np.linspace(78.0, 79.0, 5),
    )
    assert not np.any(empty_mask)
    assert np.all(np.isnan(empty_out))


def test_calibrate_edr_array_and_validation_guards():
    n_lines = 32
    img = np.full((n_lines, diag_mod.EDR_LINE_SAMPLES), 100, dtype=np.uint8)
    # Set distinct even/odd dark levels and hot column 14
    img[:, [0, 2, 4, 6, 8, 10, 12]] = 10
    img[:, 14] = 250  # hot pixel excluded by ctxcal.txt step 4
    img[:, [1, 3, 5, 7, 9, 11, 13, 15]] = 12

    lut = np.arange(256, dtype=np.float64) * 2.0
    flat = np.full(diag_mod.EDR_LINE_SAMPLES, 2.0, dtype=np.float64)
    flat[38] = 0.0  # matches authentic ctxflat.txt zero at index 38

    out = mod._calibrate_edr_array(img, lut, flat)
    assert out["raw_sci"].shape == (n_lines, 5000)
    assert np.all(np.isnan(out["cal_sci"][:, 0]))  # col 38 -> index 0 in [38:5038)
    # Even active col 40 (index 2 in sci): (200 - 20) / 2.0 = 90.0
    assert out["cal_sci"][0, 2] == pytest.approx(90.0)
    # Odd active col 39 (index 1 in sci): (200 - 24) / 2.0 = 88.0
    assert out["cal_sci"][0, 1] == pytest.approx(88.0)
    assert set(out["profiles"].keys()) == {
        "raw_sqroot",
        "decomp_dark_sub",
        "cal_full_flat",
        "ctxflat_divisor",
    }

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Unexpected CTX image shape"):
        mod._calibrate_edr_array(np.zeros((32, 100), dtype=np.uint8), lut, flat)
    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="multiple of 16"):
        mod._calibrate_edr_array(np.zeros((30, diag_mod.EDR_LINE_SAMPLES), dtype=np.uint8), lut, flat)
    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Invalid ctxdec.txt"):
        mod._calibrate_edr_array(img, lut[:100], flat)


def test_load_verified_t01_radiometry_and_error_guards(tmp_path, monkeypatch):
    ode = tmp_path / "ctx_ode"
    (ode / "edr").mkdir(parents=True)
    (ode / "pds3_labels").mkdir(parents=True)
    (ode / "mrox_0005" / "calib").mkdir(parents=True)

    n_lines = 32
    label_bytes = b"PDS3_ATTACHED_LABEL_STUB"
    img = np.full((n_lines, diag_mod.EDR_LINE_SAMPLES), 25, dtype=np.uint8)
    checksum = int(img.sum(dtype=np.uint64) & np.uint64(0xFFFFFFFF))

    edr_path = ode / "edr" / edr_mod.EDR_FILENAME
    label_path = ode / "pds3_labels" / edr_mod.PINNED_LABEL_FILENAME
    ctxdec_path = ode / "mrox_0005" / "calib" / "ctxdec.txt"
    ctxflat_path = ode / "mrox_0005" / "calib" / "ctxflat.txt"

    edr_path.write_bytes(label_bytes + img.tobytes())
    label_path.write_bytes(label_bytes)
    ctxdec_path.write_text("stub", encoding="utf-8")
    ctxflat_path.write_text("stub", encoding="utf-8")

    monkeypatch.setattr(edr_mod, "_verify_pinned_file", lambda *a, **k: None)
    monkeypatch.setattr(
        edr_mod,
        "_parse_pds3_attached_label",
        lambda _b: {
            "lines": n_lines,
            "line_samples": diag_mod.EDR_LINE_SAMPLES,
            "checksum_int": checksum,
            "checksum_hex": f"0x{checksum:08X}",
        },
    )
    monkeypatch.setattr(edr_mod, "_parse_ctxdec_table", lambda _p: np.arange(256, dtype=np.float64))
    monkeypatch.setattr(
        edr_mod,
        "_parse_ctxflat_table",
        lambda _p, line_samples: np.ones(line_samples, dtype=np.float64),
    )

    loaded = mod._load_verified_t01_radiometry(ode)
    assert loaded["lines"] == n_lines
    assert loaded["line_samples"] == diag_mod.EDR_LINE_SAMPLES
    assert loaded["checksum_hex"] == f"0x{checksum:08X}"

    # 1. Pinned file verification error
    with monkeypatch.context() as mp:
        mp.setattr(edr_mod, "_verify_pinned_file", lambda *a, **k: (_ for _ in ()).throw(ValueError("bad hash")))
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="bad hash"):
            mod._load_verified_t01_radiometry(ode)

    # 2. Attached label mismatch
    label_path.write_bytes(b"DIFFERENT_ATTACHED_LABEL")
    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="differ from pinned"):
        mod._load_verified_t01_radiometry(ode)
    label_path.write_bytes(label_bytes)

    # 3. Payload byte mismatch
    edr_path.write_bytes(label_bytes + img.tobytes()[:-10])
    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Payload byte mismatch"):
        mod._load_verified_t01_radiometry(ode)

    # 4. PDS3 checksum mismatch
    bad_img = img.copy()
    bad_img[0, 0] = 26
    edr_path.write_bytes(label_bytes + bad_img.tobytes())
    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="CHECKSUM mismatch"):
        mod._load_verified_t01_radiometry(ode)


def test_audit_ctx_warped_alignment_end_to_end_and_guards(tmp_path, monkeypatch):
    spice_root, ode_root, mola_root = _setup_fake_roots(tmp_path)
    patch_km = _synthetic_terrain(diag_mod.GRID_ROWS, diag_mod.GRID_COLS)
    fake_grid = _build_synthetic_mola_grid(patch_km)

    # Compute synthetic sun vector matching _FakeSpice
    spoint_ctr = np.array([640.0, 3120.0, 1180.0], dtype=float)
    u_sun = np.array([-4.0e7, 1.9e8, 1.1e8], dtype=float) - spoint_ctr
    u_sun /= float(np.linalg.norm(u_sun))

    # Build a synthetic CTX radiometry bundle whose SPICE/DEM projected pixels match Lambertian shading
    n_sub_r = 160
    n_lines = n_sub_r * mod.SUB_BLOCK_SIZE
    sci_w = 5000
    line_step = 7168.0 / n_sub_r
    line_sub = (np.arange(n_sub_r, dtype=np.float64) + 0.5) * line_step - 0.5
    n_sub_c = (4976 - 16) // mod.SUB_BLOCK_SIZE
    sci_sub = 16.0 + np.arange(n_sub_c, dtype=np.float64) * mod.SUB_BLOCK_SIZE + 7.5

    # Evaluate true Lambertian at each sub-block's SPICE/DEM coordinate
    cal_sub = np.empty((n_sub_r, n_sub_c), dtype=np.float64)
    for i, li in enumerate(line_sub):
        for j, si in enumerate(sci_sub):
            lat, lon = _skew_map_lat_lon(li, si, ellip_shift=False)
            n_vec, _ = fake_grid.surface_normal_iau(lat, lon)
            cal_sub[i, j] = 200.0 + 300.0 * float(np.clip(np.dot(n_vec, u_sun), 0.0, 1.0))

    cal_sci = np.full((n_lines, sci_w), 350.0, dtype=np.float64)
    cal_sci[:, 16:4976] = np.repeat(np.repeat(cal_sub, mod.SUB_BLOCK_SIZE, axis=0), mod.SUB_BLOCK_SIZE, axis=1)
    # Simulate optical vignetting in raw/dark stages
    vign = 0.8 + 0.35 * np.exp(-(((np.linspace(-1.0, 1.0, sci_w)) / 0.85) ** 2))
    raw_sci = cal_sci * vign[None, :]
    dark_sci = raw_sci.copy()

    def _fake_rad_loader(_ode_dir: Path) -> dict:
        return {
            "raw_sci": raw_sci,
            "dark_sci": dark_sci,
            "cal_sci": cal_sci,
            "profiles": {
                "raw_sqroot": mod._profile_cross_track(raw_sci),
                "decomp_dark_sub": mod._profile_cross_track(dark_sci),
                "cal_full_flat": mod._profile_cross_track(cal_sci),
                "ctxflat_divisor": mod._profile_cross_track(vign.reshape(1, -1)),
            },
        }

    class _FakeDemIntersector:
        perturb_held_out = False

        def __init__(self, *, spice_api, dem_grid, archived_footprint):
            self.spice_api = spice_api

        def _build_intersector(self, timing_convention):
            assert timing_convention == "modeled_center"
            return object()

        def _evaluate_point(self, intersector, line_index, science_index, abcorr, radii):
            lat_d, lon_d = _skew_map_lat_lon(line_index, science_index, ellip_shift=False)
            lat_e, lon_e = _skew_map_lat_lon(line_index, science_index, ellip_shift=True)
            if self.perturb_held_out and (line_index, science_index) == mod.HELD_OUT_POINTS[0]:
                lat_d += 0.01  # ~593 m error -> trips 25 m spline guard
            return {
                "dem_lat_deg": lat_d,
                "dem_east_lon_deg": lon_d,
                "ellipsoid_lat_deg": lat_e,
                "ellipsoid_east_lon_deg": lon_e,
                "epoch_et_tdb_seconds": 213219213.0,
                "_spoint_dem_km": spoint_ctr,
            }

    monkeypatch.setattr(fp_mod, "_load_archived_footprint", lambda _p: {"stub": True})
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda *a, **k: None)
    monkeypatch.setattr(dem_mod, "CTXMolaDemIntersector", _FakeDemIntersector)

    # 1. Happy path with injected dem_grid
    fake_spice = _FakeSpice()
    report = mod.audit_ctx_warped_alignment(
        spice_root=spice_root,
        ode_root=ode_root,
        mola_root=mola_root,
        spice_api=fake_spice,
        dem_grid=fake_grid,
        radiometry_loader=_fake_rad_loader,
    )
    assert fake_spice.ktotal("ALL") == 0
    assert fake_grid.closed is False  # caller owns injected dem_grid
    assert report["audit_kind"] == "mro_spice_ctx_t01_warped_alignment_audit"
    assert report["product_id"] == mod.PRODUCT_ID
    assert report["projection_model"]["spline_held_out_validation"]["max_error_m"] < 1.0
    assert report["spice_dem_lattice_evaluated"] is True
    assert report["spline_validation_within_tolerance"] is True
    assert report["ctxcal_radiometry_applied"] is True
    assert report["vignetting_bias_quantified"] is True
    assert report["spice_dem_zero_shift_peak_achieved"] is True
    assert report["ctx_mola_alignment_verified"] is False
    assert report["native_ctx_pixel_registration_verified"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False

    cal_lam = report["comparisons"]["spice_dem_cal_vs_lambert"]
    assert cal_lam["best_shift"]["dy"] == 0
    assert cal_lam["best_shift"]["dx"] == 0
    assert cal_lam["best_shift"]["corr"] > 0.95

    ori = {item["orientation"]: item for item in report["orientation_checks"]}
    assert ori["unrotated"]["best_corr"] > ori["flip_y"]["best_corr"]
    assert ori["unrotated"]["best_corr"] > ori["flip_x"]["best_corr"]

    # 2. Owned dem_grid path (dem_grid=None -> from_meg128_img + closed in finally)
    owned_grid = _build_synthetic_mola_grid(patch_km)
    with monkeypatch.context() as mp:
        mp.setattr(
            dem_mod.MolaMeg128RadiusGrid,
            "from_meg128_img",
            classmethod(lambda cls, path: owned_grid),
        )
        mod.audit_ctx_warped_alignment(
            spice_root=spice_root,
            ode_root=ode_root,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=None,
            radiometry_loader=_fake_rad_loader,
        )
    assert owned_grid.closed is True

    # 3. Defensive error guards
    with monkeypatch.context() as mp:
        mp.setattr(
            fp_mod,
            "_load_archived_footprint",
            lambda _p: (_ for _ in ()).throw(fp_mod.CTXFootprintComparisonAuditError("bad ode")),
        )
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="bad ode"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=_FakeSpice(), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )

    with monkeypatch.context() as mp:
        mp.setattr(Path, "is_symlink", lambda self: self.parent == mola_root)
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Symbolic-link MOLA"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=_FakeSpice(), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )

    with monkeypatch.context() as mp:
        mp.setattr(Path, "is_symlink", lambda self: "kernels" in str(self))
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Symbolic-link kernel"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=_FakeSpice(), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )

    with monkeypatch.context() as mp:
        mp.setattr(t01_audit, "verify_kernel", lambda p, *a: (_ for _ in ()).throw(RuntimeError("bad mola")) if p.parent == mola_root else None)
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="bad mola"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=_FakeSpice(), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )

    with monkeypatch.context() as mp:
        mp.setattr(t01_audit, "verify_kernel", lambda p, *a: (_ for _ in ()).throw(RuntimeError("bad spk")) if "kernels" in str(p) else None)
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="bad spk"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=_FakeSpice(), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Unexpected furnished kernel inventory"):
        mod.audit_ctx_warped_alignment(
            spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
            spice_api=_FakeSpice(bad_ktotal=True), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
        )

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="Unexpected frame identifier"):
        mod.audit_ctx_warped_alignment(
            spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
            spice_api=_FakeSpice(bad_frame=True), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
        )

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="zero Sun vector"):
        mod.audit_ctx_warped_alignment(
            spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
            spice_api=_FakeSpice(zero_sun=True), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
        )

    with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="pool not restored"):
        mod.audit_ctx_warped_alignment(
            spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
            spice_api=_FakeSpice(leak_pool=True), dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
        )

    with monkeypatch.context() as mp:
        mp.setattr(_FakeDemIntersector, "perturb_held_out", True)
        sp_check = _FakeSpice()
        with pytest.raises(mod.CTXWarpedAlignmentAuditError, match="spline error exceeds tolerance"):
            mod.audit_ctx_warped_alignment(
                spice_root=spice_root, ode_root=ode_root, mola_root=mola_root,
                spice_api=sp_check, dem_grid=fake_grid, radiometry_loader=_fake_rad_loader,
            )
        assert sp_check.ktotal("ALL") == 0


def test_main_prints_json(monkeypatch, capsys):
    stub = {
        "audit_kind": "mro_spice_ctx_t01_warped_alignment_audit",
        "scientific_processing_approved": False,
    }
    monkeypatch.setattr(mod, "audit_ctx_warped_alignment", lambda: stub)
    mod.main()
    parsed = json.loads(capsys.readouterr().out)
    assert parsed == stub

def test_masked_u8_b64_and_write_warped_alignment_audit(monkeypatch, tmp_path):
    arr = np.linspace(10.0, 50.0, 16).reshape(4, 4)
    mask = np.zeros((4, 4), dtype=bool)
    mask[1:3, 1:3] = True
    decoded = np.frombuffer(
        base64.b64decode(mod._to_masked_u8_b64(arr, mask, p_low=0.0, p_high=100.0)),
        dtype=np.uint8,
    ).reshape(4, 4)
    assert int(decoded[0, 0]) == 0
    assert int(decoded[mask].min()) == 0
    assert int(decoded[mask].max()) == 255

    # Constant masked region & empty mask both encode cleanly to zeros
    const_dec = np.frombuffer(
        base64.b64decode(mod._to_masked_u8_b64(np.full((4, 4), 5.0), mask)),
        dtype=np.uint8,
    )
    assert np.all(const_dec == 0)
    empty_dec = np.frombuffer(
        base64.b64decode(mod._to_masked_u8_b64(arr, np.zeros((4, 4), dtype=bool))),
        dtype=np.uint8,
    )
    assert np.all(empty_dec == 0)

    # include_grid=True returns full 17x17 or (2m+1)x(2m+1) grid
    surf = mod._masked_shift_surface(
        _synthetic_terrain(24, 24),
        np.ones((24, 24), dtype=bool),
        _synthetic_terrain(24, 24),
        max_shift=2,
        include_grid=True,
    )
    assert surf["shifts"] == [-2, -1, 0, 1, 2]
    assert len(surf["grid"]) == 5 and len(surf["grid"][0]) == 5

    # write_warped_alignment_audit writes valid JSON artifact
    stub = {
        "audit_kind": "mro_spice_ctx_t01_warped_alignment_audit",
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }
    monkeypatch.setattr(mod, "audit_ctx_warped_alignment", lambda: stub)
    out_file = tmp_path / "nested" / "ctx_warped_alignment_audit.json"
    written = mod.write_warped_alignment_audit(output_path=out_file)
    assert written == out_file
    assert json.loads(out_file.read_text(encoding="utf-8")) == stub