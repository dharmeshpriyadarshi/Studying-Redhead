"""Native-scale (~8 m/px) cross-orbit MRO CTX stereo alignment & pointing adjustment audit.

Projects two independent MRO CTX orbits covering the same Martian ground
(Phoenix landing-site stereo pair T01_000881 Em=23.14 deg vs T01_000894
Em=0.09 deg, 13 orbits apart) onto common metric grids using:
  1. Full-overlap 48.0 m/px (8x8 CTX blocks): SPICE/Ellipsoid vs SPICE/MOLA DEM
     to quantify kilometer-scale stereo terrain parallax collapse.
  2. Native-scale 8.0 m/px (1x1 full-resolution ctxcal.txt pixels) across 5
     spatially distributed patches along the overlap to directly measure
     raw unadjusted SPK/CK cross-orbit residual error beyond 463 m/px MOLA.
  3. Strictly held-out 2-DOF rigid MRO_CTX camera-frame attitude bundle
     adjustment (pitch + roll fit on endpoint control patches only, evaluated
     blindly on interior held-out patches) to test sub-pixel (< 6 m) closure.

Enforces strict scientific restraint: raw unadjusted SPK/CK residuals (~24 m)
remain documented honestly alongside held-out post-adjustment metrics, with
ctx_mola_alignment_verified = False and scientific_processing_approved = False.
"""

from dataclasses import dataclass
import json
import math
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.ndimage import uniform_filter

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mola_meg128_mosaic as mosaic_mod
from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_spice_ctx_multiscene_alignment_audit as multi_mod


DEFAULT_OUTPUT_PATH = edr_mod.CTX_ODE_ROOT / "ctx_stereo_alignment_audit.json"
DEFAULT_MOLA_TILE = "megr88n090hb.img"
NATIVE_CTX_SCALE_M = 6.0
SUBPIXEL_CLOSURE_THRESHOLD_M = NATIVE_CTX_SCALE_M
ARCSEC_PER_RAD = 180.0 * 3600.0 / math.pi


class CTXStereoAlignmentAuditError(RuntimeError):
    """Raised on missing, invalid, or failing cross-orbit CTX stereo inputs."""


@dataclass(frozen=True)
class StereoOrbitSpec:
    """Verified metadata for one MRO CTX observation in a cross-orbit stereo pair."""

    product_id: str
    edr_filename: str
    orbit_number: int
    sclk_start: str
    line_exposure_ms: float
    lines: int
    samples: int
    label_records: int
    expected_bytes: int
    expected_sha256: str
    expected_checksum: int
    emission_angle_deg: float
    incidence_angle_deg: float
    sub_solar_azimuth_deg: float
    active_col_start: int = 38
    active_col_end: int = 5038
    spatial_summing: int = 1
    sample_first_pixel: int = 0


@dataclass(frozen=True)
class StereoPatchSpec:
    """Ground center for one native-scale cross-orbit verification patch."""

    name: str
    lat_deg: float
    lon_deg: float


PHOENIX_STEREO_ORBIT_A = StereoOrbitSpec(
    product_id="T01_000881_2477_XI_67N229W",
    edr_filename="T01_000881_2477_XI_67N229W.IMG",
    orbit_number=881,
    sclk_start="0844401790:213",
    line_exposure_ms=1.877,
    lines=12288,
    samples=5056,
    label_records=1,
    expected_bytes=62133184,
    expected_sha256="cd2c94e5c0cc7ee7feaed46380403f74287ee21365d145c655aa2f03a6514715",
    expected_checksum=0x4AD21952,
    emission_angle_deg=23.14,
    incidence_angle_deg=54.95,
    sub_solar_azimuth_deg=155.02,
)

PHOENIX_STEREO_ORBIT_B = StereoOrbitSpec(
    product_id="T01_000894_2477_XI_67N229W",
    edr_filename="T01_000894_2477_XI_67N229W.IMG",
    orbit_number=894,
    sclk_start="0844489247:230",
    line_exposure_ms=1.877,
    lines=12288,
    samples=5056,
    label_records=1,
    expected_bytes=62133184,
    expected_sha256="c133abae0c74b4ea78bd5e60b8f86b552b0db8c5f6ad9b5b94e4f7656ccf5d23",
    expected_checksum=0x3AC2B556,
    emission_angle_deg=0.09,
    incidence_angle_deg=53.32,
    sub_solar_azimuth_deg=154.27,
)

DEFAULT_PATCH_SPECS: tuple[StereoPatchSpec, ...] = (
    StereoPatchSpec("south", 67.12, 130.15),
    StereoPatchSpec("mid_south", 67.31, 130.22),
    StereoPatchSpec("center", 67.50, 130.30),
    StereoPatchSpec("mid_north", 67.69, 130.38),
    StereoPatchSpec("north", 67.88, 130.46),
)

DEFAULT_CONTROL_PATCH_NAMES: tuple[str, ...] = ("south", "north")


def _rot_xy(rx_rad: float, ry_rad: float) -> np.ndarray:
    """Rigid 2-DOF (pitch rx, roll ry) rotation matrix in MRO_CTX camera frame."""
    cx, sx = math.cos(rx_rad), math.sin(rx_rad)
    cy, sy = math.cos(ry_rad), math.sin(ry_rad)
    rx = np.array([[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]], dtype=np.float64)
    ry = np.array([[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]], dtype=np.float64)
    return ry @ rx


def _calibrate_slice(
    edr_mm: np.ndarray,
    dec_lut: np.ndarray,
    flat_mode: np.ndarray,
    *,
    l0: int,
    l1: int,
    c0: int,
    c1: int,
) -> np.ndarray:
    """Apply exact ctxcal.txt radiometric calibration to an EDR slice."""
    rows = np.asarray(edr_mm[l0:l1, :], dtype=np.uint8)
    dec = dec_lut[rows]
    even_d = dec[:, multi_mod.DARK_EVEN_SUM1].mean(axis=1, keepdims=True)
    odd_d = dec[:, multi_mod.DARK_ODD_SUM1].mean(axis=1, keepdims=True)
    dec[:, 0::2] -= even_d
    dec[:, 1::2] -= odd_d
    return dec[:, c0:c1] / flat_mode[c0:c1]


def _bin_to_metric_grid(
    vals: np.ndarray,
    lat_arr: np.ndarray,
    lon_arr: np.ndarray,
    *,
    lat_c: float,
    lon_c: float,
    m_per_deg_lat: float,
    m_per_deg_lon: float,
    y_min_m: float,
    x_min_m: float,
    step_m: float,
    ny: int,
    nx: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Bin ground-projected radiometric values onto a local tangent metric grid."""
    y_m = (lat_arr - lat_c) * m_per_deg_lat
    x_m = (lon_arr - lon_c) * m_per_deg_lon
    iy = np.floor((y_m - y_min_m) / step_m).astype(np.int64)
    ix = np.floor((x_m - x_min_m) / step_m).astype(np.int64)
    valid = (iy >= 0) & (iy < ny) & (ix >= 0) & (ix < nx) & np.isfinite(vals)
    acc = np.zeros((ny, nx), dtype=np.float64)
    cnt = np.zeros((ny, nx), dtype=np.int64)
    np.add.at(acc, (iy[valid], ix[valid]), vals[valid])
    np.add.at(cnt, (iy[valid], ix[valid]), 1)
    out = np.full((ny, nx), np.nan, dtype=np.float64)
    mask = cnt > 0
    out[mask] = acc[mask] / cnt[mask]
    return out, mask


def _fft_highpass_shift(
    img_a: np.ndarray,
    mask_a: np.ndarray,
    img_b: np.ndarray,
    mask_b: np.ndarray,
    *,
    step_m: float,
    max_shift_px: int,
    hp_size: int = 15,
    inset_px: int | None = None,
) -> dict:
    """Measure cross-orbit shift (dy, dx) of A relative to B via masked high-pass FFT NCC."""
    both = mask_a & mask_b
    ys, xs = np.where(both)
    if ys.size == 0:
        raise CTXStereoAlignmentAuditError("No overlapping valid cells between stereo projections")

    pad = inset_px if inset_px is not None else max(8, max_shift_px // 2)
    cy0, cy1 = int(ys.min()) + pad, int(ys.max()) - pad + 1
    cx0, cx1 = int(xs.min()) + pad, int(xs.max()) - pad + 1
    if cy1 <= cy0 + 4 or cx1 <= cx0 + 4:
        raise CTXStereoAlignmentAuditError("Overlap region too narrow after boundary inset")

    fa_fill = np.where(mask_a, img_a, float(np.nanmedian(img_a[mask_a])))
    fb_fill = np.where(mask_b, img_b, float(np.nanmedian(img_b[mask_b])))
    ha = (img_a - uniform_filter(fa_fill, size=hp_size))[cy0:cy1, cx0:cx1]
    hb = (img_b - uniform_filter(fb_fill, size=hp_size))[cy0:cy1, cx0:cx1]
    mb_sub = both[cy0:cy1, cx0:cx1] & np.isfinite(ha) & np.isfinite(hb)
    valid_count = int(mb_sub.sum())
    if valid_count < 64:
        raise CTXStereoAlignmentAuditError(f"Insufficient overlapping interior cells ({valid_count})")

    va = np.where(mb_sub, ha - float(ha[mb_sub].mean()), 0.0)
    vb = np.where(mb_sub, hb - float(hb[mb_sub].mean()), 0.0)
    denom = float(np.linalg.norm(va) * np.linalg.norm(vb))
    if denom <= 0.0:
        raise CTXStereoAlignmentAuditError("Zero variance in stereo high-pass correlation patch")

    h_sub, w_sub = va.shape
    f_h = 1 << (2 * h_sub - 1).bit_length()
    f_w = 1 << (2 * w_sub - 1).bit_length()
    cc = np.fft.irfft2(
        np.fft.rfft2(va, s=(f_h, f_w)) * np.conj(np.fft.rfft2(vb, s=(f_h, f_w))),
        s=(f_h, f_w),
    )
    cc /= denom

    shifts = np.arange(-max_shift_px, max_shift_px + 1)
    surf = np.empty((len(shifts), len(shifts)), dtype=np.float64)
    for i, dy in enumerate(shifts):
        for j, dx in enumerate(shifts):
            surf[i, j] = cc[int(dy) % f_h, int(dx) % f_w]

    bi, bj = np.unravel_index(np.argmax(surf), surf.shape)
    best_dy, best_dx = int(shifts[bi]), int(shifts[bj])
    best_corr = float(surf[bi, bj])
    zero_corr = float(surf[max_shift_px, max_shift_px])

    sub_dy, sub_dx = float(best_dy), float(best_dx)
    if 0 < bi < len(shifts) - 1:
        y_m, y_0, y_p = surf[bi - 1, bj], surf[bi, bj], surf[bi + 1, bj]
        denom_y = y_m - 2.0 * y_0 + y_p
        if denom_y < 0.0:
            sub_dy += 0.5 * (y_m - y_p) / denom_y
    if 0 < bj < len(shifts) - 1:
        x_m, x_0, x_p = surf[bi, bj - 1], surf[bi, bj], surf[bi, bj + 1]
        denom_x = x_m - 2.0 * x_0 + x_p
        if denom_x < 0.0:
            sub_dx += 0.5 * (x_m - x_p) / denom_x

    dn_m = sub_dy * step_m
    de_m = sub_dx * step_m
    radial_m = math.hypot(dn_m, de_m)
    return {
        "grid_posting_m": round(float(step_m), 2),
        "valid_cells": valid_count,
        "fill_fraction": round(float(mb_sub.mean()), 4),
        "zero_shift_corr": round(zero_corr, 4),
        "peak_corr": round(best_corr, 4),
        "best_shift_px": {"dy": best_dy, "dx": best_dx},
        "subpixel_offset_m": {
            "north_m": round(dn_m, 2),
            "east_m": round(de_m, 2),
            "radial_m": round(radial_m, 2),
            "radial_native_ctx_px": round(radial_m / NATIVE_CTX_SCALE_M, 2),
        },
    }


def _collect_line_poses(
    spice_api,
    opt: multi_mod.CTXOpticalParameters,
    *,
    et0: float,
    line_exposure_ms: float,
    line_coords: np.ndarray,
    col_coords: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Evaluate per-line spacecraft positions, attitude matrices, and camera rays."""
    orig = np.empty((len(line_coords), 3), dtype=np.float64)
    rots = np.empty((len(line_coords), 3, 3), dtype=np.float64)
    exp_s = line_exposure_ms * 1e-3
    for i, li in enumerate(line_coords):
        et = et0 + (float(li) + 0.5) * exp_s
        pos, _ = spice_api.spkpos("MRO", et, "IAU_MARS", "NONE", "MARS")
        orig[i] = pos
        rots[i] = spice_api.pxform("MRO_CTX", "IAU_MARS", et)
    rays_c = np.array(
        [opt.ray_vector_from_detector_sample(float(sc) - 37.0) for sc in col_coords],
        dtype=np.float64,
    )
    return orig, rots, rays_c


def _intersect_from_poses(
    orig: np.ndarray,
    rots: np.ndarray,
    rays_c: np.ndarray,
    radii_km: np.ndarray,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    *,
    cam_rot: np.ndarray | None = None,
    bracket_half_km: float = 6.0,
    bracket_steps: int = 9,
    bisection_iters: int = 24,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Intersect precomputed per-line poses and optional camera attitude adjustment."""
    eff_rays = rays_c if cam_rot is None else (rays_c @ cam_rot.T)
    ray_u = np.einsum("iab,jb->ija", rots, eff_rays)
    ray_u /= np.linalg.norm(ray_u, axis=-1, keepdims=True)
    la_e, lo_e, se = multi_mod._intersect_ellipsoid_vectorized(
        orig[:, None, :], ray_u, radii_km
    )
    la_d, lo_d, max_res_m = multi_mod._intersect_dem_vectorized(
        orig[:, None, :],
        ray_u,
        se,
        mola_radius_fn,
        bracket_half_km=bracket_half_km,
        bracket_steps=bracket_steps,
        bisection_iters=bisection_iters,
    )
    return la_e, lo_e, la_d, lo_d, max_res_m


def _raycast_grid(
    spice_api,
    opt: multi_mod.CTXOpticalParameters,
    radii_km: np.ndarray,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    *,
    et0: float,
    line_exposure_ms: float,
    line_coords: np.ndarray,
    col_coords: np.ndarray,
    bracket_half_km: float = 6.0,
    bracket_steps: int = 9,
    bisection_iters: int = 24,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, float]:
    """Zero-spline per-line SPICE raycast onto both Mars ellipsoid and MOLA DEM."""
    orig, rots, rays_c = _collect_line_poses(
        spice_api,
        opt,
        et0=et0,
        line_exposure_ms=line_exposure_ms,
        line_coords=line_coords,
        col_coords=col_coords,
    )
    return _intersect_from_poses(
        orig,
        rots,
        rays_c,
        radii_km,
        mola_radius_fn,
        bracket_half_km=bracket_half_km,
        bracket_steps=bracket_steps,
        bisection_iters=bisection_iters,
    )


def _center_pointing_jacobian_2dof(
    orig: np.ndarray,
    rots: np.ndarray,
    rays_c: np.ndarray,
    radii_km: np.ndarray,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    *,
    lat_c: float,
    lon_c: float,
    m_per_deg_lat: float,
    m_per_deg_lon: float,
    eps_rad: float = 1e-5,
) -> np.ndarray:
    """Finite-difference 2x2 Jacobian d(North_m, East_m) / d(rx_rad, ry_rad) at patch center."""
    im = orig.shape[0] // 2
    jm = rays_c.shape[0] // 2
    o_c = orig[im : im + 1]
    r_c = rots[im : im + 1]
    ray_c = rays_c[jm : jm + 1]

    def _hit_ne(rx: float, ry: float) -> np.ndarray:
        _, _, la, lo, _ = _intersect_from_poses(
            o_c,
            r_c,
            ray_c,
            radii_km,
            mola_radius_fn,
            cam_rot=_rot_xy(rx, ry),
            bisection_iters=28,
        )
        return np.array(
            [
                (float(la[0, 0]) - lat_c) * m_per_deg_lat,
                (float(lo[0, 0]) - lon_c) * m_per_deg_lon,
            ],
            dtype=np.float64,
        )

    jac = np.empty((2, 2), dtype=np.float64)
    jac[:, 0] = (_hit_ne(eps_rad, 0.0) - _hit_ne(-eps_rad, 0.0)) / (2.0 * eps_rad)
    jac[:, 1] = (_hit_ne(0.0, eps_rad) - _hit_ne(0.0, -eps_rad)) / (2.0 * eps_rad)
    return jac


def _verify_and_open_stereo_edr(
    spec: StereoOrbitSpec,
    edr_dir: Path,
) -> tuple[np.ndarray, Callable[[], None], str]:
    """Verify byte size, SHA-256, and embedded PDS3 CHECKSUM, then memmap EDR."""
    path = edr_dir / spec.edr_filename
    if not path.is_file():
        raise CTXStereoAlignmentAuditError(f"Missing stereo EDR: {path}")
    size = path.stat().st_size
    if size != spec.expected_bytes:
        raise CTXStereoAlignmentAuditError(
            f"Unexpected size for {spec.edr_filename}: {size} != {spec.expected_bytes}"
        )
    digest = mosaic_mod._sha256_file(path)
    if digest != spec.expected_sha256:
        raise CTXStereoAlignmentAuditError(
            f"SHA-256 mismatch for {spec.edr_filename}: {digest}"
        )
    offset = spec.label_records * spec.samples
    mm = np.memmap(
        path, dtype=np.uint8, mode="r", offset=offset, shape=(spec.lines, spec.samples)
    )
    acc = np.uint64(0)
    for r0 in range(0, spec.lines, 2048):
        acc += np.asarray(mm[r0 : r0 + 2048], dtype=np.uint8).sum(dtype=np.uint64)
    computed_chk = int(acc & np.uint64(0xFFFFFFFF))
    if computed_chk != spec.expected_checksum:
        mm._mmap.close()
        raise CTXStereoAlignmentAuditError(
            f"PDS3 CHECKSUM mismatch for {spec.edr_filename}: "
            f"0x{computed_chk:08X} != 0x{spec.expected_checksum:08X}"
        )
    return mm, mm._mmap.close, digest


def audit_ctx_stereo_alignment(
    *,
    orbit_a: StereoOrbitSpec = PHOENIX_STEREO_ORBIT_A,
    orbit_b: StereoOrbitSpec = PHOENIX_STEREO_ORBIT_B,
    patch_specs: tuple[StereoPatchSpec, ...] = DEFAULT_PATCH_SPECS,
    control_patch_names: tuple[str, ...] = DEFAULT_CONTROL_PATCH_NAMES,
    run_pointing_bundle_adjustment: bool = True,
    mola_tile: str = DEFAULT_MOLA_TILE,
    edr_dir: Path = edr_mod.CTX_ODE_ROOT / "edr",
    calib_dir: Path = edr_mod.CTX_ODE_ROOT / "mrox_0005" / "calib",
    mola_root: Path = dem_mod.MOLA_ROOT,
    spice_root: Path = ellip_mod.ROOT / "mro_spice" / "kernels",
    coarse_block_size: int = 8,
    coarse_step_m: float = 48.0,
    coarse_max_shift_px: int = 40,
    native_step_m: float = 8.0,
    native_patch_px: int = 384,
    native_max_shift_px: int = 24,
    spice_api=None,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
    calib_loader: Callable[[], tuple[np.ndarray, np.ndarray]] | None = None,
    edr_loader: Callable[[StereoOrbitSpec], tuple[np.ndarray, Callable[[], None], str]] | None = None,
    verify_kernels: bool = True,
) -> dict:
    """Run full-overlap (48 m/px), native (8 m/px), and held-out 2-DOF stereo audit."""
    if not patch_specs:
        raise CTXStereoAlignmentAuditError("At least one StereoPatchSpec is required")

    if spice_api is None:  # pragma: no cover
        import spiceypy as spice_api  # type: ignore[no-redef]

    dec_lut, flat_5056 = (
        calib_loader()
        if calib_loader is not None
        else multi_mod._load_verified_calibration_tables(calib_dir)
    )
    flat_a = multi_mod._align_ctxflat_for_mode(
        flat_5056,
        samples=orbit_a.samples,
        spatial_summing=orbit_a.spatial_summing,
        sample_first_pixel=orbit_a.sample_first_pixel,
    )
    flat_b = multi_mod._align_ctxflat_for_mode(
        flat_5056,
        samples=orbit_b.samples,
        spatial_summing=orbit_b.spatial_summing,
        sample_first_pixel=orbit_b.sample_first_pixel,
    )

    closers: list[Callable[[], None]] = []
    loaded_kernels: list[str] = []
    try:
        if mola_radius_fn is None:
            mosaic = mosaic_mod.MolaMeg128Mosaic.from_directory(
                mola_root, tile_filenames=[mola_tile]
            )
            closers.append(mosaic.close)
            radius_fn = mosaic.radius_km
        else:
            radius_fn = mola_radius_fn

        if verify_kernels:
            for kind, fname, exp_bytes, exp_sha in ellip_mod.KERNELS:
                kp = spice_root / kind / fname
                if not kp.is_file():
                    raise CTXStereoAlignmentAuditError(f"Missing SPICE kernel: {kp}")
                if kp.stat().st_size != exp_bytes:
                    raise CTXStereoAlignmentAuditError(
                        f"SPICE kernel size mismatch for {fname}"
                    )
                if mosaic_mod._sha256_file(kp) != exp_sha:
                    raise CTXStereoAlignmentAuditError(
                        f"SPICE kernel SHA-256 mismatch for {fname}"
                    )
                spice_api.furnsh(str(kp.resolve()))
                loaded_kernels.append(str(kp.resolve()))
        else:
            for kind, fname, _, _ in ellip_mod.KERNELS:
                kp_str = str((spice_root / kind / fname).resolve())
                spice_api.furnsh(kp_str)
                loaded_kernels.append(kp_str)

        opt = multi_mod.CTXOpticalParameters(
            boresight_sample=float(spice_api.gdpool("INS-74021_BORESIGHT_SAMPLE", 0, 1)[0]),
            boresight_line=float(spice_api.gdpool("INS-74021_BORESIGHT_LINE", 0, 1)[0]),
            focal_length_mm=float(spice_api.gdpool("INS-74021_FOCAL_LENGTH", 0, 1)[0]),
            od_k=tuple(float(v) for v in spice_api.gdpool("INS-74021_OD_K", 0, 3)),
            transx=tuple(float(v) for v in spice_api.gdpool("INS-74021_TRANSX", 0, 3)),
            transy=tuple(float(v) for v in spice_api.gdpool("INS-74021_TRANSY", 0, 3)),
        )
        radii_km = np.asarray(spice_api.bodvrd("MARS", "RADII", 3)[1], dtype=np.float64)
        et0_a = float(spice_api.scs2e(-74, orbit_a.sclk_start))
        et0_b = float(spice_api.scs2e(-74, orbit_b.sclk_start))

        loader = edr_loader or (lambda sp: _verify_and_open_stereo_edr(sp, edr_dir))
        mm_a, close_a, sha_a = loader(orbit_a)
        closers.append(close_a)
        mm_b, close_b, sha_b = loader(orbit_b)
        closers.append(close_b)

        # 1. Full-overlap coarse (48 m/px) Ellipsoid vs MOLA DEM parallax collapse
        edge_trim = 16
        _, _, cal_a_blk, _, _ = multi_mod._calibrate_chunked_blocks(
            mm_a,
            dec_lut,
            flat_5056,
            spatial_summing=orbit_a.spatial_summing,
            sample_first_pixel=orbit_a.sample_first_pixel,
            active_col_start=orbit_a.active_col_start,
            active_col_end=orbit_a.active_col_end,
            block_size=coarse_block_size,
            edge_trim=edge_trim,
        )
        _, _, cal_b_blk, _, _ = multi_mod._calibrate_chunked_blocks(
            mm_b,
            dec_lut,
            flat_5056,
            spatial_summing=orbit_b.spatial_summing,
            sample_first_pixel=orbit_b.sample_first_pixel,
            active_col_start=orbit_b.active_col_start,
            active_col_end=orbit_b.active_col_end,
            block_size=coarse_block_size,
            edge_trim=edge_trim,
        )

        blk_l_a = np.arange(cal_a_blk.shape[0], dtype=np.float64) * coarse_block_size + (
            coarse_block_size - 1
        ) / 2.0
        blk_c_a = (
            orbit_a.active_col_start
            + edge_trim
            + np.arange(cal_a_blk.shape[1], dtype=np.float64) * coarse_block_size
            + (coarse_block_size - 1) / 2.0
        )
        blk_l_b = np.arange(cal_b_blk.shape[0], dtype=np.float64) * coarse_block_size + (
            coarse_block_size - 1
        ) / 2.0
        blk_c_b = (
            orbit_b.active_col_start
            + edge_trim
            + np.arange(cal_b_blk.shape[1], dtype=np.float64) * coarse_block_size
            + (coarse_block_size - 1) / 2.0
        )

        la_ea, lo_ea, la_da, lo_da, res_a = _raycast_grid(
            spice_api, opt, radii_km, radius_fn,
            et0=et0_a, line_exposure_ms=orbit_a.line_exposure_ms,
            line_coords=blk_l_a, col_coords=blk_c_a,
        )
        la_eb, lo_eb, la_db, lo_db, res_b = _raycast_grid(
            spice_api, opt, radii_km, radius_fn,
            et0=et0_b, line_exposure_ms=orbit_b.line_exposure_ms,
            line_coords=blk_l_b, col_coords=blk_c_b,
        )

        lat_lo = max(float(la_da.min()), float(la_db.min()))
        lat_hi = min(float(la_da.max()), float(la_db.max()))
        lon_lo = max(float(lo_da.min()), float(lo_db.min()))
        lon_hi = min(float(lo_da.max()), float(lo_db.max()))
        lat_c = 0.5 * (lat_lo + lat_hi)
        lon_c = 0.5 * (lon_lo + lon_hi)
        phi_c = math.radians(lat_c)
        r_loc_m = 1000.0 / math.sqrt(
            (math.cos(phi_c) / radii_km[0]) ** 2 + (math.sin(phi_c) / radii_km[2]) ** 2
        )
        m_lat = (math.pi / 180.0) * r_loc_m
        m_lon = m_lat * math.cos(phi_c)
        span_y_m = (lat_hi - lat_lo) * m_lat
        span_x_m = (lon_hi - lon_lo) * m_lon
        ny_c = max(64, int(math.ceil(span_y_m / coarse_step_m)) + 8)
        nx_c = max(64, int(math.ceil(span_x_m / coarse_step_m)) + 8)
        y_min_c = -0.5 * ny_c * coarse_step_m
        x_min_c = -0.5 * nx_c * coarse_step_m

        ge_a, me_a = _bin_to_metric_grid(
            cal_a_blk, la_ea, lo_ea,
            lat_c=lat_c, lon_c=lon_c, m_per_deg_lat=m_lat, m_per_deg_lon=m_lon,
            y_min_m=y_min_c, x_min_m=x_min_c, step_m=coarse_step_m, ny=ny_c, nx=nx_c,
        )
        ge_b, me_b = _bin_to_metric_grid(
            cal_b_blk, la_eb, lo_eb,
            lat_c=lat_c, lon_c=lon_c, m_per_deg_lat=m_lat, m_per_deg_lon=m_lon,
            y_min_m=y_min_c, x_min_m=x_min_c, step_m=coarse_step_m, ny=ny_c, nx=nx_c,
        )
        coarse_ellip = _fft_highpass_shift(
            ge_a, me_a, ge_b, me_b,
            step_m=coarse_step_m, max_shift_px=coarse_max_shift_px,
        )

        gd_a, md_a = _bin_to_metric_grid(
            cal_a_blk, la_da, lo_da,
            lat_c=lat_c, lon_c=lon_c, m_per_deg_lat=m_lat, m_per_deg_lon=m_lon,
            y_min_m=y_min_c, x_min_m=x_min_c, step_m=coarse_step_m, ny=ny_c, nx=nx_c,
        )
        gd_b, md_b = _bin_to_metric_grid(
            cal_b_blk, la_db, lo_db,
            lat_c=lat_c, lon_c=lon_c, m_per_deg_lat=m_lat, m_per_deg_lon=m_lon,
            y_min_m=y_min_c, x_min_m=x_min_c, step_m=coarse_step_m, ny=ny_c, nx=nx_c,
        )
        coarse_dem = _fft_highpass_shift(
            gd_a, md_a, gd_b, md_b,
            step_m=coarse_step_m, max_shift_px=coarse_max_shift_px,
        )

        # 2. Native-scale (8.0 m/px, 1x1 CTX pixels) across spatially distributed patches
        hw_m = 0.5 * native_patch_px * native_step_m
        patch_results: list[dict] = []
        patch_cache: list[dict] = []
        for pspec in patch_specs:
            phi_p = math.radians(pspec.lat_deg)
            r_p_km = float(radius_fn(np.array([pspec.lat_deg]), np.array([pspec.lon_deg]))[0])
            ml_p = (math.pi / 180.0) * (r_p_km * 1000.0)
            mo_p = ml_p * math.cos(phi_p)

            def _extract_patch_poses(
                mm: np.ndarray,
                flat_m: np.ndarray,
                orbit: StereoOrbitSpec,
                et0: float,
                la_blk: np.ndarray,
                lo_blk: np.ndarray,
            ) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
                ym = (la_blk - pspec.lat_deg) * ml_p
                xm = (lo_blk - pspec.lon_deg) * mo_p
                hit = (np.abs(ym) <= hw_m + 250.0) & (np.abs(xm) <= hw_m + 250.0)
                ii, jj = np.where(hit)
                if ii.size == 0:
                    raise CTXStereoAlignmentAuditError(
                        f"Patch '{pspec.name}' outside projected swath of {orbit.product_id}"
                    )
                l0 = max(0, int(ii.min()) * coarse_block_size - coarse_block_size)
                l1 = min(orbit.lines, (int(ii.max()) + 1) * coarse_block_size + coarse_block_size)
                c_base = orbit.active_col_start + edge_trim
                c0 = max(c_base, c_base + int(jj.min()) * coarse_block_size - coarse_block_size)
                c1 = min(
                    orbit.active_col_end - edge_trim,
                    c_base + (int(jj.max()) + 1) * coarse_block_size + coarse_block_size,
                )
                cal_sub = _calibrate_slice(mm, dec_lut, flat_m, l0=l0, l1=l1, c0=c0, c1=c1)
                orig, rots, rays_c = _collect_line_poses(
                    spice_api, opt,
                    et0=et0, line_exposure_ms=orbit.line_exposure_ms,
                    line_coords=np.arange(l0, l1, dtype=np.float64),
                    col_coords=np.arange(c0, c1, dtype=np.float64),
                )
                return cal_sub, orig, rots, rays_c

            cal_a, orig_a, rots_a, rays_a = _extract_patch_poses(
                mm_a, flat_a, orbit_a, et0_a, la_da, lo_da
            )
            cal_b, orig_b, rots_b, rays_b = _extract_patch_poses(
                mm_b, flat_b, orbit_b, et0_b, la_db, lo_db
            )
            _, _, la_a0, lo_a0, _ = _intersect_from_poses(
                orig_a, rots_a, rays_a, radii_km, radius_fn
            )
            _, _, la_b0, lo_b0, _ = _intersect_from_poses(
                orig_b, rots_b, rays_b, radii_km, radius_fn
            )
            g1, m1 = _bin_to_metric_grid(
                cal_a, la_a0, lo_a0,
                lat_c=pspec.lat_deg, lon_c=pspec.lon_deg,
                m_per_deg_lat=ml_p, m_per_deg_lon=mo_p,
                y_min_m=-hw_m, x_min_m=-hw_m,
                step_m=native_step_m, ny=native_patch_px, nx=native_patch_px,
            )
            g2, m2 = _bin_to_metric_grid(
                cal_b, la_b0, lo_b0,
                lat_c=pspec.lat_deg, lon_c=pspec.lon_deg,
                m_per_deg_lat=ml_p, m_per_deg_lon=mo_p,
                y_min_m=-hw_m, x_min_m=-hw_m,
                step_m=native_step_m, ny=native_patch_px, nx=native_patch_px,
            )
            pres = _fft_highpass_shift(
                g1, m1, g2, m2,
                step_m=native_step_m,
                max_shift_px=native_max_shift_px,
                hp_size=21,
                inset_px=max(8, native_max_shift_px),
            )
            pres["patch_name"] = pspec.name
            pres["center_lat_deg"] = pspec.lat_deg
            pres["center_lon_deg"] = pspec.lon_deg
            pres["mola_center_radius_km"] = round(r_p_km, 4)
            patch_results.append(pres)
            patch_cache.append({
                "spec": pspec,
                "r_p_km": r_p_km,
                "ml_p": ml_p,
                "mo_p": mo_p,
                "cal_a": cal_a,
                "orig_a": orig_a,
                "rots_a": rots_a,
                "rays_a": rays_a,
                "gb": g2,
                "mb": m2,
            })

        norths = [p["subpixel_offset_m"]["north_m"] for p in patch_results]
        easts = [p["subpixel_offset_m"]["east_m"] for p in patch_results]
        radials = [p["subpixel_offset_m"]["radial_m"] for p in patch_results]
        peaks = [p["peak_corr"] for p in patch_results]
        med_rad = float(np.median(radials))
        ellip_rad = float(coarse_ellip["subpixel_offset_m"]["radial_m"])
        collapse_pct = (
            round(100.0 * (1.0 - med_rad / ellip_rad), 2) if ellip_rad > 0.0 else 0.0
        )

        # 3. Optional strictly held-out 2-DOF rigid camera-frame pointing bundle adjustment
        control_set = set(control_patch_names)
        ctrl_indices = [
            i for i, ps in enumerate(patch_specs) if ps.name in control_set
        ]
        held_out_indices = [
            i for i, ps in enumerate(patch_specs) if ps.name not in control_set
        ]
        bundle_block: dict | None = None
        bundle_applied = False
        held_out_closed = False

        if (
            run_pointing_bundle_adjustment
            and len(ctrl_indices) >= 2
            and len(held_out_indices) >= 1
        ):
            j_rows = []
            b_rows = []
            for idx in ctrl_indices:
                pc = patch_cache[idx]
                j_rows.append(
                    _center_pointing_jacobian_2dof(
                        pc["orig_a"], pc["rots_a"], pc["rays_a"],
                        radii_km, radius_fn,
                        lat_c=pc["spec"].lat_deg, lon_c=pc["spec"].lon_deg,
                        m_per_deg_lat=pc["ml_p"], m_per_deg_lon=pc["mo_p"],
                    )
                )
                off0 = patch_results[idx]["subpixel_offset_m"]
                b_rows.append(np.array([-off0["north_m"], -off0["east_m"]], dtype=np.float64))

            sol_xy, _, _, _ = np.linalg.lstsq(
                np.vstack(j_rows), np.concatenate(b_rows), rcond=None
            )
            rx_rad, ry_rad = float(sol_xy[0]), float(sol_xy[1])
            cam_rot = _rot_xy(rx_rad, ry_rad)

            adj_patches: list[dict] = []
            for idx, pc in enumerate(patch_cache):
                _, _, la_adj, lo_adj, _ = _intersect_from_poses(
                    pc["orig_a"], pc["rots_a"], pc["rays_a"],
                    radii_km, radius_fn, cam_rot=cam_rot,
                )
                ga_adj, ma_adj = _bin_to_metric_grid(
                    pc["cal_a"], la_adj, lo_adj,
                    lat_c=pc["spec"].lat_deg, lon_c=pc["spec"].lon_deg,
                    m_per_deg_lat=pc["ml_p"], m_per_deg_lon=pc["mo_p"],
                    y_min_m=-hw_m, x_min_m=-hw_m,
                    step_m=native_step_m, ny=native_patch_px, nx=native_patch_px,
                )
                ares = _fft_highpass_shift(
                    ga_adj, ma_adj, pc["gb"], pc["mb"],
                    step_m=native_step_m,
                    max_shift_px=native_max_shift_px,
                    hp_size=21,
                    inset_px=max(8, native_max_shift_px),
                )
                ares["patch_name"] = pc["spec"].name
                ares["role"] = "control" if idx in ctrl_indices else "held_out"
                adj_patches.append(ares)

            ho_list = [p for p in adj_patches if p["role"] == "held_out"]
            ho_n = [p["subpixel_offset_m"]["north_m"] for p in ho_list]
            ho_e = [p["subpixel_offset_m"]["east_m"] for p in ho_list]
            ho_r = [p["subpixel_offset_m"]["radial_m"] for p in ho_list]
            ho_pk = [p["peak_corr"] for p in ho_list]
            ho_zr = [p["zero_shift_corr"] for p in ho_list]
            ho_med = float(np.median(ho_r))
            ho_max = float(max(ho_r))
            held_out_closed = bool(ho_max < SUBPIXEL_CLOSURE_THRESHOLD_M)
            bundle_applied = True
            bundle_block = {
                "model": "rigid_2dof_camera_frame_pitch_roll",
                "adjusted_orbit": orbit_a.product_id,
                "reference_orbit": orbit_b.product_id,
                "control_patches": [patch_specs[i].name for i in ctrl_indices],
                "held_out_patches": [patch_specs[i].name for i in held_out_indices],
                "solved_attitude_arcsec": {
                    "rx_pitch_arcsec": round(rx_rad * ARCSEC_PER_RAD, 3),
                    "ry_roll_arcsec": round(ry_rad * ARCSEC_PER_RAD, 3),
                },
                "patches": adj_patches,
                "held_out_summary": {
                    "patch_count": len(ho_list),
                    "mean_north_m": round(float(np.mean(ho_n)), 2),
                    "std_north_m": round(float(np.std(ho_n)), 2),
                    "mean_east_m": round(float(np.mean(ho_e)), 2),
                    "std_east_m": round(float(np.std(ho_e)), 2),
                    "radial_min_m": round(float(min(ho_r)), 2),
                    "radial_median_m": round(ho_med, 2),
                    "radial_max_m": round(ho_max, 2),
                    "radial_median_native_ctx_px": round(ho_med / NATIVE_CTX_SCALE_M, 2),
                    "radial_max_native_ctx_px": round(ho_max / NATIVE_CTX_SCALE_M, 2),
                    "zero_shift_corr_median": round(float(np.median(ho_zr)), 4),
                    "peak_corr_median": round(float(np.median(ho_pk)), 4),
                    "unadjusted_to_adjusted_reduction_pct": (
                        round(100.0 * (1.0 - ho_med / med_rad), 2) if med_rad > 0.0 else 0.0
                    ),
                    "total_ellipsoid_to_adjusted_reduction_pct": (
                        round(100.0 * (1.0 - ho_med / ellip_rad), 2) if ellip_rad > 0.0 else 0.0
                    ),
                },
                "held_out_subpixel_closed": held_out_closed,
            }

        return {
            "audit_kind": "mro_spice_ctx_stereo_alignment_audit",
            "mola_tile": mola_tile,
            "orbit_a": {
                "product_id": orbit_a.product_id,
                "orbit_number": orbit_a.orbit_number,
                "emission_angle_deg": orbit_a.emission_angle_deg,
                "incidence_angle_deg": orbit_a.incidence_angle_deg,
                "sha256": sha_a,
                "dem_bisection_max_residual_m": float(f"{res_a:.2e}"),
            },
            "orbit_b": {
                "product_id": orbit_b.product_id,
                "orbit_number": orbit_b.orbit_number,
                "emission_angle_deg": orbit_b.emission_angle_deg,
                "incidence_angle_deg": orbit_b.incidence_angle_deg,
                "sha256": sha_b,
                "dem_bisection_max_residual_m": float(f"{res_b:.2e}"),
            },
            "coarse_full_overlap_48m": {
                "spice_ellipsoid": coarse_ellip,
                "spice_mola_dem": coarse_dem,
            },
            "native_scale_patches": patch_results,
            "native_scale_summary": {
                "patch_count": len(patch_results),
                "grid_posting_m": round(float(native_step_m), 2),
                "mean_north_m": round(float(np.mean(norths)), 2),
                "std_north_m": round(float(np.std(norths)), 2),
                "mean_east_m": round(float(np.mean(easts)), 2),
                "std_east_m": round(float(np.std(easts)), 2),
                "radial_min_m": round(float(min(radials)), 2),
                "radial_median_m": round(med_rad, 2),
                "radial_max_m": round(float(max(radials)), 2),
                "radial_median_native_ctx_px": round(med_rad / NATIVE_CTX_SCALE_M, 2),
                "peak_corr_median": round(float(np.median(peaks)), 4),
                "ellipsoid_to_dem_parallax_reduction_pct": collapse_pct,
            },
            "pointing_bundle_adjustment": bundle_block,
            "stereo_parallax_collapse_observed": bool(
                ellip_rad > 200.0 and med_rad < 100.0 and float(np.median(peaks)) >= 0.40
            ),
            "native_scale_cross_orbit_subpixel_closed": bool(
                med_rad < SUBPIXEL_CLOSURE_THRESHOLD_M
            ),
            "bundle_adjustment_applied": bundle_applied,
            "bundle_adjusted_held_out_subpixel_closed": held_out_closed,
            "ctx_mola_alignment_verified": False,
            "scientific_processing_approved": False,
        }
    finally:
        for fn in reversed(closers):
            fn()
        for kp in reversed(loaded_kernels):
            spice_api.unload(kp)


def write_stereo_alignment_audit(
    output_path: Path = DEFAULT_OUTPUT_PATH,
    **kwargs,
) -> Path:
    """Run native-scale cross-orbit CTX stereo alignment audit and save JSON."""
    payload = audit_ctx_stereo_alignment(**kwargs)
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print(json.dumps(audit_ctx_stereo_alignment(), indent=2))


if __name__ == "__main__":  # pragma: no cover
    main()