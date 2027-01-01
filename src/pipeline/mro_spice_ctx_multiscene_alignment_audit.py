"""Multi-scene MRO CTX SPICE/DEM-projected and ctxcal.txt-calibrated alignment audit.

Generalizes the single-scene T01_000883 alignment audit to multiple verified
MROX_0005 observations inside local 8-kernel SPICE CK and MOLA MEG128 coverage
using smooth spacecraft/ray interpolation paired with direct vectorized
ray-to-DEM intersection.

Does not certify native 5.6 m CTX pixel registration, historical radiometric
accuracy, USGS ISIS parity, or scientific processing approval.
"""

from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_spice_ctx_optics as optics_mod
from src.pipeline import mro_spice_ctx_rays as rays_mod
from src.pipeline import mro_spice_ctx_warped_alignment_audit as warped_mod


MRO_SC_ID = -74
BLOCK_SIZE = 16
EDGE_TRIM_PX = 16
MAX_SHIFT_PX = 8
MAX_RAYCAST_INTERP_ERROR_M = 10.0
MAX_RADIAL_RESIDUAL_M = 1e-3
MOLA_TILE_LINES = 5632
MOLA_TILE_SAMPLES = 11520
MOLA_TILE_BYTES = MOLA_TILE_LINES * MOLA_TILE_SAMPLES * 2
MOLA_NORTH_LAT_DEG = 44.0
MOLA_PPD = 128.0
MOLA_RADIUS_OFFSET_M = 3396000.0
DEFAULT_OUTPUT_PATH = edr_mod.CTX_ODE_ROOT / "ctx_multiscene_alignment_audit.json"

CTXDEC_SHA256 = "11f64082ff7c16104497ec31325e2dc2e0e7d38cc3121b8d67cbf2bf81c11882"
CTXFLAT_SHA256 = "536a358ff885c89bf0576c15b1df1abb298afb666ddd31184fda82f800ae0877"
DARK_EVEN_COLS = np.array([0, 2, 4, 6, 8, 10, 12], dtype=np.int64)
DARK_ODD_COLS = np.array([1, 3, 5, 7, 9, 11, 13, 15], dtype=np.int64)


class CTXMultiSceneAlignmentAuditError(RuntimeError):
    """Invalid multi-scene SPICE/DEM alignment inputs, checksums, or raycasts."""


@dataclass(frozen=True)
class CTXSceneSpec:
    """Verified metadata specification for a SPATIAL_SUMMING=1 MROX_0005 EDR."""

    product_id: str
    edr_filename: str
    expected_bytes: int
    expected_sha256: str
    expected_checksum_hex: str
    lines: int
    samples: int
    sclk_start: str
    line_exposure_ms: float
    lattice_rows: int
    lattice_cols: int
    held_out_points: tuple[tuple[int, int], ...]
    rationale_desc: str
    archived_emission_deg: float
    archived_incidence_deg: float


DEFAULT_SCENE_SPECS: tuple[CTXSceneSpec, ...] = (
    CTXSceneSpec(
        product_id="T01_000883_2006_XI_20N281W",
        edr_filename="T01_000883_2006_XI_20N281W.IMG",
        expected_bytes=36_246_464,
        expected_sha256=(
            "8cee74ccb8be88e1ca330aa75ba0031b85b016b2740aabe8d10dbb35ad48b017"
        ),
        expected_checksum_hex="0x9FD7A4D6",
        lines=7168,
        samples=5056,
        sclk_start="0844414359:228",
        line_exposure_ms=1.877,
        lattice_rows=13,
        lattice_cols=9,
        held_out_points=(
            (1493, 937),
            (2688, 2187),
            (4480, 3437),
            (5674, 4062),
        ),
        rationale_desc="Terrain south of Nili Fossae",
        archived_emission_deg=8.32,
        archived_incidence_deg=46.65,
    ),
    CTXSceneSpec(
        product_id="T01_000885_1910_XI_11N335W",
        edr_filename="T01_000885_1910_XI_11N335W.IMG",
        expected_bytes=108_729_280,
        expected_sha256=(
            "db2188a719ae6d10a69c214549b556ebd7965cf7af742bc40f5b550c800cbefa"
        ),
        expected_checksum_hex="0x97939502",
        lines=21504,
        samples=5056,
        sclk_start="0844427619:226",
        line_exposure_ms=1.877,
        lattice_rows=25,
        lattice_cols=9,
        held_out_points=(
            (1344, 937),
            (4928, 2187),
            (8512, 3437),
            (12096, 1562),
            (15680, 2812),
            (19264, 4062),
        ),
        rationale_desc="Henry Crater rim",
        archived_emission_deg=15.95,
        archived_incidence_deg=49.24,
    ),
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _strip_pds3_text_header(path: Path) -> list[str]:
    lines = path.read_text(encoding="ascii").splitlines()
    for i, ln in enumerate(lines):
        if ln.strip() == "END":
            return [x for x in lines[i + 1 :] if x.strip()]
    raise CTXMultiSceneAlignmentAuditError(f"Missing PDS3 END marker in {path}")


def _load_verified_calibration_tables(
    calib_dir: Path,
    *,
    verify_digests: bool = True,
) -> tuple[np.ndarray, np.ndarray]:
    """Load and validate ctxdec.txt (256 LUT) and ctxflat.txt (5056 divisors)."""
    dec_path = calib_dir / "ctxdec.txt"
    flat_path = calib_dir / "ctxflat.txt"
    if not dec_path.is_file() or not flat_path.is_file():
        raise CTXMultiSceneAlignmentAuditError(
            f"Missing calibration tables in {calib_dir}"
        )
    if verify_digests:
        if _sha256_file(dec_path) != CTXDEC_SHA256:
            raise CTXMultiSceneAlignmentAuditError("ctxdec.txt SHA-256 mismatch")
        if _sha256_file(flat_path) != CTXFLAT_SHA256:
            raise CTXMultiSceneAlignmentAuditError("ctxflat.txt SHA-256 mismatch")

    dec_lut = np.array(
        [int(x.strip()) for x in _strip_pds3_text_header(dec_path)],
        dtype=np.float64,
    )
    if dec_lut.shape != (256,):
        raise CTXMultiSceneAlignmentAuditError(
            f"Expected 256 ctxdec entries, got {dec_lut.shape}"
        )
    flat_lines = _strip_pds3_text_header(flat_path)
    if len(flat_lines) < 5056:
        raise CTXMultiSceneAlignmentAuditError(
            f"Expected >=5056 ctxflat entries, got {len(flat_lines)}"
        )
    flat_5056 = np.array(
        [float(ln.split()[1]) for ln in flat_lines[:5056]],
        dtype=np.float64,
    )
    if not np.all(flat_5056[39:5038] > 0.0):
        raise CTXMultiSceneAlignmentAuditError(
            "Non-positive flat-field divisor inside active [39:5038) window"
        )
    return dec_lut, flat_5056


def _verify_and_open_edr(
    edr_dir: Path,
    spec: CTXSceneSpec,
) -> tuple[np.ndarray, dict]:
    """Verify EDR size, SHA-256, and uint32 PDS3 CHECKSUM, returning memmap."""
    path = edr_dir / spec.edr_filename
    if not path.is_file():
        raise CTXMultiSceneAlignmentAuditError(f"Missing EDR file: {path}")
    size = path.stat().st_size
    if size != spec.expected_bytes:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} size mismatch: {size} != {spec.expected_bytes}"
        )
    expected_layout = (spec.lines + 1) * spec.samples
    if size != expected_layout:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} byte size {size} != (lines+1)*samples ({expected_layout})"
        )

    sha = _sha256_file(path)
    if sha != spec.expected_sha256:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} SHA-256 mismatch: {sha}"
        )

    raw_u8 = np.memmap(
        path,
        dtype=np.uint8,
        mode="r",
        offset=spec.samples,
        shape=(spec.lines, spec.samples),
    )
    # Streaming uint32 byte sum over chunks to keep peak memory small
    chk_acc = np.uint64(0)
    for r0 in range(0, spec.lines, 1024):
        chk_acc += np.asarray(raw_u8[r0 : r0 + 1024], dtype=np.uint8).sum(
            dtype=np.uint64
        )
    computed_hex = f"0x{int(chk_acc & np.uint64(0xFFFFFFFF)):08X}"
    if computed_hex.upper() != spec.expected_checksum_hex.upper():
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} PDS3 CHECKSUM mismatch: "
            f"{computed_hex} != {spec.expected_checksum_hex}"
        )
    return raw_u8, {
        "edr_filename": spec.edr_filename,
        "bytes": size,
        "sha256": sha,
        "pds3_checksum_hex": computed_hex,
        "checksum_verified": True,
    }


def _calibrate_chunked_blocks(
    raw_u8: np.ndarray,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
    *,
    block_size: int = BLOCK_SIZE,
    edge_trim: int = EDGE_TRIM_PX,
    chunk_blocks: int = 64,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict]:
    """Stream ctxcal.txt radiometry into anti-aliased block arrays + profiles."""
    if raw_u8.ndim != 2 or raw_u8.shape[1] != 5056:
        raise CTXMultiSceneAlignmentAuditError(
            f"Expected (lines, 5056) EDR array, got {raw_u8.shape}"
        )
    lines = int(raw_u8.shape[0])
    if lines < block_size or lines % block_size != 0:
        raise CTXMultiSceneAlignmentAuditError(
            f"Line count {lines} must be a positive multiple of {block_size}"
        )

    s_start = 38 + edge_trim
    n_s_blk = (5000 - 2 * edge_trim) // block_size
    s_end = s_start + n_s_blk * block_size
    n_l_blk = lines // block_size

    raw_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)
    dark_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)
    cal_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)

    flat_slice = flat_5056[s_start:s_end]
    flat_4998 = flat_5056[39:5037]
    prof_raw = np.zeros(4998, dtype=np.float64)
    prof_dark = np.zeros(4998, dtype=np.float64)
    prof_cal = np.zeros(4998, dtype=np.float64)

    for b0 in range(0, n_l_blk, chunk_blocks):
        b1 = min(n_l_blk, b0 + chunk_blocks)
        chunk_u8 = np.asarray(
            raw_u8[b0 * block_size : b1 * block_size, :], dtype=np.uint8
        )
        dec = dec_lut[chunk_u8]
        even_d = dec[:, DARK_EVEN_COLS].mean(axis=1, keepdims=True)
        odd_d = dec[:, DARK_ODD_COLS].mean(axis=1, keepdims=True)
        dark_sub = dec.copy()
        dark_sub[:, 0::2] -= even_d
        dark_sub[:, 1::2] -= odd_d

        prof_raw += chunk_u8[:, 39:5037].sum(axis=0, dtype=np.float64)
        prof_dark += dark_sub[:, 39:5037].sum(axis=0, dtype=np.float64)
        prof_cal += (dark_sub[:, 39:5037] / flat_4998).sum(
            axis=0, dtype=np.float64
        )

        nb = b1 - b0
        r_sub = chunk_u8[:, s_start:s_end].astype(np.float64)
        d_sub = dark_sub[:, s_start:s_end]
        c_sub = d_sub / flat_slice
        raw_blk[b0:b1] = r_sub.reshape(nb, block_size, n_s_blk, block_size).mean(
            axis=(1, 3)
        )
        dark_blk[b0:b1] = d_sub.reshape(nb, block_size, n_s_blk, block_size).mean(
            axis=(1, 3)
        )
        cal_blk[b0:b1] = c_sub.reshape(nb, block_size, n_s_blk, block_size).mean(
            axis=(1, 3)
        )

    prof_raw /= lines
    prof_dark /= lines
    prof_cal /= lines
    third = 4998 // 3

    def _summarize(p: np.ndarray) -> dict:
        return {
            "left_third_mean": round(float(p[:third].mean()), 4),
            "center_third_mean": round(float(p[third : 2 * third].mean()), 4),
            "right_third_mean": round(float(p[2 * third :].mean()), 4),
            "left_edge_mean": round(float(p[:32].mean()), 4),
            "right_edge_mean": round(float(p[-32:].mean()), 4),
        }

    profiles = {
        "raw_sqroot": _summarize(prof_raw),
        "decomp_dark_sub": _summarize(prof_dark),
        "cal_full_flat": _summarize(prof_cal),
    }
    return raw_blk, dark_blk, cal_blk, profiles


def _make_meg128_radius_fn(
    mola_img_path: Path,
) -> tuple[Callable[[np.ndarray, np.ndarray], np.ndarray], Callable[[], None]]:
    """Open verified MEGR44N000HB tile and return vectorized bilinear lookup."""
    if not mola_img_path.is_file():
        raise CTXMultiSceneAlignmentAuditError(
            f"Missing MOLA MEG128 file: {mola_img_path}"
        )
    if mola_img_path.stat().st_size != MOLA_TILE_BYTES:
        raise CTXMultiSceneAlignmentAuditError(
            f"Unexpected MOLA MEG128 size: {mola_img_path.stat().st_size}"
        )
    mola_raw = np.memmap(
        mola_img_path,
        dtype=">i2",
        mode="r",
        shape=(MOLA_TILE_LINES, MOLA_TILE_SAMPLES),
    )

    def radius_km_vec(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
        lat_a = np.asarray(lat_deg, dtype=np.float64)
        lon_a = np.asarray(lon_deg, dtype=np.float64) % 360.0
        r = (MOLA_NORTH_LAT_DEG - lat_a) * MOLA_PPD - 0.5
        c = lon_a * MOLA_PPD - 0.5
        r0 = np.floor(r).astype(np.int64)
        c0 = np.floor(c).astype(np.int64)
        if (
            np.any(r0 < 0)
            or np.any(r0 + 1 >= MOLA_TILE_LINES)
            or np.any(c0 < 0)
            or np.any(c0 + 1 >= MOLA_TILE_SAMPLES)
        ):
            raise CTXMultiSceneAlignmentAuditError(
                "Ray query fell outside MEGR44N000HB bounds"
            )
        dr = r - r0
        dc = c - c0
        v00 = mola_raw[r0, c0].astype(np.float64)
        v01 = mola_raw[r0, c0 + 1].astype(np.float64)
        v10 = mola_raw[r0 + 1, c0].astype(np.float64)
        v11 = mola_raw[r0 + 1, c0 + 1].astype(np.float64)
        dn = (
            v00 * (1.0 - dr) * (1.0 - dc)
            + v01 * (1.0 - dr) * dc
            + v10 * dr * (1.0 - dc)
            + v11 * dr * dc
        )
        return (MOLA_RADIUS_OFFSET_M + dn) / 1000.0

    def close_fn() -> None:
        mmap_obj = getattr(mola_raw, "_mmap", None)
        if mmap_obj is not None:
            mmap_obj.close()

    return radius_km_vec, close_fn


def _intersect_ellipsoid_vectorized(
    origin_km: np.ndarray,
    ray_u: np.ndarray,
    radii_km: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact analytic first-crossing ray intersection with Mars ellipsoid."""
    inv_r2 = 1.0 / (np.asarray(radii_km, dtype=np.float64) ** 2)
    a = np.sum((ray_u * ray_u) * inv_r2, axis=-1)
    b = 2.0 * np.sum((origin_km * ray_u) * inv_r2, axis=-1)
    c = np.sum((origin_km * origin_km) * inv_r2, axis=-1) - 1.0
    disc = b * b - 4.0 * a * c
    if np.any(disc < 0.0):
        raise CTXMultiSceneAlignmentAuditError(
            "Ray missed reference triaxial Mars ellipsoid"
        )
    s_hit = (-b - np.sqrt(disc)) / (2.0 * a)
    if np.any(s_hit <= 0.0):
        raise CTXMultiSceneAlignmentAuditError(
            "Non-positive ellipsoid intersection distance"
        )
    p = origin_km + s_hit[..., None] * ray_u
    rmag = np.linalg.norm(p, axis=-1)
    lat = np.degrees(np.arcsin(np.clip(p[..., 2] / rmag, -1.0, 1.0)))
    lon = np.degrees(np.arctan2(p[..., 1], p[..., 0])) % 360.0
    return lat, lon, s_hit


def _intersect_dem_vectorized(
    origin_km: np.ndarray,
    ray_u: np.ndarray,
    s_ellip_km: np.ndarray,
    radius_km_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    *,
    bracket_half_km: float = 15.0,
    bracket_steps: int = 31,
    bisection_iters: int = 34,
) -> tuple[np.ndarray, np.ndarray, float]:
    """Vectorized first-crossing bisection of camera rays against DEM radius."""
    s_grid = np.linspace(-bracket_half_km, bracket_half_km, bracket_steps)
    lo = np.empty_like(s_ellip_km, dtype=np.float64)
    hi = np.empty_like(s_ellip_km, dtype=np.float64)
    found = np.zeros(s_ellip_km.shape, dtype=bool)

    def _eval_f(
        s_arr: np.ndarray,
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        p = origin_km + s_arr[..., None] * ray_u
        rmag = np.linalg.norm(p, axis=-1)
        lat = np.degrees(np.arcsin(np.clip(p[..., 2] / rmag, -1.0, 1.0)))
        lon = np.degrees(np.arctan2(p[..., 1], p[..., 0])) % 360.0
        return rmag - radius_km_fn(lat, lon), lat, lon

    prev_s = s_ellip_km + s_grid[0]
    prev_f, _, _ = _eval_f(prev_s)
    for ds in s_grid[1:]:
        cur_s = s_ellip_km + ds
        cur_f, _, _ = _eval_f(cur_s)
        hit = (~found) & (prev_f >= 0.0) & (cur_f <= 0.0)
        lo = np.where(hit, prev_s, lo)
        hi = np.where(hit, cur_s, hi)
        found |= hit
        prev_s, prev_f = cur_s, cur_f

    if not np.all(found):
        raise CTXMultiSceneAlignmentAuditError(
            "One or more rays failed to bracket MOLA DEM crossing"
        )

    f_lo, _, _ = _eval_f(lo)
    for _ in range(bisection_iters):
        mid = 0.5 * (lo + hi)
        f_mid, _, _ = _eval_f(mid)
        same_sign = (f_lo >= 0.0) == (f_mid >= 0.0)
        lo = np.where(same_sign, mid, lo)
        f_lo = np.where(same_sign, f_mid, f_lo)
        hi = np.where(same_sign, hi, mid)

    s_hit = 0.5 * (lo + hi)
    f_res, lat_hit, lon_hit = _eval_f(s_hit)
    max_res_m = float(np.max(np.abs(f_res)) * 1000.0)
    if max_res_m > MAX_RADIAL_RESIDUAL_M:
        raise CTXMultiSceneAlignmentAuditError(
            f"DEM bisection radial residual exceeded limit: {max_res_m} m"
        )
    return lat_hit, lon_hit, max_res_m


def _compute_lambertian_patch(
    lats_1d: np.ndarray,
    lons_1d: np.ndarray,
    sun_u: np.ndarray,
    radius_km_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute planetary-radius patch, physical IAU_MARS Lambertian, and slope."""
    lat_grid, lon_grid = np.meshgrid(lats_1d, lons_1d, indexing="ij")
    h_deg = 1.0 / MOLA_PPD
    h_rad = math.radians(h_deg)
    r_c = radius_km_fn(lat_grid, lon_grid)
    dr_dphi = (
        radius_km_fn(lat_grid + h_deg, lon_grid)
        - radius_km_fn(lat_grid - h_deg, lon_grid)
    ) / (2.0 * h_rad)
    dr_dlam = (
        radius_km_fn(lat_grid, lon_grid + h_deg)
        - radius_km_fn(lat_grid, lon_grid - h_deg)
    ) / (2.0 * h_rad)

    phi = np.radians(lat_grid)
    lam = np.radians(lon_grid)
    e_r = np.stack(
        [np.cos(phi) * np.cos(lam), np.cos(phi) * np.sin(lam), np.sin(phi)],
        axis=-1,
    )
    e_phi = np.stack(
        [-np.sin(phi) * np.cos(lam), -np.sin(phi) * np.sin(lam), np.cos(phi)],
        axis=-1,
    )
    e_lam = np.stack(
        [-np.sin(lam), np.cos(lam), np.zeros_like(lam)],
        axis=-1,
    )
    n_vec = (
        e_r
        - (dr_dphi / r_c)[..., None] * e_phi
        - (dr_dlam / (r_c * np.cos(phi)))[..., None] * e_lam
    )
    n_vec /= np.linalg.norm(n_vec, axis=-1, keepdims=True)
    lambert = np.clip(np.sum(n_vec * sun_u[None, None, :], axis=-1), 0.0, None)
    slopes_deg = np.degrees(
        np.arccos(np.clip(np.sum(n_vec * e_r, axis=-1), -1.0, 1.0))
    )
    return r_c, lambert, slopes_deg


def _orientation_checks(
    ctx_cal: np.ndarray,
    mask: np.ndarray,
    lambert: np.ndarray,
) -> list[dict]:
    """Run 5 orientation sanity checks against Lambertian shading."""
    n_rows, n_cols = lambert.shape
    cases = (
        ("unrotated", ctx_cal, mask),
        ("flip_y", ctx_cal[::-1, :], mask[::-1, :]),
        ("flip_x", ctx_cal[:, ::-1], mask[:, ::-1]),
        ("rot90_ccw", np.rot90(ctx_cal, 1), np.rot90(mask, 1)),
        ("rot90_cw", np.rot90(ctx_cal, -1), np.rot90(mask, -1)),
    )
    out = []
    for name, arr, msk in cases:
        if arr.shape != (n_rows, n_cols):
            r_idx = np.linspace(0, arr.shape[0] - 1, n_rows).round().astype(int)
            c_idx = np.linspace(0, arr.shape[1] - 1, n_cols).round().astype(int)
            arr = arr[np.ix_(r_idx, c_idx)]
            msk = msk[np.ix_(r_idx, c_idx)]
        surf = warped_mod._masked_shift_surface(
            arr, msk, lambert, max_shift=MAX_SHIFT_PX
        )
        bs = surf["best_shift"]
        out.append(
            {
                "orientation": name,
                "zero_shift_corr": surf["zero_shift_corr"],
                "best_corr": bs["corr"],
                "best_dy": bs["dy"],
                "best_dx": bs["dx"],
            }
        )
    return out


def _evaluate_single_scene(
    spec: CTXSceneSpec,
    *,
    spice_api,
    ray_model: rays_mod.CTXCameraRayModel,
    radii_km: np.ndarray,
    radius_km_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
    edr_dir: Path,
    edr_loader: Callable[[CTXSceneSpec], tuple[np.ndarray, dict]] | None = None,
) -> dict:
    """Evaluate SPICE/DEM raycast alignment and ctxcal.txt radiometry for one scene."""
    raw_u8, edr_meta = (
        edr_loader(spec)
        if edr_loader is not None
        else _verify_and_open_edr(edr_dir, spec)
    )
    try:
        raw_blk, dark_blk, cal_blk, profiles = _calibrate_chunked_blocks(
            raw_u8, dec_lut, flat_5056
        )
    finally:
        mmap_obj = getattr(raw_u8, "_mmap", None)
        if mmap_obj is not None:
            mmap_obj.close()

    et0 = float(spice_api.scs2e(MRO_SC_ID, spec.sclk_start))
    line_exp_s = spec.line_exposure_ms * 1e-3

    def _eval_spice_ray(line_idx: int, sci_idx: int) -> tuple[np.ndarray, np.ndarray, float]:
        et = et0 + (line_idx + 0.5) * line_exp_s
        ray_ctx = np.asarray(
            ray_model.ray_vector_for_science_index(int(sci_idx)),
            dtype=np.float64,
        )
        sp_e, _trgepc, srfvec_e = spice_api.sincpt(
            "Ellipsoid",
            "MARS",
            et,
            "IAU_MARS",
            "NONE",
            "MRO",
            "MRO_CTX",
            ray_ctx,
        )
        sp_e_a = np.asarray(sp_e, dtype=np.float64)
        srf_a = np.asarray(srfvec_e, dtype=np.float64)
        origin = sp_e_a - srf_a
        s_e = float(np.linalg.norm(srf_a))
        return origin, srf_a / s_e, s_e

    lat_lines = np.linspace(0, spec.lines - 1, spec.lattice_rows).round().astype(int)
    lat_samps = np.linspace(0, 4999, spec.lattice_cols).round().astype(int)
    origins_1d = np.empty((spec.lattice_rows, 3), dtype=np.float64)
    rays_2d = np.empty((spec.lattice_rows, spec.lattice_cols, 3), dtype=np.float64)
    se_2d = np.empty((spec.lattice_rows, spec.lattice_cols), dtype=np.float64)

    for i, li in enumerate(lat_lines):
        for j, si in enumerate(lat_samps):
            o, ru, se = _eval_spice_ray(int(li), int(si))
            if j == 0:
                origins_1d[i] = o
            rays_2d[i, j] = ru
            se_2d[i, j] = se

    cs_orig = [CubicSpline(lat_lines, origins_1d[:, k]) for k in range(3)]
    sp_ray = [
        RectBivariateSpline(lat_lines, lat_samps, rays_2d[:, :, k], kx=3, ky=3)
        for k in range(3)
    ]

    # Held-out mid-cell validation: interpolated (origin, ray_u) + DEM vs exact SPICE ray + DEM
    held_out_errs: list[float] = []
    for li, si in spec.held_out_points:
        o_ex, ru_ex, se_ex = _eval_spice_ray(li, si)
        lat_ex, lon_ex, _ = _intersect_dem_vectorized(
            o_ex[None, :],
            ru_ex[None, :],
            np.array([se_ex], dtype=np.float64),
            radius_km_fn,
        )
        o_int = np.array([float(cs_orig[k](li)) for k in range(3)], dtype=np.float64)[None, :]
        ru_int = np.array(
            [float(sp_ray[k](li, si)[0, 0]) for k in range(3)], dtype=np.float64
        )
        ru_int = (ru_int / np.linalg.norm(ru_int))[None, :]
        _, _, se_int = _intersect_ellipsoid_vectorized(o_int, ru_int, radii_km)
        lat_int, lon_int, _ = _intersect_dem_vectorized(
            o_int, ru_int, se_int, radius_km_fn
        )
        err_m = dem_mod._spherical_distance_m(
            float(lat_ex[0]),
            float(lon_ex[0]),
            float(lat_int[0]),
            float(lon_int[0]),
            float(radii_km[0]),
        )
        held_out_errs.append(err_m)

    max_interp_err_m = float(max(held_out_errs))
    mean_interp_err_m = float(np.mean(held_out_errs))
    if max_interp_err_m > MAX_RAYCAST_INTERP_ERROR_M:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} held-out raycast interpolation error "
            f"{max_interp_err_m:.2f} m > {MAX_RAYCAST_INTERP_ERROR_M} m"
        )

    # Project all 16x16 anti-aliased sub-blocks via exact ellipsoid & direct MOLA DEM raycast
    n_l_blk, n_s_blk = cal_blk.shape
    blk_lines = np.arange(n_l_blk, dtype=np.float64) * BLOCK_SIZE + (BLOCK_SIZE - 1) / 2.0
    blk_samps = (
        EDGE_TRIM_PX
        + np.arange(n_s_blk, dtype=np.float64) * BLOCK_SIZE
        + (BLOCK_SIZE - 1) / 2.0
    )
    orig_blk = np.stack([cs_orig[k](blk_lines) for k in range(3)], axis=-1)[:, None, :]
    ray_blk = np.stack([sp_ray[k](blk_lines, blk_samps) for k in range(3)], axis=-1)
    ray_blk /= np.linalg.norm(ray_blk, axis=-1, keepdims=True)

    lat_e_blk, lon_e_blk, se_blk = _intersect_ellipsoid_vectorized(
        orig_blk, ray_blk, radii_km
    )
    lat_d_blk, lon_d_blk, max_rad_res_m = _intersect_dem_vectorized(
        orig_blk, ray_blk, se_blk, radius_km_fn
    )

    # Quantify terrain parallax across all projected sub-blocks
    dlat_rad = np.radians(lat_d_blk - lat_e_blk)
    dlon_rad = np.radians(lon_d_blk - lon_e_blk) * np.cos(
        np.radians(0.5 * (lat_d_blk + lat_e_blk))
    )
    parallax_m = np.hypot(dlat_rad, dlon_rad) * float(radii_km[0]) * 1000.0

    # Local MOLA MEG128 grid covering the swath with 1-pixel margin
    pad_deg = 1.0 / MOLA_PPD
    south_lat = float(min(lat_d_blk.min(), lat_e_blk.min())) - pad_deg
    north_lat = float(max(lat_d_blk.max(), lat_e_blk.max())) + pad_deg
    west_lon = float(min(lon_d_blk.min(), lon_e_blk.min())) - pad_deg
    east_lon = float(max(lon_d_blk.max(), lon_e_blk.max())) + pad_deg

    r_n = int(round((MOLA_NORTH_LAT_DEG - north_lat) * MOLA_PPD))
    r_s = int(round((MOLA_NORTH_LAT_DEG - south_lat) * MOLA_PPD))
    c_w = int(round(west_lon * MOLA_PPD))
    c_e = int(round(east_lon * MOLA_PPD))
    n_rows = r_s - r_n + 1
    n_cols = c_e - c_w + 1
    lats_1d = np.array(
        [MOLA_NORTH_LAT_DEG - (r_s - i + 0.5) / MOLA_PPD for i in range(n_rows)],
        dtype=np.float64,
    )
    lons_1d = np.array(
        [(c_w + j + 0.5) / MOLA_PPD for j in range(n_cols)],
        dtype=np.float64,
    )

    et_center = et0 + (0.5 * spec.lines) * line_exp_s
    sun_pos, _ = spice_api.spkpos("SUN", et_center, "IAU_MARS", "LT+S", "MARS")
    sun_u = np.asarray(sun_pos, dtype=np.float64)
    sun_u /= np.linalg.norm(sun_u)

    patch_km, lambert, slopes_deg = _compute_lambertian_patch(
        lats_1d, lons_1d, sun_u, radius_km_fn
    )

    ctx_dem_raw, m_dem = warped_mod._forward_bin_to_grid(
        raw_blk, lat_d_blk, lon_d_blk, lats_1d, lons_1d
    )
    ctx_dem_dark, _ = warped_mod._forward_bin_to_grid(
        dark_blk, lat_d_blk, lon_d_blk, lats_1d, lons_1d
    )
    ctx_dem_cal, _ = warped_mod._forward_bin_to_grid(
        cal_blk, lat_d_blk, lon_d_blk, lats_1d, lons_1d
    )
    ctx_ell_cal, m_ell = warped_mod._forward_bin_to_grid(
        cal_blk, lat_e_blk, lon_e_blk, lats_1d, lons_1d
    )

    lat_u = np.linspace(lats_1d[0], lats_1d[-1], n_l_blk)[:, None]
    lon_u = np.linspace(lons_1d[0], lons_1d[-1], n_s_blk)[None, :]
    ctx_unw_raw, m_unw = warped_mod._forward_bin_to_grid(
        raw_blk,
        np.broadcast_to(lat_u, raw_blk.shape),
        np.broadcast_to(lon_u, raw_blk.shape),
        lats_1d,
        lons_1d,
    )

    all_true = np.ones((n_rows, n_cols), dtype=bool)
    lam_hp, _ = warped_mod._masked_highpass(lambert, all_true)
    cal_dem_hp, m_dem_hp = warped_mod._masked_highpass(ctx_dem_cal, m_dem)
    cal_ell_hp, m_ell_hp = warped_mod._masked_highpass(ctx_ell_cal, m_ell)

    lam_grad, _ = warped_mod._grad_mag_masked(lambert, all_true)
    raw_dem_grad, m_dem_g = warped_mod._grad_mag_masked(ctx_dem_raw, m_dem)
    cal_dem_grad, _ = warped_mod._grad_mag_masked(ctx_dem_cal, m_dem)
    cal_ell_grad, m_ell_g = warped_mod._grad_mag_masked(ctx_ell_cal, m_ell)

    comparisons = {
        "unwarped_raw_vs_lambert": warped_mod._masked_shift_surface(
            ctx_unw_raw, m_unw, lambert, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_raw_vs_lambert": warped_mod._masked_shift_surface(
            ctx_dem_raw, m_dem, lambert, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_dark_vs_lambert": warped_mod._masked_shift_surface(
            ctx_dem_dark, m_dem, lambert, max_shift=MAX_SHIFT_PX
        ),
        "spice_ellipsoid_cal_vs_lambert": warped_mod._masked_shift_surface(
            ctx_ell_cal, m_ell, lambert, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_cal_vs_lambert": warped_mod._masked_shift_surface(
            ctx_dem_cal, m_dem, lambert, max_shift=MAX_SHIFT_PX
        ),
        "spice_ellipsoid_cal_hp_vs_lam_hp": warped_mod._masked_shift_surface(
            cal_ell_hp, m_ell_hp, lam_hp, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_cal_hp_vs_lam_hp": warped_mod._masked_shift_surface(
            cal_dem_hp, m_dem_hp, lam_hp, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_raw_grad_vs_lam_grad": warped_mod._masked_shift_surface(
            raw_dem_grad, m_dem_g, lam_grad, max_shift=MAX_SHIFT_PX
        ),
        "spice_ellipsoid_cal_grad_vs_lam_grad": warped_mod._masked_shift_surface(
            cal_ell_grad, m_ell_g, lam_grad, max_shift=MAX_SHIFT_PX
        ),
        "spice_dem_cal_grad_vs_lam_grad": warped_mod._masked_shift_surface(
            cal_dem_grad, m_dem_g, lam_grad, max_shift=MAX_SHIFT_PX
        ),
    }
    ori_checks = _orientation_checks(ctx_dem_cal, m_dem, lambert)
    best_ori = max(ori_checks, key=lambda o: o["best_corr"])["orientation"]

    dem_cal = comparisons["spice_dem_cal_vs_lambert"]
    ell_cal = comparisons["spice_ellipsoid_cal_vs_lambert"]
    dem_hp = comparisons["spice_dem_cal_hp_vs_lam_hp"]
    dem_grad = comparisons["spice_dem_cal_grad_vs_lam_grad"]

    zero_shift_all = all(
        c["best_shift"]["dy"] == 0 and c["best_shift"]["dx"] == 0
        for c in (dem_cal, dem_hp, dem_grad)
    )

    return {
        "product_id": spec.product_id,
        "rationale_desc": spec.rationale_desc,
        "dimensions": {"lines": spec.lines, "samples": spec.samples},
        "archived_angles_deg": {
            "emission": spec.archived_emission_deg,
            "incidence": spec.archived_incidence_deg,
        },
        "edr_integrity": edr_meta,
        "projection_model": {
            "method": "smooth_origin_ray_interpolation_plus_direct_vectorized_dem_raycast",
            "timing_convention": "modeled_center",
            "aberration_correction": "NONE",
            "lattice_rows": spec.lattice_rows,
            "lattice_cols": spec.lattice_cols,
            "projected_sub_blocks": int(n_l_blk * n_s_blk),
            "max_radial_residual_m": float(f"{max_rad_res_m:.3e}"),
            "held_out_validation": {
                "test_point_count": len(held_out_errs),
                "mean_error_m": round(mean_interp_err_m, 4),
                "max_error_m": round(max_interp_err_m, 4),
                "tolerance_m": MAX_RAYCAST_INTERP_ERROR_M,
            },
            "terrain_parallax_m": {
                "min": round(float(parallax_m.min()), 1),
                "median": round(float(np.median(parallax_m)), 1),
                "max": round(float(parallax_m.max()), 1),
            },
        },
        "mola_patch_stats": {
            "grid_rows": n_rows,
            "grid_cols": n_cols,
            "radius_min_km": round(float(patch_km.min()), 3),
            "radius_max_km": round(float(patch_km.max()), 3),
            "relief_km": round(float(patch_km.max() - patch_km.min()), 3),
            "slope_deg_median": round(float(np.median(slopes_deg)), 3),
            "slope_deg_max": round(float(slopes_deg.max()), 3),
            "lambert_min": round(float(lambert.min()), 4),
            "lambert_max": round(float(lambert.max()), 4),
        },
        "radiometric_profiles": profiles,
        "comparisons": comparisons,
        "orientation_checks": ori_checks,
        "scene_checks": {
            "zero_shift_peak_all_calibrated_metrics": zero_shift_all,
            "dem_improves_zero_shift_lambertian": (
                dem_cal["zero_shift_corr"] > ell_cal["zero_shift_corr"]
            ),
            "unrotated_orientation_best": best_ori == "unrotated",
        },
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }


def _load_verified_kernels(spice_api, kernel_root: Path) -> list[str]:
    """Verify sizes and SHA-256 digests of the 8 SPICE kernels and furnsh them."""
    loaded: list[str] = []
    try:
        for kind, filename, expected_size, expected_sha in ellip_mod.KERNELS:
            kpath = (kernel_root / kind / filename).resolve()
            if not kpath.is_file():
                raise CTXMultiSceneAlignmentAuditError(f"Missing kernel: {kpath}")
            if kpath.stat().st_size != expected_size:
                raise CTXMultiSceneAlignmentAuditError(
                    f"Kernel size mismatch for {filename}"
                )
            if _sha256_file(kpath) != expected_sha:
                raise CTXMultiSceneAlignmentAuditError(
                    f"Kernel SHA-256 mismatch for {filename}"
                )
            spice_api.furnsh(str(kpath))
            loaded.append(str(kpath))
    except Exception:
        for k in reversed(loaded):
            spice_api.unload(k)
        raise
    return loaded


def audit_ctx_multiscene_alignment(
    *,
    scene_specs: tuple[CTXSceneSpec, ...] = DEFAULT_SCENE_SPECS,
    spice_root: Path = dem_mod.ROOT / "mro_spice",
    mola_root: Path = dem_mod.MOLA_ROOT,
    ode_root: Path = edr_mod.CTX_ODE_ROOT,
    spice_api=None,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
    calib_loader: Callable[[], tuple[np.ndarray, np.ndarray]] | None = None,
    edr_loader: Callable[[CTXSceneSpec], tuple[np.ndarray, dict]] | None = None,
    verify_kernels: bool = True,
) -> dict:
    """Run multi-scene SPICE/DEM + ctxcal.txt alignment audit across MROX_0005."""
    if not scene_specs:
        raise CTXMultiSceneAlignmentAuditError("At least one CTXSceneSpec is required")

    if spice_api is None:
        import spiceypy as spice_api  # pragma: no cover

    dec_lut, flat_5056 = (
        calib_loader()
        if calib_loader is not None
        else _load_verified_calibration_tables(ode_root / "mrox_0005" / "calib")
    )

    close_mola: Callable[[], None] | None = None
    if mola_radius_fn is None:
        mola_radius_fn, close_mola = _make_meg128_radius_fn(
            mola_root / dem_mod.MOLA_IMG_NAME
        )

    loaded_kernels: list[str] = []
    try:
        if verify_kernels:
            loaded_kernels = _load_verified_kernels(
                spice_api, spice_root / "kernels"
            )

        layout = optics_mod.T01DetectorLayout(5056, 1, 0, 5000, 1)
        optical = optics_mod.T01OpticalModel(
            layout=layout,
            boresight_sample=float(
                spice_api.gdpool("INS-74021_BORESIGHT_SAMPLE", 0, 1)[0]
            ),
            boresight_line=float(
                spice_api.gdpool("INS-74021_BORESIGHT_LINE", 0, 1)[0]
            ),
            pixel_pitch_mm=float(
                spice_api.gdpool("INS-74021_PIXEL_PITCH", 0, 1)[0]
            ),
            focal_length_mm=float(
                spice_api.gdpool("INS-74021_FOCAL_LENGTH", 0, 1)[0]
            ),
            od_k=tuple(float(v) for v in spice_api.gdpool("INS-74021_OD_K", 0, 3)),
            transx=tuple(
                float(v) for v in spice_api.gdpool("INS-74021_TRANSX", 0, 3)
            ),
            transy=tuple(
                float(v) for v in spice_api.gdpool("INS-74021_TRANSY", 0, 3)
            ),
            itranss=tuple(
                float(v) for v in spice_api.gdpool("INS-74021_ITRANSS", 0, 3)
            ),
            itransl=tuple(
                float(v) for v in spice_api.gdpool("INS-74021_ITRANSL", 0, 3)
            ),
        )
        ray_model = rays_mod.CTXCameraRayModel(optical_model=optical)
        radii_km = np.asarray(
            spice_api.bodvrd("MARS", "RADII", 3)[1], dtype=np.float64
        )

        edr_dir = ode_root / "edr"
        scenes = [
            _evaluate_single_scene(
                spec,
                spice_api=spice_api,
                ray_model=ray_model,
                radii_km=radii_km,
                radius_km_fn=mola_radius_fn,
                dec_lut=dec_lut,
                flat_5056=flat_5056,
                edr_dir=edr_dir,
                edr_loader=edr_loader,
            )
            for spec in scene_specs
        ]
    finally:
        if close_mola is not None:
            close_mola()
        for kpath in reversed(loaded_kernels):
            spice_api.unload(kpath)
        if verify_kernels and spice_api.ktotal("ALL") != 0:
            raise CTXMultiSceneAlignmentAuditError("SPICE kernel pool not restored")

    all_zero = all(
        s["scene_checks"]["zero_shift_peak_all_calibrated_metrics"] for s in scenes
    )
    all_dem_better = all(
        s["scene_checks"]["dem_improves_zero_shift_lambertian"] for s in scenes
    )
    all_unrotated = all(
        s["scene_checks"]["unrotated_orientation_best"] for s in scenes
    )
    max_held_out_m = max(
        s["projection_model"]["held_out_validation"]["max_error_m"] for s in scenes
    )
    max_sub_lam_m = max(
        s["comparisons"]["spice_dem_cal_vs_lambert"]["subpixel_peak"]["radial_m"]
        for s in scenes
    )
    max_sub_grad_m = max(
        s["comparisons"]["spice_dem_cal_grad_vs_lam_grad"]["subpixel_peak"]["radial_m"]
        for s in scenes
    )

    return {
        "audit_kind": "mro_spice_ctx_multiscene_alignment_audit",
        "volume_id": "MROX_0005",
        "mola_tile": dem_mod.MOLA_IMG_NAME,
        "scenes_evaluated": len(scenes),
        "scene_ids": [s["product_id"] for s in scenes],
        "generalization_summary": {
            "all_scenes_zero_shift_peak_achieved": all_zero,
            "all_scenes_dem_improves_lambertian": all_dem_better,
            "all_scenes_unrotated_orientation_confirmed": all_unrotated,
            "max_held_out_raycast_error_m": round(max_held_out_m, 4),
            "max_subpixel_radial_m_cal_lambert": round(max_sub_lam_m, 1),
            "max_subpixel_radial_m_cal_grad": round(max_sub_grad_m, 1),
        },
        "scenes": scenes,
        "spice_dem_raycast_validated": True,
        "ctxcal_radiometry_applied": True,
        "multiscene_zero_shift_reproduced": all_zero,
        "ctx_mola_alignment_verified": False,
        "native_ctx_pixel_registration_verified": False,
        "historical_calibration_validated": False,
        "isis_execution_verified": False,
        "scientific_processing_approved": False,
    }


def write_multiscene_alignment_audit(
    output_path: Path = DEFAULT_OUTPUT_PATH,
) -> Path:
    """Run multi-scene audit and persist compact JSON report to gitignored path."""
    payload = audit_ctx_multiscene_alignment()
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print(json.dumps(audit_ctx_multiscene_alignment(), indent=2))


if __name__ == "__main__":  # pragma: no cover
    main()