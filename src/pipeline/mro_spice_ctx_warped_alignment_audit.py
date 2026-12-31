"""Audit SPICE/DEM-projected and ctxcal.txt-calibrated T01 CTX-to-MOLA alignment.

Replaces the unwarped bounding-box approximation with authentic 8-kernel SPICE
ray-to-MOLA-DEM projection and ctxcal.txt radiometric calibration (decompanding,
per-line even/odd dark subtraction excluding hot column 14, and flat-field
division) to quantify:
- Spline interpolation error against held-out interior SPICE/DEM ray intercepts.
- Cross-track lens vignetting removal across calibration stages.
- 17x17 shift correlation surfaces and sub-pixel parabolic peak residuals (m)
  against physical IAU_MARS Lambertian shading, local high-pass Lambertian, and
  Lambertian gradient magnitude.
- Orientation sanity checks (unrotated vs. flips and 90-degree rotations).

Coarse sub-MOLA-pixel (~48-136 m on a 463 m/px DEM) zero-shift consistency does
not establish native 5.6 m CTX pixel registration, independent USGS ISIS parity,
or scientific processing approval.
"""

from __future__ import annotations

import base64
import json
from pathlib import Path
from typing import Callable

import numpy as np
from scipy.interpolate import RectBivariateSpline
from scipy.ndimage import uniform_filter

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_ctx_mola_alignment_diagnostic as diag_mod
from src.pipeline import mro_spice_ctx_footprint_comparison as fp_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_spice_t01_audit as t01_audit


PRODUCT_ID = dem_mod.PRODUCT_ID
DEFAULT_OUTPUT_PATH = edr_mod.CTX_ODE_ROOT / "ctx_warped_alignment_audit.json"
LATTICE_ROWS = 13
LATTICE_COLS = 9
HELD_OUT_POINTS = (
    (1111, 1234),
    (2777, 3654),
    (4444, 1500),
    (6123, 3900),
)
MAX_SPLINE_ERROR_TOLERANCE_M = 25.0
SUB_BLOCK_SIZE = 16
SCIENCE_TRIM_EDGE_PX = 16
ACTIVE_SCIENCE_START = 38
ACTIVE_SCIENCE_END = 5038
EVEN_DARK_COLS = (0, 2, 4, 6, 8, 10, 12)
ODD_DARK_COLS = (1, 3, 5, 7, 9, 11, 13, 15)
HIGHPASS_WINDOW_PX = 11
MAX_SHIFT_PX = diag_mod.MAX_SHIFT_PX
MIN_VALID_CORR_CELLS = 100
MARS_DEG_TO_M = 59274.7


class CTXWarpedAlignmentAuditError(RuntimeError):
    """Raised when SPICE/DEM-projected alignment auditing fails validation."""


def _masked_corr(a: np.ndarray, b: np.ndarray, mask: np.ndarray) -> float:
    valid = mask & np.isfinite(a) & np.isfinite(b)
    if int(valid.sum()) < MIN_VALID_CORR_CELLS:
        return 0.0
    af = a[valid].astype(np.float64)
    bf = b[valid].astype(np.float64)
    af = af - af.mean()
    bf = bf - bf.mean()
    denom = float(np.linalg.norm(af) * np.linalg.norm(bf))
    return float(np.dot(af, bf) / denom) if denom > 0.0 else 0.0


def _masked_shift_surface(
    src: np.ndarray,
    src_mask: np.ndarray,
    dst: np.ndarray,
    max_shift: int = MAX_SHIFT_PX,
    *,
    include_grid: bool = False,
) -> dict:
    if max_shift < 1:
        raise CTXWarpedAlignmentAuditError("max_shift must be >= 1")
    h, w = dst.shape
    shifts = list(range(-max_shift, max_shift + 1))
    grid = np.zeros((len(shifts), len(shifts)), dtype=np.float64)
    best = {"corr": -999.0, "dy": 0, "dx": 0}
    zero = _masked_corr(src, dst, src_mask)

    for iy, dy in enumerate(shifts):
        for ix, dx in enumerate(shifts):
            ys0, ys1 = max(0, dy), min(h, h + dy)
            xs0, xs1 = max(0, dx), min(w, w + dx)
            yt0, yt1 = ys0 - dy, ys1 - dy
            xt0, xt1 = xs0 - dx, xs1 - dx
            if ys1 <= ys0 or xs1 <= xs0:
                c = 0.0
            else:
                m = src_mask[ys0:ys1, xs0:xs1]
                c = _masked_corr(src[ys0:ys1, xs0:xs1], dst[yt0:yt1, xt0:xt1], m)
            grid[iy, ix] = c
            if c > best["corr"]:
                best = {"corr": float(c), "dy": int(dy), "dx": int(dx)}

    bi = shifts.index(best["dy"])
    bj = shifts.index(best["dx"])
    sub_dy = float(best["dy"])
    sub_dx = float(best["dx"])
    if 0 < bi < len(shifts) - 1:
        y_m, y_0, y_p = grid[bi - 1, bj], grid[bi, bj], grid[bi + 1, bj]
        denom_y = y_m - 2.0 * y_0 + y_p
        if denom_y < -1e-9:
            sub_dy += float(np.clip(0.5 * (y_m - y_p) / denom_y, -0.5, 0.5))
    if 0 < bj < len(shifts) - 1:
        x_m, x_0, x_p = grid[bi, bj - 1], grid[bi, bj], grid[bi, bj + 1]
        denom_x = x_m - 2.0 * x_0 + x_p
        if denom_x < -1e-9:
            sub_dx += float(np.clip(0.5 * (x_m - x_p) / denom_x, -0.5, 0.5))

    scale_m = diag_mod.MOLA_SCALE_KM_PER_PX * 1000.0
    result = {
        "max_shift_px": int(max_shift),
        "valid_cells": int(np.sum(src_mask & np.isfinite(src))),
        "zero_shift_corr": round(float(zero), 5),
        "best_shift": {
            "corr": round(float(best["corr"]), 5),
            "dy": int(best["dy"]),
            "dx": int(best["dx"]),
        },
        "subpixel_peak": {
            "dy_px": round(sub_dy, 3),
            "dx_px": round(sub_dx, 3),
            "radial_m": round(float(np.hypot(sub_dy, sub_dx)) * scale_m, 1),
        },
        "integer_shift_radial_km": round(
            float(np.hypot(best["dy"], best["dx"])) * diag_mod.MOLA_SCALE_KM_PER_PX,
            3,
        ),
    }
    if include_grid:
        result["shifts"] = shifts
        result["grid"] = [
            [round(float(v), 5) for v in row] for row in grid
        ]
    return result


def _to_masked_u8_b64(
    arr: np.ndarray,
    mask: np.ndarray,
    *,
    p_low: float = 1.0,
    p_high: float = 99.0,
) -> str:
    valid = mask & np.isfinite(arr)
    scaled = np.zeros(arr.shape, dtype=np.uint8)
    if np.any(valid):
        vals = arr[valid]
        lo = float(np.percentile(vals, p_low))
        hi = float(np.percentile(vals, p_high))
        if hi > lo:
            norm = np.clip((vals - lo) / (hi - lo), 0.0, 1.0)
            scaled[valid] = np.rint(norm * 255.0).astype(np.uint8)
    return base64.b64encode(scaled.tobytes()).decode("ascii")


def _erode_mask(mask: np.ndarray, passes: int = 1) -> np.ndarray:
    m = mask.copy()
    for _ in range(passes):
        out = np.zeros_like(m)
        out[1:-1, 1:-1] = (
            m[1:-1, 1:-1]
            & m[:-2, 1:-1]
            & m[2:, 1:-1]
            & m[1:-1, :-2]
            & m[1:-1, 2:]
        )
        m = out
    return m


def _masked_highpass(
    arr: np.ndarray, mask: np.ndarray, size: int = HIGHPASS_WINDOW_PX
) -> tuple[np.ndarray, np.ndarray]:
    valid = (mask & np.isfinite(arr)).astype(np.float64)
    filled = np.where(valid > 0.5, arr, 0.0)
    num = uniform_filter(filled, size=size, mode="constant", cval=0.0)
    den = uniform_filter(valid, size=size, mode="constant", cval=0.0)
    hp = np.full_like(arr, np.nan, dtype=np.float64)
    ok = (valid > 0.5) & (den > 0.5)
    hp[ok] = arr[ok] - (num[ok] / den[ok])
    return hp, _erode_mask(ok, passes=2)


def _grad_mag_masked(
    arr: np.ndarray, mask: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    inner = _erode_mask(mask, passes=1)
    gy = np.zeros_like(arr, dtype=np.float64)
    gx = np.zeros_like(arr, dtype=np.float64)
    gy[1:-1, 1:-1] = 0.5 * (arr[2:, 1:-1] - arr[:-2, 1:-1])
    gx[1:-1, 1:-1] = 0.5 * (arr[1:-1, 2:] - arr[1:-1, :-2])
    return np.hypot(gx, gy), inner


def _forward_bin_to_grid(
    vals_sub: np.ndarray,
    lat_sub: np.ndarray,
    lon_sub: np.ndarray,
    lats: np.ndarray,
    lons: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    rows, cols = len(lats), len(lons)
    dlat = float(lats[1] - lats[0])
    dlon = float(lons[1] - lons[0])
    ri = np.rint((lat_sub - lats[0]) / dlat).astype(int)
    ci = np.rint((lon_sub - lons[0]) / dlon).astype(int)
    ok = (
        np.isfinite(vals_sub)
        & (ri >= 0)
        & (ri < rows)
        & (ci >= 0)
        & (ci < cols)
    )
    sums = np.zeros((rows, cols), dtype=np.float64)
    cnts = np.zeros((rows, cols), dtype=np.int32)
    np.add.at(sums, (ri[ok], ci[ok]), vals_sub[ok])
    np.add.at(cnts, (ri[ok], ci[ok]), 1)
    med_cnt = float(np.median(cnts[cnts > 0])) if np.any(cnts > 0) else 1.0
    mask = cnts >= max(1, int(0.5 * med_cnt))
    out = np.full((rows, cols), np.nan, dtype=np.float64)
    out[mask] = sums[mask] / cnts[mask]
    return out, mask


def _profile_cross_track(arr: np.ndarray) -> dict:
    prof = np.nanmean(arr, axis=0)
    n = len(prof)
    t = n // 3
    edge = min(32, max(1, n // 10))
    return {
        "left_third_mean": round(float(np.nanmean(prof[:t])), 4),
        "center_third_mean": round(float(np.nanmean(prof[t : 2 * t])), 4),
        "right_third_mean": round(float(np.nanmean(prof[2 * t :])), 4),
        "left_edge_mean": round(float(np.nanmean(prof[:edge])), 4),
        "right_edge_mean": round(float(np.nanmean(prof[-edge:])), 4),
    }


def _calibrate_edr_array(
    img: np.ndarray, lut: np.ndarray, flat: np.ndarray
) -> dict:
    if img.ndim != 2 or img.shape[1] != diag_mod.EDR_LINE_SAMPLES:
        raise CTXWarpedAlignmentAuditError(
            f"Unexpected CTX image shape: {img.shape}"
        )
    if img.shape[0] < SUB_BLOCK_SIZE or img.shape[0] % SUB_BLOCK_SIZE != 0:
        raise CTXWarpedAlignmentAuditError(
            f"CTX line count must be a positive multiple of {SUB_BLOCK_SIZE}: {img.shape[0]}"
        )
    if lut.shape != (256,) or flat.shape != (diag_mod.EDR_LINE_SAMPLES,):
        raise CTXWarpedAlignmentAuditError(
            "Invalid ctxdec.txt LUT or ctxflat.txt table shape"
        )

    decomp = lut[img].astype(np.float64)
    even_dark = decomp[:, list(EVEN_DARK_COLS)].mean(axis=1, keepdims=True)
    odd_dark = decomp[:, list(ODD_DARK_COLS)].mean(axis=1, keepdims=True)

    dark_sub = decomp.copy()
    dark_sub[:, 0::2] -= even_dark
    dark_sub[:, 1::2] -= odd_dark

    cal_full = dark_sub.copy()
    nz = flat > 0.0
    cal_full[:, nz] /= flat[nz]
    cal_full[:, ~nz] = np.nan

    profiles = {
        "raw_sqroot": _profile_cross_track(
            img[:, diag_mod.ACTIVE_COL_START : diag_mod.ACTIVE_COL_END].astype(
                np.float64
            )
        ),
        "decomp_dark_sub": _profile_cross_track(
            dark_sub[:, diag_mod.ACTIVE_COL_START : diag_mod.ACTIVE_COL_END]
        ),
        "cal_full_flat": _profile_cross_track(
            cal_full[:, diag_mod.ACTIVE_COL_START : diag_mod.ACTIVE_COL_END]
        ),
        "ctxflat_divisor": _profile_cross_track(
            flat[diag_mod.ACTIVE_COL_START : diag_mod.ACTIVE_COL_END].reshape(1, -1)
        ),
    }

    return {
        "raw_sci": img[:, ACTIVE_SCIENCE_START:ACTIVE_SCIENCE_END].astype(np.float64),
        "dark_sci": dark_sub[:, ACTIVE_SCIENCE_START:ACTIVE_SCIENCE_END],
        "cal_sci": cal_full[:, ACTIVE_SCIENCE_START:ACTIVE_SCIENCE_END],
        "profiles": profiles,
    }


def _load_verified_t01_radiometry(ctx_ode_root: Path) -> dict:
    base = Path(ctx_ode_root)
    edr_path = base / "edr" / edr_mod.EDR_FILENAME
    pinned_label_path = base / "pds3_labels" / edr_mod.PINNED_LABEL_FILENAME
    ctxdec_path = base / "mrox_0005" / "calib" / "ctxdec.txt"
    ctxflat_path = base / "mrox_0005" / "calib" / "ctxflat.txt"

    try:
        edr_mod._verify_pinned_file(
            edr_path, edr_mod.EDR_BYTES, edr_mod.EDR_SHA256, "T01 EDR image"
        )
        edr_mod._verify_pinned_file(
            pinned_label_path,
            edr_mod.LABEL_BYTES,
            edr_mod.LABEL_SHA256,
            "pinned attached PDS3 label",
        )
        edr_mod._verify_pinned_file(
            ctxdec_path, edr_mod.CTXDEC_BYTES, edr_mod.CTXDEC_SHA256, "ctxdec.txt"
        )
        edr_mod._verify_pinned_file(
            ctxflat_path,
            edr_mod.CTXFLAT_BYTES,
            edr_mod.CTXFLAT_SHA256,
            "ctxflat.txt",
        )
    except Exception as exc:
        raise CTXWarpedAlignmentAuditError(str(exc)) from exc

    raw = edr_path.read_bytes()
    pinned_raw = pinned_label_path.read_bytes()
    if raw[: len(pinned_raw)] != pinned_raw:
        raise CTXWarpedAlignmentAuditError(
            "EDR attached PDS3 label bytes differ from pinned label file"
        )

    label_meta = edr_mod._parse_pds3_attached_label(raw[: len(pinned_raw)])
    payload = raw[len(pinned_raw) :]
    expected_bytes = label_meta["lines"] * label_meta["line_samples"]
    if len(payload) != expected_bytes:
        raise CTXWarpedAlignmentAuditError(
            f"Payload byte mismatch: expected {expected_bytes}, got {len(payload)}"
        )

    img = np.frombuffer(payload, dtype=np.uint8).reshape(
        label_meta["lines"], label_meta["line_samples"]
    )
    computed_checksum = int(img.sum(dtype=np.uint64) & np.uint64(0xFFFFFFFF))
    if computed_checksum != label_meta["checksum_int"]:
        raise CTXWarpedAlignmentAuditError(
            f"PDS3 IMAGE CHECKSUM mismatch: expected {label_meta['checksum_hex']}, "
            f"computed 0x{computed_checksum:08X}"
        )

    lut = edr_mod._parse_ctxdec_table(ctxdec_path)
    flat = edr_mod._parse_ctxflat_table(
        ctxflat_path, line_samples=label_meta["line_samples"]
    )
    result = _calibrate_edr_array(img, lut, flat)
    result["checksum_hex"] = label_meta["checksum_hex"]
    result["lines"] = int(label_meta["lines"])
    result["line_samples"] = int(label_meta["line_samples"])
    return result


def audit_ctx_warped_alignment(
    spice_root: Path = dem_mod.ROOT,
    ode_root: Path = dem_mod.ODE_ROOT,
    mola_root: Path = dem_mod.MOLA_ROOT,
    *,
    spice_api=None,
    dem_grid: dem_mod.MolaMeg128RadiusGrid | None = None,
    radiometry_loader: Callable[[Path], dict] | None = None,
) -> dict:
    """Run SPICE/DEM-warped and ctxcal.txt-calibrated T01 vs. MOLA alignment audit."""
    if spice_api is None:
        import spiceypy as spice_api

    ode_dir = Path(ode_root)
    try:
        archived = fp_mod._load_archived_footprint(ode_dir)
    except fp_mod.CTXFootprintComparisonAuditError as exc:
        raise CTXWarpedAlignmentAuditError(str(exc)) from exc

    loader = (
        _load_verified_t01_radiometry
        if radiometry_loader is None
        else radiometry_loader
    )
    rad = loader(ode_dir)

    mola_dir = Path(mola_root)
    for filename, size, sha in dem_mod.MOLA_FILES:
        path = mola_dir / filename
        if path.is_symlink():
            raise CTXWarpedAlignmentAuditError(
                f"Symbolic-link MOLA file not permitted: {filename}"
            )
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXWarpedAlignmentAuditError(str(exc)) from exc

    kernel_root = Path(spice_root) / "mro_spice" / "kernels"
    paths = []
    for kind, filename, size, sha in dem_mod.KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXWarpedAlignmentAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXWarpedAlignmentAuditError(str(exc)) from exc
        paths.append(path)

    owns_grid = dem_grid is None
    active_grid = (
        dem_mod.MolaMeg128RadiusGrid.from_meg128_img(
            mola_dir / dem_mod.MOLA_IMG_NAME
        )
        if owns_grid
        else dem_grid
    )

    loaded: list[str] = []
    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(dem_mod.KERNELS)
            or spice_api.ktotal("CK") != 1
            or spice_api.ktotal("SPK") != dem_mod.EXPECTED_SPK_KERNEL_COUNT
            or spice_api.ktotal("TEXT") != dem_mod.EXPECTED_TEXT_KERNEL_COUNT
        ):
            raise CTXWarpedAlignmentAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in dem_mod.EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXWarpedAlignmentAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        radii = np.asarray(spice_api.bodvrd("MARS", "RADII", 3)[1], dtype=float)
        auditor = dem_mod.CTXMolaDemIntersector(
            spice_api=spice_api,
            dem_grid=active_grid,
            archived_footprint=archived,
        )
        intersector = auditor._build_intersector("modeled_center")

        line_nodes = np.rint(np.linspace(0, 7167, LATTICE_ROWS)).astype(int)
        sci_nodes = np.rint(np.linspace(0, 4999, LATTICE_COLS)).astype(int)

        dem_lat_grid = np.empty((LATTICE_ROWS, LATTICE_COLS), dtype=np.float64)
        dem_lon_grid = np.empty_like(dem_lat_grid)
        ell_lat_grid = np.empty_like(dem_lat_grid)
        ell_lon_grid = np.empty_like(dem_lat_grid)

        for i, li in enumerate(line_nodes):
            for j, si in enumerate(sci_nodes):
                pt = auditor._evaluate_point(
                    intersector, int(li), int(si), "NONE", radii
                )
                dem_lat_grid[i, j] = pt["dem_lat_deg"]
                dem_lon_grid[i, j] = pt["dem_east_lon_deg"]
                ell_lat_grid[i, j] = pt["ellipsoid_lat_deg"]
                ell_lon_grid[i, j] = pt["ellipsoid_east_lon_deg"]

        spl_dem_lat = RectBivariateSpline(line_nodes, sci_nodes, dem_lat_grid, kx=3, ky=3)
        spl_dem_lon = RectBivariateSpline(line_nodes, sci_nodes, dem_lon_grid, kx=3, ky=3)
        spl_ell_lat = RectBivariateSpline(line_nodes, sci_nodes, ell_lat_grid, kx=3, ky=3)
        spl_ell_lon = RectBivariateSpline(line_nodes, sci_nodes, ell_lon_grid, kx=3, ky=3)

        held_out_errors_m: list[float] = []
        for li, si in HELD_OUT_POINTS:
            pt = auditor._evaluate_point(intersector, li, si, "NONE", radii)
            plat = float(spl_dem_lat.ev(li, si))
            plon = float(spl_dem_lon.ev(li, si))
            dlat_m = (plat - pt["dem_lat_deg"]) * MARS_DEG_TO_M
            dlon_m = (
                (plon - pt["dem_east_lon_deg"])
                * MARS_DEG_TO_M
                * np.cos(np.radians(pt["dem_lat_deg"]))
            )
            held_out_errors_m.append(float(np.hypot(dlat_m, dlon_m)))

        max_spline_err_m = float(max(held_out_errors_m))
        if max_spline_err_m > MAX_SPLINE_ERROR_TOLERANCE_M:
            raise CTXWarpedAlignmentAuditError(
                f"SPICE/DEM spline error exceeds tolerance: {max_spline_err_m:.3f} m"
            )

        center_pt = auditor._evaluate_point(intersector, 3583, 2499, "NONE", radii)
        et_ctr = float(center_pt["epoch_et_tdb_seconds"])
        sun_pos, _ = spice_api.spkpos("SUN", et_ctr, "IAU_MARS", "LT+S", "MARS")
        u_sun_iau = np.asarray(sun_pos, dtype=float) - np.asarray(
            center_pt["_spoint_dem_km"], dtype=float
        )
        sun_norm = float(np.linalg.norm(u_sun_iau))
        if sun_norm <= 0.0:
            raise CTXWarpedAlignmentAuditError("Invalid zero Sun vector in IAU_MARS")
        u_sun_iau /= sun_norm

        b = diag_mod.T01_BOUNDS_EAST_NORTH
        lats = np.linspace(b["south_lat_deg"], b["north_lat_deg"], diag_mod.GRID_ROWS)
        lons = np.linspace(b["west_lon_deg"], b["east_lon_deg"], diag_mod.GRID_COLS)
        patch_km = np.empty((diag_mod.GRID_ROWS, diag_mod.GRID_COLS), dtype=np.float64)
        lambert = np.empty_like(patch_km)
        slope_deg = np.empty_like(patch_km)

        for i, lat in enumerate(lats):
            lat_r = np.radians(float(lat))
            for j, lon in enumerate(lons):
                lon_r = np.radians(float(lon))
                n_iau, r_km = active_grid.surface_normal_iau(float(lat), float(lon))
                n_vec = np.asarray(n_iau, dtype=float)
                patch_km[i, j] = float(r_km)
                lambert[i, j] = float(np.clip(np.dot(n_vec, u_sun_iau), 0.0, 1.0))
                u_rad = np.array(
                    [
                        np.cos(lat_r) * np.cos(lon_r),
                        np.cos(lat_r) * np.sin(lon_r),
                        np.sin(lat_r),
                    ]
                )
                slope_deg[i, j] = float(
                    np.degrees(np.arccos(np.clip(np.dot(n_vec, u_rad), -1.0, 1.0)))
                )

        # Anti-aliased 16x16 sub-blocks (trimmed 16 px on each cross-track edge)
        raw_sci = rad["raw_sci"]
        dark_sci = rad["dark_sci"]
        cal_sci = rad["cal_sci"]
        n_sub_r = raw_sci.shape[0] // SUB_BLOCK_SIZE
        sci_end = 5000 - SCIENCE_TRIM_EDGE_PX - 8  # 4976 -> 4960 = 310 * 16
        n_sub_c = (sci_end - SCIENCE_TRIM_EDGE_PX) // SUB_BLOCK_SIZE

        raw_blk = (
            raw_sci[:, SCIENCE_TRIM_EDGE_PX:sci_end]
            .reshape(n_sub_r, SUB_BLOCK_SIZE, n_sub_c, SUB_BLOCK_SIZE)
            .mean(axis=(1, 3))
        )
        dark_blk = (
            dark_sci[:, SCIENCE_TRIM_EDGE_PX:sci_end]
            .reshape(n_sub_r, SUB_BLOCK_SIZE, n_sub_c, SUB_BLOCK_SIZE)
            .mean(axis=(1, 3))
        )
        cal_blk = (
            cal_sci[:, SCIENCE_TRIM_EDGE_PX:sci_end]
            .reshape(n_sub_r, SUB_BLOCK_SIZE, n_sub_c, SUB_BLOCK_SIZE)
            .mean(axis=(1, 3))
        )

        # Map sub-block centers onto the 0..7167 T01 line coordinate frame
        line_step = 7168.0 / n_sub_r
        line_sub = (np.arange(n_sub_r, dtype=np.float64) + 0.5) * line_step - 0.5
        sci_sub = (
            float(SCIENCE_TRIM_EDGE_PX)
            + np.arange(n_sub_c, dtype=np.float64) * SUB_BLOCK_SIZE
            + 0.5 * (SUB_BLOCK_SIZE - 1)
        )

        dem_lat_sub = spl_dem_lat(line_sub, sci_sub)
        dem_lon_sub = spl_dem_lon(line_sub, sci_sub)
        ell_lat_sub = spl_ell_lat(line_sub, sci_sub)
        ell_lon_sub = spl_ell_lon(line_sub, sci_sub)

        ctx_dem_raw, m_dem = _forward_bin_to_grid(
            raw_blk, dem_lat_sub, dem_lon_sub, lats, lons
        )
        ctx_dem_dark, _ = _forward_bin_to_grid(
            dark_blk, dem_lat_sub, dem_lon_sub, lats, lons
        )
        ctx_dem_cal, _ = _forward_bin_to_grid(
            cal_blk, dem_lat_sub, dem_lon_sub, lats, lons
        )
        ctx_ell_cal, m_ell = _forward_bin_to_grid(
            cal_blk, ell_lat_sub, ell_lon_sub, lats, lons
        )

        unwarped_raw = diag_mod._block_resize(
            raw_sci[:, 1:4999], diag_mod.GRID_ROWS, diag_mod.GRID_COLS
        )
        full_mask = np.ones_like(lambert, dtype=bool)

        lam_hp, _ = _masked_highpass(lambert, full_mask, size=HIGHPASS_WINDOW_PX)
        raw_dem_hp, m_dem_hp = _masked_highpass(
            ctx_dem_raw, m_dem, size=HIGHPASS_WINDOW_PX
        )
        dark_dem_hp, _ = _masked_highpass(
            ctx_dem_dark, m_dem, size=HIGHPASS_WINDOW_PX
        )
        cal_dem_hp, _ = _masked_highpass(
            ctx_dem_cal, m_dem, size=HIGHPASS_WINDOW_PX
        )
        cal_ell_hp, m_ell_hp = _masked_highpass(
            ctx_ell_cal, m_ell, size=HIGHPASS_WINDOW_PX
        )

        lam_grad, _ = _grad_mag_masked(lambert, full_mask)
        cal_dem_grad, m_dem_g = _grad_mag_masked(ctx_dem_cal, m_dem)
        raw_dem_grad, _ = _grad_mag_masked(ctx_dem_raw, m_dem)

        comparisons = {
            "unwarped_raw_vs_lambert": _masked_shift_surface(
                unwarped_raw, full_mask, lambert
            ),
            "spice_dem_raw_vs_lambert": _masked_shift_surface(
                ctx_dem_raw, m_dem, lambert
            ),
            "spice_dem_decomp_dark_vs_lambert": _masked_shift_surface(
                ctx_dem_dark, m_dem, lambert
            ),
            "spice_dem_cal_vs_lambert": _masked_shift_surface(
                ctx_dem_cal, m_dem, lambert, include_grid=True
            ),
            "spice_ellipsoid_cal_vs_lambert": _masked_shift_surface(
                ctx_ell_cal, m_ell, lambert
            ),
            "spice_dem_raw_hp_vs_lambert_hp": _masked_shift_surface(
                raw_dem_hp, m_dem_hp, lam_hp
            ),
            "spice_dem_dark_hp_vs_lambert_hp": _masked_shift_surface(
                dark_dem_hp, m_dem_hp, lam_hp
            ),
            "spice_dem_cal_hp_vs_lambert_hp": _masked_shift_surface(
                cal_dem_hp, m_dem_hp, lam_hp
            ),
            "spice_ellipsoid_cal_hp_vs_lambert_hp": _masked_shift_surface(
                cal_ell_hp, m_ell_hp, lam_hp
            ),
            "spice_dem_raw_grad_vs_lambert_grad": _masked_shift_surface(
                raw_dem_grad, m_dem_g, lam_grad
            ),
            "spice_dem_cal_grad_vs_lambert_grad": _masked_shift_surface(
                cal_dem_grad, m_dem_g, lam_grad, include_grid=True
            ),
        }

        # Orientation sanity checks on SPICE/DEM calibrated vs. Lambertian
        ori_checks = []
        cal_filled = np.where(m_dem, ctx_dem_cal, np.nan)
        for label, arr, m_arr in (
            ("unrotated", cal_filled, m_dem),
            ("flip_y", cal_filled[::-1, :], m_dem[::-1, :]),
            ("flip_x", cal_filled[:, ::-1], m_dem[:, ::-1]),
            (
                "rot90_ccw",
                diag_mod._resample_nearest(
                    np.rot90(np.nan_to_num(cal_filled, nan=0.0), k=1),
                    diag_mod.GRID_ROWS,
                    diag_mod.GRID_COLS,
                ),
                diag_mod._resample_nearest(
                    np.rot90(m_dem.astype(np.uint8), k=1),
                    diag_mod.GRID_ROWS,
                    diag_mod.GRID_COLS,
                ).astype(bool),
            ),
            (
                "rot90_cw",
                diag_mod._resample_nearest(
                    np.rot90(np.nan_to_num(cal_filled, nan=0.0), k=3),
                    diag_mod.GRID_ROWS,
                    diag_mod.GRID_COLS,
                ),
                diag_mod._resample_nearest(
                    np.rot90(m_dem.astype(np.uint8), k=3),
                    diag_mod.GRID_ROWS,
                    diag_mod.GRID_COLS,
                ).astype(bool),
            ),
        ):
            surf = _masked_shift_surface(arr, m_arr, lambert)
            ori_checks.append(
                {
                    "orientation": label,
                    "zero_shift_corr": surf["zero_shift_corr"],
                    "best_corr": surf["best_shift"]["corr"],
                    "best_dy": surf["best_shift"]["dy"],
                    "best_dx": surf["best_shift"]["dx"],
                }
            )

        cal_lam = comparisons["spice_dem_cal_vs_lambert"]
        cal_grad = comparisons["spice_dem_cal_grad_vs_lambert_grad"]
        cal_hp = comparisons["spice_dem_cal_hp_vs_lambert_hp"]
        zero_shift_achieved = (
            cal_lam["best_shift"]["dy"] == 0
            and cal_lam["best_shift"]["dx"] == 0
            and cal_grad["best_shift"]["dy"] == 0
            and cal_grad["best_shift"]["dx"] == 0
            and cal_hp["best_shift"]["dy"] == 0
            and cal_hp["best_shift"]["dx"] == 0
        )

        report = {
            "audit_kind": "mro_spice_ctx_t01_warped_alignment_audit",
            "product_id": PRODUCT_ID,
            "projection_model": {
                "timing_convention": "modeled_center",
                "aberration_correction": "NONE",
                "lattice_rows": LATTICE_ROWS,
                "lattice_cols": LATTICE_COLS,
                "dem_corners_east_north": {
                    "L0_S0": [
                        round(float(dem_lon_grid[0, 0]), 5),
                        round(float(dem_lat_grid[0, 0]), 5),
                    ],
                    "L0_S4999": [
                        round(float(dem_lon_grid[0, -1]), 5),
                        round(float(dem_lat_grid[0, -1]), 5),
                    ],
                    "L7167_S0": [
                        round(float(dem_lon_grid[-1, 0]), 5),
                        round(float(dem_lat_grid[-1, 0]), 5),
                    ],
                    "L7167_S4999": [
                        round(float(dem_lon_grid[-1, -1]), 5),
                        round(float(dem_lat_grid[-1, -1]), 5),
                    ],
                },
                "spline_held_out_validation": {
                    "test_point_count": len(held_out_errors_m),
                    "max_error_m": round(max_spline_err_m, 3),
                    "mean_error_m": round(float(np.mean(held_out_errors_m)), 3),
                    "tolerance_m": MAX_SPLINE_ERROR_TOLERANCE_M,
                },
            },
            "mola_shading_stats": {
                "grid_rows": diag_mod.GRID_ROWS,
                "grid_cols": diag_mod.GRID_COLS,
                "mola_scale_km_per_px": diag_mod.MOLA_SCALE_KM_PER_PX,
                "slope_deg_min": round(float(slope_deg.min()), 3),
                "slope_deg_median": round(float(np.median(slope_deg)), 3),
                "slope_deg_max": round(float(slope_deg.max()), 3),
                "lambert_min": round(float(lambert.min()), 4),
                "lambert_max": round(float(lambert.max()), 4),
            },
            "radiometric_profiles": rad["profiles"],
            "comparisons": comparisons,
            "orientation_checks": ori_checks,
            "layers_u8_b64": {
                "ctx_warped_cal": _to_masked_u8_b64(ctx_dem_cal, m_dem),
                "ctx_warped_mask": base64.b64encode(
                    (m_dem.astype(np.uint8) * 255).tobytes()
                ).decode("ascii"),
                "mola_lambert": diag_mod._to_u8_b64(
                    lambert, p_low=0.0, p_high=100.0
                ),
                "mola_elevation": diag_mod._to_u8_b64(
                    patch_km, p_low=0.0, p_high=100.0
                ),
                "ctx_warped_grad": _to_masked_u8_b64(cal_dem_grad, m_dem_g),
                "ctx_warped_grad_mask": base64.b64encode(
                    (m_dem_g.astype(np.uint8) * 255).tobytes()
                ).decode("ascii"),
                "mola_lambert_grad": diag_mod._to_u8_b64(
                    lam_grad, p_low=1.0, p_high=99.0
                ),
            },            "spice_dem_lattice_evaluated": True,
            "spline_validation_within_tolerance": True,
            "ctxcal_radiometry_applied": True,
            "vignetting_bias_quantified": True,
            "spice_dem_zero_shift_peak_achieved": bool(zero_shift_achieved),
            "ctx_mola_alignment_verified": False,
            "native_ctx_pixel_registration_verified": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)
        if owns_grid and active_grid is not None:
            active_grid.close()

    if spice_api.ktotal("ALL") != 0:
        raise CTXWarpedAlignmentAuditError("SPICE kernel pool not restored")

    return report


def write_warped_alignment_audit(
    output_path: Path = DEFAULT_OUTPUT_PATH,
) -> Path:
    payload = audit_ctx_warped_alignment()
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print(json.dumps(audit_ctx_warped_alignment(), indent=2))


if __name__ == "__main__":
    main()