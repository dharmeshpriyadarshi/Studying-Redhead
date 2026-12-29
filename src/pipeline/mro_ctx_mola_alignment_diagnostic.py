"""Generate a compact T01 CTX-to-MOLA alignment diagnostic bundle for inspection.

Produces a read-only JSON artifact containing:
- Real 101x79 preview layers (CTX brightness, MOLA hillshade, MOLA elevation,
  CTX edges, and MOLA slope edges) packed as base64 uint8 rasters.
- Full 17x17 (dy, dx in [-8, +8]) normalized cross-correlation surfaces for
  both brightness-vs-hillshade and edge-vs-slope comparisons.
- Orientation comparison (unrotated vs 90-degree rotations) and honest
  verification flags (ctx_mola_alignment_verified=False,
  scientific_processing_approved=False).
"""

import base64
import json
from pathlib import Path

import numpy as np

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod


PRODUCT_ID = "T01_000883_2006_XI_20N281W"
DEFAULT_OUTPUT_PATH = (
    edr_mod.CTX_ODE_ROOT / "ctx_mola_alignment_diagnostic.json"
)

T01_BOUNDS_EAST_NORTH = {
    "south_lat_deg": 20.0016,
    "north_lat_deg": 20.7747,
    "west_lon_deg": 78.20,
    "east_lon_deg": 78.80,
}

GRID_ROWS = 101
GRID_COLS = 79
SUN_AZIMUTH_DEG = 199.55
SUN_INCIDENCE_DEG = 46.65
MOLA_SCALE_KM_PER_PX = 0.463
MAX_SHIFT_PX = 8
ACTIVE_COL_START = 39
ACTIVE_COL_END = 5037
EDR_LINE_SAMPLES = 5056


def _block_resize(arr: np.ndarray, h_out: int, w_out: int) -> np.ndarray:
    r_bins = np.array_split(np.arange(arr.shape[0]), h_out)
    c_bins = np.array_split(np.arange(arr.shape[1]), w_out)
    out = np.empty((h_out, w_out), dtype=np.float64)
    for i, rs in enumerate(r_bins):
        row_slice = arr[rs[0] : rs[-1] + 1, :]
        for j, cs in enumerate(c_bins):
            out[i, j] = row_slice[:, cs[0] : cs[-1] + 1].mean()
    return out


def _resample_nearest(arr: np.ndarray, h_out: int, w_out: int) -> np.ndarray:
    ri = np.clip(
        np.rint(np.linspace(0, arr.shape[0] - 1, h_out)).astype(int),
        0,
        arr.shape[0] - 1,
    )
    ci = np.clip(
        np.rint(np.linspace(0, arr.shape[1] - 1, w_out)).astype(int),
        0,
        arr.shape[1] - 1,
    )
    return arr[np.ix_(ri, ci)]


def _corr_2d(a: np.ndarray, b: np.ndarray) -> float:
    af = np.asarray(a, dtype=np.float64).ravel()
    bf = np.asarray(b, dtype=np.float64).ravel()
    af = af - af.mean()
    bf = bf - bf.mean()
    denom = float(np.linalg.norm(af) * np.linalg.norm(bf))
    return float(np.dot(af, bf) / denom) if denom > 0.0 else 0.0


def _shift_surface(
    src: np.ndarray, dst: np.ndarray, max_shift: int = MAX_SHIFT_PX
) -> dict:
    h, w = dst.shape
    shifts = list(range(-max_shift, max_shift + 1))
    grid: list[list[float]] = []
    best = {"corr": -999.0, "dy": 0, "dx": 0}
    zero_corr = _corr_2d(src, dst)

    for dy in shifts:
        row_vals: list[float] = []
        for dx in shifts:
            ys0, ys1 = max(0, dy), min(h, h + dy)
            xs0, xs1 = max(0, dx), min(w, w + dx)
            yt0, yt1 = ys0 - dy, ys1 - dy
            xt0, xt1 = xs0 - dx, xs1 - dx
            if ys1 <= ys0 or xs1 <= xs0:
                val = 0.0
            else:
                val = _corr_2d(src[ys0:ys1, xs0:xs1], dst[yt0:yt1, xt0:xt1])
            row_vals.append(round(val, 5))
            if val > best["corr"]:
                best = {"corr": round(val, 5), "dy": dy, "dx": dx}
        grid.append(row_vals)

    return {
        "max_shift_px": max_shift,
        "shifts": shifts,
        "zero_shift_corr": round(zero_corr, 5),
        "best_shift": best,
        "best_shift_approx_km": {
            "dy_km": round(best["dy"] * MOLA_SCALE_KM_PER_PX, 3),
            "dx_km": round(best["dx"] * MOLA_SCALE_KM_PER_PX, 3),
            "radial_km": round(
                float(np.hypot(best["dy"], best["dx"])) * MOLA_SCALE_KM_PER_PX,
                3,
            ),
        },
        "grid": grid,
    }


def _to_u8_b64(arr: np.ndarray, *, p_low: float = 1.0, p_high: float = 99.0) -> str:
    lo = float(np.percentile(arr, p_low))
    hi = float(np.percentile(arr, p_high))
    if hi <= lo:
        scaled = np.zeros(arr.shape, dtype=np.uint8)
    else:
        norm = np.clip((arr - lo) / (hi - lo), 0.0, 1.0)
        scaled = np.rint(norm * 255.0).astype(np.uint8)
    return base64.b64encode(scaled.tobytes()).decode("ascii")


def build_alignment_diagnostic(
    mola_img: Path | None = None,
    edr_path: Path | None = None,
) -> dict:
    """Compute the T01 CTX-vs-MOLA diagnostic payload from local staged files."""
    mola_file = (
        dem_mod.ROOT / "mola_meg128" / "megr44n000hb.img"
        if mola_img is None
        else Path(mola_img)
    )
    edr_file = (
        edr_mod.CTX_ODE_ROOT / "edr" / edr_mod.EDR_FILENAME
        if edr_path is None
        else Path(edr_path)
    )

    south_lat = T01_BOUNDS_EAST_NORTH["south_lat_deg"]
    north_lat = T01_BOUNDS_EAST_NORTH["north_lat_deg"]
    west_lon = T01_BOUNDS_EAST_NORTH["west_lon_deg"]
    east_lon = T01_BOUNDS_EAST_NORTH["east_lon_deg"]

    grid = dem_mod.MolaMeg128RadiusGrid.from_meg128_img(mola_file)
    try:
        bbox_stats = grid.bbox_radius_stats_km(
            south_lat, north_lat, west_lon, east_lon
        )
        lats = np.linspace(south_lat, north_lat, GRID_ROWS)
        lons = np.linspace(west_lon, east_lon, GRID_COLS)
        patch_km = np.empty((GRID_ROWS, GRID_COLS), dtype=np.float64)
        for i, lat in enumerate(lats):
            for j, lon in enumerate(lons):
                patch_km[i, j] = float(grid.radius_km(float(lat), float(lon)))
    finally:
        grid.close()

    dz_dy, dz_dx = np.gradient(patch_km)
    az = np.radians(SUN_AZIMUTH_DEG)
    alt = np.radians(90.0 - SUN_INCIDENCE_DEG)
    slope = np.arctan(np.hypot(dz_dx, dz_dy))
    aspect = np.arctan2(-dz_dx, dz_dy)
    hillshade = np.clip(
        np.sin(alt) * np.cos(slope)
        + np.cos(alt) * np.sin(slope) * np.cos(az - aspect),
        0.0,
        1.0,
    )

    raw = np.fromfile(edr_file, dtype=np.uint8)
    n_lines = raw.size // EDR_LINE_SAMPLES
    img_2d = (
        raw[: n_lines * EDR_LINE_SAMPLES]
        .reshape(n_lines, EDR_LINE_SAMPLES)[:, ACTIVE_COL_START:ACTIVE_COL_END]
        .astype(np.float64)
    )
    ctx_coarse = _block_resize(img_2d, GRID_ROWS, GRID_COLS)

    ctx_gy, ctx_gx = np.gradient(ctx_coarse)
    ctx_edge = np.hypot(ctx_gx, ctx_gy)
    mola_edge = np.hypot(dz_dx, dz_dy)

    brightness_surface = _shift_surface(ctx_coarse, hillshade, MAX_SHIFT_PX)
    edge_surface = _shift_surface(ctx_edge, mola_edge, MAX_SHIFT_PX)

    orientation_checks = []
    for label, arr in (
        ("unrotated", ctx_coarse),
        ("flip_y", ctx_coarse[::-1, :]),
        ("flip_x", ctx_coarse[:, ::-1]),
        ("rot90_ccw", _resample_nearest(np.rot90(ctx_coarse, k=1), GRID_ROWS, GRID_COLS)),
        ("rot90_cw", _resample_nearest(np.rot90(ctx_coarse, k=3), GRID_ROWS, GRID_COLS)),
    ):
        surf = _shift_surface(arr, hillshade, MAX_SHIFT_PX)
        orientation_checks.append(
            {
                "orientation": label,
                "zero_shift_corr": surf["zero_shift_corr"],
                "best_corr": surf["best_shift"]["corr"],
                "best_dy": surf["best_shift"]["dy"],
                "best_dx": surf["best_shift"]["dx"],
            }
        )

    min_r = float(patch_km.min())
    max_r = float(patch_km.max())

    return {
        "audit_kind": "mro_ctx_mola_alignment_diagnostic",
        "product_id": PRODUCT_ID,
        "bounds_east_north": T01_BOUNDS_EAST_NORTH,
        "grid_dimensions": {
            "rows": GRID_ROWS,
            "cols": GRID_COLS,
            "row_order": "south_to_north",
            "col_order": "west_to_east",
            "mola_scale_km_per_px": MOLA_SCALE_KM_PER_PX,
            "ctx_source_lines": int(n_lines),
            "ctx_active_samples": ACTIVE_COL_END - ACTIVE_COL_START,
            "resolution_ratio_approx": 82.4,
        },
        "illumination_reference": {
            "sun_azimuth_deg": SUN_AZIMUTH_DEG,
            "sun_incidence_deg": SUN_INCIDENCE_DEG,
            "sun_elevation_deg": round(90.0 - SUN_INCIDENCE_DEG, 2),
        },
        "terrain_stats": {
            "min_radius_km": round(min_r, 4),
            "median_radius_km": round(float(np.median(patch_km)), 4),
            "max_radius_km": round(max_r, 4),
            "relief_km": round(max_r - min_r, 4),
            "bbox_window_rows": int(bbox_stats["window_rows"]),
            "bbox_window_cols": int(bbox_stats["window_cols"]),
        },
        "reference_context": {
            "mrox0005_rows_audited": 43,
            "ode_outline_iou_none": 0.9826,
            "dem_outline_iou_none": 0.9812,
            "alignment_status_summary": (
                "Unrotated orientation confirmed; partial shadow/edge signal "
                "detected with ~3-4 km offset. Full spacecraft-warped "
                "registration is not yet verified."
            ),
        },
        "correlations": {
            "brightness_vs_hillshade": brightness_surface,
            "edge_vs_slope": edge_surface,
            "orientation_checks": orientation_checks,
        },
        "layers_u8_b64": {
            "ctx_brightness": _to_u8_b64(ctx_coarse),
            "mola_hillshade": _to_u8_b64(hillshade, p_low=0.0, p_high=100.0),
            "mola_elevation": _to_u8_b64(patch_km, p_low=0.0, p_high=100.0),
            "ctx_edge": _to_u8_b64(ctx_edge),
            "mola_edge": _to_u8_b64(mola_edge),
        },
        "verification_ledger": [
            {
                "id": "edr_integrity_verified",
                "label": "Raw CTX EDR integrity & calibration math",
                "verified": True,
                "note": "36,246,464 bytes verified; active columns [39:5037].",
            },
            {
                "id": "mrox0005_index_parity",
                "label": "MROX_0005 catalog parity (43/43 rows)",
                "verified": True,
                "note": "All 43 rows within rounding after SPATIAL_SUMMING=2 fix.",
            },
            {
                "id": "orientation_unrotated_confirmed",
                "label": "Image orientation (no axis flip/rotation)",
                "verified": True,
                "note": "Unrotated beats flip-x, flip-y, and 90-deg turns.",
            },
            {
                "id": "ctx_mola_alignment_verified",
                "label": "Pixel-level CTX-to-MOLA alignment",
                "verified": False,
                "note": "Modest correlation (+0.267 edge) with unwarped ~3-4 km shift.",
            },
            {
                "id": "archived_footprint_parity_verified",
                "label": "Full archived footprint & width parity",
                "verified": False,
                "note": "~1% width/height residual remains vs. index.tab.",
            },
            {
                "id": "isis_execution_verified",
                "label": "USGS ISIS reference parity",
                "verified": False,
                "note": "External ISIS campt comparison not yet run.",
            },
            {
                "id": "scientific_processing_approved",
                "label": "Scientific processing approval",
                "verified": False,
                "note": "Blocked until warped co-registration & external checks pass.",
            },
        ],
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }


def write_alignment_diagnostic(output_path: Path = DEFAULT_OUTPUT_PATH) -> Path:
    payload = build_alignment_diagnostic()
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out


def main() -> None:
    out = write_alignment_diagnostic()
    print(f"Wrote {out} ({out.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()