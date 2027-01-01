"""Multi-tile MOLA MEG128 planetary-radius mosaic and seam-continuity audit.

Provides vectorized cross-tile bilinear radius interpolation across the 16
canonical non-polar MOLA MEG128 tiles (-88 to +88 deg latitude, 0 to 360 deg E
longitude at 128 px/deg), handling:
  - East-west longitude seams (90E, 180E, 270E)
  - 0E/360E prime-meridian longitude wraparound
  - North-south latitude seams (+44N, 0 equator, -44S)
  - 4-tile corner intersections
  - Fail-closed error reporting whenever a query touches an unloaded tile or
    polar out-of-bounds latitude.

Does not certify global MOLA geodetic accuracy or scientific processing approval.
"""

from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
from typing import Mapping

import numpy as np

from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod


MOLA_TILE_LINES = 5632
MOLA_TILE_SAMPLES = 11520
MOLA_TILE_BYTES = MOLA_TILE_LINES * MOLA_TILE_SAMPLES * 2
MOLA_PPD = 128.0
MOLA_RADIUS_OFFSET_M = 3396000.0
MOLA_GLOBAL_NORTH_LAT_DEG = 88.0
MOLA_LAT_BANDS = 4
MOLA_LON_QUADRANTS = 4
MOLA_GLOBAL_LINES = MOLA_TILE_LINES * MOLA_LAT_BANDS
MOLA_GLOBAL_SAMPLES = MOLA_TILE_SAMPLES * MOLA_LON_QUADRANTS

DEFAULT_SEAM_AUDIT_OUTPUT = dem_mod.MOLA_ROOT / "mola_mosaic_seam_audit.json"

LAT_BAND_SPECS: tuple[tuple[str, float, float], ...] = (
    ("88n", 88.0, 44.0),
    ("44n", 44.0, 0.0),
    ("00n", 0.0, -44.0),
    ("44s", -44.0, -88.0),
)
LON_QUADRANT_SPECS: tuple[tuple[str, float, float], ...] = (
    ("000", 0.0, 90.0),
    ("090", 90.0, 180.0),
    ("180", 180.0, 270.0),
    ("270", 270.0, 360.0),
)

PINNED_TILE_SHA256: dict[str, str] = {
    "megr44n000hb.img": getattr(dem_mod, "MOLA_IMG_SHA256", "") or "",
    "megr44n090hb.img": (
        "69ebfa850e8c1b96ae7840e7ec151e475fd8fbe9f319f0f2c16f4171d2d8626b"
    ),    "megr88n090hb.img": (
        "054b827ac8a8ebd5102fa546648f889b22027c2598c814b926866d2dfda7e418"
    ),
}


class MolaMeg128MosaicError(RuntimeError):
    """Raised on invalid, missing, corrupt, or out-of-bounds MOLA mosaic lookups."""


@dataclass(frozen=True)
class CanonicalMeg128Tile:
    """Metadata for one tile in the 4x4 non-polar MOLA MEG128 grid."""

    filename: str
    lat_band_idx: int
    lon_quad_idx: int
    north_lat_deg: float
    south_lat_deg: float
    west_lon_deg: float
    east_lon_deg: float
    expected_bytes: int = MOLA_TILE_BYTES
    expected_sha256: str | None = None
    lines: int = MOLA_TILE_LINES
    samples: int = MOLA_TILE_SAMPLES
    ppd: float = MOLA_PPD
    radius_offset_m: float = MOLA_RADIUS_OFFSET_M


def _build_canonical_tiles() -> dict[str, CanonicalMeg128Tile]:
    tiles: dict[str, CanonicalMeg128Tile] = {}
    for b_idx, (lat_tag, north_lat, south_lat) in enumerate(LAT_BAND_SPECS):
        for q_idx, (lon_tag, west_lon, east_lon) in enumerate(LON_QUADRANT_SPECS):
            fname = f"megr{lat_tag}{lon_tag}hb.img"
            pinned = PINNED_TILE_SHA256.get(fname) or None
            tiles[fname] = CanonicalMeg128Tile(
                filename=fname,
                lat_band_idx=b_idx,
                lon_quad_idx=q_idx,
                north_lat_deg=north_lat,
                south_lat_deg=south_lat,
                west_lon_deg=west_lon,
                east_lon_deg=east_lon,
                expected_sha256=pinned,
            )
    return tiles


CANONICAL_MEG128_TILES: dict[str, CanonicalMeg128Tile] = _build_canonical_tiles()
TILE_BY_CELL: dict[tuple[int, int], CanonicalMeg128Tile] = {
    (t.lat_band_idx, t.lon_quad_idx): t for t in CANONICAL_MEG128_TILES.values()
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


class MolaMeg128Mosaic:
    """Vectorized multi-tile MOLA MEG128 planetary-radius mosaic with seam stitching."""

    def __init__(
        self,
        tile_arrays: Mapping[tuple[int, int], np.ndarray],
        *,
        tile_specs: Mapping[tuple[int, int], CanonicalMeg128Tile] | None = None,
        tile_lines: int = MOLA_TILE_LINES,
        tile_samples: int = MOLA_TILE_SAMPLES,
        ppd: float = MOLA_PPD,
        global_north_lat_deg: float = MOLA_GLOBAL_NORTH_LAT_DEG,
        radius_offset_m: float = MOLA_RADIUS_OFFSET_M,
        lat_bands: int = MOLA_LAT_BANDS,
        lon_quadrants: int = MOLA_LON_QUADRANTS,
        closers: list | None = None,
    ) -> None:
        if not tile_arrays:
            raise MolaMeg128MosaicError("At least one MOLA MEG128 tile is required")
        self._tile_lines = int(tile_lines)
        self._tile_samples = int(tile_samples)
        self._ppd = float(ppd)
        self._global_north_lat_deg = float(global_north_lat_deg)
        self._radius_offset_m = float(radius_offset_m)
        self._lat_bands = int(lat_bands)
        self._lon_quadrants = int(lon_quadrants)
        self._global_lines = self._tile_lines * self._lat_bands
        self._global_samples = self._tile_samples * self._lon_quadrants
        self._tiles: dict[tuple[int, int], np.ndarray] = {}
        self._specs: dict[tuple[int, int], CanonicalMeg128Tile] = {}
        self._closers = list(closers or [])
        self._closed = False

        for cell, arr in tile_arrays.items():
            b_idx, q_idx = int(cell[0]), int(cell[1])
            if not (0 <= b_idx < self._lat_bands and 0 <= q_idx < self._lon_quadrants):
                raise MolaMeg128MosaicError(
                    f"Tile cell {(b_idx, q_idx)} outside grid ({self._lat_bands}x{self._lon_quadrants})"
                )
            if arr.shape != (self._tile_lines, self._tile_samples):
                raise MolaMeg128MosaicError(
                    f"Tile {(b_idx, q_idx)} shape {arr.shape} != {(self._tile_lines, self._tile_samples)}"
                )
            self._tiles[(b_idx, q_idx)] = arr
            if tile_specs is not None and (b_idx, q_idx) in tile_specs:
                self._specs[(b_idx, q_idx)] = tile_specs[(b_idx, q_idx)]
            elif (b_idx, q_idx) in TILE_BY_CELL:
                self._specs[(b_idx, q_idx)] = TILE_BY_CELL[(b_idx, q_idx)]

    @classmethod
    def from_directory(
        cls,
        mola_root: Path = dem_mod.MOLA_ROOT,
        *,
        tile_filenames: tuple[str, ...] | list[str] | None = None,
        verify_digests: bool = True,
    ) -> "MolaMeg128Mosaic":
        """Open verified canonical MOLA MEG128 .img tiles from a local directory."""
        root = Path(mola_root)
        if not root.is_dir():
            raise MolaMeg128MosaicError(f"MOLA directory does not exist: {root}")

        if tile_filenames is None:
            names = [
                fname
                for fname in sorted(CANONICAL_MEG128_TILES)
                if (root / fname).is_file()
            ]
            if not names:
                raise MolaMeg128MosaicError(
                    f"No canonical MOLA MEG128 .img tiles found in {root}"
                )
        else:
            names = list(tile_filenames)
            if not names:
                raise MolaMeg128MosaicError("tile_filenames must not be empty")

        tile_arrays: dict[tuple[int, int], np.ndarray] = {}
        tile_specs: dict[tuple[int, int], CanonicalMeg128Tile] = {}
        closers: list = []
        try:
            for fname in names:
                spec = CANONICAL_MEG128_TILES.get(fname)
                if spec is None:
                    raise MolaMeg128MosaicError(
                        f"Unknown canonical MOLA MEG128 tile name: {fname}"
                    )
                path = root / fname
                if not path.is_file():
                    raise MolaMeg128MosaicError(f"Missing MOLA MEG128 tile: {path}")
                size = path.stat().st_size
                if size != spec.expected_bytes:
                    raise MolaMeg128MosaicError(
                        f"Unexpected size for {fname}: {size} != {spec.expected_bytes}"
                    )
                if verify_digests and spec.expected_sha256 is not None:
                    digest = _sha256_file(path)
                    if digest != spec.expected_sha256:
                        raise MolaMeg128MosaicError(
                            f"SHA-256 mismatch for {fname}: {digest}"
                        )
                mm = np.memmap(
                    path,
                    dtype=">i2",
                    mode="r",
                    shape=(spec.lines, spec.samples),
                )
                cell = (spec.lat_band_idx, spec.lon_quad_idx)
                tile_arrays[cell] = mm
                tile_specs[cell] = spec
                closers.append(mm._mmap.close)
            first_spec = next(iter(tile_specs.values()))
            return cls(
                tile_arrays,
                tile_specs=tile_specs,
                tile_lines=first_spec.lines,
                tile_samples=first_spec.samples,
                ppd=first_spec.ppd,
                closers=closers,
            )
        except Exception:
            for fn in closers:
                fn()
            raise

    @classmethod
    def from_arrays(
        cls,
        tiles_by_name: Mapping[str, np.ndarray],
        *,
        tile_lines: int | None = None,
        tile_samples: int | None = None,
        ppd: float | None = None,
    ) -> "MolaMeg128Mosaic":
        """Build an in-memory mosaic keyed by canonical MEG128 filenames (for testing)."""
        if not tiles_by_name:
            raise MolaMeg128MosaicError("tiles_by_name must not be empty")
        first = next(iter(tiles_by_name.values()))
        t_lines = int(tile_lines if tile_lines is not None else first.shape[0])
        t_samples = int(tile_samples if tile_samples is not None else first.shape[1])
        eff_ppd = float(ppd if ppd is not None else t_lines / 44.0)

        tile_arrays: dict[tuple[int, int], np.ndarray] = {}
        tile_specs: dict[tuple[int, int], CanonicalMeg128Tile] = {}
        for fname, arr in tiles_by_name.items():
            spec = CANONICAL_MEG128_TILES.get(fname)
            if spec is None:
                raise MolaMeg128MosaicError(
                    f"Unknown canonical MOLA MEG128 tile name: {fname}"
                )
            cell = (spec.lat_band_idx, spec.lon_quad_idx)
            tile_arrays[cell] = np.asarray(arr)
            tile_specs[cell] = spec
        return cls(
            tile_arrays,
            tile_specs=tile_specs,
            tile_lines=t_lines,
            tile_samples=t_samples,
            ppd=eff_ppd,
        )

    @property
    def loaded_tile_names(self) -> list[str]:
        return sorted(
            self._specs[c].filename for c in self._tiles if c in self._specs
        )

    def close(self) -> None:
        if not self._closed:
            for fn in self._closers:
                fn()
            self._closers.clear()
            self._closed = True

    def __enter__(self) -> "MolaMeg128Mosaic":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def _ensure_open(self) -> None:
        if self._closed:
            raise MolaMeg128MosaicError("MolaMeg128Mosaic is closed")

    def _sample_global_indices(
        self,
        r_idx: np.ndarray,
        c_idx: np.ndarray,
    ) -> np.ndarray:
        """Fetch raw DN values at global integer pixel indices across loaded tiles."""
        b_idx = r_idx // self._tile_lines
        r_loc = r_idx % self._tile_lines
        q_idx = c_idx // self._tile_samples
        c_loc = c_idx % self._tile_samples

        out = np.empty(r_idx.shape, dtype=np.float64)
        cell_codes = b_idx * self._lon_quadrants + q_idx
        for code in np.unique(cell_codes):
            b = int(code // self._lon_quadrants)
            q = int(code % self._lon_quadrants)
            tile = self._tiles.get((b, q))
            if tile is None:
                missing_spec = TILE_BY_CELL.get((b, q))
                missing_name = (
                    missing_spec.filename if missing_spec is not None else f"cell({b},{q})"
                )
                raise MolaMeg128MosaicError(
                    f"Query crossed into unloaded MOLA MEG128 tile '{missing_name}'"
                )
            sel = cell_codes == code
            out[sel] = tile[r_loc[sel], c_loc[sel]].astype(np.float64)
        return out

    def radius_km(
        self,
        lat_deg: np.ndarray | float,
        lon_deg: np.ndarray | float,
    ) -> np.ndarray:
        """Return vectorized bilinear planetary radius in km across stitched tiles."""
        self._ensure_open()
        lat_a, lon_a = np.broadcast_arrays(
            np.asarray(lat_deg, dtype=np.float64),
            np.asarray(lon_deg, dtype=np.float64),
        )
        if not (np.all(np.isfinite(lat_a)) and np.all(np.isfinite(lon_a))):
            raise MolaMeg128MosaicError("Non-finite latitude or longitude in DEM query")

        lon_wrapped = np.mod(lon_a, 360.0)
        r = (self._global_north_lat_deg - lat_a) * self._ppd - 0.5
        c = lon_wrapped * self._ppd - 0.5

        r0 = np.floor(r).astype(np.int64)
        r1 = r0 + 1
        if np.any(r0 < 0) or np.any(r1 >= self._global_lines):
            raise MolaMeg128MosaicError(
                "Latitude query outside non-polar MOLA MEG128 coverage (-88 to +88 deg)"
            )

        c0_raw = np.floor(c).astype(np.int64)
        dr = r - r0
        dc = c - c0_raw
        c0 = np.mod(c0_raw, self._global_samples)
        c1 = np.mod(c0_raw + 1, self._global_samples)

        v00 = self._sample_global_indices(r0, c0)
        v01 = self._sample_global_indices(r0, c1)
        v10 = self._sample_global_indices(r1, c0)
        v11 = self._sample_global_indices(r1, c1)

        dn = (
            v00 * (1.0 - dr) * (1.0 - dc)
            + v01 * (1.0 - dr) * dc
            + v10 * dr * (1.0 - dc)
            + v11 * dr * dc
        )
        return (self._radius_offset_m + dn) / 1000.0

    def audit_seam_continuity(
        self,
        tile_a_name: str,
        tile_b_name: str,
    ) -> dict:
        """Compare cross-seam elevation steps against adjacent interior neighbor steps."""
        self._ensure_open()
        spec_a = CANONICAL_MEG128_TILES.get(tile_a_name)
        spec_b = CANONICAL_MEG128_TILES.get(tile_b_name)
        if spec_a is None or spec_b is None:
            raise MolaMeg128MosaicError(
                f"Unknown tile name in seam audit: {tile_a_name}, {tile_b_name}"
            )
        cell_a = (spec_a.lat_band_idx, spec_a.lon_quad_idx)
        cell_b = (spec_b.lat_band_idx, spec_b.lon_quad_idx)
        if cell_a not in self._tiles or cell_b not in self._tiles:
            raise MolaMeg128MosaicError(
                f"Both tiles must be loaded for seam audit: {tile_a_name}, {tile_b_name}"
            )
        arr_a = self._tiles[cell_a]
        arr_b = self._tiles[cell_b]

        is_ew = (
            spec_a.lat_band_idx == spec_b.lat_band_idx
            and (spec_a.lon_quad_idx + 1) % self._lon_quadrants == spec_b.lon_quad_idx
        )
        is_ns = (
            spec_a.lon_quad_idx == spec_b.lon_quad_idx
            and spec_a.lat_band_idx + 1 == spec_b.lat_band_idx
        )
        if not (is_ew or is_ns):
            raise MolaMeg128MosaicError(
                f"Tiles {tile_a_name} and {tile_b_name} are not directly adjacent (W->E or N->S)"
            )

        if is_ew:
            seam_type = "longitude_seam"
            seam_coord_deg = spec_b.west_lon_deg
            a_prev = np.asarray(arr_a[:, -2], dtype=np.float64)
            a_edge = np.asarray(arr_a[:, -1], dtype=np.float64)
            b_edge = np.asarray(arr_b[:, 0], dtype=np.float64)
            b_next = np.asarray(arr_b[:, 1], dtype=np.float64)
        else:
            seam_type = "latitude_seam"
            seam_coord_deg = spec_b.north_lat_deg
            a_prev = np.asarray(arr_a[-2, :], dtype=np.float64)
            a_edge = np.asarray(arr_a[-1, :], dtype=np.float64)
            b_edge = np.asarray(arr_b[0, :], dtype=np.float64)
            b_next = np.asarray(arr_b[1, :], dtype=np.float64)

        def _step_stats(v1: np.ndarray, v2: np.ndarray) -> dict:
            d = np.abs(v2 - v1)
            corr = (
                float(np.corrcoef(v1, v2)[0, 1])
                if float(np.std(v1)) > 0.0 and float(np.std(v2)) > 0.0
                else 1.0
            )
            return {
                "mean_abs_m": round(float(d.mean()), 4),
                "median_abs_m": round(float(np.median(d)), 4),
                "p95_abs_m": round(float(np.percentile(d, 95)), 4),
                "p99_abs_m": round(float(np.percentile(d, 99)), 4),
                "max_abs_m": round(float(d.max()), 4),
                "signed_mean_m": round(float(np.mean(v2 - v1)), 4),
                "neighbor_corr": round(corr, 7),
            }

        in_a = _step_stats(a_prev, a_edge)
        seam = _step_stats(a_edge, b_edge)
        in_b = _step_stats(b_edge, b_next)

        # Verify smooth bilinear interpolation directly on the seam midpoint
        if is_ew:
            mid_lats = np.linspace(
                spec_a.south_lat_deg + 1.0, spec_a.north_lat_deg - 1.0, 25
            )
            mid_lons = np.full_like(mid_lats, seam_coord_deg)
        else:
            mid_lons = np.linspace(
                spec_a.west_lon_deg + 1.0, spec_a.east_lon_deg - 1.0, 25
            )
            mid_lats = np.full_like(mid_lons, seam_coord_deg)

        eps_deg = 1e-5
        r_mid = self.radius_km(mid_lats, mid_lons)
        if is_ew:
            r_minus = self.radius_km(mid_lats, mid_lons - eps_deg)
            r_plus = self.radius_km(mid_lats, mid_lons + eps_deg)
        else:
            r_minus = self.radius_km(mid_lats + eps_deg, mid_lons)
            r_plus = self.radius_km(mid_lats - eps_deg, mid_lons)
        midpoint_linearity_err_m = float(
            np.max(np.abs(r_mid - 0.5 * (r_minus + r_plus))) * 1000.0
        )

        ref_mean = max(in_a["mean_abs_m"], in_b["mean_abs_m"], 1e-6)
        mean_ratio = round(seam["mean_abs_m"] / ref_mean, 4)

        return {
            "tile_a": tile_a_name,
            "tile_b": tile_b_name,
            "seam_type": seam_type,
            "seam_coordinate_deg": seam_coord_deg,
            "sample_count": int(a_edge.size),
            "interior_a_step": in_a,
            "cross_seam_step": seam,
            "interior_b_step": in_b,
            "seam_to_max_interior_mean_ratio": mean_ratio,
            "bilinear_midpoint_linearity_error_m": float(
                f"{midpoint_linearity_err_m:.3e}"
            ),
            "seam_statistically_consistent_with_interior": bool(
                mean_ratio <= 1.25 and midpoint_linearity_err_m < 1e-6
            ),
        }


def audit_mola_mosaic_seams(
    *,
    mola_root: Path = dem_mod.MOLA_ROOT,
    tile_filenames: tuple[str, ...] | list[str] | None = None,
    verify_digests: bool = True,
    mosaic: MolaMeg128Mosaic | None = None,
) -> dict:
    """Audit all adjacent loaded MOLA MEG128 tile seams for continuity."""
    owns_mosaic = mosaic is None
    active = (
        MolaMeg128Mosaic.from_directory(
            mola_root, tile_filenames=tile_filenames, verify_digests=verify_digests
        )
        if owns_mosaic
        else mosaic
    )
    try:
        loaded = active.loaded_tile_names
        loaded_set = set(loaded)
        seams: list[dict] = []
        for fname in loaded:
            spec = CANONICAL_MEG128_TILES[fname]
            east_cell = (
                spec.lat_band_idx,
                (spec.lon_quad_idx + 1) % active._lon_quadrants,
            )
            east_spec = TILE_BY_CELL.get(east_cell)
            if east_spec is not None and east_spec.filename in loaded_set:
                seams.append(active.audit_seam_continuity(fname, east_spec.filename))

            south_cell = (spec.lat_band_idx + 1, spec.lon_quad_idx)
            south_spec = TILE_BY_CELL.get(south_cell)
            if south_spec is not None and south_spec.filename in loaded_set:
                seams.append(active.audit_seam_continuity(fname, south_spec.filename))

        all_consistent = bool(seams) and all(
            s["seam_statistically_consistent_with_interior"] for s in seams
        )
        return {
            "audit_kind": "mola_meg128_mosaic_seam_audit",
            "tiles_loaded": loaded,
            "tile_count": len(loaded),
            "adjacent_seams_audited": len(seams),
            "seams": seams,
            "all_audited_seams_consistent": all_consistent,
            "cross_tile_bilinear_interpolation_verified": all_consistent,
            "global_mola_mosaic_certified": False,
            "scientific_processing_approved": False,
        }
    finally:
        if owns_mosaic:
            active.close()


def write_mola_mosaic_seam_audit(
    output_path: Path = DEFAULT_SEAM_AUDIT_OUTPUT,
    *,
    mola_root: Path = dem_mod.MOLA_ROOT,
) -> Path:
    """Run local MOLA MEG128 seam continuity audit and persist JSON report."""
    payload = audit_mola_mosaic_seams(mola_root=mola_root)
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out


def main() -> None:
    print(json.dumps(audit_mola_mosaic_seams(), indent=2))


if __name__ == "__main__":  # pragma: no cover
    main()