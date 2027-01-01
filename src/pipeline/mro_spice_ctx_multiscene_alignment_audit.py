"""Multi-scene, multi-tile, multi-mode MRO CTX SPICE/DEM alignment audit.

Generalizes SPICE/DEM-projected and ctxcal.txt-calibrated alignment across:
  - Multiple MOLA MEG128 tiles (megr44n000hb: 0-90E, megr44n090hb: 90-180E)
  - Multiple CTX readout modes (full 5056-wide sum=1, truncated 4096-wide sum=1,
    and windowed 1280-wide SPATIAL_SUMMING=2 with SAMPLE_FIRST_PIXEL=1248)
  - Zero-spline exact per-block-line SPICE (spkpos + pxform) paired with
    direct vectorized ray-to-DEM intersection across every CTX sub-block.

Does not certify native CTX pixel registration, historical radiometric
accuracy, USGS ISIS parity, or scientific processing approval.
"""

from dataclasses import dataclass
import base64
import hashlib
import json
import math
from pathlib import Path
from typing import Callable

import numpy as np

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mola_meg128_mosaic as mosaic_mod
from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_ctx_mola_alignment_diagnostic as diag_mod
from src.pipeline import mro_spice_ctx_warped_alignment_audit as warped_mod


MRO_SC_ID = -74
BLOCK_SIZE = 16
EDGE_TRIM_PX = 16
MAX_SHIFT_PX = 8
MAX_SINCPT_CLOSURE_ERROR_M = 1e-3
MAX_RADIAL_RESIDUAL_M = 1e-3
LOW_RELIEF_THRESHOLD_KM = 0.25
PREVIEW_MAX_DIM = 220

MOLA_TILE_LINES = 5632
MOLA_TILE_SAMPLES = 11520
MOLA_TILE_BYTES = MOLA_TILE_LINES * MOLA_TILE_SAMPLES * 2
MOLA_NORTH_LAT_DEG = 44.0
MOLA_PPD = 128.0
MOLA_RADIUS_OFFSET_M = 3396000.0
DEFAULT_OUTPUT_PATH = edr_mod.CTX_ODE_ROOT / "ctx_multiscene_alignment_audit.json"

CTXDEC_SHA256 = "11f64082ff7c16104497ec31325e2dc2e0e7d38cc3121b8d67cbf2bf81c11882"
CTXFLAT_SHA256 = "536a358ff885c89bf0576c15b1df1abb298afb666ddd31184fda82f800ae0877"
DARK_EVEN_SUM1 = np.array([0, 2, 4, 6, 8, 10, 12], dtype=np.int64)
DARK_ODD_SUM1 = np.array([1, 3, 5, 7, 9, 11, 13, 15], dtype=np.int64)
DARK_EVEN_SUM2 = np.array([0, 2, 4, 6], dtype=np.int64)
DARK_ODD_SUM2 = np.array([1, 3, 5, 7], dtype=np.int64)


class CTXMultiSceneAlignmentAuditError(RuntimeError):
    """Invalid multi-scene SPICE/DEM alignment inputs, checksums, or raycasts."""


@dataclass(frozen=True)
class MolaTileSpec:
    """Verified metadata specification for a MOLA MEG128 planetary-radius tile."""

    filename: str
    expected_bytes: int
    expected_sha256: str | None
    lines: int
    samples: int
    north_lat_deg: float
    west_lon_deg: float
    ppd: float = MOLA_PPD
    radius_offset_m: float = MOLA_RADIUS_OFFSET_M


@dataclass(frozen=True)
class CTXOpticalParameters:
    """IK optical calibration parameters supporting arbitrary real detector samples."""

    boresight_sample: float
    boresight_line: float
    focal_length_mm: float
    od_k: tuple[float, float, float]
    transx: tuple[float, float, float]
    transy: tuple[float, float, float]

    def ray_vector_from_detector_sample(self, detector_sample: float) -> np.ndarray:
        """Return normalized MRO_CTX camera ray for a real detector_sample in [0.5, 5000.5]."""
        if not math.isfinite(detector_sample) or not (0.5 <= detector_sample <= 5000.5):
            raise CTXMultiSceneAlignmentAuditError(
                f"Detector sample out of physical CCD bounds [0.5, 5000.5]: {detector_sample}"
            )
        cs = detector_sample - self.boresight_sample
        cl = 0.0 - self.boresight_line
        xd = self.transx[0] + self.transx[1] * cs + self.transx[2] * cl
        yd = self.transy[0] + self.transy[1] * cs + self.transy[2] * cl
        r2 = xd * xd + yd * yd
        frac = self.od_k[0] + r2 * (self.od_k[1] + r2 * self.od_k[2])
        ux = xd * (1.0 - frac)
        uy = yd * (1.0 - frac)
        vec = np.array([ux, uy, self.focal_length_mm], dtype=np.float64)
        return vec / float(np.linalg.norm(vec))


@dataclass(frozen=True)
class CTXSceneSpec:
    """Verified metadata specification for a MROX_0005 CTX EDR observation."""

    product_id: str
    edr_filename: str
    expected_bytes: int
    expected_sha256: str
    expected_checksum_hex: str
    lines: int
    samples: int
    sclk_start: str
    line_exposure_ms: float
    verification_points: tuple[tuple[int, int], ...]
    rationale_desc: str
    archived_emission_deg: float
    archived_incidence_deg: float
    mola_tile: str = dem_mod.MOLA_IMG_NAME
    label_records: int = 1
    spatial_summing: int = 1
    sample_first_pixel: int = 0
    active_col_start: int = 38
    active_col_end: int = 5038
    edge_trim_px: int = EDGE_TRIM_PX
    block_size: int = BLOCK_SIZE


DEFAULT_MOLA_TILES: dict[str, MolaTileSpec] = {
    "megr44n000hb.img": MolaTileSpec(
        filename="megr44n000hb.img",
        expected_bytes=MOLA_TILE_BYTES,
        expected_sha256=getattr(dem_mod, "MOLA_IMG_SHA256", None),
        lines=MOLA_TILE_LINES,
        samples=MOLA_TILE_SAMPLES,
        north_lat_deg=44.0,
        west_lon_deg=0.0,
    ),
    "megr44n090hb.img": MolaTileSpec(
        filename="megr44n090hb.img",
        expected_bytes=MOLA_TILE_BYTES,
        expected_sha256=(
            "69ebfa850e8c1b96ae7840e7ec151e475fd8fbe9f319f0f2c16f4171d2d8626b"
        ),
        lines=MOLA_TILE_LINES,
        samples=MOLA_TILE_SAMPLES,
        north_lat_deg=44.0,
        west_lon_deg=90.0,
    ),
}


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
        verification_points=(
            (1493, 975),
            (2688, 2225),
            (4480, 3475),
            (5674, 4100),
        ),
        rationale_desc="Terrain south of Nili Fossae",
        archived_emission_deg=8.32,
        archived_incidence_deg=46.65,
        mola_tile="megr44n000hb.img",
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
        verification_points=(
            (1344, 975),
            (4928, 2225),
            (8512, 3475),
            (12096, 1600),
            (15680, 2850),
            (19264, 4100),
        ),
        rationale_desc="Henry Crater rim",
        archived_emission_deg=15.95,
        archived_incidence_deg=49.24,
        mola_tile="megr44n000hb.img",
    ),
    CTXSceneSpec(
        product_id="T01_000867_2005_XN_20N204W",
        edr_filename="T01_000867_2005_XN_20N204W.IMG",
        expected_bytes=20_975_616,
        expected_sha256=(
            "33f2b0fe6621ceaee9446aa298562bb8607f62e453ff1ed4e4a5a9ac9a653b57"
        ),
        expected_checksum_hex="0x79843CF6",
        lines=5120,
        samples=4096,
        sclk_start="0844306728:072",
        line_exposure_ms=1.877,
        verification_points=(
            (1066, 800),
            (2346, 2050),
            (3626, 3300),
        ),
        rationale_desc="Flows east of Elysium Rise",
        archived_emission_deg=0.60,
        archived_incidence_deg=47.21,
        mola_tile="megr44n090hb.img",
        label_records=1,
        spatial_summing=1,
        sample_first_pixel=0,
        active_col_start=38,
        active_col_end=4096,
        edge_trim_px=16,
    ),
    CTXSceneSpec(
        product_id="T01_000880_2033_XN_23N199W",
        edr_filename="T01_000880_2033_XN_23N199W.IMG",
        expected_bytes=81_267_200,
        expected_sha256=(
            "b3037cc9bdcb6399608df79e1cd6eb252f9dd4cd215a6693296d01c7f5cb9805"
        ),
        expected_checksum_hex="0x934C7A3C",
        lines=63488,
        samples=1280,
        sclk_start="0844394116:223",
        line_exposure_ms=1.884,
        verification_points=(
            (5208, 250),
            (18104, 560),
            (31496, 875),
            (44888, 405),
            (57784, 1030),
        ),
        rationale_desc="Terrain north of Cerberus",
        archived_emission_deg=0.09,
        archived_incidence_deg=46.61,
        mola_tile="megr44n090hb.img",
        label_records=2,
        spatial_summing=2,
        sample_first_pixel=1248,
        active_col_start=8,
        active_col_end=1280,
        edge_trim_px=8,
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


def _align_ctxflat_for_mode(
    flat_5056: np.ndarray,
    *,
    samples: int,
    spatial_summing: int,
    sample_first_pixel: int,
) -> np.ndarray:
    """Align and pair-average ctxflat.txt per ctxcal.txt Rules 2 and 3."""
    if spatial_summing not in (1, 2):
        raise CTXMultiSceneAlignmentAuditError(
            f"Unsupported SPATIAL_SUMMING={spatial_summing} (expected 1 or 2)"
        )
    if sample_first_pixel < 0:
        raise CTXMultiSceneAlignmentAuditError(
            f"Invalid negative SAMPLE_FIRST_PIXEL={sample_first_pixel}"
        )
    if sample_first_pixel == 0:
        start_idx = 0
    else:
        start_idx = sample_first_pixel - 16
        if start_idx < 0:
            raise CTXMultiSceneAlignmentAuditError(
                f"SAMPLE_FIRST_PIXEL={sample_first_pixel} yields negative flat start"
            )

    end_idx = start_idx + samples * spatial_summing
    if end_idx > len(flat_5056):
        raise CTXMultiSceneAlignmentAuditError(
            f"Aligned ctxflat span [{start_idx}:{end_idx}) exceeds {len(flat_5056)}"
        )
    aligned = flat_5056[start_idx:end_idx]
    if spatial_summing == 1:
        return aligned.copy()
    return aligned.reshape(samples, spatial_summing).mean(axis=1)


def _detector_sample_for_stored_col(
    stored_col: float,
    *,
    spatial_summing: int,
    sample_first_pixel: int,
) -> float:
    """Map stored 0-based column index to 1-based IK detector_sample (ConvA)."""
    full_start = (sample_first_pixel - 16) if sample_first_pixel > 0 else 0
    full_center = full_start + spatial_summing * float(stored_col) + 0.5 * (
        spatial_summing - 1
    )
    return full_center - 37.0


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
    offset = spec.label_records * spec.samples
    expected_layout = offset + spec.lines * spec.samples
    if size != expected_layout:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} byte size {size} != (lines+label_records)*samples ({expected_layout})"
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
        offset=offset,
        shape=(spec.lines, spec.samples),
    )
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
        "label_records": spec.label_records,
        "sha256": sha,
        "pds3_checksum_hex": computed_hex,
        "checksum_verified": True,
    }


def _calibrate_chunked_blocks(
    raw_u8: np.ndarray,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
    *,
    spatial_summing: int = 1,
    sample_first_pixel: int = 0,
    active_col_start: int = 38,
    active_col_end: int = 5038,
    block_size: int = BLOCK_SIZE,
    edge_trim: int = EDGE_TRIM_PX,
    chunk_blocks: int = 64,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, dict, str]:
    """Stream mode-aware ctxcal.txt radiometry into anti-aliased blocks + profiles."""
    if raw_u8.ndim != 2:
        raise CTXMultiSceneAlignmentAuditError(
            f"Expected 2D EDR array, got {raw_u8.shape}"
        )
    lines, samples = int(raw_u8.shape[0]), int(raw_u8.shape[1])
    if samples < 64 or active_col_end > samples or active_col_start >= active_col_end:
        raise CTXMultiSceneAlignmentAuditError(
            f"Invalid active column window [{active_col_start}:{active_col_end}) for width {samples}"
        )
    if lines < block_size or lines % block_size != 0:
        raise CTXMultiSceneAlignmentAuditError(
            f"Line count {lines} must be a positive multiple of {block_size}"
        )

    flat_mode = _align_ctxflat_for_mode(
        flat_5056,
        samples=samples,
        spatial_summing=spatial_summing,
        sample_first_pixel=sample_first_pixel,
    )
    s_start = active_col_start + edge_trim
    usable_width = active_col_end - active_col_start - 2 * edge_trim
    n_s_blk = usable_width // block_size
    if n_s_blk <= 0:
        raise CTXMultiSceneAlignmentAuditError(
            f"No usable blocks in active width {usable_width} with block_size={block_size}"
        )
    s_end = s_start + n_s_blk * block_size
    n_l_blk = lines // block_size

    flat_slice = flat_mode[s_start:s_end]
    if not np.all(flat_slice > 0.0):
        raise CTXMultiSceneAlignmentAuditError(
            f"Non-positive aligned flat divisor inside [{s_start}:{s_end})"
        )

    dark_even = DARK_EVEN_SUM1 if spatial_summing == 1 else DARK_EVEN_SUM2
    dark_odd = DARK_ODD_SUM1 if spatial_summing == 1 else DARK_ODD_SUM2
    dark_cols_span = 16 if spatial_summing == 1 else 8

    dark_all_zero = bool(np.all(raw_u8[:: max(1, lines // 128), :dark_cols_span] == 0))
    dark_mode = (
        "skipped_zero_filled_dark_columns"
        if dark_all_zero
        else "even_odd_line_subtracted"
    )

    raw_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)
    dark_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)
    cal_blk = np.empty((n_l_blk, n_s_blk), dtype=np.float64)

    prof_len = s_end - s_start
    prof_raw = np.zeros(prof_len, dtype=np.float64)
    prof_dark = np.zeros(prof_len, dtype=np.float64)
    prof_cal = np.zeros(prof_len, dtype=np.float64)

    for b0 in range(0, n_l_blk, chunk_blocks):
        b1 = min(n_l_blk, b0 + chunk_blocks)
        chunk_u8 = np.asarray(
            raw_u8[b0 * block_size : b1 * block_size, :], dtype=np.uint8
        )
        dec = dec_lut[chunk_u8]
        dark_sub = dec.copy()
        if not dark_all_zero:
            even_d = dec[:, dark_even].mean(axis=1, keepdims=True)
            odd_d = dec[:, dark_odd].mean(axis=1, keepdims=True)
            dark_sub[:, 0::2] -= even_d
            dark_sub[:, 1::2] -= odd_d

        r_sub = chunk_u8[:, s_start:s_end].astype(np.float64)
        d_sub = dark_sub[:, s_start:s_end]
        c_sub = d_sub / flat_slice

        prof_raw += r_sub.sum(axis=0, dtype=np.float64)
        prof_dark += d_sub.sum(axis=0, dtype=np.float64)
        prof_cal += c_sub.sum(axis=0, dtype=np.float64)

        nb = b1 - b0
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
    third = prof_len // 3
    edge_w = min(32, prof_len)

    def _summarize(p: np.ndarray) -> dict:
        return {
            "left_third_mean": round(float(p[:third].mean()), 4),
            "center_third_mean": round(float(p[third : 2 * third].mean()), 4),
            "right_third_mean": round(float(p[2 * third :].mean()), 4),
            "left_edge_mean": round(float(p[:edge_w].mean()), 4),
            "right_edge_mean": round(float(p[-edge_w:].mean()), 4),
        }

    profiles = {
        "evaluated_stored_col_span": [s_start, s_end],
        "dark_reference_mode": dark_mode,
        "raw_sqroot": _summarize(prof_raw),
        "decomp_dark_sub": _summarize(prof_dark),
        "cal_full_flat": _summarize(prof_cal),
    }
    return raw_blk, dark_blk, cal_blk, profiles, dark_mode


def _make_meg128_radius_fn(
    mola_img_path: Path,
    *,
    tile_spec: MolaTileSpec | None = None,
    verify_digest: bool = True,
) -> tuple[Callable[[np.ndarray, np.ndarray], np.ndarray], Callable[[], None]]:
    """Open verified MEG128 tile and return vectorized bilinear radius lookup."""
    spec = tile_spec or DEFAULT_MOLA_TILES["megr44n000hb.img"]
    if not mola_img_path.is_file():
        raise CTXMultiSceneAlignmentAuditError(
            f"Missing MOLA MEG128 file: {mola_img_path}"
        )
    if mola_img_path.stat().st_size != spec.expected_bytes:
        raise CTXMultiSceneAlignmentAuditError(
            f"Unexpected MOLA MEG128 size for {spec.filename}: {mola_img_path.stat().st_size}"
        )
    if verify_digest and spec.expected_sha256 is not None:
        if _sha256_file(mola_img_path) != spec.expected_sha256:
            raise CTXMultiSceneAlignmentAuditError(
                f"MOLA MEG128 SHA-256 mismatch for {spec.filename}"
            )
    mola_raw = np.memmap(
        mola_img_path,
        dtype=">i2",
        mode="r",
        shape=(spec.lines, spec.samples),
    )

    def radius_km_vec(lat_deg: np.ndarray, lon_deg: np.ndarray) -> np.ndarray:
        lat_a = np.asarray(lat_deg, dtype=np.float64)
        lon_a = np.asarray(lon_deg, dtype=np.float64) % 360.0
        r = (spec.north_lat_deg - lat_a) * spec.ppd - 0.5
        c = (lon_a - spec.west_lon_deg) * spec.ppd - 0.5
        r0 = np.floor(r).astype(np.int64)
        c0 = np.floor(c).astype(np.int64)
        if (
            np.any(r0 < 0)
            or np.any(r0 + 1 >= spec.lines)
            or np.any(c0 < 0)
            or np.any(c0 + 1 >= spec.samples)
        ):
            raise CTXMultiSceneAlignmentAuditError(
                f"Ray query fell outside {spec.filename} bounds"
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
        return (spec.radius_offset_m + dn) / 1000.0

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


def _downsample_grid_nearest(
    arr: np.ndarray,
    target_rows: int,
    target_cols: int,
) -> np.ndarray:
    """Deterministic nearest-index downsampling preserving exact array dtype."""
    src_rows, src_cols = arr.shape
    if src_rows == target_rows and src_cols == target_cols:
        return arr
    r_idx = np.linspace(0, src_rows - 1, target_rows).round().astype(np.int64)
    c_idx = np.linspace(0, src_cols - 1, target_cols).round().astype(np.int64)
    return arr[np.ix_(r_idx, c_idx)]


def _build_workbench_preview(
    *,
    ctx_dem_cal: np.ndarray,
    m_dem: np.ndarray,
    cal_dem_grad: np.ndarray,
    m_dem_g: np.ndarray,
    lambert: np.ndarray,
    lam_grad: np.ndarray,
    patch_km: np.ndarray,
    max_dim: int = PREVIEW_MAX_DIM,
) -> dict:
    """Encode compact uint8 base64 preview layers for /workbench (within 1 MB cap)."""
    orig_rows, orig_cols = lambert.shape
    longest = max(orig_rows, orig_cols)
    if longest > max_dim:
        scale = max_dim / float(longest)
        p_rows = max(16, int(round(orig_rows * scale)))
        p_cols = max(16, int(round(orig_cols * scale)))
    else:
        p_rows, p_cols = orig_rows, orig_cols

    c_cal = _downsample_grid_nearest(ctx_dem_cal, p_rows, p_cols)
    c_msk = _downsample_grid_nearest(m_dem, p_rows, p_cols)
    c_grd = _downsample_grid_nearest(cal_dem_grad, p_rows, p_cols)
    c_gmsk = _downsample_grid_nearest(m_dem_g, p_rows, p_cols)
    m_lam = _downsample_grid_nearest(lambert, p_rows, p_cols)
    m_elv = _downsample_grid_nearest(patch_km, p_rows, p_cols)
    m_grd = _downsample_grid_nearest(lam_grad, p_rows, p_cols)

    return {
        "rows": p_rows,
        "cols": p_cols,
        "orig_rows": orig_rows,
        "orig_cols": orig_cols,
        "stride_y": round(orig_rows / float(p_rows), 6),
        "stride_x": round(orig_cols / float(p_cols), 6),
        "mola_scale_km_per_px": diag_mod.MOLA_SCALE_KM_PER_PX,
        "layers_u8_b64": {
            "ctx_warped_cal": warped_mod._to_masked_u8_b64(c_cal, c_msk),
            "ctx_warped_mask": base64.b64encode(
                (c_msk.astype(np.uint8) * 255).tobytes()
            ).decode("ascii"),
            "mola_lambert": diag_mod._to_u8_b64(m_lam, p_low=0.0, p_high=100.0),
            "mola_elevation": diag_mod._to_u8_b64(m_elv, p_low=0.0, p_high=100.0),
            "ctx_warped_grad": warped_mod._to_masked_u8_b64(c_grd, c_gmsk),
            "ctx_warped_grad_mask": base64.b64encode(
                (c_gmsk.astype(np.uint8) * 255).tobytes()
            ).decode("ascii"),
            "mola_lambert_grad": diag_mod._to_u8_b64(
                m_grd, p_low=1.0, p_high=99.0
            ),
        },
    }


def _orientation_checks(
    ctx_layer: np.ndarray,
    mask: np.ndarray,
    target_layer: np.ndarray,
) -> list[dict]:
    """Run 5 orientation sanity checks against a reference MOLA surface layer."""
    n_rows, n_cols = target_layer.shape
    cases = (
        ("unrotated", ctx_layer, mask),
        ("flip_y", ctx_layer[::-1, :], mask[::-1, :]),
        ("flip_x", ctx_layer[:, ::-1], mask[:, ::-1]),
        ("rot90_ccw", np.rot90(ctx_layer, 1), np.rot90(mask, 1)),
        ("rot90_cw", np.rot90(ctx_layer, -1), np.rot90(mask, -1)),
    )
    out = []
    for name, arr, msk in cases:
        if arr.shape != (n_rows, n_cols):
            r_idx = np.linspace(0, arr.shape[0] - 1, n_rows).round().astype(int)
            c_idx = np.linspace(0, arr.shape[1] - 1, n_cols).round().astype(int)
            arr = arr[np.ix_(r_idx, c_idx)]
            msk = msk[np.ix_(r_idx, c_idx)]
        surf = warped_mod._masked_shift_surface(
            arr, msk, target_layer, max_shift=MAX_SHIFT_PX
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
    optical_params: CTXOpticalParameters,
    radii_km: np.ndarray,
    radius_km_fn: Callable[[np.ndarray, np.ndarray], np.ndarray],
    tile_spec: MolaTileSpec,
    dec_lut: np.ndarray,
    flat_5056: np.ndarray,
    edr_dir: Path,
    edr_loader: Callable[[CTXSceneSpec], tuple[np.ndarray, dict]] | None = None,
) -> dict:
    """Evaluate exact SPICE/DEM raycast alignment and ctxcal.txt radiometry for one scene."""
    raw_u8, edr_meta = (
        edr_loader(spec)
        if edr_loader is not None
        else _verify_and_open_edr(edr_dir, spec)
    )
    try:
        raw_blk, dark_blk, cal_blk, profiles, dark_mode = _calibrate_chunked_blocks(
            raw_u8,
            dec_lut,
            flat_5056,
            spatial_summing=spec.spatial_summing,
            sample_first_pixel=spec.sample_first_pixel,
            active_col_start=spec.active_col_start,
            active_col_end=spec.active_col_end,
            block_size=spec.block_size,
            edge_trim=spec.edge_trim_px,
        )
    finally:
        mmap_obj = getattr(raw_u8, "_mmap", None)
        if mmap_obj is not None:
            mmap_obj.close()

    et0 = float(spice_api.scs2e(MRO_SC_ID, spec.sclk_start))
    line_period_s = spec.spatial_summing * spec.line_exposure_ms * 1e-3

    # Independent closure check: exact spkpos+pxform raycast vs spice.sincpt
    closure_errs: list[float] = []
    for li, sc in spec.verification_points:
        et = et0 + (li + 0.5) * line_period_s
        det_sample = _detector_sample_for_stored_col(
            float(sc),
            spatial_summing=spec.spatial_summing,
            sample_first_pixel=spec.sample_first_pixel,
        )
        ray_ctx = optical_params.ray_vector_from_detector_sample(det_sample)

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
        o_ex = sp_e_a - srf_a
        se_ex = float(np.linalg.norm(srf_a))
        ru_ex = srf_a / se_ex
        lat_ex, lon_ex, _ = _intersect_dem_vectorized(
            o_ex[None, :],
            ru_ex[None, :],
            np.array([se_ex], dtype=np.float64),
            radius_km_fn,
        )

        pos_mro, _ = spice_api.spkpos("MRO", et, "IAU_MARS", "NONE", "MARS")
        rot_ctx = np.asarray(
            spice_api.pxform("MRO_CTX", "IAU_MARS", et), dtype=np.float64
        )
        o_px = np.asarray(pos_mro, dtype=np.float64)[None, :]
        ru_px = rot_ctx @ ray_ctx
        ru_px = (ru_px / float(np.linalg.norm(ru_px)))[None, :]
        _, _, se_px = _intersect_ellipsoid_vectorized(o_px, ru_px, radii_km)
        lat_px, lon_px, _ = _intersect_dem_vectorized(
            o_px, ru_px, se_px, radius_km_fn
        )

        closure_errs.append(
            dem_mod._spherical_distance_m(
                float(lat_ex[0]),
                float(lon_ex[0]),
                float(lat_px[0]),
                float(lon_px[0]),
                float(radii_km[0]),
            )
        )

    max_closure_m = float(max(closure_errs))
    mean_closure_m = float(np.mean(closure_errs))
    if max_closure_m > MAX_SINCPT_CLOSURE_ERROR_M:
        raise CTXMultiSceneAlignmentAuditError(
            f"{spec.product_id} spkpos+pxform vs sincpt closure error "
            f"{max_closure_m:.6f} m > {MAX_SINCPT_CLOSURE_ERROR_M} m"
        )

    # Zero-spline exact per-block-line spkpos + pxform & per-block-col IK rays
    s_start, _s_end = profiles["evaluated_stored_col_span"]
    n_l_blk, n_s_blk = cal_blk.shape
    blk_lines = (
        np.arange(n_l_blk, dtype=np.float64) * spec.block_size
        + (spec.block_size - 1) / 2.0
    )
    blk_cols = (
        s_start
        + np.arange(n_s_blk, dtype=np.float64) * spec.block_size
        + (spec.block_size - 1) / 2.0
    )

    origins_l = np.empty((n_l_blk, 3), dtype=np.float64)
    rots_l = np.empty((n_l_blk, 3, 3), dtype=np.float64)
    for i, li in enumerate(blk_lines):
        et = et0 + (float(li) + 0.5) * line_period_s
        pos_mro, _ = spice_api.spkpos("MRO", et, "IAU_MARS", "NONE", "MARS")
        origins_l[i] = np.asarray(pos_mro, dtype=np.float64)
        rots_l[i] = np.asarray(
            spice_api.pxform("MRO_CTX", "IAU_MARS", et), dtype=np.float64
        )

    rays_ctx_s = np.empty((n_s_blk, 3), dtype=np.float64)
    for j, sc in enumerate(blk_cols):
        det_s = _detector_sample_for_stored_col(
            float(sc),
            spatial_summing=spec.spatial_summing,
            sample_first_pixel=spec.sample_first_pixel,
        )
        rays_ctx_s[j] = optical_params.ray_vector_from_detector_sample(det_s)

    orig_blk = origins_l[:, None, :]
    ray_blk = np.einsum("iab,jb->ija", rots_l, rays_ctx_s)
    ray_blk /= np.linalg.norm(ray_blk, axis=-1, keepdims=True)

    lat_e_blk, lon_e_blk, se_blk = _intersect_ellipsoid_vectorized(
        orig_blk, ray_blk, radii_km
    )
    lat_d_blk, lon_d_blk, max_rad_res_m = _intersect_dem_vectorized(
        orig_blk, ray_blk, se_blk, radius_km_fn
    )

    dlat_rad = np.radians(lat_d_blk - lat_e_blk)
    dlon_rad = np.radians(lon_d_blk - lon_e_blk) * np.cos(
        np.radians(0.5 * (lat_d_blk + lat_e_blk))
    )
    parallax_m = np.hypot(dlat_rad, dlon_rad) * float(radii_km[0]) * 1000.0

    pad_deg = 1.0 / tile_spec.ppd
    south_lat = float(min(lat_d_blk.min(), lat_e_blk.min())) - pad_deg
    north_lat = float(max(lat_d_blk.max(), lat_e_blk.max())) + pad_deg
    west_lon = float(min(lon_d_blk.min(), lon_e_blk.min())) - pad_deg
    east_lon = float(max(lon_d_blk.max(), lon_e_blk.max())) + pad_deg

    r_n = int(round((tile_spec.north_lat_deg - north_lat) * tile_spec.ppd))
    r_s = int(round((tile_spec.north_lat_deg - south_lat) * tile_spec.ppd))
    c_w = int(round((west_lon - tile_spec.west_lon_deg) * tile_spec.ppd))
    c_e = int(round((east_lon - tile_spec.west_lon_deg) * tile_spec.ppd))
    n_rows = r_s - r_n + 1
    n_cols = c_e - c_w + 1
    lats_1d = np.array(
        [
            tile_spec.north_lat_deg - (r_s - i + 0.5) / tile_spec.ppd
            for i in range(n_rows)
        ],
        dtype=np.float64,
    )
    lons_1d = np.array(
        [
            tile_spec.west_lon_deg + (c_w + j + 0.5) / tile_spec.ppd
            for j in range(n_cols)
        ],
        dtype=np.float64,
    )

    et_center = et0 + (0.5 * spec.lines) * line_period_s
    sun_pos, _ = spice_api.spkpos("SUN", et_center, "IAU_MARS", "LT+S", "MARS")
    sun_u = np.asarray(sun_pos, dtype=np.float64)
    sun_u /= np.linalg.norm(sun_u)

    patch_km, lambert, slopes_deg = _compute_lambertian_patch(
        lats_1d, lons_1d, sun_u, radius_km_fn
    )
    relief_km = float(patch_km.max() - patch_km.min())
    low_relief = relief_km < LOW_RELIEF_THRESHOLD_KM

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
            ctx_dem_cal, m_dem, lambert, max_shift=MAX_SHIFT_PX, include_grid=True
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
            cal_dem_grad, m_dem_g, lam_grad, max_shift=MAX_SHIFT_PX, include_grid=True
        ),
    }

    ori_lam = _orientation_checks(ctx_dem_cal, m_dem, lambert)
    ori_grad = _orientation_checks(cal_dem_grad, m_dem_g, lam_grad)
    best_ori_lam = max(ori_lam, key=lambda o: o["best_corr"])["orientation"]
    best_ori_grad = max(ori_grad, key=lambda o: o["best_corr"])["orientation"]

    dem_cal = comparisons["spice_dem_cal_vs_lambert"]
    ell_cal = comparisons["spice_ellipsoid_cal_vs_lambert"]
    dem_hp = comparisons["spice_dem_cal_hp_vs_lam_hp"]
    dem_grad = comparisons["spice_dem_cal_grad_vs_lam_grad"]

    zero_local_contrast = all(
        c["best_shift"]["dy"] == 0 and c["best_shift"]["dx"] == 0
        for c in (dem_hp, dem_grad)
    )
    zero_all_cal = (
        dem_cal["best_shift"]["dy"] == 0
        and dem_cal["best_shift"]["dx"] == 0
        and zero_local_contrast
    )

    return {
        "product_id": spec.product_id,
        "rationale_desc": spec.rationale_desc,
        "mola_tile": spec.mola_tile,
        "detector_mode": {
            "lines": spec.lines,
            "samples": spec.samples,
            "spatial_summing": spec.spatial_summing,
            "sample_first_pixel": spec.sample_first_pixel,
            "dark_reference_mode": dark_mode,
        },
        "archived_angles_deg": {
            "emission": spec.archived_emission_deg,
            "incidence": spec.archived_incidence_deg,
        },
        "edr_integrity": edr_meta,
        "projection_model": {
            "method": "exact_per_block_line_spkpos_pxform_plus_direct_vectorized_dem_raycast",
            "timing_convention": "modeled_center_scaled_by_spatial_summing",
            "aberration_correction": "NONE",
            "exact_block_lines_evaluated": int(n_l_blk),
            "exact_block_cols_evaluated": int(n_s_blk),
            "projected_sub_blocks": int(n_l_blk * n_s_blk),
            "max_radial_residual_m": float(f"{max_rad_res_m:.3e}"),
            "sincpt_closure_validation": {
                "test_point_count": len(closure_errs),
                "mean_error_m": float(f"{mean_closure_m:.3e}"),
                "max_error_m": float(f"{max_closure_m:.3e}"),
                "tolerance_m": MAX_SINCPT_CLOSURE_ERROR_M,
            },
            "terrain_parallax_m": {
                "min": round(float(parallax_m.min()), 1),
                "median": round(float(np.median(parallax_m)), 1),
                "max": round(float(parallax_m.max()), 1),
            },
        },
        "bounds_east_north": {
            "south_lat_deg": round(float(lats_1d[0]), 4),
            "north_lat_deg": round(float(lats_1d[-1]), 4),
            "west_lon_deg": round(float(lons_1d[0]), 4),
            "east_lon_deg": round(float(lons_1d[-1]), 4),
        },
        "mola_patch_stats": {
            "grid_rows": n_rows,
            "grid_cols": n_cols,
            "radius_min_km": round(float(patch_km.min()), 3),
            "radius_median_km": round(float(np.median(patch_km)), 3),
            "radius_max_km": round(float(patch_km.max()), 3),
            "relief_km": round(relief_km, 3),
            "low_topographic_relief_albedo_dominated": low_relief,
            "slope_deg_median": round(float(np.median(slopes_deg)), 3),
            "slope_deg_max": round(float(slopes_deg.max()), 3),
            "lambert_min": round(float(lambert.min()), 4),
            "lambert_max": round(float(lambert.max()), 4),
        },
        "radiometric_profiles": profiles,
        "comparisons": comparisons,
        "orientation_checks": ori_lam,
        "orientation_checks_grad": ori_grad,
        "workbench_preview": _build_workbench_preview(
            ctx_dem_cal=ctx_dem_cal,
            m_dem=m_dem,
            cal_dem_grad=cal_dem_grad,
            m_dem_g=m_dem_g,
            lambert=lambert,
            lam_grad=lam_grad,
            patch_km=patch_km,
        ),
        "scene_checks": {
            "zero_shift_peak_local_contrast_metrics": zero_local_contrast,
            "zero_shift_peak_all_calibrated_metrics": zero_all_cal,
            "dem_improves_zero_shift_lambertian": (
                dem_cal["zero_shift_corr"] > ell_cal["zero_shift_corr"]
            ),
            "unrotated_orientation_best_lambert": best_ori_lam == "unrotated",
            "unrotated_orientation_best_grad": best_ori_grad == "unrotated",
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
    mola_tiles: dict[str, MolaTileSpec] | None = None,
    spice_root: Path = dem_mod.ROOT / "mro_spice",
    mola_root: Path = dem_mod.MOLA_ROOT,
    ode_root: Path = edr_mod.CTX_ODE_ROOT,
    spice_api=None,
    mola_radius_fn: Callable[[np.ndarray, np.ndarray], np.ndarray] | None = None,
    mola_radius_fns: dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] | None = None,
    calib_loader: Callable[[], tuple[np.ndarray, np.ndarray]] | None = None,
    edr_loader: Callable[[CTXSceneSpec], tuple[np.ndarray, dict]] | None = None,
    verify_kernels: bool = True,
) -> dict:
    """Run multi-scene, multi-tile SPICE/DEM + ctxcal.txt alignment audit."""
    if not scene_specs:
        raise CTXMultiSceneAlignmentAuditError("At least one CTXSceneSpec is required")

    if spice_api is None:
        import spiceypy as spice_api  # pragma: no cover

    tile_registry = mola_tiles or DEFAULT_MOLA_TILES
    dec_lut, flat_5056 = (
        calib_loader()
        if calib_loader is not None
        else _load_verified_calibration_tables(ode_root / "mrox_0005" / "calib")
    )

    tile_closers: list[Callable[[], None]] = []
    radius_lookup_by_tile: dict[str, Callable[[np.ndarray, np.ndarray], np.ndarray]] = {}
    loaded_kernels: list[str] = []
    try:
        disk_tiles_needed: list[str] = []
        for spec in scene_specs:
            if spec.mola_tile not in tile_registry:
                raise CTXMultiSceneAlignmentAuditError(
                    f"Unknown MOLA tile '{spec.mola_tile}' for {spec.product_id}"
                )
            if spec.mola_tile not in radius_lookup_by_tile:
                if mola_radius_fns is not None and spec.mola_tile in mola_radius_fns:
                    radius_lookup_by_tile[spec.mola_tile] = mola_radius_fns[spec.mola_tile]
                elif mola_radius_fn is not None:
                    radius_lookup_by_tile[spec.mola_tile] = mola_radius_fn
                elif spec.mola_tile not in disk_tiles_needed:
                    disk_tiles_needed.append(spec.mola_tile)

        if disk_tiles_needed:
            all_canonical = all(
                t in mosaic_mod.CANONICAL_MEG128_TILES for t in disk_tiles_needed
            )
            if all_canonical and mola_tiles is None:
                mosaic = mosaic_mod.MolaMeg128Mosaic.from_directory(
                    mola_root, tile_filenames=disk_tiles_needed
                )
                tile_closers.append(mosaic.close)
                for tname in disk_tiles_needed:
                    radius_lookup_by_tile[tname] = mosaic.radius_km
            else:
                for tname in disk_tiles_needed:
                    fn, closer = _make_meg128_radius_fn(
                        mola_root / tname,
                        tile_spec=tile_registry[tname],
                    )
                    radius_lookup_by_tile[tname] = fn
                    tile_closers.append(closer)

        if verify_kernels:
            loaded_kernels = _load_verified_kernels(
                spice_api, spice_root / "kernels"
            )

        optical_params = CTXOpticalParameters(
            boresight_sample=float(
                spice_api.gdpool("INS-74021_BORESIGHT_SAMPLE", 0, 1)[0]
            ),
            boresight_line=float(
                spice_api.gdpool("INS-74021_BORESIGHT_LINE", 0, 1)[0]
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
        )
        radii_km = np.asarray(
            spice_api.bodvrd("MARS", "RADII", 3)[1], dtype=np.float64
        )

        edr_dir = ode_root / "edr"
        scenes = [
            _evaluate_single_scene(
                spec,
                spice_api=spice_api,
                optical_params=optical_params,
                radii_km=radii_km,
                radius_km_fn=radius_lookup_by_tile[spec.mola_tile],
                tile_spec=tile_registry[spec.mola_tile],
                dec_lut=dec_lut,
                flat_5056=flat_5056,
                edr_dir=edr_dir,
                edr_loader=edr_loader,
            )
            for spec in scene_specs
        ]
    finally:
        for closer in tile_closers:
            closer()
        for kpath in reversed(loaded_kernels):
            spice_api.unload(kpath)
        if verify_kernels and spice_api.ktotal("ALL") != 0:
            raise CTXMultiSceneAlignmentAuditError("SPICE kernel pool not restored")

    high_relief_scenes = [
        s
        for s in scenes
        if not s["mola_patch_stats"]["low_topographic_relief_albedo_dominated"]
    ]
    all_zero_local = all(
        s["scene_checks"]["zero_shift_peak_local_contrast_metrics"] for s in scenes
    )
    all_high_relief_zero = bool(high_relief_scenes) and all(
        s["scene_checks"]["zero_shift_peak_all_calibrated_metrics"]
        for s in high_relief_scenes
    )
    all_high_relief_dem_better = bool(high_relief_scenes) and all(
        s["scene_checks"]["dem_improves_zero_shift_lambertian"]
        for s in high_relief_scenes
    )
    all_unrotated_grad = all(
        s["scene_checks"]["unrotated_orientation_best_grad"] for s in scenes
    )
    max_closure_m = max(
        s["projection_model"]["sincpt_closure_validation"]["max_error_m"]
        for s in scenes
    )
    max_sub_grad_m = max(
        s["comparisons"]["spice_dem_cal_grad_vs_lam_grad"]["subpixel_peak"]["radial_m"]
        for s in scenes
    )
    max_sub_hp_m = max(
        s["comparisons"]["spice_dem_cal_hp_vs_lam_hp"]["subpixel_peak"]["radial_m"]
        for s in scenes
    )
    used_tiles = sorted({s["mola_tile"] for s in scenes})
    used_summings = sorted({s["detector_mode"]["spatial_summing"] for s in scenes})

    return {
        "audit_kind": "mro_spice_ctx_multiscene_alignment_audit",
        "volume_id": "MROX_0005",
        "mola_tiles_evaluated": used_tiles,
        "spatial_summings_evaluated": used_summings,
        "scenes_evaluated": len(scenes),
        "scene_ids": [s["product_id"] for s in scenes],
        "generalization_summary": {
            "all_scenes_zero_shift_local_contrast_achieved": all_zero_local,
            "high_relief_scenes_count": len(high_relief_scenes),
            "all_high_relief_scenes_zero_shift_lambertian": all_high_relief_zero,
            "all_high_relief_scenes_dem_improves_lambertian": all_high_relief_dem_better,
            "all_scenes_unrotated_orientation_grad_confirmed": all_unrotated_grad,
            "max_sincpt_closure_error_m": float(f"{max_closure_m:.3e}"),
            "max_subpixel_radial_m_cal_hp": round(max_sub_hp_m, 1),
            "max_subpixel_radial_m_cal_grad": round(max_sub_grad_m, 1),
        },
        "scenes": scenes,
        "spice_dem_raycast_validated": True,
        "ctxcal_radiometry_applied": True,
        "multiscene_zero_shift_reproduced": all_zero_local,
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