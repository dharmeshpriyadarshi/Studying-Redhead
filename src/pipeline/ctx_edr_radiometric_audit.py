"""T01 raw CTX EDR integrity, MROX_0005 index, and ctxcal.txt radiometric audit.

Audits the locally staged Mars Reconnaissance Orbiter CTX EDR product
T01_000883_2006_XI_20N281W.IMG alongside its pinned 5,056-byte attached PDS3
label and official MROX_0005 calibration/index files (ctxcal.txt, ctxdec.txt,
ctxflat.txt, index.lbl, index.tab).

Performs:
1. Local byte-count, SHA-256, and symlink-rejection checks on all 7 inputs.
2. Attached PDS3 label identity check, header parsing, and uint32 byte-sum
   verification against embedded IMAGE CHECKSUM = 16#9FD7A4D6#.
3. Fixed-width parsing of all 51 columns in index.lbl/index.tab and
   cross-consistency verification against the attached PDS3 label.
4. Parsing and validation of ctxdec.txt (256-entry SQROOT LUT) and
   ctxflat.txt (5,064-entry flat divisor table, last 8 unused zeros).
5. Execution of MSSS/PDS ctxcal.txt steps 0-7 (decompanding, odd/even dark
   subtraction excluding high-dark pixel 14, along-track drift profiling,
   flattening, radiance I, I/F, Lambertian (I/F)/cos(i), and 1-sigma scale
   uncertainty propagation), reporting absolute-index even/odd parity on both
   [38:5038) and the exact non-zero ctxflat mask [39:5037].

Does not verify an external upstream MD5/SHA-256 manifest for the .IMG file,
validate post-launch flight calibration beyond MROX_0005's 2007-05-25 tables
(response uncertainty ~21.5%), establish ISIS mroctx2isis/ctxcal parity,
verify archived index.tab geometry/planetographic parity, verify CTX-to-MOLA
co-registration, or approve scientific processing.
"""

import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_footprint_comparison import PRODUCT_ID
from src.pipeline.mro_spice_ctx_inertial_geometry import ROOT


CTX_ODE_ROOT = ROOT / "ctx_ode"

EDR_FILENAME = "T01_000883_2006_XI_20N281W.IMG"
EDR_BYTES = 36246464
EDR_SHA256 = "8cee74ccb8be88e1ca330aa75ba0031b85b016b2740aabe8d10dbb35ad48b017"
EDR_MD5 = "4ff4b77b20671867b1d9e9b748a53b3d"

PINNED_LABEL_FILENAME = "t01_000883_2006_xi_20n281w_attached_label.bin"
LABEL_BYTES = 5056
LABEL_SHA256 = "c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc"

CTXCAL_BYTES = 3133
CTXCAL_SHA256 = "a9e140094e1297e2da1a7cba19543e063aa4e3f993f3ce30fb0c8ee5bbe1d976"

CTXDEC_BYTES = 1584
CTXDEC_SHA256 = "11f64082ff7c16104497ec31325e2dc2e0e7d38cc3121b8d67cbf2bf81c11882"

CTXFLAT_BYTES = 92736
CTXFLAT_SHA256 = "536a358ff885c89bf0576c15b1df1abb298afb666ddd31184fda82f800ae0877"

INDEX_LBL_BYTES = 14647
INDEX_LBL_SHA256 = "3aa228bcca329911ae21604caa7a5e9d605248150cb4b5b8e01d51648e64c490"

INDEX_TAB_BYTES = 23865
INDEX_TAB_SHA256 = "cee21534eee8654f8478d2cf0badb8829e4dc025c9d2120518e1401fae72c429"

EXPECTED_LINES = 7168
EXPECTED_LINE_SAMPLES = 5056
EXPECTED_PREFIX_PIXELS = 38
EXPECTED_ACTIVE_END = 5038
EXPECTED_SUMMING = 1
EXPECTED_BDS_CHECKSUM = 0x9FD7A4D6

CTXDEC_ENTRIES = 256
CTXFLAT_TOTAL_ENTRIES = 5064
CTXFLAT_TRAILING_UNUSED = 8
INDEX_EXPECTED_COLUMNS = 51
INDEX_EXPECTED_ROWS = 43

# Official MSSS/PDS ctxcal.txt (2007-05-25) Step 7 radiometric constants
RESPONSE_COEFF = 8.55
RESPONSE_COEFF_UNC = 1.84
SOLAR_IRRADIANCE_1AU = 1690.0
SOLAR_IRRADIANCE_UNC = 5.0
AU_KM = 149597870.7

EVEN_DARK_INDICES_EXCL14 = (0, 2, 4, 6, 8, 10, 12)
EVEN_DARK_INDICES_INCL14 = (0, 2, 4, 6, 8, 10, 12, 14)
ODD_DARK_INDICES = (1, 3, 5, 7, 9, 11, 13, 15)
HIGH_DARK_INDEX = 14

_PDS3_KV_RE = re.compile(r'^\s*(\^?[A-Za-z0-9_]+)\s*=\s*(.+?)\s*$')
_HEX_RADIX_RE = re.compile(r"^16#([0-9A-Fa-f]+)#$")
_NUM_WITH_UNIT_RE = re.compile(r"^([+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d+)?)")


class CTXEdrRadiometricAuditError(RuntimeError):
    """Invalid EDR binary, PDS3 checksum, calibration table, or index metadata."""


def _verify_pinned_file(
    path: Path, expected_bytes: int, expected_sha256: str, label: str
) -> None:
    if path.is_symlink():
        raise CTXEdrRadiometricAuditError(
            f"Symbolic-link {label} not permitted: {path.name}"
        )
    try:
        t01_audit.verify_kernel(path, expected_bytes, expected_sha256)
    except Exception as exc:
        raise CTXEdrRadiometricAuditError(str(exc)) from exc


def _file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _strip_pds3_text_header(path: Path) -> list[str]:
    lines = Path(path).read_text(encoding="ascii").splitlines()
    for idx, line in enumerate(lines):
        if line.strip() == "END":
            return [entry for entry in lines[idx + 1 :] if entry.strip()]
    raise CTXEdrRadiometricAuditError(
        f"Missing PDS3 END terminator in {Path(path).name}"
    )


def _strip_quotes(raw_value: str) -> str:
    val = raw_value.strip()
    if len(val) >= 2 and val[0] == '"' and val[-1] == '"':
        return val[1:-1].strip()
    return val


def _parse_leading_float(raw_value: str, key: str) -> float:
    match = _NUM_WITH_UNIT_RE.match(_strip_quotes(raw_value))
    if match is None:
        raise CTXEdrRadiometricAuditError(
            f"Expected numeric value for {key}, got {raw_value!r}"
        )
    value = float(match.group(1))
    if not math.isfinite(value):
        raise CTXEdrRadiometricAuditError(f"Non-finite numeric value for {key}")
    return value


def _parse_pds3_attached_label(label_bytes: bytes) -> dict:
    """Parse required PDS3 header fields from the attached CTX EDR label block."""
    text = label_bytes.rstrip(b"\x00").decode("ascii", errors="strict")
    kv: dict[str, str] = {}
    for line in text.splitlines():
        match = _PDS3_KV_RE.match(line)
        if match is not None:
            key, val = match.group(1).strip(), match.group(2).strip()
            if key not in kv:
                kv[key] = val

    required_keys = (
        "PRODUCT_ID",
        "ORIGINAL_PRODUCT_ID",
        "START_TIME",
        "STOP_TIME",
        "SPACECRAFT_CLOCK_START_COUNT",
        "FOCAL_PLANE_TEMPERATURE",
        "SAMPLE_BIT_MODE_ID",
        "OFFSET_MODE_ID",
        "LINE_EXPOSURE_DURATION",
        "SAMPLING_FACTOR",
        "SAMPLE_FIRST_PIXEL",
        "DATA_QUALITY_DESC",
        "ORBIT_NUMBER",
        "RECORD_BYTES",
        "FILE_RECORDS",
        "LABEL_RECORDS",
        "^IMAGE",
        "LINES",
        "LINE_SAMPLES",
        "SAMPLE_BITS",
        "CHECKSUM",
    )
    missing = [k for k in required_keys if k not in kv]
    if missing:
        raise CTXEdrRadiometricAuditError(
            f"Attached PDS3 label missing required keys: {missing}"
        )

    hex_match = _HEX_RADIX_RE.match(kv["CHECKSUM"])
    if hex_match is None:
        raise CTXEdrRadiometricAuditError(
            f"Invalid PDS3 radix checksum format: {kv['CHECKSUM']!r}"
        )

    try:
        parsed = {
            "product_id": _strip_quotes(kv["PRODUCT_ID"]),
            "original_product_id": _strip_quotes(kv["ORIGINAL_PRODUCT_ID"]),
            "start_time": _strip_quotes(kv["START_TIME"]),
            "stop_time": _strip_quotes(kv["STOP_TIME"]),
            "sclk_start": _strip_quotes(kv["SPACECRAFT_CLOCK_START_COUNT"]),
            "focal_plane_temperature_k": _parse_leading_float(
                kv["FOCAL_PLANE_TEMPERATURE"], "FOCAL_PLANE_TEMPERATURE"
            ),
            "sample_bit_mode_id": _strip_quotes(kv["SAMPLE_BIT_MODE_ID"]),
            "offset_mode_id": _strip_quotes(kv["OFFSET_MODE_ID"]),
            "line_exposure_duration_ms": _parse_leading_float(
                kv["LINE_EXPOSURE_DURATION"], "LINE_EXPOSURE_DURATION"
            ),
            "sampling_factor": int(_strip_quotes(kv["SAMPLING_FACTOR"])),
            "sample_first_pixel": int(_strip_quotes(kv["SAMPLE_FIRST_PIXEL"])),
            "data_quality_desc": _strip_quotes(kv["DATA_QUALITY_DESC"]),
            "orbit_number": int(_strip_quotes(kv["ORBIT_NUMBER"])),
            "record_bytes": int(_strip_quotes(kv["RECORD_BYTES"])),
            "file_records": int(_strip_quotes(kv["FILE_RECORDS"])),
            "label_records": int(_strip_quotes(kv["LABEL_RECORDS"])),
            "image_start_record": int(_strip_quotes(kv["^IMAGE"])),
            "lines": int(_strip_quotes(kv["LINES"])),
            "line_samples": int(_strip_quotes(kv["LINE_SAMPLES"])),
            "sample_bits": int(_strip_quotes(kv["SAMPLE_BITS"])),
            "checksum_hex": f"0x{int(hex_match.group(1), 16):08X}",
            "checksum_int": int(hex_match.group(1), 16),
        }
    except ValueError as exc:
        raise CTXEdrRadiometricAuditError(
            f"Non-integer field in attached PDS3 label: {exc}"
        ) from exc

    if (
        parsed["sample_bits"] != 8
        or parsed["sample_bit_mode_id"] != "SQROOT"
        or parsed["label_records"] != 1
        or parsed["image_start_record"] != 2
        or parsed["file_records"] != parsed["lines"] + parsed["label_records"]
        or parsed["record_bytes"] != parsed["line_samples"]
        or parsed["sampling_factor"] != EXPECTED_SUMMING
        or parsed["sample_first_pixel"] != 0
    ):
        raise CTXEdrRadiometricAuditError(
            "Attached PDS3 label violates expected full-width sum=1 SQROOT layout"
        )
    if parsed["line_exposure_duration_ms"] <= 0.0:
        raise CTXEdrRadiometricAuditError(
            "LINE_EXPOSURE_DURATION must be strictly positive"
        )
    return parsed


def _parse_ctxdec_table(path: Path) -> np.ndarray:
    rows = _strip_pds3_text_header(path)
    if len(rows) != CTXDEC_ENTRIES:
        raise CTXEdrRadiometricAuditError(
            f"ctxdec.txt expected {CTXDEC_ENTRIES} entries, got {len(rows)}"
        )
    try:
        lut = np.array([int(row.strip()) for row in rows], dtype=np.float64)
    except ValueError as exc:
        raise CTXEdrRadiometricAuditError(
            f"Non-integer entry in ctxdec.txt: {exc}"
        ) from exc
    if not np.all(np.isfinite(lut)) or not np.all(np.diff(lut) > 0):
        raise CTXEdrRadiometricAuditError(
            "ctxdec.txt LUT must be strictly increasing and finite"
        )
    if lut[0] < 0.0 or lut[-1] > 4095.0:
        raise CTXEdrRadiometricAuditError(
            f"ctxdec.txt values outside 12-bit bounds: [{lut[0]}, {lut[-1]}]"
        )
    return lut


def _parse_ctxflat_table(path: Path, *, line_samples: int) -> np.ndarray:
    rows = _strip_pds3_text_header(path)
    if len(rows) != CTXFLAT_TOTAL_ENTRIES:
        raise CTXEdrRadiometricAuditError(
            f"ctxflat.txt expected {CTXFLAT_TOTAL_ENTRIES} entries, got {len(rows)}"
        )
    indices: list[int] = []
    values: list[float] = []
    for row_no, row in enumerate(rows):
        parts = row.split()
        if len(parts) != 2:
            raise CTXEdrRadiometricAuditError(
                f"Malformed ctxflat.txt row at offset {row_no}: {row!r}"
            )
        try:
            idx = int(parts[0])
            val = float(parts[1])
        except ValueError as exc:
            raise CTXEdrRadiometricAuditError(
                f"Non-numeric entry in ctxflat.txt at offset {row_no}: {exc}"
            ) from exc
        if not math.isfinite(val) or val < 0.0:
            raise CTXEdrRadiometricAuditError(
                f"Invalid negative or non-finite flat divisor at index {idx}: {val}"
            )
        indices.append(idx)
        values.append(val)

    idx_arr = np.asarray(indices, dtype=np.int64)
    val_arr = np.asarray(values, dtype=np.float64)
    if not np.array_equal(idx_arr, np.arange(CTXFLAT_TOTAL_ENTRIES)):
        raise CTXEdrRadiometricAuditError(
            "ctxflat.txt pixel indices must be contiguous 0..5063"
        )
    if not np.all(val_arr[-CTXFLAT_TRAILING_UNUSED:] == 0.0):
        raise CTXEdrRadiometricAuditError(
            "Expected trailing 8 unused ctxflat.txt entries to be zero"
        )
    if line_samples > CTXFLAT_TOTAL_ENTRIES - CTXFLAT_TRAILING_UNUSED:
        raise CTXEdrRadiometricAuditError(
            f"line_samples={line_samples} exceeds usable ctxflat.txt length"
        )
    return val_arr[:line_samples]


def _parse_index_lbl_columns(lbl_path: Path) -> tuple[int, list[tuple[str, int, int]]]:
    text = Path(lbl_path).read_text(encoding="ascii")
    rows_m = re.search(r"^\s*ROWS\s*=\s*(\d+)\s*$", text, flags=re.MULTILINE)
    cols_m = re.search(r"^\s*COLUMNS\s*=\s*(\d+)\s*$", text, flags=re.MULTILINE)
    if rows_m is None or cols_m is None:
        raise CTXEdrRadiometricAuditError(
            "index.lbl missing required ROWS or COLUMNS declarations"
        )
    declared_rows = int(rows_m.group(1))
    declared_cols = int(cols_m.group(1))

    blocks = re.findall(
        r"OBJECT\s*=\s*COLUMN\b(.*?)END_OBJECT\s*=\s*COLUMN\b",
        text,
        flags=re.S,
    )
    cols: list[tuple[str, int, int]] = []
    for blk in blocks:
        name_m = re.search(r'^\s*NAME\s*=\s*"?([^"\r\n]+?)"?\s*$', blk, flags=re.M)
        start_m = re.search(r"^\s*START_BYTE\s*=\s*(\d+)\s*$", blk, flags=re.M)
        bytes_m = re.search(r"^\s*BYTES\s*=\s*(\d+)\s*$", blk, flags=re.M)
        if name_m is None or start_m is None or bytes_m is None:
            raise CTXEdrRadiometricAuditError(
                "Malformed OBJECT = COLUMN block in index.lbl"
            )
        start_0 = int(start_m.group(1)) - 1
        width = int(bytes_m.group(1))
        if start_0 < 0 or width <= 0:
            raise CTXEdrRadiometricAuditError(
                f"Invalid byte span for column {name_m.group(1)} in index.lbl"
            )
        cols.append((name_m.group(1).strip(), start_0, width))

    if len(cols) != declared_cols:
        raise CTXEdrRadiometricAuditError(
            f"index.lbl declared {declared_cols} columns, parsed {len(cols)}"
        )
    return declared_rows, cols


def _parse_index_tab_t01_row(
    tab_path: Path,
    declared_rows: int,
    cols: list[tuple[str, int, int]],
    product_id: str,
) -> dict[str, str]:
    lines = Path(tab_path).read_text(encoding="ascii").splitlines()
    if len(lines) != declared_rows:
        raise CTXEdrRadiometricAuditError(
            f"index.tab row count mismatch: expected {declared_rows}, got {len(lines)}"
        )
    matches = [ln for ln in lines if product_id in ln]
    if len(matches) != 1:
        raise CTXEdrRadiometricAuditError(
            f"Expected exactly 1 index.tab row for {product_id}, found {len(matches)}"
        )
    row = matches[0]
    min_width = max(s0 + w for _name, s0, w in cols)
    if len(row) < min_width:
        raise CTXEdrRadiometricAuditError(
            f"index.tab row shorter than schema width ({len(row)} < {min_width})"
        )
    return {name: _strip_quotes(row[s0 : s0 + w]) for name, s0, w in cols}


def _cross_check_label_vs_index(label: dict, row: dict[str, str]) -> dict:
    checks = {
        "product_id": label["product_id"] == row["PRODUCT_ID"],
        "original_product_id": label["original_product_id"] == row["ORIGINAL_PRODUCT_ID"],
        "image_time_eq_start_time": label["start_time"] == row["IMAGE_TIME"],
        "lines": label["lines"] == int(row["LINES"]),
        "line_samples": label["line_samples"] == int(row["LINE_SAMPLES"]),
        "spatial_summing": label["sampling_factor"] == int(row["SPATIAL_SUMMING"]),
        "focal_plane_temperature_k": math.isclose(
            label["focal_plane_temperature_k"],
            float(row["FOCAL_PLANE_TEMPERATURE"]),
            abs_tol=1e-6,
        ),
        "line_exposure_duration_ms": math.isclose(
            label["line_exposure_duration_ms"],
            float(row["LINE_EXPOSURE_DURATION"]),
            abs_tol=1e-6,
        ),
        "offset_mode_id": label["offset_mode_id"] == row["OFFSET_MODE_ID"],
        "sample_first_pixel": label["sample_first_pixel"] == int(row["SAMPLE_FIRST_PIXEL"]),
        "data_quality_desc": label["data_quality_desc"] == row["DATA_QUALITY_DESC"],
        "orbit_number": label["orbit_number"] == int(row["ORBIT_NUMBER"]),
        "sclk_start": label["sclk_start"] == row["SPACECRAFT_CLOCK_START_COUNT"],
    }
    failed = [k for k, ok in checks.items() if not ok]
    if failed:
        raise CTXEdrRadiometricAuditError(
            f"Attached label vs. index.tab mismatch on fields: {failed}"
        )

    solar_distance_km = float(row["SOLAR_DISTANCE"])
    incidence_deg = float(row["INCIDENCE_ANGLE"])
    if not (math.isfinite(solar_distance_km) and solar_distance_km > 0.0):
        raise CTXEdrRadiometricAuditError(
            f"Invalid SOLAR_DISTANCE in index.tab: {row['SOLAR_DISTANCE']!r}"
        )
    if not (math.isfinite(incidence_deg) and 0.0 <= incidence_deg < 90.0):
        raise CTXEdrRadiometricAuditError(
            f"Invalid INCIDENCE_ANGLE in index.tab: {row['INCIDENCE_ANGLE']!r}"
        )

    return {
        "fields_verified": checks,
        "all_fields_matched": True,
        "archived_geometry_reference": {
            "emission_angle_deg": float(row["EMISSION_ANGLE"]),
            "incidence_angle_deg": incidence_deg,
            "phase_angle_deg": float(row["PHASE_ANGLE"]),
            "center_longitude_west_deg": float(row["CENTER_LONGITUDE"]),
            "center_latitude_deg": float(row["CENTER_LATITUDE"]),
            "target_center_distance_km": float(row["TARGET_CENTER_DISTANCE"]),
            "slant_distance_km": float(row["SLANT_DISTANCE"]),
            "solar_distance_km": solar_distance_km,
            "solar_longitude_deg": float(row["SOLAR_LONGITUDE"]),
            "local_time_hours": float(row["LOCAL_TIME"]),
        },
    }


def _parity_stats(arr: np.ndarray, col_indices: np.ndarray) -> dict:
    """Compute mean even vs. odd DN using absolute detector column indices."""
    even_cols = col_indices[col_indices % 2 == 0]
    odd_cols = col_indices[col_indices % 2 == 1]
    if even_cols.size == 0 or odd_cols.size == 0:
        raise CTXEdrRadiometricAuditError(
            "Column selection must contain both even and odd detector indices"
        )
    even_mean = float(arr[:, even_cols].mean())
    odd_mean = float(arr[:, odd_cols].mean())
    return {
        "even_col_count": int(even_cols.size),
        "odd_col_count": int(odd_cols.size),
        "even_mean": even_mean,
        "odd_mean": odd_mean,
        "even_minus_odd": even_mean - odd_mean,
    }


def _quantile_summary(values: np.ndarray) -> dict:
    q0, q1, q50, q99, q100 = np.percentile(values, [0, 1, 50, 99, 100])
    return {
        "min": float(q0),
        "p1": float(q1),
        "median": float(q50),
        "p99": float(q99),
        "max": float(q100),
        "mean": float(values.mean()),
    }


def _contiguous_runs(indices: np.ndarray) -> list[list[int]]:
    if indices.size == 0:
        return []
    splits = np.where(np.diff(indices) > 1)[0] + 1
    return [[int(chunk[0]), int(chunk[-1])] for chunk in np.split(indices, splits)]


def _compute_radiometry_audit(
    img: np.ndarray,
    lut: np.ndarray,
    flat: np.ndarray,
    *,
    exposure_ms: float,
    summing: int,
    solar_distance_km: float,
    incidence_angle_deg: float,
    active_start: int = EXPECTED_PREFIX_PIXELS,
    active_end: int = EXPECTED_ACTIVE_END,
) -> dict:
    lines, line_samples = img.shape
    raw_q0, raw_q1, raw_q50, raw_q99, raw_q100 = np.percentile(img, [0, 1, 50, 99, 100])
    raw_stats = {
        "min": int(raw_q0),
        "p1": float(raw_q1),
        "median": float(raw_q50),
        "p99": float(raw_q99),
        "max": int(raw_q100),
        "mean": float(img.mean()),
        "std": float(img.std()),
        "zero_count": int(np.sum(img == 0)),
        "saturated_255_count": int(np.sum(img == 255)),
    }

    dec = lut[img]  # float64 linear DN
    ev_dark_line = dec[:, list(EVEN_DARK_INDICES_EXCL14)].mean(axis=1)
    ev_dark_line_incl14 = dec[:, list(EVEN_DARK_INDICES_INCL14)].mean(axis=1)
    od_dark_line = dec[:, list(ODD_DARK_INDICES)].mean(axis=1)

    ev_dark_glob = float(ev_dark_line.mean())
    ev_dark_glob_incl14 = float(ev_dark_line_incl14.mean())
    od_dark_glob = float(od_dark_line.mean())
    col14_mean = float(dec[:, HIGH_DARK_INDEX].mean())

    band_size = max(1, min(512, lines // 3)) if lines >= 3 else lines
    mid_start = max(0, (lines - band_size) // 2)
    end_start = max(0, lines - band_size)
    drift = {
        "window_lines": int(band_size),
        "start_even_excl14_mean": float(ev_dark_line[:band_size].mean()),
        "start_odd_mean": float(od_dark_line[:band_size].mean()),
        "mid_even_excl14_mean": float(ev_dark_line[mid_start : mid_start + band_size].mean()),
        "mid_odd_mean": float(od_dark_line[mid_start : mid_start + band_size].mean()),
        "end_even_excl14_mean": float(ev_dark_line[end_start:].mean()),
        "end_odd_mean": float(od_dark_line[end_start:].mean()),
    }

    sub_glob = dec.copy()
    sub_glob[:, 0::2] -= ev_dark_glob
    sub_glob[:, 1::2] -= od_dark_glob

    sub_line = dec.copy()
    sub_line[:, 0::2] -= ev_dark_line[:, None]
    sub_line[:, 1::2] -= od_dark_line[:, None]

    active_flat_mask = flat != 0.0
    nonzero_cols = np.flatnonzero(active_flat_mask)
    if nonzero_cols.size == 0:
        raise CTXEdrRadiometricAuditError("ctxflat.txt contains no non-zero divisors")
    flat_safe = np.where(active_flat_mask, flat, 1.0)
    cal_glob = np.where(active_flat_mask[None, :], sub_glob / flat_safe[None, :], 0.0)
    cal_line = np.where(active_flat_mask[None, :], sub_line / flat_safe[None, :], 0.0)

    active_cols = np.arange(active_start, min(active_end, line_samples), dtype=np.int64)
    active_zero_flat = active_cols[flat[active_cols] == 0.0]

    # Active-line dropout diagnostics across non-zero ctxflat columns
    row_means = cal_line[:, nonzero_cols].mean(axis=1)
    glob_vs_line_diff = cal_line[:, nonzero_cols] - cal_glob[:, nonzero_cols]

    cal_nz = cal_line[:, nonzero_cols]
    solar_dist_au = solar_distance_km / AU_KM
    f_solar = SOLAR_IRRADIANCE_1AU / math.pi / (solar_dist_au ** 2)
    radiance_scale = 1.0 / (exposure_ms * summing * RESPONSE_COEFF)
    radiance_i = cal_nz * radiance_scale
    i_over_f = radiance_i / f_solar
    cos_inc = math.cos(math.radians(incidence_angle_deg))
    rel_unc_1sigma = math.hypot(
        RESPONSE_COEFF_UNC / RESPONSE_COEFF,
        SOLAR_IRRADIANCE_UNC / SOLAR_IRRADIANCE_1AU,
    )

    return {
        "raw_dn_stats": raw_stats,
        "raw_active_row_means": {
            "min": float(img[:, active_cols].mean(axis=1).min()),
            "max": float(img[:, active_cols].mean(axis=1).max()),
        },
        "ctxdec_summary": {
            "entry_count": int(lut.size),
            "min_linear_dn": float(lut[0]),
            "max_linear_dn": float(lut[-1]),
            "strictly_increasing": True,
        },
        "ctxflat_summary": {
            "usable_entries": int(flat.size),
            "trailing_unused_entries_zero": CTXFLAT_TRAILING_UNUSED,
            "nonzero_count": int(nonzero_cols.size),
            "nonzero_runs_inclusive": _contiguous_runs(nonzero_cols),
            "zero_indices_in_active_window": [int(c) for c in active_zero_flat],
            "nonzero_divisor_stats": _quantile_summary(flat[nonzero_cols]),
            "nonzero_divisor_parity": _parity_stats(flat[None, :], nonzero_cols),
        },
        "dark_reference_linear_dn": {
            "even_excl14_global_mean": ev_dark_glob,
            "even_excl14_line_min": float(ev_dark_line.min()),
            "even_excl14_line_max": float(ev_dark_line.max()),
            "even_excl14_line_std": float(ev_dark_line.std()),
            "even_incl14_global_mean": ev_dark_glob_incl14,
            "high_dark_col14_mean": col14_mean,
            "col14_inclusion_delta_dn": ev_dark_glob_incl14 - ev_dark_glob,
            "odd_global_mean": od_dark_glob,
            "odd_line_min": float(od_dark_line.min()),
            "odd_line_max": float(od_dark_line.max()),
            "odd_line_std": float(od_dark_line.std()),
            "along_track_drift": drift,
        },
        "even_odd_parity_active_window": {
            "window": [int(active_cols[0]), int(active_cols[-1])],
            "decompanded_no_dark_sub": _parity_stats(dec, active_cols),
            "dark_sub_global_excl14": _parity_stats(sub_glob, active_cols),
            "flattened_global_excl14": _parity_stats(cal_glob, active_cols),
            "flattened_per_line_excl14": _parity_stats(cal_line, active_cols),
        },
        "even_odd_parity_ctxflat_nonzero": {
            "window": [int(nonzero_cols[0]), int(nonzero_cols[-1])],
            "decompanded_no_dark_sub": _parity_stats(dec, nonzero_cols),
            "dark_sub_global_excl14": _parity_stats(sub_glob, nonzero_cols),
            "flattened_global_excl14": _parity_stats(cal_glob, nonzero_cols),
            "flattened_per_line_excl14": _parity_stats(cal_line, nonzero_cols),
        },
        "global_vs_per_line_flattened_diff": {
            "mean": float(glob_vs_line_diff.mean()),
            "std": float(glob_vs_line_diff.std()),
            "max_abs": float(np.abs(glob_vs_line_diff).max()),
        },
        "flattened_row_mean_range": {
            "min": float(row_means.min()),
            "max": float(row_means.max()),
        },
        "flattened_linear_dn_stats": _quantile_summary(cal_nz),
        "radiance_and_iof": {
            "exposure_ms": exposure_ms,
            "summing": summing,
            "response_coeff": RESPONSE_COEFF,
            "response_coeff_unc_1sigma": RESPONSE_COEFF_UNC,
            "solar_irradiance_1au": SOLAR_IRRADIANCE_1AU,
            "solar_irradiance_unc_1sigma": SOLAR_IRRADIANCE_UNC,
            "solar_distance_km": solar_distance_km,
            "solar_distance_au": solar_dist_au,
            "solar_flux_f_w_m2_um_sr": f_solar,
            "radiance_i_w_m2_um_sr": _quantile_summary(radiance_i),
            "i_over_f": _quantile_summary(i_over_f),
            "incidence_angle_deg": incidence_angle_deg,
            "cos_incidence": cos_inc,
            "lambertian_iof_median": float(np.median(i_over_f) / cos_inc),
            "relative_scale_uncertainty_1sigma_pct": rel_unc_1sigma * 100.0,
        },
    }


def audit_ctx_edr_radiometry(ctx_ode_root: Path = CTX_ODE_ROOT) -> dict:
    """Verify T01 EDR integrity, MROX_0005 index row, and ctxcal.txt radiometry."""
    base = Path(ctx_ode_root)
    edr_path = base / "edr" / EDR_FILENAME
    pinned_label_path = base / "pds3_labels" / PINNED_LABEL_FILENAME
    mrox_root = base / "mrox_0005"
    ctxcal_path = mrox_root / "calib" / "ctxcal.txt"
    ctxdec_path = mrox_root / "calib" / "ctxdec.txt"
    ctxflat_path = mrox_root / "calib" / "ctxflat.txt"
    index_lbl_path = mrox_root / "index" / "index.lbl"
    index_tab_path = mrox_root / "index" / "index.tab"

    _verify_pinned_file(edr_path, EDR_BYTES, EDR_SHA256, "T01 EDR image")
    _verify_pinned_file(
        pinned_label_path, LABEL_BYTES, LABEL_SHA256, "pinned attached PDS3 label"
    )
    _verify_pinned_file(ctxcal_path, CTXCAL_BYTES, CTXCAL_SHA256, "ctxcal.txt")
    _verify_pinned_file(ctxdec_path, CTXDEC_BYTES, CTXDEC_SHA256, "ctxdec.txt")
    _verify_pinned_file(ctxflat_path, CTXFLAT_BYTES, CTXFLAT_SHA256, "ctxflat.txt")
    _verify_pinned_file(index_lbl_path, INDEX_LBL_BYTES, INDEX_LBL_SHA256, "index.lbl")
    _verify_pinned_file(index_tab_path, INDEX_TAB_BYTES, INDEX_TAB_SHA256, "index.tab")

    raw = edr_path.read_bytes()
    pinned_raw = pinned_label_path.read_bytes()
    attached_raw = raw[: len(pinned_raw)]
    if attached_raw != pinned_raw:
        raise CTXEdrRadiometricAuditError(
            "EDR attached PDS3 label bytes differ from pinned label file"
        )

    label_meta = _parse_pds3_attached_label(attached_raw)
    if label_meta["product_id"] != PRODUCT_ID:
        raise CTXEdrRadiometricAuditError(
            f"Unexpected PRODUCT_ID in EDR label: {label_meta['product_id']}"
        )

    payload = raw[len(pinned_raw) :]
    expected_payload_bytes = label_meta["lines"] * label_meta["line_samples"]
    if len(payload) != expected_payload_bytes:
        raise CTXEdrRadiometricAuditError(
            f"Payload byte mismatch: expected {expected_payload_bytes}, got {len(payload)}"
        )

    img = np.frombuffer(payload, dtype=np.uint8).reshape(
        label_meta["lines"], label_meta["line_samples"]
    )
    computed_checksum = int(img.sum(dtype=np.uint64) & np.uint64(0xFFFFFFFF))
    if computed_checksum != label_meta["checksum_int"]:
        raise CTXEdrRadiometricAuditError(
            f"PDS3 IMAGE CHECKSUM mismatch: expected {label_meta['checksum_hex']}, "
            f"computed 0x{computed_checksum:08X}"
        )

    declared_rows, index_cols = _parse_index_lbl_columns(index_lbl_path)
    index_row = _parse_index_tab_t01_row(
        index_tab_path, declared_rows, index_cols, PRODUCT_ID
    )
    index_check = _cross_check_label_vs_index(label_meta, index_row)

    lut = _parse_ctxdec_table(ctxdec_path)
    flat = _parse_ctxflat_table(ctxflat_path, line_samples=label_meta["line_samples"])

    geom_ref = index_check["archived_geometry_reference"]
    radiometry = _compute_radiometry_audit(
        img,
        lut,
        flat,
        exposure_ms=label_meta["line_exposure_duration_ms"],
        summing=label_meta["sampling_factor"],
        solar_distance_km=geom_ref["solar_distance_km"],
        incidence_angle_deg=geom_ref["incidence_angle_deg"],
    )

    return {
        "audit_kind": "ctx_t01_edr_radiometric_audit",
        "product_id": PRODUCT_ID,
        "edr_file": {
            "filename": EDR_FILENAME,
            "bytes": len(raw),
            "local_sha256": hashlib.sha256(raw).hexdigest(),
            "local_md5": _file_md5(edr_path),
            "attached_label_bytes": len(attached_raw),
            "attached_label_sha256": hashlib.sha256(attached_raw).hexdigest(),
            "pds3_checksum_expected": label_meta["checksum_hex"],
            "pds3_checksum_computed": f"0x{computed_checksum:08X}",
            "pds3_checksum_matched": True,
        },
        "attached_label": {
            k: v for k, v in label_meta.items() if k != "checksum_int"
        },
        "mrox0005_manifests": {
            "ctxcal_sha256": CTXCAL_SHA256,
            "ctxdec_sha256": CTXDEC_SHA256,
            "ctxflat_sha256": CTXFLAT_SHA256,
            "index_lbl_sha256": INDEX_LBL_SHA256,
            "index_tab_sha256": INDEX_TAB_SHA256,
            "index_rows": declared_rows,
            "index_columns": len(index_cols),
        },
        "index_cross_check": index_check,
        "radiometry": radiometry,
        "edr_local_fingerprint_verified": True,
        "edr_attached_label_matches_pinned": True,
        "edr_pds3_checksum_verified": True,
        "mrox0005_calib_and_index_fingerprints_verified": True,
        "mrox0005_index_row_cross_checked": True,
        "ctxdec_table_verified": True,
        "ctxflat_table_verified": True,
        "ctxcal_radiometry_executed": True,
        "even_odd_parity_audited": True,
        "independent_nasa_edr_manifest_checksum_verified": False,
        "historical_calibration_validated": False,
        "isis_mroctx2isis_ctxcal_parity_verified": False,
        "archived_footprint_parity_verified": False,
        "archived_illumination_parity_verified": False,
        "archived_ga_variant_planetographic_verified": False,
        "archived_derivation_method_verified": False,
        "ctx_mola_alignment_verified": False,
        "image_georegistration_verified": False,
        "mars_fixed_geometry_verified": False,
        "independent_trajectory_accuracy_verified": False,
        "independent_pointing_accuracy_verified": False,
        "physical_timing_validated": False,
        "isis_execution_verified": False,
        "scientific_processing_approved": False,
    }


def main() -> None:
    print(json.dumps(audit_ctx_edr_radiometry(), indent=2))


if __name__ == "__main__":
    main()