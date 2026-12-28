"""Offline tests for T01 raw CTX EDR integrity and ctxcal.txt radiometric audit."""

import hashlib
import math
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.ctx_edr_radiometric_audit import (
    CTXEdrRadiometricAuditError,
    _compute_radiometry_audit,
    _contiguous_runs,
    _cross_check_label_vs_index,
    _file_md5,
    _parity_stats,
    _parse_ctxdec_table,
    _parse_ctxflat_table,
    _parse_index_lbl_columns,
    _parse_index_tab_t01_row,
    _parse_leading_float,
    _parse_pds3_attached_label,
    _strip_pds3_text_header,
    _strip_quotes,
    audit_ctx_edr_radiometry,
)


def _make_pds3_text(body_lines: list[str], *, include_end: bool = True) -> str:
    header = [
        "PDS_VERSION_ID      = PDS3",
        "RECORD_TYPE         = STREAM",
        "OBJECT              = TEXT",
        '  NOTE              = "Synthetic fixture"',
        "END_OBJECT          = TEXT",
    ]
    if include_end:
        header.append("END")
    header.append("")
    return "\n".join(header + body_lines) + "\n"


def _make_attached_label_bytes(
    *,
    product_id: str = edr_mod.PRODUCT_ID,
    lines: int = 12,
    line_samples: int = 5056,
    sample_bits: int = 8,
    sample_bit_mode: str = "SQROOT",
    exposure_str: str = "1.877 <MSEC>",
    orbit_str: str = "883",
    checksum_str: str = "16#00000000#",
    omit_key: str | None = None,
    duplicate_orbit: bool = False,
    total_size: int = 5056,
) -> bytes:
    entries = [
        ("PDS_VERSION_ID", "PDS3"),
        ("PRODUCT_ID", f'"{product_id}"'),
        ("ORIGINAL_PRODUCT_ID", '"4A_04_1001005900"'),
        ("START_TIME", "2006-10-04T07:32:21.079"),
        ("STOP_TIME", "2006-10-04T07:32:34.531"),
        ("SPACECRAFT_CLOCK_START_COUNT", '"0844414359:228"'),
        ("FOCAL_PLANE_TEMPERATURE", "291.1 <K>"),
        ("SAMPLE_BIT_MODE_ID", f'"{sample_bit_mode}"'),
        ("OFFSET_MODE_ID", '"195/234/232"'),
        ("LINE_EXPOSURE_DURATION", exposure_str),
        ("SAMPLING_FACTOR", "1"),
        ("SAMPLE_FIRST_PIXEL", "0"),
        ("DATA_QUALITY_DESC", '"OK"'),
        ("ORBIT_NUMBER", orbit_str),
        ("RECORD_BYTES", str(line_samples)),
        ("FILE_RECORDS", str(lines + 1)),
        ("LABEL_RECORDS", "1"),
        ("^IMAGE", "2"),
        ("LINES", str(lines)),
        ("LINE_SAMPLES", str(line_samples)),
        ("SAMPLE_BITS", str(sample_bits)),
        ("CHECKSUM", checksum_str),
    ]
    body_lines = []
    for key, val in entries:
        if key == omit_key:
            continue
        body_lines.append(f"{key} = {val}")
        if duplicate_orbit and key == "ORBIT_NUMBER":
            body_lines.append(f"{key} = 999")
    body_lines.append("END")
    raw = ("\n".join(body_lines) + "\n").encode("ascii")
    if len(raw) > total_size:
        raise AssertionError("Synthetic label exceeds total_size")
    return raw + b"\x00" * (total_size - len(raw))


def _make_synthetic_ctx_image(lines: int = 12, line_samples: int = 5056) -> np.ndarray:
    img = np.zeros((lines, line_samples), dtype=np.uint8)
    for r in range(lines):
        drift = r // 4
        img[r, 0::2] = 9 + drift
        img[r, 1::2] = 8 + drift
        img[r, 14] = 12 + drift  # high-dark pixel 14
        img[r, 38] = 55
        img[r, 39:5038:2] = 75
        img[r, 40:5038:2] = 74
    return img


def _make_index_files(
    index_dir: Path,
    *,
    lines: int = 12,
    line_samples: int = 5056,
    overrides: dict[str, str] | None = None,
    duplicate_t01: bool = False,
) -> tuple[Path, Path]:
    index_dir.mkdir(parents=True, exist_ok=True)
    fields: list[tuple[str, int, str]] = [
        ("PRODUCT_ID", 28, f'"{edr_mod.PRODUCT_ID}"'),
        ("ORIGINAL_PRODUCT_ID", 18, '"4A_04_1001005900"'),
        ("IMAGE_TIME", 25, '"2006-10-04T07:32:21.079"'),
        ("LINES", 6, str(lines)),
        ("LINE_SAMPLES", 6, str(line_samples)),
        ("SPATIAL_SUMMING", 2, "1"),
        ("FOCAL_PLANE_TEMPERATURE", 6, "291.1"),
        ("LINE_EXPOSURE_DURATION", 8, "1.877"),
        ("OFFSET_MODE_ID", 13, '"195/234/232"'),
        ("SAMPLE_FIRST_PIXEL", 4, "0"),
        ("DATA_QUALITY_DESC", 6, '"OK"'),
        ("ORBIT_NUMBER", 6, "883"),
        ("SPACECRAFT_CLOCK_START_COUNT", 16, '"0844414359:228"'),
        ("EMISSION_ANGLE", 6, "8.32"),
        ("INCIDENCE_ANGLE", 6, "46.65"),
        ("PHASE_ANGLE", 6, "54.53"),
        ("CENTER_LONGITUDE", 6, "281.50"),
        ("CENTER_LATITUDE", 6, "20.61"),
        ("TARGET_CENTER_DISTANCE", 8, "3672.17"),
        ("SLANT_DISTANCE", 7, "281.18"),
        ("SOLAR_DISTANCE", 12, "242034088.6"),
        ("SOLAR_LONGITUDE", 6, "115.71"),
        ("LOCAL_TIME", 5, "15.37"),
    ]
    override_map = overrides or {}

    def _render_row(values_map: dict[str, str]) -> str:
        return ",".join(f"{values_map[name]:<{w}s}" for name, w, _ in fields)

    t01_values = {name: override_map.get(name, val) for name, _w, val in fields}
    other_values = {
        name: ('"OTHER_PRODUCT_ID"' if name == "PRODUCT_ID" else val)
        for name, _w, val in fields
    }
    rows = [_render_row(other_values), _render_row(t01_values)]
    if duplicate_t01:
        rows.append(_render_row(t01_values))

    lbl_lines = [
        "PDS_VERSION_ID = PDS3",
        "OBJECT = TABLE",
        f" ROWS = {len(rows)}",
        f" COLUMNS = {len(fields)}",
    ]
    pos_1based = 1
    for col_no, (name, w, _val) in enumerate(fields, start=1):
        lbl_lines.extend(
            [
                "OBJECT = COLUMN",
                f"NAME = {name}",
                f"COLUMN_NUMBER = {col_no}",
                f"START_BYTE = {pos_1based}",
                f"BYTES = {w}",
                "END_OBJECT = COLUMN",
            ]
        )
        pos_1based += w + 1
    lbl_lines.append("END_OBJECT = TABLE")
    lbl_lines.append("END")

    lbl_path = index_dir / "index.lbl"
    tab_path = index_dir / "index.tab"
    lbl_path.write_text("\n".join(lbl_lines) + "\n", encoding="ascii", newline="\n")
    tab_path.write_text("\n".join(rows) + "\n", encoding="ascii", newline="\n")
    return lbl_path, tab_path


def _setup_fixture_tree(
    tmp_path: Path,
    monkeypatch,
    *,
    lines: int = 12,
    line_samples: int = 5056,
    label_product_id: str = edr_mod.PRODUCT_ID,
    alter_pinned_label: bool = False,
    truncate_payload: bool = False,
    bad_checksum: bool = False,
) -> Path:
    ctx_ode = tmp_path / "ctx_ode"
    edr_dir = ctx_ode / "edr"
    lbl_dir = ctx_ode / "pds3_labels"
    calib_dir = ctx_ode / "mrox_0005" / "calib"
    index_dir = ctx_ode / "mrox_0005" / "index"
    edr_dir.mkdir(parents=True, exist_ok=True)
    lbl_dir.mkdir(parents=True, exist_ok=True)
    calib_dir.mkdir(parents=True, exist_ok=True)

    img = _make_synthetic_ctx_image(lines=lines, line_samples=line_samples)
    payload = img.tobytes()
    checksum = int(img.sum(dtype=np.uint64) & np.uint64(0xFFFFFFFF))
    if bad_checksum:
        checksum ^= 0x1

    attached_label = _make_attached_label_bytes(
        product_id=label_product_id,
        lines=lines,
        line_samples=line_samples,
        checksum_str=f"16#{checksum:08X}#",
    )
    pinned_label = (
        attached_label[:-1] + b"X" if alter_pinned_label else attached_label
    )
    (lbl_dir / edr_mod.PINNED_LABEL_FILENAME).write_bytes(pinned_label)

    stored_payload = payload[:-1] if truncate_payload else payload
    (edr_dir / edr_mod.EDR_FILENAME).write_bytes(attached_label + stored_payload)

    (calib_dir / "ctxcal.txt").write_text(
        _make_pds3_text(["CTX calibration placeholder"]),
        encoding="ascii",
        newline="\n",
    )
    # 256-entry strictly increasing LUT in [1, 4080]
    dec_entries = [str(1 + int(round(i * 4079 / 255))) for i in range(256)]
    (calib_dir / "ctxdec.txt").write_text(
        _make_pds3_text(dec_entries), encoding="ascii", newline="\n"
    )
    # 5064-entry flat table: [39..5037] non-zero with slight even/odd gain ratio
    flat_rows = []
    for i in range(5064):
        if 39 <= i <= 5037:
            val = "0.994" if i % 2 == 0 else "1.006"
        else:
            val = "0"
        flat_rows.append(f"{i} {val}")
    (calib_dir / "ctxflat.txt").write_text(
        _make_pds3_text(flat_rows), encoding="ascii", newline="\n"
    )

    _make_index_files(index_dir, lines=lines, line_samples=line_samples)
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    return ctx_ode


def test_text_label_and_value_parsers(tmp_path):
    assert _strip_quotes('"abc"') == "abc"
    assert _strip_quotes("abc") == "abc"
    assert math.isclose(_parse_leading_float("1.877 <MSEC>", "EXP"), 1.877)
    with pytest.raises(CTXEdrRadiometricAuditError, match="Expected numeric"):
        _parse_leading_float("N/A", "EXP")
    with pytest.raises(CTXEdrRadiometricAuditError, match="Non-finite"):
        _parse_leading_float("1e999", "EXP")

    no_end = tmp_path / "no_end.txt"
    no_end.write_text("HEADER = 1\n", encoding="ascii", newline="\n")
    with pytest.raises(CTXEdrRadiometricAuditError, match="Missing PDS3 END"):
        _strip_pds3_text_header(no_end)

    lbl_ok = _parse_pds3_attached_label(_make_attached_label_bytes(duplicate_orbit=True))
    assert lbl_ok["orbit_number"] == 883
    assert lbl_ok["checksum_hex"] == "0x00000000"

    with pytest.raises(CTXEdrRadiometricAuditError, match="missing required keys"):
        _parse_pds3_attached_label(_make_attached_label_bytes(omit_key="CHECKSUM"))
    with pytest.raises(CTXEdrRadiometricAuditError, match="Invalid PDS3 radix"):
        _parse_pds3_attached_label(_make_attached_label_bytes(checksum_str="9FD7A4D6"))
    with pytest.raises(CTXEdrRadiometricAuditError, match="Non-integer field"):
        _parse_pds3_attached_label(_make_attached_label_bytes(orbit_str="abc"))
    with pytest.raises(CTXEdrRadiometricAuditError, match="violates expected"):
        _parse_pds3_attached_label(_make_attached_label_bytes(sample_bits=12))
    with pytest.raises(CTXEdrRadiometricAuditError, match="strictly positive"):
        _parse_pds3_attached_label(_make_attached_label_bytes(exposure_str="0.0 <MSEC>"))


def test_ctxdec_ctxflat_and_index_parsers(tmp_path):
    dec_ok = tmp_path / "ctxdec.txt"
    dec_ok.write_text(
        _make_pds3_text([str(1 + i) for i in range(256)]),
        encoding="ascii",
        newline="\n",
    )
    lut = _parse_ctxdec_table(dec_ok)
    assert lut.shape == (256,)
    assert _file_md5(dec_ok) == hashlib.md5(dec_ok.read_bytes()).hexdigest()

    dec_short = tmp_path / "dec_short.txt"
    dec_short.write_text(_make_pds3_text(["1", "2"]), encoding="ascii", newline="\n")
    with pytest.raises(CTXEdrRadiometricAuditError, match="expected 256"):
        _parse_ctxdec_table(dec_short)

    dec_nonint = tmp_path / "dec_nonint.txt"
    dec_nonint.write_text(
        _make_pds3_text(["x"] + [str(i) for i in range(255)]),
        encoding="ascii",
        newline="\n",
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="Non-integer entry"):
        _parse_ctxdec_table(dec_nonint)

    dec_noninc = tmp_path / "dec_noninc.txt"
    dec_noninc.write_text(
        _make_pds3_text(["5"] * 256), encoding="ascii", newline="\n"
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="strictly increasing"):
        _parse_ctxdec_table(dec_noninc)

    dec_oob = tmp_path / "dec_oob.txt"
    dec_oob.write_text(
        _make_pds3_text([str(3900 + i) for i in range(256)]),
        encoding="ascii",
        newline="\n",
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="outside 12-bit bounds"):
        _parse_ctxdec_table(dec_oob)

    # ctxflat.txt
    flat_ok = tmp_path / "ctxflat.txt"
    flat_ok.write_text(
        _make_pds3_text([f"{i} {'1.0' if 39 <= i <= 5037 else '0'}" for i in range(5064)]),
        encoding="ascii",
        newline="\n",
    )
    assert _parse_ctxflat_table(flat_ok, line_samples=5056).shape == (5056,)
    with pytest.raises(CTXEdrRadiometricAuditError, match="exceeds usable"):
        _parse_ctxflat_table(flat_ok, line_samples=5057)

    for fname, rows, pattern in (
        ("flat_short.txt", ["0 0"], "expected 5064"),
        ("flat_mal.txt", ["0"] + [f"{i} 0" for i in range(1, 5064)], "Malformed"),
        ("flat_nonnum.txt", ["0 abc"] + [f"{i} 0" for i in range(1, 5064)], "Non-numeric"),
        ("flat_neg.txt", ["0 -1.0"] + [f"{i} 0" for i in range(1, 5064)], "negative or non-finite"),
        ("flat_idx.txt", ["1 0"] + [f"{i} 0" for i in range(1, 5064)], "contiguous 0..5063"),
        ("flat_tail.txt", [f"{i} 0" for i in range(5063)] + ["5063 1.0"], "trailing 8"),
    ):
        p = tmp_path / fname
        p.write_text(_make_pds3_text(rows), encoding="ascii", newline="\n")
        with pytest.raises(CTXEdrRadiometricAuditError, match=pattern):
            _parse_ctxflat_table(p, line_samples=5056)

    # index.lbl / index.tab
    idx_dir = tmp_path / "idx_ok"
    lbl_path, tab_path = _make_index_files(idx_dir)
    declared_rows, cols = _parse_index_lbl_columns(lbl_path)
    row = _parse_index_tab_t01_row(tab_path, declared_rows, cols, edr_mod.PRODUCT_ID)
    assert row["PRODUCT_ID"] == edr_mod.PRODUCT_ID

    lbl_parsed = _parse_pds3_attached_label(_make_attached_label_bytes())
    xcheck = _cross_check_label_vs_index(lbl_parsed, row)
    assert xcheck["all_fields_matched"] is True

    bad_row = dict(row, ORBIT_NUMBER="999")
    with pytest.raises(CTXEdrRadiometricAuditError, match="mismatch on fields"):
        _cross_check_label_vs_index(lbl_parsed, bad_row)
    with pytest.raises(CTXEdrRadiometricAuditError, match="Invalid SOLAR_DISTANCE"):
        _cross_check_label_vs_index(lbl_parsed, dict(row, SOLAR_DISTANCE="0"))
    with pytest.raises(CTXEdrRadiometricAuditError, match="Invalid INCIDENCE_ANGLE"):
        _cross_check_label_vs_index(lbl_parsed, dict(row, INCIDENCE_ANGLE="90.0"))

    with pytest.raises(CTXEdrRadiometricAuditError, match="row count mismatch"):
        _parse_index_tab_t01_row(tab_path, 99, cols, edr_mod.PRODUCT_ID)

    idx_dup = tmp_path / "idx_dup"
    lbl_d, tab_d = _make_index_files(idx_dup, duplicate_t01=True)
    dr_d, cols_d = _parse_index_lbl_columns(lbl_d)
    with pytest.raises(CTXEdrRadiometricAuditError, match="Expected exactly 1"):
        _parse_index_tab_t01_row(tab_d, dr_d, cols_d, edr_mod.PRODUCT_ID)

    tab_short = tmp_path / "short.tab"
    tab_short.write_text(f"{edr_mod.PRODUCT_ID}\n", encoding="ascii", newline="\n")
    with pytest.raises(CTXEdrRadiometricAuditError, match="shorter than schema"):
        _parse_index_tab_t01_row(tab_short, 1, cols, edr_mod.PRODUCT_ID)

    for fname, content, pattern in (
        ("lbl_norows.lbl", "COLUMNS = 1\n", "missing required ROWS"),
        (
            "lbl_badblk.lbl",
            "ROWS = 1\nCOLUMNS = 1\nOBJECT = COLUMN\nNAME = A\nEND_OBJECT = COLUMN\n",
            "Malformed OBJECT = COLUMN",
        ),
        (
            "lbl_badspan.lbl",
            "ROWS = 1\nCOLUMNS = 1\nOBJECT = COLUMN\nNAME = A\nSTART_BYTE = 0\nBYTES = 5\nEND_OBJECT = COLUMN\n",
            "Invalid byte span",
        ),
        (
            "lbl_cnt.lbl",
            "ROWS = 1\nCOLUMNS = 2\nOBJECT = COLUMN\nNAME = A\nSTART_BYTE = 1\nBYTES = 5\nEND_OBJECT = COLUMN\n",
            "declared 2 columns, parsed 1",
        ),
    ):
        p = tmp_path / fname
        p.write_text(content, encoding="ascii", newline="\n")
        with pytest.raises(CTXEdrRadiometricAuditError, match=pattern):
            _parse_index_lbl_columns(p)


def test_radiometry_helpers_and_edge_cases():
    assert _contiguous_runs(np.array([], dtype=np.int64)) == []
    assert _contiguous_runs(np.array([2, 3, 4, 8, 9], dtype=np.int64)) == [[2, 4], [8, 9]]

    arr = np.ones((2, 6), dtype=np.float64)
    with pytest.raises(CTXEdrRadiometricAuditError, match="both even and odd"):
        _parity_stats(arr, np.array([0, 2, 4], dtype=np.int64))

    img_tiny = _make_synthetic_ctx_image(lines=2, line_samples=5056)
    lut = np.linspace(1.0, 4080.0, 256)
    flat_zero = np.zeros(5056, dtype=np.float64)
    with pytest.raises(CTXEdrRadiometricAuditError, match="no non-zero divisors"):
        _compute_radiometry_audit(
            img_tiny,
            lut,
            flat_zero,
            exposure_ms=1.877,
            summing=1,
            solar_distance_km=242034088.6,
            incidence_angle_deg=46.65,
        )

    flat_ok = np.zeros(5056, dtype=np.float64)
    flat_ok[39:5038] = 1.0
    rad_tiny = _compute_radiometry_audit(
        img_tiny,
        lut,
        flat_ok,
        exposure_ms=1.877,
        summing=1,
        solar_distance_km=242034088.6,
        incidence_angle_deg=46.65,
    )
    assert rad_tiny["dark_reference_linear_dn"]["along_track_drift"]["window_lines"] == 2


def test_audit_ctx_edr_radiometry_end_to_end_and_error_guards(tmp_path, monkeypatch):
    ctx_ode = _setup_fixture_tree(tmp_path / "ok", monkeypatch)
    report = audit_ctx_edr_radiometry(ctx_ode_root=ctx_ode)

    assert report["audit_kind"] == "ctx_t01_edr_radiometric_audit"
    assert report["product_id"] == edr_mod.PRODUCT_ID
    assert report["edr_file"]["pds3_checksum_matched"] is True
    assert report["index_cross_check"]["all_fields_matched"] is True

    rad = report["radiometry"]
    assert rad["ctxflat_summary"]["nonzero_count"] == 4999
    assert rad["ctxflat_summary"]["nonzero_runs_inclusive"] == [[39, 5037]]
    assert rad["ctxflat_summary"]["zero_indices_in_active_window"] == [38]
    assert rad["dark_reference_linear_dn"]["col14_inclusion_delta_dn"] > 0.0
    assert rad["even_odd_parity_ctxflat_nonzero"]["window"] == [39, 5037]
    assert (
        rad["even_odd_parity_ctxflat_nonzero"]["flattened_per_line_excl14"][
            "even_col_count"
        ]
        == 2499
    )
    assert (
        rad["even_odd_parity_ctxflat_nonzero"]["flattened_per_line_excl14"][
            "odd_col_count"
        ]
        == 2500
    )
    assert rad["radiance_and_iof"]["i_over_f"]["median"] > 0.0
    assert rad["radiance_and_iof"]["relative_scale_uncertainty_1sigma_pct"] > 20.0

    # 9 True flags
    assert report["edr_local_fingerprint_verified"] is True
    assert report["edr_attached_label_matches_pinned"] is True
    assert report["edr_pds3_checksum_verified"] is True
    assert report["mrox0005_calib_and_index_fingerprints_verified"] is True
    assert report["mrox0005_index_row_cross_checked"] is True
    assert report["ctxdec_table_verified"] is True
    assert report["ctxflat_table_verified"] is True
    assert report["ctxcal_radiometry_executed"] is True
    assert report["even_odd_parity_audited"] is True

    # 15 False flags
    assert report["independent_nasa_edr_manifest_checksum_verified"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_mroctx2isis_ctxcal_parity_verified"] is False
    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_illumination_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["ctx_mola_alignment_verified"] is False
    assert report["image_georegistration_verified"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False

    # End-to-end error guards
    ctx_pin = _setup_fixture_tree(
        tmp_path / "pin_diff", monkeypatch, alter_pinned_label=True
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="differ from pinned"):
        audit_ctx_edr_radiometry(ctx_ode_root=ctx_pin)

    ctx_pid = _setup_fixture_tree(
        tmp_path / "bad_pid", monkeypatch, label_product_id="WRONG_PRODUCT"
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="Unexpected PRODUCT_ID"):
        audit_ctx_edr_radiometry(ctx_ode_root=ctx_pid)

    ctx_trunc = _setup_fixture_tree(
        tmp_path / "trunc", monkeypatch, truncate_payload=True
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="Payload byte mismatch"):
        audit_ctx_edr_radiometry(ctx_ode_root=ctx_trunc)

    ctx_chk = _setup_fixture_tree(
        tmp_path / "bad_chk", monkeypatch, bad_checksum=True
    )
    with pytest.raises(CTXEdrRadiometricAuditError, match="PDS3 IMAGE CHECKSUM mismatch"):
        audit_ctx_edr_radiometry(ctx_ode_root=ctx_chk)

    with monkeypatch.context() as mp:
        def _fail_sha(path, size, sha):
            if Path(path).name == edr_mod.EDR_FILENAME:
                raise ValueError("bad edr sha")

        mp.setattr(t01_audit, "verify_kernel", _fail_sha)
        with pytest.raises(CTXEdrRadiometricAuditError, match="bad edr sha"):
            audit_ctx_edr_radiometry(ctx_ode_root=ctx_ode)

    with monkeypatch.context() as mp:
        mp.setattr(
            Path, "is_symlink", lambda self: self.name == edr_mod.EDR_FILENAME
        )
        with pytest.raises(CTXEdrRadiometricAuditError, match="Symbolic-link"):
            audit_ctx_edr_radiometry(ctx_ode_root=ctx_ode)