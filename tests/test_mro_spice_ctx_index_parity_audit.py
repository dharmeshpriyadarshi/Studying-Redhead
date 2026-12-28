"""Offline tests for MROX_0005 index.tab vs. SPICE and ODE footprint parity audit."""

import io
import math
import struct
import zipfile
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_ctx_index_parity_audit as idx_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_index_parity_audit import (
    CTXIndexParityAuditError,
    _cw_angle_deg,
    _east_to_west_deg,
    _evaluate_ode_vs_index_conversion,
    _haversine_m,
    _inspect_ode_shapefile_zip,
    _parse_all_index_rows,
    _pc_to_pg_deg,
    _pg_to_pc_deg,
    _read_dbf_bytes,
    _summarize_residuals,
    _west_to_east_deg,
    _wrap_hour_diff,
    audit_ctx_index_parity,
)


def _build_dbf(fields: list[tuple[str, str, int]], records: list[dict[str, str]], *, deleted_first: bool = False) -> bytes:
    header_len = 32 + 32 * len(fields) + 1
    rec_len = 1 + sum(width for _name, _ftype, width in fields)
    header = bytearray(header_len)
    struct.pack_into("<IHH", header, 4, len(records), header_len, rec_len)
    for i, (name, ftype, width) in enumerate(fields):
        off = 32 + i * 32
        header[off : off + len(name)] = name.encode("ascii")[:11]
        header[off + 11] = ord(ftype)
        header[off + 16] = width
    header[header_len - 1] = 0x0D

    payload = bytearray()
    for r_idx, rec in enumerate(records):
        flag = b"*" if (deleted_first and r_idx == 0) else b" "
        payload.extend(flag)
        for name, _ftype, width in fields:
            val = rec.get(name, "").encode("latin-1")[:width]
            payload.extend(val.ljust(width, b" "))
    return bytes(header + payload)


def _build_ode_zip(zip_path: Path, *, declare_pc: bool = True, diff_dbf: bool = False, extra_rec: bool = False) -> None:
    fields = [
        ("ShpSource", "C", 25),
        ("CenterLat", "C", 10),
        ("CenterLon", "C", 10),
        ("EmAngle", "C", 8),
        ("InAngle", "C", 8),
        ("PhAngle", "C", 8),
        ("SolLong", "C", 8),
    ]
    base_rec = {
        "ShpSource": "PDS Archive Index Table",
        "CenterLat": "20.3883",
        "CenterLon": "78.4995",
        "EmAngle": "8.32",
        "InAngle": "46.65",
        "PhAngle": "54.53",
        "SolLong": "115.71",
    }
    alt_rec = dict(base_rec, CenterLat="20.9999") if diff_dbf else dict(base_rec)
    pc_line = idx_mod.PLANETOCENTRIC_SENTENCE if declare_pc else "No CRS note."
    xml_body = f"<metadata><note>{pc_line}</note></metadata>".encode("utf-8")

    with zipfile.ZipFile(zip_path, "w") as zf:
        for variant, rec in (("c0a", base_rec), ("c180a", base_rec), ("ga", alt_rec)):
            recs = [rec, dict(rec)] if (extra_rec and variant == "c0a") else [rec]
            zf.writestr(f"t01_img_{variant}.dbf", _build_dbf(fields, recs))
            zf.writestr(f"t01_img_{variant}.shp.xml", xml_body)


def _build_index_files(index_dir: Path) -> tuple[Path, Path]:
    index_dir.mkdir(parents=True, exist_ok=True)
    schema = [
        ("PRODUCT_ID", 28),
        ("IMAGE_TIME", 25),
        ("LINES", 6),
        ("SPATIAL_SUMMING", 2),
        ("LINE_EXPOSURE_DURATION", 6),
        ("CENTER_LATITUDE", 6),
        ("CENTER_LONGITUDE", 7),
        ("UPPER_LEFT_LATITUDE", 6),
        ("UPPER_LEFT_LONGITUDE", 7),
        ("UPPER_RIGHT_LATITUDE", 6),
        ("UPPER_RIGHT_LONGITUDE", 7),
        ("LOWER_LEFT_LATITUDE", 6),
        ("LOWER_LEFT_LONGITUDE", 7),
        ("LOWER_RIGHT_LATITUDE", 6),
        ("LOWER_RIGHT_LONGITUDE", 7),
        ("SCALED_IMAGE_WIDTH", 6),
        ("SCALED_IMAGE_HEIGHT", 6),
        ("SCALED_PIXEL_WIDTH", 5),
        ("PIXEL_ASPECT_RATIO", 5),
        ("IMAGE_SKEW_ANGLE", 5),
        ("NORTH_AZIMUTH", 6),
        ("SUB_SOLAR_AZIMUTH", 6),
        ("EMISSION_ANGLE", 5),
        ("INCIDENCE_ANGLE", 5),
        ("PHASE_ANGLE", 5),
        ("SPACECRAFT_ALTITUDE", 6),
        ("TARGET_CENTER_DISTANCE", 7),
        ("SLANT_DISTANCE", 6),
        ("SUB_SPACECRAFT_LATITUDE", 6),
        ("SUB_SPACECRAFT_LONGITUDE", 7),
        ("SUB_SOLAR_LATITUDE", 6),
        ("SUB_SOLAR_LONGITUDE", 7),
        ("SOLAR_DISTANCE", 12),
        ("SOLAR_LONGITUDE", 6),
        ("LOCAL_TIME", 5),
    ]
    t01_row = {
        "PRODUCT_ID": f'"{idx_mod.PRODUCT_ID}"',
        "IMAGE_TIME": '"2006-10-04T07:32:21.079"',
        "LINES": "7168",
        "SPATIAL_SUMMING": "1",
        "LINE_EXPOSURE_DURATION": "1.877",
        "CENTER_LATITUDE": "20.61",
        "CENTER_LONGITUDE": "281.50",
        "UPPER_LEFT_LATITUDE": "20.22",
        "UPPER_LEFT_LONGITUDE": "281.71",
        "UPPER_RIGHT_LATITUDE": "20.28",
        "UPPER_RIGHT_LONGITUDE": "281.20",
        "LOWER_LEFT_LATITUDE": "20.94",
        "LOWER_LEFT_LONGITUDE": "281.80",
        "LOWER_RIGHT_LATITUDE": "21.00",
        "LOWER_RIGHT_LONGITUDE": "281.29",
        "SCALED_IMAGE_WIDTH": "28.45",
        "SCALED_IMAGE_HEIGHT": "43.05",
        "SCALED_PIXEL_WIDTH": "5.68",
        "PIXEL_ASPECT_RATIO": "1.06",
        "IMAGE_SKEW_ANGLE": "90.1",
        "NORTH_AZIMUTH": "277.19",
        "SUB_SOLAR_AZIMUTH": "199.55",
        "EMISSION_ANGLE": "8.32",
        "INCIDENCE_ANGLE": "46.65",
        "PHASE_ANGLE": "54.53",
        "SPACECRAFT_ALTITUDE": "278.45",
        "TARGET_CENTER_DISTANCE": "3672.17",
        "SLANT_DISTANCE": "281.18",
        "SUB_SPACECRAFT_LATITUDE": "20.69",
        "SUB_SPACECRAFT_LONGITUDE": "280.83",
        "SUB_SOLAR_LATITUDE": "22.79",
        "SUB_SOLAR_LONGITUDE": "331.86",
        "SOLAR_DISTANCE": "242034088.6",
        "SOLAR_LONGITUDE": "115.71",
        "LOCAL_TIME": "15.37",
    }
    sum2_row = dict(t01_row, PRODUCT_ID='"T01_SUM2_ROW"', SPATIAL_SUMMING="2", LINES="63488", LINE_EXPOSURE_DURATION="1.884")

    def _fmt(row_dict: dict[str, str]) -> str:
        return ",".join(f"{row_dict[name]:<{w}s}" for name, w in schema)

    lbl_lines = ["PDS_VERSION_ID = PDS3", "OBJECT = TABLE", "ROWS = 2", f"COLUMNS = {len(schema)}"]
    pos = 1
    for i, (name, w) in enumerate(schema, start=1):
        lbl_lines.extend(
            ["OBJECT = COLUMN", f"NAME = {name}", f"COLUMN_NUMBER = {i}", f"START_BYTE = {pos}", f"BYTES = {w}", "END_OBJECT = COLUMN"]
        )
        pos += w + 1
    lbl_lines.extend(["END_OBJECT = TABLE", "END"])
    lbl_path = index_dir / "index.lbl"
    tab_path = index_dir / "index.tab"
    lbl_path.write_text("\n".join(lbl_lines) + "\n", encoding="ascii", newline="\n")
    tab_path.write_text(_fmt(t01_row) + "\n" + _fmt(sum2_row) + "\n", encoding="ascii", newline="\n")
    return lbl_path, tab_path


class _FakeSpice:
    RE = 3396.19
    RP = 3376.20

    def kclear(self):
        return None

    def furnsh(self, _path):
        return None

    def bodvrd(self, _body, _item, _maxn):
        return (3, np.array([self.RE, self.RE, self.RP]))

    def str2et(self, _timestr):
        return 213219206.0

    def pgrrec(self, _body, lon_w_rad, lat_pg_rad, _alt, re_km, f):
        rp_km = re_km * (1.0 - f)
        lat_pc = math.atan(((rp_km / re_km) ** 2) * math.tan(lat_pg_rad))
        lon_e = -lon_w_rad
        r = re_km
        return np.array([r * math.cos(lat_pc) * math.cos(lon_e), r * math.cos(lat_pc) * math.sin(lon_e), r * math.sin(lat_pc)])

    def recpgr(self, _body, rect, _re_km, _f):
        return (math.radians(280.83), math.radians(20.69), 0.0)

    def vsep(self, v1, v2):
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        return math.acos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / (n1 * n2))))

    def spkezr(self, targ, _et, _frame, _ab, _obs):
        if targ == "SUN":
            return (np.array([242034088.6, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0)
        return (np.array([3672.17, 0.0, 0.0, 0.0, 0.0, 0.0]), 0.0)

    def subpnt(self, _method, _target, _et, _fixref, _ab, _obs):
        pt = np.array([3396.19, 0.0, 0.0])
        return (pt, 0.0, np.array([278.45, 0.0, 0.0]))

    def subslr(self, _method, _target, _et, _fixref, _ab, _obs):
        return (np.array([3396.19, 100.0, 50.0]), 0.0, np.array([0.0, 0.0, 0.0]))

    def lspcn(self, _body, _et, _ab):
        return math.radians(115.71)

    def et2lst(self, _et, _body, _lon, _ltype):
        return (15, 21, 26, "15:21:26", "03:21:26 P.M.")

    def ilumin(self, _method, _target, _et, _fixref, _ab, _obs, _spoint):
        return (0.0, np.zeros(3), math.radians(54.53), math.radians(46.65), math.radians(8.32))


def _fake_footprint_report() -> dict:
    return {
        "archived_footprint": {
            "vertices_east_north": [
                [78.71, 20.7747],
                [78.80, 20.0610],
                [78.29, 20.0016],
                [78.20, 20.7152],
            ],
            "center_east_north": [78.4995, 20.3883],
        },
        "comparisons": [
            {
                "timing_convention": "modeled_center",
                "aberration_correction": "NONE",
                "center_comparison": {
                    "spice_planetocentric_lat_deg": 20.387574,
                    "spice_east_lon_deg": 78.500968,
                },
                "corner_comparisons": [
                    {"matched_spice_corner": "L0_S0", "spice_planetocentric_lat_deg": 20.00055, "spice_east_lon_deg": 78.29659},
                    {"matched_spice_corner": "L0_S4999", "spice_planetocentric_lat_deg": 20.05924, "spice_east_lon_deg": 78.79731},
                    {"matched_spice_corner": "L7167_S0", "spice_planetocentric_lat_deg": 20.71501, "spice_east_lon_deg": 78.20007},
                    {"matched_spice_corner": "L7167_S4999", "spice_planetocentric_lat_deg": 20.77386, "spice_east_lon_deg": 78.70402},
                ],
            }
        ],
    }


def test_geometry_and_dbf_helpers(tmp_path):
    re_km, rp_km = 3396.19, 3376.20
    pc = _pg_to_pc_deg(20.61, re_km, rp_km)
    assert math.isclose(_pc_to_pg_deg(pc, re_km, rp_km), 20.61, abs_tol=1e-9)
    assert math.isclose(_west_to_east_deg(_east_to_west_deg(78.5)), 78.5, abs_tol=1e-9)
    assert math.isclose(_wrap_hour_diff(0.1, 23.9), 0.2, abs_tol=1e-9)
    assert _haversine_m(20.0, 78.0, 20.0, 78.0, re_km) == 0.0
    ang = _cw_angle_deg(np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0]))
    assert math.isclose(ang, 270.0, abs_tol=1e-9)

    summary = _summarize_residuals([-1.0, 0.0, 1.0])
    assert summary["count"] == 3 and summary["max_abs"] == 1.0
    with pytest.raises(CTXIndexParityAuditError, match="empty residual"):
        _summarize_residuals([])

    # DBF parsing + error paths
    raw_del = _build_dbf([("A", "C", 4)], [{"A": "skip"}, {"A": "keep"}], deleted_first=True)
    assert _read_dbf_bytes(raw_del) == [{"A": "keep"}]
    with pytest.raises(CTXIndexParityAuditError, match="Truncated DBF header"):
        _read_dbf_bytes(b"short")
    with pytest.raises(CTXIndexParityAuditError, match="Invalid DBF header"):
        _read_dbf_bytes(b"\x00" * 32)
    bad_flen = bytearray(_build_dbf([("A", "C", 4)], []))
    bad_flen[32 + 16] = 0
    with pytest.raises(CTXIndexParityAuditError, match="Invalid DBF field length"):
        _read_dbf_bytes(bytes(bad_flen))
    trunc_rec = _build_dbf([("A", "C", 4)], [{"A": "keep"}])[:-1]
    with pytest.raises(CTXIndexParityAuditError, match="Truncated DBF record"):
        _read_dbf_bytes(trunc_rec)

    zip_empty = tmp_path / "empty.zip"
    with zipfile.ZipFile(zip_empty, "w") as zf:
        zf.writestr("readme.txt", "none")
    with pytest.raises(CTXIndexParityAuditError, match="missing expected .dbf"):
        _inspect_ode_shapefile_zip(zip_empty)

    zip_extra = tmp_path / "extra.zip"
    _build_ode_zip(zip_extra, extra_rec=True)
    with pytest.raises(CTXIndexParityAuditError, match="Expected 1 DBF record"):
        _inspect_ode_shapefile_zip(zip_extra)


def test_audit_ctx_index_parity_end_to_end_and_guards(tmp_path, monkeypatch):
    spice_root = tmp_path / "spice"
    ode_root = tmp_path / "ctx_ode"
    (ode_root / "shapefiles").mkdir(parents=True)
    (ode_root / "kml").mkdir(parents=True)
    lbl_path, tab_path = _build_index_files(ode_root / "mrox_0005" / "index")
    zip_path = ode_root / idx_mod.ODE_ZIP_REL
    _build_ode_zip(zip_path, declare_pc=True, diff_dbf=False)
    (ode_root / idx_mod.ODE_KML_REL).write_text("<kml/>", encoding="utf-8")

    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    fp_rep = _fake_footprint_report()

    report = audit_ctx_index_parity(
        spice_root=spice_root,
        ode_root=ode_root,
        spice_api=_FakeSpice(),
        footprint_report=fp_rep,
        t01_et_center=213219212.98757282,
    )
    assert report["audit_kind"] == "mro_ctx_index_tab_parity_audit"
    assert report["ode_vs_index_conversion"]["pck00008_all_four_corners_round4_exact"] is True
    assert report["ode_shapefile_archive"]["all_dbfs_identical"] is True
    assert report["ode_shapefile_archive"]["all_xml_variants_declare_planetocentric"] is True
    assert report["mrox0005_volume_audit"]["rows_audited"] == 2
    assert len(report["mrox0005_volume_audit"]["spatial_summing_gt1_diagnostics"]) == 1

    # 5 True flags
    assert report["mrox0005_index_fingerprints_verified"] is True
    assert report["index_vs_ode_corner_conversion_verified"] is True
    assert report["ode_ga_variant_explicitly_planetocentric_confirmed"] is True
    assert report["t01_index_parity_comparison_completed"] is True
    assert report["mrox0005_volume_wide_solar_subpoint_audit_completed"] is True

    # 13 False flags
    for flag in (
        "archived_ga_variant_planetographic_verified",
        "archived_footprint_parity_verified",
        "archived_illumination_parity_verified",
        "archived_derivation_method_verified",
        "ctx_mola_alignment_verified",
        "image_georegistration_verified",
        "mars_fixed_geometry_verified",
        "independent_trajectory_accuracy_verified",
        "independent_pointing_accuracy_verified",
        "physical_timing_validated",
        "historical_calibration_validated",
        "isis_execution_verified",
        "scientific_processing_approved",
    ):
        assert report[flag] is False

    # Guard: missing T01 row & bad schema
    tab_orig = tab_path.read_text(encoding="ascii")
    tab_path.write_text(tab_orig.replace(idx_mod.PRODUCT_ID, "OTHER_PROD".ljust(len(idx_mod.PRODUCT_ID))), encoding="ascii")
    with pytest.raises(CTXIndexParityAuditError, match="Expected exactly 1"):
        audit_ctx_index_parity(spice_root, ode_root, spice_api=_FakeSpice(), footprint_report=fp_rep, t01_et_center=0.0)
    tab_path.write_text(tab_orig, encoding="ascii")

    # Guard: symlink rejection & sha failure
    with monkeypatch.context() as mp:
        mp.setattr(Path, "is_symlink", lambda self: self.name == "index.tab")
        with pytest.raises(CTXIndexParityAuditError, match="Symbolic-link"):
            audit_ctx_index_parity(spice_root, ode_root, spice_api=_FakeSpice(), footprint_report=fp_rep, t01_et_center=0.0)

    with monkeypatch.context() as mp:
        mp.setattr(t01_audit, "verify_kernel", lambda path, size, sha: (_ for _ in ()).throw(ValueError("bad sha")))
        with pytest.raises(CTXIndexParityAuditError, match="bad sha"):
            audit_ctx_index_parity(spice_root, ode_root, spice_api=_FakeSpice(), footprint_report=fp_rep, t01_et_center=0.0)

    # Guard: ODE vertex count & zero-area checks
    _rows_count, _cols_count, parsed_rows = _parse_all_index_rows(lbl_path, tab_path)
    with pytest.raises(CTXIndexParityAuditError, match="Expected 4 ODE"):
        _evaluate_ode_vs_index_conversion(parsed_rows[0], {"vertices_east_north": [], "center_east_north": [78.5, 20.3]}, 3396.19, 3376.20)
    with pytest.raises(CTXIndexParityAuditError, match="Degenerate zero-area"):
        _evaluate_ode_vs_index_conversion(
            parsed_rows[0],
            {
                "vertices_east_north": [[78.29, 20.0], [78.80, 20.0], [78.20, 20.0], [78.71, 20.0]],
                "center_east_north": [78.5, 20.0],
            },
            3396.19,
            3376.20,
        )