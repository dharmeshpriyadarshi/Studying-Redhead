"""MROX_0005 index.tab vs. 8-kernel SPICE and ODE footprint parity audit.

Compares official MROX_0005/index/index.tab (43 rows x 51 columns) against:
1. WUSTL ODE T01_000883_2006_XI_20N281W footprint ZIP (.dbf/.shp.xml/.prj) and
   KML coordinates via pure-stdlib DBF/XML parsing (avoiding geopandas/fiona).
2. pck00008.tpc ellipsoid planetographic/west-longitude <-> planetocentric/
   east-longitude conversions (contrasted with MOLA reference and sphere radii).
3. Modeled T01 8-kernel SPICE ellipsoid footprints (NONE and LT+S), ground
   scale/aspect/skew/azimuths, MRO-relative distances/angles, sub-points,
   solar distance, L_s, and LTST (et2lst).
4. All 43 MROX_0005 rows across the staged CK window using the
   SPATIAL_SUMMING-scaled midpoint epoch (et0 + 0.5 * lines * summing * exp_s),
   while also recording unscaled midpoint residuals for sum > 1 rows.

Does not claim archived_ga_variant_planetographic_verified (all three ODE
.shp.xml files explicitly declare planetocentric latitudes), full footprint
or illumination parity, MSSS/ODE 2007 derivation source verification, CTX-MOLA
co-registration, ISIS campt parity, or scientific processing approval.
"""

import json
import math
import struct
import zipfile
from pathlib import Path

import numpy as np

from src.pipeline import ctx_edr_radiometric_audit as edr_mod
from src.pipeline import mro_spice_ctx_footprint_comparison as fp_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import KERNELS
from src.pipeline.mro_spice_ctx_inertial_geometry import ROOT
from src.pipeline.mro_spice_ctx_inertial_rays import _default_t01_integrator


PRODUCT_ID = fp_mod.PRODUCT_ID
ODE_ZIP_REL = Path("shapefiles/t01_000883_2006_xi_20n281w_img.zip")
ODE_ZIP_BYTES = 26442
ODE_ZIP_SHA256 = "c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda"
ODE_KML_REL = Path("kml/t01_000883_2006_xi_20n281w_img.kml")
ODE_KML_BYTES = 3343
ODE_KML_SHA256 = "cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862"

MOLA_REF_EQUATORIAL_KM = 3396.00
PLANETOCENTRIC_SENTENCE = "All latitudes are planetocentric."

CORNER_LABEL_TO_INDEX_PREFIX = (
    ("L0_S0", "UL", "UPPER_LEFT"),
    ("L0_S4999", "UR", "UPPER_RIGHT"),
    ("L7167_S0", "LL", "LOWER_LEFT"),
    ("L7167_S4999", "LR", "LOWER_RIGHT"),
)


class CTXIndexParityAuditError(RuntimeError):
    """Invalid index.tab, ODE archive, SPICE state, or parity-audit input."""


def _verify_pinned(
    path: Path, expected_bytes: int, expected_sha256: str, label: str
) -> None:
    if path.is_symlink():
        raise CTXIndexParityAuditError(
            f"Symbolic-link {label} not permitted: {path.name}"
        )
    try:
        t01_audit.verify_kernel(path, expected_bytes, expected_sha256)
    except Exception as exc:
        raise CTXIndexParityAuditError(str(exc)) from exc


def _read_dbf_bytes(raw: bytes) -> list[dict[str, str]]:
    if len(raw) < 32:
        raise CTXIndexParityAuditError("Truncated DBF header (< 32 bytes)")
    num_records, header_len, rec_len = struct.unpack_from("<IHH", raw, 4)
    if header_len > len(raw) or rec_len <= 0:
        raise CTXIndexParityAuditError("Invalid DBF header/record length")
    fields: list[tuple[str, int]] = []
    pos = 32
    while pos + 32 <= header_len and raw[pos] != 0x0D:
        name = (
            raw[pos : pos + 11]
            .split(b"\x00", 1)[0]
            .decode("ascii", errors="replace")
            .strip()
        )
        flen = int(raw[pos + 16])
        if flen <= 0:
            raise CTXIndexParityAuditError(f"Invalid DBF field length for {name!r}")
        fields.append((name, flen))
        pos += 32

    rows: list[dict[str, str]] = []
    offset = header_len
    for _ in range(num_records):
        rec = raw[offset : offset + rec_len]
        if len(rec) != rec_len:
            raise CTXIndexParityAuditError("Truncated DBF record payload")
        offset += rec_len
        if rec[0:1] == b"*":
            continue
        cur = 1
        item: dict[str, str] = {}
        for name, flen in fields:
            item[name] = rec[cur : cur + flen].decode("latin-1", errors="replace").strip()
            cur += flen
        rows.append(item)
    return rows


def _inspect_ode_shapefile_zip(zip_path: Path) -> dict:
    dbf_records: dict[str, dict[str, str]] = {}
    xml_planetocentric: dict[str, bool] = {}
    with zipfile.ZipFile(zip_path) as zf:
        names = sorted(zf.namelist())
        dbf_names = [n for n in names if n.endswith(".dbf")]
        xml_names = [n for n in names if n.endswith(".shp.xml")]
        if not dbf_names or not xml_names:
            raise CTXIndexParityAuditError(
                "ODE shapefile ZIP missing expected .dbf or .shp.xml members"
            )
        for name in dbf_names:
            recs = _read_dbf_bytes(zf.read(name))
            if len(recs) != 1:
                raise CTXIndexParityAuditError(
                    f"Expected 1 DBF record in {name}, got {len(recs)}"
                )
            dbf_records[name] = recs[0]
        for name in xml_names:
            text = zf.read(name).decode("utf-8", errors="replace")
            xml_planetocentric[name] = PLANETOCENTRIC_SENTENCE in text

    base_name = sorted(dbf_records)[0]
    base_rec = dbf_records[base_name]
    all_dbfs_identical = all(rec == base_rec for rec in dbf_records.values())
    all_xml_declare_pc = all(xml_planetocentric.values())
    return {
        "dbf_variants": sorted(dbf_records),
        "all_dbfs_identical": all_dbfs_identical,
        "shp_source": base_rec.get("ShpSource", ""),
        "xml_variants_declare_planetocentric": xml_planetocentric,
        "all_xml_variants_declare_planetocentric": all_xml_declare_pc,
        "dbf_center_lat_pc_deg": float(base_rec["CenterLat"]),
        "dbf_center_lon_east_deg": float(base_rec["CenterLon"]),
        "dbf_em_angle_deg": float(base_rec["EmAngle"]),
        "dbf_in_angle_deg": float(base_rec["InAngle"]),
        "dbf_ph_angle_deg": float(base_rec["PhAngle"]),
        "dbf_sol_long_deg": float(base_rec["SolLong"]),
    }


def _parse_all_index_rows(
    lbl_path: Path, tab_path: Path
) -> tuple[int, int, list[dict[str, str]]]:
    try:
        declared_rows, cols = edr_mod._parse_index_lbl_columns(lbl_path)
    except Exception as exc:
        raise CTXIndexParityAuditError(str(exc)) from exc
    lines = Path(tab_path).read_text(encoding="ascii").splitlines()
    if len(lines) != declared_rows:
        raise CTXIndexParityAuditError(
            f"index.tab row count mismatch: expected {declared_rows}, got {len(lines)}"
        )
    min_width = max(s0 + w for _name, s0, w in cols)
    rows: list[dict[str, str]] = []
    for idx, line in enumerate(lines):
        if len(line) < min_width:
            raise CTXIndexParityAuditError(
                f"index.tab row {idx} shorter than schema width ({len(line)} < {min_width})"
            )
        rows.append(
            {name: edr_mod._strip_quotes(line[s0 : s0 + w]) for name, s0, w in cols}
        )
    return declared_rows, len(cols), rows


def _pg_to_pc_deg(pg_deg: float, re_km: float, rp_km: float) -> float:
    return math.degrees(math.atan(((rp_km / re_km) ** 2) * math.tan(math.radians(pg_deg))))


def _pc_to_pg_deg(pc_deg: float, re_km: float, rp_km: float) -> float:
    return math.degrees(math.atan(((re_km / rp_km) ** 2) * math.tan(math.radians(pc_deg))))


def _east_to_west_deg(east_deg: float) -> float:
    return (360.0 - east_deg) % 360.0


def _west_to_east_deg(west_deg: float) -> float:
    return (360.0 - west_deg) % 360.0


def _wrap_hour_diff(lhs_h: float, rhs_h: float) -> float:
    return ((lhs_h - rhs_h + 12.0) % 24.0) - 12.0


def _haversine_m(
    lat1_deg: float, lon1_deg: float, lat2_deg: float, lon2_deg: float, radius_km: float
) -> float:
    p1, p2 = math.radians(lat1_deg), math.radians(lat2_deg)
    dp = math.radians(lat2_deg - lat1_deg)
    dl = math.radians(lon2_deg - lon1_deg)
    a = math.sin(dp / 2.0) ** 2 + math.cos(p1) * math.cos(p2) * math.sin(dl / 2.0) ** 2
    return 2.0 * radius_km * 1000.0 * math.asin(min(1.0, math.sqrt(a)))


def _cw_angle_deg(ref_u: np.ndarray, tgt_u: np.ndarray, normal_u: np.ndarray) -> float:
    cos_v = float(np.clip(np.dot(ref_u, tgt_u), -1.0, 1.0))
    sin_v = float(np.dot(np.cross(tgt_u, ref_u), normal_u))
    return math.degrees(math.atan2(sin_v, cos_v)) % 360.0


def _summarize_residuals(values: list[float]) -> dict:
    if not values:
        raise CTXIndexParityAuditError("Cannot summarize an empty residual sequence")
    arr = np.asarray(values, dtype=float)
    return {
        "count": int(arr.size),
        "mean": float(arr.mean()),
        "std": float(arr.std()),
        "min": float(arr.min()),
        "max": float(arr.max()),
        "max_abs": float(np.abs(arr).max()),
    }


def _evaluate_ode_vs_index_conversion(
    t01_row: dict[str, str], archived_fp: dict, re_km: float, rp_km: float
) -> dict:
    # Map archived ODE ring vertices ([78.71, 20.7747], [78.8, 20.061], [78.29, 20.0016], [78.2, 20.7152])
    # to named corners by nearest rounded east longitude match.
    idx_corners = {
        short: (
            float(t01_row[f"{prefix}_LATITUDE"]),
            float(t01_row[f"{prefix}_LONGITUDE"]),
        )
        for _spice_id, short, prefix in CORNER_LABEL_TO_INDEX_PREFIX
    }
    ode_verts = list(archived_fp["vertices_east_north"])
    if len(ode_verts) != 4:
        raise CTXIndexParityAuditError(
            f"Expected 4 ODE footprint vertices, got {len(ode_verts)}"
        )

    matched_ode: dict[str, tuple[float, float]] = {}
    for short, (_pg, wlon) in idx_corners.items():
        elon = _west_to_east_deg(wlon)
        hits = [v for v in ode_verts if math.isclose(float(v[0]), elon, abs_tol=1e-4)]
        if len(hits) != 1:
            raise CTXIndexParityAuditError(
                f"Expected 1 ODE vertex matching {short} east_lon={elon}, found {len(hits)}"
            )
        matched_ode[short] = (float(hits[0][0]), float(hits[0][1]))

    radii_models: list[dict] = []
    pck_exact_count = 0
    for model_name, r_eq, r_pol in (
        ("pck00008", re_km, rp_km),
        ("mola_ref", MOLA_REF_EQUATORIAL_KM, rp_km),
        ("sphere", re_km, re_km),
    ):
        diffs: list[float] = []
        exact_4dec = 0
        per_corner: dict[str, dict] = {}
        for short in ("UL", "UR", "LL", "LR"):
            idx_pg, idx_w = idx_corners[short]
            ode_e, ode_pc = matched_ode[short]
            conv_pc = _pg_to_pc_deg(idx_pg, r_eq, r_pol)
            d_lat = conv_pc - ode_pc
            diffs.append(abs(d_lat))
            is_exact = round(conv_pc, 4) == round(ode_pc, 4)
            if is_exact:
                exact_4dec += 1
            per_corner[short] = {
                "index_pg_lat_deg": idx_pg,
                "index_west_lon_deg": idx_w,
                "converted_pc_lat_deg": conv_pc,
                "ode_pc_lat_deg": ode_pc,
                "ode_east_lon_deg": ode_e,
                "diff_deg": d_lat,
                "round4_exact": is_exact,
            }
        if model_name == "pck00008":
            pck_exact_count = exact_4dec
        radii_models.append(
            {
                "model": model_name,
                "re_km": r_eq,
                "rp_km": r_pol,
                "max_abs_dlat_deg": max(diffs),
                "round4_exact_corners": exact_4dec,
                "corners": per_corner,
            }
        )

    ode_ctr_e = float(archived_fp["center_east_north"][0])
    ode_ctr_pc = float(archived_fp["center_east_north"][1])
    mean_e = sum(v[0] for v in ode_verts) / 4.0
    mean_pc = sum(v[1] for v in ode_verts) / 4.0
    closed = ode_verts + [ode_verts[0]]
    area2 = 0.0
    cx = 0.0
    cy = 0.0
    for (x1, y1), (x2, y2) in zip(closed[:-1], closed[1:]):
        cross = x1 * y2 - x2 * y1
        area2 += cross
        cx += (x1 + x2) * cross
        cy += (y1 + y2) * cross
    if area2 == 0.0:
        raise CTXIndexParityAuditError("Degenerate zero-area ODE footprint polygon")
    idx_ctr_pg = float(t01_row["CENTER_LATITUDE"])
    idx_ctr_w = float(t01_row["CENTER_LONGITUDE"])
    idx_ctr_e = _west_to_east_deg(idx_ctr_w)
    idx_ctr_pc = _pg_to_pc_deg(idx_ctr_pg, re_km, rp_km)

    return {
        "radii_models": radii_models,
        "pck00008_all_four_corners_round4_exact": pck_exact_count == 4,
        "center_comparisons": {
            "ode_center_east_north": [ode_ctr_e, ode_ctr_pc],
            "ode_ring_vertex_mean": [mean_e, mean_pc],
            "ode_shoelace_centroid": [cx / (3.0 * area2), cy / (3.0 * area2)],
            "index_center_converted_pck00008": [idx_ctr_e, idx_ctr_pc],
            "ode_minus_index_converted_deg": [
                ode_ctr_e - idx_ctr_e,
                ode_ctr_pc - idx_ctr_pc,
            ],
        },
    }


def _evaluate_t01_footprint_and_orientation(
    t01_row: dict[str, str],
    fp_report: dict,
    spice,
    re_km: float,
    rp_km: float,
    flattening: float,
    et_center: float,
) -> list[dict]:
    id_to_meta = {sid: (short, prefix) for sid, short, prefix in CORNER_LABEL_TO_INDEX_PREFIX}
    idx_ctr_pg = float(t01_row["CENTER_LATITUDE"])
    idx_ctr_w = float(t01_row["CENTER_LONGITUDE"])
    idx_ctr_e = _west_to_east_deg(idx_ctr_w)
    idx_ctr_pc = _pg_to_pc_deg(idx_ctr_pg, re_km, rp_km)

    idx_width_km = float(t01_row["SCALED_IMAGE_WIDTH"])
    idx_height_km = float(t01_row["SCALED_IMAGE_HEIGHT"])
    idx_px_w_m = float(t01_row["SCALED_PIXEL_WIDTH"])
    idx_aspect = float(t01_row["PIXEL_ASPECT_RATIO"])
    idx_skew = float(t01_row["IMAGE_SKEW_ANGLE"])
    idx_north_az = float(t01_row["NORTH_AZIMUTH"])
    idx_ss_az = float(t01_row["SUB_SOLAR_AZIMUTH"])

    results: list[dict] = []
    for comp in fp_report["comparisons"]:
        tc = comp["timing_convention"]
        ab = comp["aberration_correction"]
        if tc != "modeled_center":
            continue
        ctr = comp["center_comparison"]
        c_pc = float(ctr["spice_planetocentric_lat_deg"])
        c_e = float(ctr["spice_east_lon_deg"])
        c_pg = _pc_to_pg_deg(c_pc, re_km, rp_km)
        c_w = _east_to_west_deg(c_e)
        ctr_dist_m = _haversine_m(idx_ctr_pc, idx_ctr_e, c_pc, c_e, re_km)

        corners_out: dict[str, dict] = {}
        vecs: dict[str, np.ndarray] = {}
        for crn in comp["corner_comparisons"]:
            sid = crn["matched_spice_corner"]
            if sid not in id_to_meta:
                continue
            short, prefix = id_to_meta[sid]
            pc = float(crn["spice_planetocentric_lat_deg"])
            el = float(crn["spice_east_lon_deg"])
            pg = _pc_to_pg_deg(pc, re_km, rp_km)
            wl = _east_to_west_deg(el)
            idx_pg = float(t01_row[f"{prefix}_LATITUDE"])
            idx_w = float(t01_row[f"{prefix}_LONGITUDE"])
            idx_pc = _pg_to_pc_deg(idx_pg, re_km, rp_km)
            idx_e = _west_to_east_deg(idx_w)
            dm = _haversine_m(idx_pc, idx_e, pc, el, re_km)
            vecs[short] = np.asarray(
                spice.pgrrec("MARS", math.radians(wl), math.radians(pg), 0.0, re_km, flattening),
                dtype=float,
            )
            corners_out[short] = {
                "spice_corner_id": sid,
                "spice_pg_lat_deg": pg,
                "spice_west_lon_deg": wl,
                "index_pg_lat_deg": idx_pg,
                "index_west_lon_deg": idx_w,
                "d_pg_deg": pg - idx_pg,
                "d_west_deg": wl - idx_w,
                "haversine_diff_m": dm,
            }
        if set(vecs) != {"UL", "UR", "LL", "LR"}:
            raise CTXIndexParityAuditError(
                f"Missing matched corners in footprint comparison ({tc}, {ab}): {sorted(vecs)}"
            )

        w_mean_km = 0.5 * (
            float(np.linalg.norm(vecs["UR"] - vecs["UL"]))
            + float(np.linalg.norm(vecs["LR"] - vecs["LL"]))
        )
        h_mean_km = 0.5 * (
            float(np.linalg.norm(vecs["LL"] - vecs["UL"]))
            + float(np.linalg.norm(vecs["LR"] - vecs["UR"]))
        )
        px_w_m = w_mean_km * 1000.0 / 5000.0
        px_h_m = h_mean_km * 1000.0 / float(t01_row["LINES"])
        aspect = px_h_m / px_w_m
        skew_deg = math.degrees(spice.vsep(vecs["UL"] - vecs["LL"], vecs["LR"] - vecs["LL"]))

        ctr_v = np.asarray(
            spice.pgrrec("MARS", math.radians(c_w), math.radians(c_pg), 0.0, re_km, flattening),
            dtype=float,
        )
        east_u = np.array([-math.sin(math.radians(c_e)), math.cos(math.radians(c_e)), 0.0])
        up_pg = np.array(
            [
                math.cos(math.radians(c_pg)) * math.cos(math.radians(c_e)),
                math.cos(math.radians(c_pg)) * math.sin(math.radians(c_e)),
                math.sin(math.radians(c_pg)),
            ]
        )
        north_u = np.cross(up_pg, east_u)
        north_u /= np.linalg.norm(north_u)
        right_edge = 0.5 * (vecs["UR"] + vecs["LR"]) - 0.5 * (vecs["UL"] + vecs["LL"])
        right_t = right_edge - np.dot(right_edge, up_pg) * up_pg
        right_t /= np.linalg.norm(right_t)
        north_az_deg = _cw_angle_deg(right_t, north_u, up_pg)

        ss_pt, _, _ = spice.subslr("NEAR POINT/ELLIPSOID", "MARS", et_center, "IAU_MARS", ab, "-74")
        ss_vec = np.asarray(ss_pt, dtype=float) - ctr_v
        ss_t = ss_vec - np.dot(ss_vec, up_pg) * up_pg
        ss_t /= np.linalg.norm(ss_t)
        ss_az_deg = _cw_angle_deg(right_t, ss_t, up_pg)

        results.append(
            {
                "timing_convention": tc,
                "aberration_correction": ab,
                "center": {
                    "spice_pg_lat_deg": c_pg,
                    "spice_west_lon_deg": c_w,
                    "index_pg_lat_deg": idx_ctr_pg,
                    "index_west_lon_deg": idx_ctr_w,
                    "d_pg_deg": c_pg - idx_ctr_pg,
                    "d_west_deg": c_w - idx_ctr_w,
                    "haversine_diff_m": ctr_dist_m,
                },
                "corners": corners_out,
                "dimensions_and_orientation": {
                    "spice_width_5000_km": w_mean_km,
                    "index_width_km": idx_width_km,
                    "width_ratio_index_over_spice": idx_width_km / w_mean_km,
                    "spice_pixel_width_m": px_w_m,
                    "index_pixel_width_m": idx_px_w_m,
                    "spice_height_km": h_mean_km,
                    "index_height_km": idx_height_km,
                    "height_ratio_index_over_spice": idx_height_km / h_mean_km,
                    "spice_pixel_aspect_ratio": aspect,
                    "index_pixel_aspect_ratio": idx_aspect,
                    "spice_skew_angle_deg": skew_deg,
                    "index_skew_angle_deg": idx_skew,
                    "spice_north_azimuth_deg": north_az_deg,
                    "index_north_azimuth_deg": idx_north_az,
                    "spice_sub_solar_azimuth_deg": ss_az_deg,
                    "index_sub_solar_azimuth_deg": idx_ss_az,
                },
            }
        )
    if not results:
        raise CTXIndexParityAuditError(
            "No modeled_center entries found in footprint comparison report"
        )
    return results


def _evaluate_t01_ancillary_modes(
    t01_row: dict[str, str],
    spice,
    re_km: float,
    flattening: float,
    et_center: float,
) -> list[dict]:
    c_pg_ref = float(t01_row["CENTER_LATITUDE"])
    c_w_ref = float(t01_row["CENTER_LONGITUDE"])
    c_e_ref = _west_to_east_deg(c_w_ref)
    ctr_pt_ref = np.asarray(
        spice.pgrrec("MARS", math.radians(c_w_ref), math.radians(c_pg_ref), 0.0, re_km, flattening),
        dtype=float,
    )
    hr, mn, sc, _tstr, _ampm = spice.et2lst(
        et_center, 499, math.radians(c_e_ref), "PLANETOCENTRIC"
    )
    lt_et2lst_h = hr + mn / 60.0 + sc / 3600.0
    idx_lt_h = float(t01_row["LOCAL_TIME"])

    modes: list[dict] = []
    for ab in ("NONE", "LT", "LT+S"):
        sc_pos, _ = spice.spkezr("-74", et_center, "IAU_MARS", ab, "499")
        sc_pos = np.asarray(sc_pos[:3], dtype=float)
        rev_pos, _ = spice.spkezr("499", et_center, "IAU_MARS", ab, "-74")
        tgt_rev_km = float(np.linalg.norm(rev_pos[:3]))
        sp_sc_np, _, srf_sc = spice.subpnt(
            "NEAR POINT/ELLIPSOID", "MARS", et_center, "IAU_MARS", ab, "-74"
        )
        sc_np_w, sc_np_pg, _ = spice.recpgr("MARS", sp_sc_np, re_km, flattening)
        sp_sol_in, _, _ = spice.subslr(
            "INTERCEPT/ELLIPSOID", "MARS", et_center, "IAU_MARS", ab, "-74"
        )
        sol_in_w, sol_in_pg, _ = spice.recpgr("MARS", sp_sol_in, re_km, flattening)
        sp_sol_np, _, _ = spice.subslr(
            "NEAR POINT/ELLIPSOID", "MARS", et_center, "IAU_MARS", ab, "-74"
        )
        sol_np_w, sol_np_pg, _ = spice.recpgr("MARS", sp_sol_np, re_km, flattening)
        sun_pos, _ = spice.spkezr("SUN", et_center, "IAU_MARS", ab, "499")
        sol_dist_km = float(np.linalg.norm(np.asarray(sun_pos[:3], dtype=float) - ctr_pt_ref))
        ls_deg = math.degrees(spice.lspcn("MARS", et_center, ab)) % 360.0
        _, _, ph_r, in_r, em_r = spice.ilumin(
            "ELLIPSOID", "MARS", et_center, "IAU_MARS", ab, "-74", ctr_pt_ref
        )
        modes.append(
            {
                "aberration_correction": ab,
                "spacecraft_altitude_km": float(np.linalg.norm(srf_sc)),
                "target_center_distance_sc_wrt_mars_km": float(np.linalg.norm(sc_pos)),
                "target_center_distance_mars_wrt_sc_km": tgt_rev_km,
                "slant_distance_km": float(np.linalg.norm(ctr_pt_ref - sc_pos)),
                "emission_angle_deg": math.degrees(em_r),
                "incidence_angle_deg": math.degrees(in_r),
                "phase_angle_deg": math.degrees(ph_r),
                "sub_sc_near_point_pg_lat_deg": math.degrees(sc_np_pg),
                "sub_sc_near_point_west_lon_deg": math.degrees(sc_np_w),
                "sub_solar_intercept_pg_lat_deg": math.degrees(sol_in_pg),
                "sub_solar_intercept_west_lon_deg": math.degrees(sol_in_w),
                "sub_solar_near_point_pg_lat_deg": math.degrees(sol_np_pg),
                "sub_solar_near_point_west_lon_deg": math.degrees(sol_np_w),
                "solar_distance_surface_center_km": sol_dist_km,
                "solar_longitude_ls_deg": ls_deg,
                "local_time_et2lst_h": lt_et2lst_h,
                "index_minus_et2lst_h": _wrap_hour_diff(idx_lt_h, lt_et2lst_h),
            }
        )
    return modes


def _audit_mrox0005_volume(
    all_rows: list[dict[str, str]],
    spice,
    re_km: float,
    flattening: float,
) -> dict:
    sc_np_none, sc_np_lt, sc_int_none = [], [], []
    sol_np_none, sol_int_none, sol_int_lt = [], [], []
    sd_none, sd_lt, sd_lts = [], [], []
    ls_none, ls_lts = [], []
    lt_diff_et2lst = []
    lt_diff_self = []
    summing_gt1_diagnostics: list[dict] = []

    for r in all_rows:
        et0 = float(spice.str2et(r["IMAGE_TIME"]))
        lines_r = int(r["LINES"])
        summing = int(r["SPATIAL_SUMMING"])
        exp_ms = float(r["LINE_EXPOSURE_DURATION"])
        etc_scaled = et0 + 0.5 * lines_r * summing * (exp_ms / 1000.0)
        c_pg = float(r["CENTER_LATITUDE"])
        c_w = float(r["CENTER_LONGITUDE"])
        c_e = _west_to_east_deg(c_w)
        pt = np.asarray(
            spice.pgrrec("MARS", math.radians(c_w), math.radians(c_pg), 0.0, re_km, flattening),
            dtype=float,
        )

        # Sub-spacecraft latitude comparison
        sp_np_n, _, _ = spice.subpnt("NEAR POINT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "NONE", "-74")
        _, np_n_pg, _ = spice.recpgr("MARS", sp_np_n, re_km, flattening)
        sp_np_l, _, _ = spice.subpnt("NEAR POINT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "LT", "-74")
        _, np_l_pg, _ = spice.recpgr("MARS", sp_np_l, re_km, flattening)
        sp_in_n, _, _ = spice.subpnt("INTERCEPT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "NONE", "-74")
        _, in_n_pg, _ = spice.recpgr("MARS", sp_in_n, re_km, flattening)
        idx_sc_pg = float(r["SUB_SPACECRAFT_LATITUDE"])
        sc_np_none.append(math.degrees(np_n_pg) - idx_sc_pg)
        sc_np_lt.append(math.degrees(np_l_pg) - idx_sc_pg)
        sc_int_none.append(math.degrees(in_n_pg) - idx_sc_pg)

        # Sub-solar latitude comparison
        ss_np_n, _, _ = spice.subslr("NEAR POINT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "NONE", "499")
        _, ss_np_n_pg, _ = spice.recpgr("MARS", ss_np_n, re_km, flattening)
        ss_in_n, _, _ = spice.subslr("INTERCEPT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "NONE", "499")
        _, ss_in_n_pg, _ = spice.recpgr("MARS", ss_in_n, re_km, flattening)
        ss_in_l, _, _ = spice.subslr("INTERCEPT/ELLIPSOID", "MARS", etc_scaled, "IAU_MARS", "LT", "499")
        _, ss_in_l_pg, _ = spice.recpgr("MARS", ss_in_l, re_km, flattening)
        idx_ss_pg = float(r["SUB_SOLAR_LATITUDE"])
        sol_np_none.append(math.degrees(ss_np_n_pg) - idx_ss_pg)
        sol_int_none.append(math.degrees(ss_in_n_pg) - idx_ss_pg)
        sol_int_lt.append(math.degrees(ss_in_l_pg) - idx_ss_pg)

        # Solar distance comparison (surface center)
        idx_sd = float(r["SOLAR_DISTANCE"])
        for ab, target_list in (("NONE", sd_none), ("LT", sd_lt), ("LT+S", sd_lts)):
            sv, _ = spice.spkezr("SUN", etc_scaled, "IAU_MARS", ab, "499")
            target_list.append(float(np.linalg.norm(np.asarray(sv[:3], dtype=float) - pt)) - idx_sd)

        # Solar longitude (L_s) comparison
        idx_ls = float(r["SOLAR_LONGITUDE"])
        ls_none.append(math.degrees(spice.lspcn("MARS", etc_scaled, "NONE")) % 360.0 - idx_ls)
        ls_lts.append(math.degrees(spice.lspcn("MARS", etc_scaled, "LT+S")) % 360.0 - idx_ls)

        # Local true solar time comparison
        idx_lt = float(r["LOCAL_TIME"])
        hr, mn, sc, _tstr, _ampm = spice.et2lst(
            etc_scaled, 499, math.radians(c_e), "PLANETOCENTRIC"
        )
        lt_diff_et2lst.append(_wrap_hour_diff(idx_lt, hr + mn / 60.0 + sc / 3600.0))
        lt_self = ((float(r["SUB_SOLAR_LONGITUDE"]) - c_w) / 15.0 + 12.0) % 24.0
        lt_diff_self.append(_wrap_hour_diff(idx_lt, lt_self))

        if summing > 1:
            etc_unscaled = et0 + 0.5 * lines_r * (exp_ms / 1000.0)
            sp_u, _, _ = spice.subpnt(
                "NEAR POINT/ELLIPSOID", "MARS", etc_unscaled, "IAU_MARS", "NONE", "-74"
            )
            _, u_pg, _ = spice.recpgr("MARS", sp_u, re_km, flattening)
            sv_u, _ = spice.spkezr("SUN", etc_unscaled, "IAU_MARS", "LT", "499")
            summing_gt1_diagnostics.append(
                {
                    "product_id": r["PRODUCT_ID"],
                    "spatial_summing": summing,
                    "lines": lines_r,
                    "line_exposure_duration_ms": exp_ms,
                    "unscaled_d_sub_sc_near_point_none_deg": math.degrees(u_pg) - idx_sc_pg,
                    "scaled_d_sub_sc_near_point_none_deg": math.degrees(np_n_pg) - idx_sc_pg,
                    "unscaled_d_solar_distance_lt_km": float(
                        np.linalg.norm(np.asarray(sv_u[:3], dtype=float) - pt)
                    )
                    - idx_sd,
                    "scaled_d_solar_distance_lt_km": sd_lt[-1],
                }
            )

    return {
        "rows_audited": len(all_rows),
        "epoch_convention": "start_time + 0.5 * lines * spatial_summing * line_exposure_duration_s",
        "sub_sc_lat_near_point_none_minus_index_deg": _summarize_residuals(sc_np_none),
        "sub_sc_lat_near_point_lt_minus_index_deg": _summarize_residuals(sc_np_lt),
        "sub_sc_lat_intercept_none_minus_index_deg": _summarize_residuals(sc_int_none),
        "sub_solar_lat_near_point_none_minus_index_deg": _summarize_residuals(sol_np_none),
        "sub_solar_lat_intercept_none_minus_index_deg": _summarize_residuals(sol_int_none),
        "sub_solar_lat_intercept_lt_minus_index_deg": _summarize_residuals(sol_int_lt),
        "solar_distance_ctr_none_minus_index_km": _summarize_residuals(sd_none),
        "solar_distance_ctr_lt_minus_index_km": _summarize_residuals(sd_lt),
        "solar_distance_ctr_lts_minus_index_km": _summarize_residuals(sd_lts),
        "solar_longitude_ls_none_minus_index_deg": _summarize_residuals(ls_none),
        "solar_longitude_ls_lts_minus_index_deg": _summarize_residuals(ls_lts),
        "local_time_index_minus_et2lst_h": _summarize_residuals(lt_diff_et2lst),
        "local_time_index_minus_sub_solar_self_h": _summarize_residuals(lt_diff_self),
        "spatial_summing_gt1_diagnostics": summing_gt1_diagnostics,
    }


def audit_ctx_index_parity(
    spice_root: Path = ROOT,
    ode_root: Path = edr_mod.CTX_ODE_ROOT,
    *,
    spice_api=None,
    footprint_report: dict | None = None,
    t01_et_center: float | None = None,
) -> dict:
    """Run T01 and 43-row MROX_0005 index.tab parity audit against SPICE and ODE."""
    s_root = Path(spice_root)
    o_root = Path(ode_root)
    kernel_root = s_root / "mro_spice" / "kernels"

    index_lbl = o_root / "mrox_0005" / "index" / "index.lbl"
    index_tab = o_root / "mrox_0005" / "index" / "index.tab"
    zip_path = o_root / ODE_ZIP_REL
    kml_path = o_root / ODE_KML_REL

    _verify_pinned(index_lbl, edr_mod.INDEX_LBL_BYTES, edr_mod.INDEX_LBL_SHA256, "index.lbl")
    _verify_pinned(index_tab, edr_mod.INDEX_TAB_BYTES, edr_mod.INDEX_TAB_SHA256, "index.tab")
    _verify_pinned(zip_path, ODE_ZIP_BYTES, ODE_ZIP_SHA256, "ODE shapefile ZIP")
    _verify_pinned(kml_path, ODE_KML_BYTES, ODE_KML_SHA256, "ODE KML")
    for kind, fname, sz, sha in KERNELS:
        _verify_pinned(kernel_root / kind / fname, sz, sha, f"SPICE kernel {fname}")

    declared_rows, num_cols, all_rows = _parse_all_index_rows(index_lbl, index_tab)
    t01_matches = [r for r in all_rows if r["PRODUCT_ID"] == PRODUCT_ID]
    if len(t01_matches) != 1:
        raise CTXIndexParityAuditError(
            f"Expected exactly 1 index.tab row for {PRODUCT_ID}, got {len(t01_matches)}"
        )
    t01_row = t01_matches[0]
    ode_zip_meta = _inspect_ode_shapefile_zip(zip_path)

    # Run footprint comparison BEFORE loading our own SPICE pool to avoid pool collisions.
    if footprint_report is None:
        fp_report = fp_mod.audit_ctx_footprint_comparison(
            spice_root=s_root,
            ode_root=o_root,
            configs=(("modeled_center", "NONE"), ("modeled_center", "LT+S")),
            spice_api=spice_api,
        )
    else:
        fp_report = footprint_report

    if spice_api is None:
        import spiceypy as spice  # pragma: no cover - exercised by local CLI
    else:
        spice = spice_api

    spice.kclear()
    try:
        for kind, fname, _sz, _sha in KERNELS:
            spice.furnsh(str((kernel_root / kind / fname).resolve()))
        radii = np.asarray(spice.bodvrd("MARS", "RADII", 3)[1], dtype=float)
        re_km, rb_km, rp_km = float(radii[0]), float(radii[1]), float(radii[2])
        flattening = (re_km - rp_km) / re_km

        if t01_et_center is None:  # pragma: no cover - exercised by local CLI
            integ = _default_t01_integrator(timing_convention="modeled_center")
            et_center = float(integ.epoch_et_for_line(integ.timing.line_count // 2 - 1))
        else:
            et_center = float(t01_et_center)

        ode_conv = _evaluate_ode_vs_index_conversion(
            t01_row, fp_report["archived_footprint"], re_km, rp_km
        )
        t01_fp = _evaluate_t01_footprint_and_orientation(
            t01_row, fp_report, spice, re_km, rp_km, flattening, et_center
        )
        t01_anc = _evaluate_t01_ancillary_modes(
            t01_row, spice, re_km, flattening, et_center
        )
        volume = _audit_mrox0005_volume(all_rows, spice, re_km, flattening)
    finally:
        spice.kclear()

    return {
        "audit_kind": "mro_ctx_index_tab_parity_audit",
        "product_id": PRODUCT_ID,
        "index_schema": {
            "rows": declared_rows,
            "columns": num_cols,
            "index_lbl_sha256": edr_mod.INDEX_LBL_SHA256,
            "index_tab_sha256": edr_mod.INDEX_TAB_SHA256,
        },
        "mars_radii_pck00008_km": {
            "re_km": re_km,
            "rb_km": rb_km,
            "rp_km": rp_km,
            "flattening": flattening,
        },
        "ode_shapefile_archive": ode_zip_meta,
        "ode_vs_index_conversion": ode_conv,
        "t01_index_reference": {
            "emission_angle_deg": float(t01_row["EMISSION_ANGLE"]),
            "incidence_angle_deg": float(t01_row["INCIDENCE_ANGLE"]),
            "phase_angle_deg": float(t01_row["PHASE_ANGLE"]),
            "spacecraft_altitude_km": float(t01_row["SPACECRAFT_ALTITUDE"]),
            "target_center_distance_km": float(t01_row["TARGET_CENTER_DISTANCE"]),
            "slant_distance_km": float(t01_row["SLANT_DISTANCE"]),
            "sub_spacecraft_pg_lat_deg": float(t01_row["SUB_SPACECRAFT_LATITUDE"]),
            "sub_spacecraft_west_lon_deg": float(t01_row["SUB_SPACECRAFT_LONGITUDE"]),
            "sub_solar_pg_lat_deg": float(t01_row["SUB_SOLAR_LATITUDE"]),
            "sub_solar_west_lon_deg": float(t01_row["SUB_SOLAR_LONGITUDE"]),
            "solar_distance_km": float(t01_row["SOLAR_DISTANCE"]),
            "solar_longitude_ls_deg": float(t01_row["SOLAR_LONGITUDE"]),
            "local_time_h": float(t01_row["LOCAL_TIME"]),
        },
        "t01_footprint_and_orientation": t01_fp,
        "t01_ancillary_modes": t01_anc,
        "mrox0005_volume_audit": volume,
        "mrox0005_index_fingerprints_verified": True,
        "index_vs_ode_corner_conversion_verified": ode_conv[
            "pck00008_all_four_corners_round4_exact"
        ],
        "ode_ga_variant_explicitly_planetocentric_confirmed": ode_zip_meta[
            "all_xml_variants_declare_planetocentric"
        ]
        and ode_zip_meta["all_dbfs_identical"],
        "t01_index_parity_comparison_completed": True,
        "mrox0005_volume_wide_solar_subpoint_audit_completed": True,
        "archived_ga_variant_planetographic_verified": False,
        "archived_footprint_parity_verified": False,
        "archived_illumination_parity_verified": False,
        "archived_derivation_method_verified": False,
        "ctx_mola_alignment_verified": False,
        "image_georegistration_verified": False,
        "mars_fixed_geometry_verified": False,
        "independent_trajectory_accuracy_verified": False,
        "independent_pointing_accuracy_verified": False,
        "physical_timing_validated": False,
        "historical_calibration_validated": False,
        "isis_execution_verified": False,
        "scientific_processing_approved": False,
    }


def main() -> None:
    print(json.dumps(audit_ctx_index_parity(), indent=2))


if __name__ == "__main__":
    main()