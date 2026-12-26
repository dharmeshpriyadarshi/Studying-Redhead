"""Offline tests for MRO CTX SPICE ellipsoid vs. archived ODE footprint audit."""

import hashlib
import io
import math
import struct
import zipfile
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Point, Polygon

from src.pipeline import ctx_footprint_audit as fp_audit
from src.pipeline import mro_spice_ctx_ellipsoid_intercept as ellip_mod
from src.pipeline import mro_spice_ctx_footprint_comparison as cmp_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import _analytic_ellipsoid_intercept
from src.pipeline.mro_spice_ctx_footprint_comparison import (
    CTXFootprintComparisonAuditError,
    CTXFootprintComparisonAuditor,
    _dbf_float,
    _ellipsoid_emission_angle_deg,
    _load_archived_footprint,
    _parse_dbf,
    _read_zip_member,
    _verify_local_file,
    audit_ctx_footprint_comparison,
)


START_ET = 213219206.26134333
ORBIT_RADIUS_KM = 3672.0
BASE_LAT_DEG = 20.0
BASE_LON_DEG = 78.504
LAT_RATE_DEG_S = 0.056
MARS_SPIN_RATE_DEG_S = 0.004
MARS_RADII_KM = np.array([3396.19, 3396.19, 3376.2], dtype=float)
BARY_TO_MARS_J2000_KM = np.array([-0.0026, -0.00165, 0.0006], dtype=float)
C_KM_S = 299792.458

VALID_PRJ = (
    'GEOGCS["GCS_Mars_2000_Sphere",'
    'DATUM["D_Mars_2000_Sphere",'
    'SPHEROID["Mars_2000_Sphere_IAU_IAG",3396190.0,0.0]],'
    'PRIMEM["Reference_Meridian",0.0],'
    'UNIT["Degree",0.0174532925199433]]'
)


def _rot_z(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c = math.cos(rad)
    s = math.sin(rad)
    return np.array(
        [
            [c, -s, 0.0],
            [s, c, 0.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=float,
    )


def _polar_basis(et: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lat = math.radians(BASE_LAT_DEG + (et - START_ET) * LAT_RATE_DEG_S)
    phi = math.radians(BASE_LON_DEG)
    u_r = np.array(
        [math.cos(lat) * math.cos(phi), math.cos(lat) * math.sin(phi), math.sin(lat)],
        dtype=float,
    )
    u_n = np.array(
        [-math.sin(lat) * math.cos(phi), -math.sin(lat) * math.sin(phi), math.cos(lat)],
        dtype=float,
    )
    u_e = np.array([-math.sin(phi), math.cos(phi), 0.0], dtype=float)
    return u_r, u_n, u_e


def _polar_orbit_state(et: float) -> tuple[np.ndarray, float]:
    u_r, u_n, _u_e = _polar_basis(et)
    omega = math.radians(LAT_RATE_DEG_S)
    pos = ORBIT_RADIUS_KM * u_r
    vel = ORBIT_RADIUS_KM * omega * u_n
    return np.concatenate([pos, vel]), float(np.linalg.norm(pos)) / C_KM_S


def _nadir_pointing_rotation(et: float) -> np.ndarray:
    u_r, u_n, u_e = _polar_basis(et)
    return np.column_stack([u_n, u_e, -u_r])


def _j2000_to_iau_mars(et: float) -> np.ndarray:
    return _rot_z(-(et - START_ET) * MARS_SPIN_RATE_DEG_S)


class _FakeSpice:
    def __init__(
        self,
        *,
        ck_count: int = 1,
        spk_count: int = 2,
        text_count: int = 5,
        extra_all: int = 0,
        bad_frame: str | None = None,
        leak_on_unload: bool = False,
        bad_radii: bool = False,
        fail_sincpt: bool = False,
    ):
        self.loaded: list[str] = []
        self.furnished_order: list[str] = []
        self.unloaded: list[str] = []
        self.ck_count = ck_count
        self.spk_count = spk_count
        self.text_count = text_count
        self.extra_all = extra_all
        self.bad_frame = bad_frame
        self.leak_on_unload = leak_on_unload
        self.bad_radii = bad_radii
        self.fail_sincpt = fail_sincpt

    def furnsh(self, path: str) -> None:
        self.loaded.append(path)
        self.furnished_order.append(path)

    def unload(self, path: str) -> None:
        self.unloaded.append(path)
        if not self.leak_on_unload and path in self.loaded:
            self.loaded.remove(path)

    def ktotal(self, kind: str) -> int:
        if kind == "ALL":
            return len(self.loaded) + self.extra_all
        if kind == "CK":
            return self.ck_count
        if kind == "SPK":
            return self.spk_count
        if kind == "TEXT":
            return self.text_count
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def namfrm(self, name: str) -> int:
        ids = {"MRO_CTX": -74021, "J2000": 1, "IAU_MARS": 10014}
        if name == self.bad_frame:
            return 999
        return ids[name]

    def bodvrd(self, body: str, item: str, maxn: int):
        assert body == "MARS" and item == "RADII" and maxn == 3
        if self.bad_radii:
            return 2, np.array([3396.19, 3376.2], dtype=float)
        return 3, MARS_RADII_KM.copy()

    def pxform(self, src: str, dst: str, et: float) -> np.ndarray:
        if src == "MRO_CTX" and dst == "J2000":
            return _nadir_pointing_rotation(et)
        if src == "J2000" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et)
        if src == "MRO_CTX" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et) @ _nadir_pointing_rotation(et)
        raise AssertionError(f"Unexpected pxform({src}->{dst})")

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert targ == "-74" and ref == "J2000" and abcorr == "NONE"
        state_4, lt_4 = _polar_orbit_state(et)
        if obs == "4":
            return state_4, lt_4
        if obs == "499":
            pos_499 = state_4[:3] - BARY_TO_MARS_J2000_KM
            return np.concatenate([pos_499, state_4[3:]]), float(
                np.linalg.norm(pos_499)
            ) / C_KM_S
        raise AssertionError(f"Unexpected spkezr observer: {obs}")

    def spkpos(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert abcorr == "NONE"
        rot = _j2000_to_iau_mars(et)
        if targ == "-74" and obs == "4" and ref == "IAU_MARS":
            state_4, lt_4 = _polar_orbit_state(et)
            return rot @ state_4[:3], lt_4
        if targ == "-74" and obs == "499" and ref == "IAU_MARS":
            state_4, _ = _polar_orbit_state(et)
            pos_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
            return pos_iau, float(np.linalg.norm(pos_iau)) / C_KM_S
        if targ == "499" and obs == "4" and ref == "J2000":
            return BARY_TO_MARS_J2000_KM.copy(), float(
                np.linalg.norm(BARY_TO_MARS_J2000_KM)
            ) / C_KM_S
        if targ == "499" and obs == "4" and ref == "IAU_MARS":
            off_iau = rot @ BARY_TO_MARS_J2000_KM
            return off_iau, float(np.linalg.norm(off_iau)) / C_KM_S
        raise AssertionError(f"Unexpected spkpos({targ}, {ref}, {obs})")

    def sincpt(
        self,
        method: str,
        target: str,
        et: float,
        fixref: str,
        abcorr: str,
        obsrvr: str,
        dref: str,
        dvec,
    ):
        if self.fail_sincpt:
            raise RuntimeError("simulated sincpt failure")
        rot = _j2000_to_iau_mars(et)
        state_4, _ = _polar_orbit_state(et)
        origin_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
        ray_iau = (rot @ _nadir_pointing_rotation(et)) @ np.asarray(dvec, dtype=float)
        ray_iau = ray_iau / np.linalg.norm(ray_iau)

        if abcorr == "LT+S":
            ray_iau = _rot_z(0.00005) @ ray_iau
            ray_iau = ray_iau / np.linalg.norm(ray_iau)

        spoint, slant_km = _analytic_ellipsoid_intercept(
            origin_iau, ray_iau, MARS_RADII_KM
        )
        srfvec = spoint - origin_iau
        trgepc = et if abcorr == "NONE" else et - (slant_km / C_KM_S)
        return spoint, trgepc, srfvec

    def reclat(self, rectan):
        x, y, z = [float(c) for c in rectan]
        r = math.sqrt(x * x + y * y + z * z)
        lon = math.atan2(y, x)
        lat = math.asin(max(-1.0, min(1.0, z / r)))
        return r, lon, lat


def _build_dbf(
    fields: list[tuple[str, str, int]],
    rows: list[dict[str, str]],
    *,
    deleted: list[bool] | None = None,
) -> bytes:
    rec_len = 1 + sum(length for _name, _ftype, length in fields)
    hdr_len = 32 + 32 * len(fields) + 1
    header = bytearray(struct.pack("<BBBBIHH", 3, 26, 12, 26, len(rows), hdr_len, rec_len))
    header.extend(b"\x00" * (32 - len(header)))
    for name, ftype, length in fields:
        desc = bytearray(32)
        encoded = name.encode("ascii")[:11]
        desc[: len(encoded)] = encoded
        desc[11:12] = ftype.encode("ascii")[:1]
        desc[16] = length
        header.extend(desc)
    header.append(0x0D)

    body = bytearray()
    for idx, row in enumerate(rows):
        is_del = deleted[idx] if deleted is not None else False
        body.append(ord("*") if is_del else ord(" "))
        for name, _ftype, length in fields:
            val = row.get(name, "").encode("ascii").ljust(length, b" ")[:length]
            body.extend(val)
    return bytes(header + body)


def _compute_synthetic_archived_geometry(fake_spice: _FakeSpice) -> tuple[Polygon, Point, float]:
    integrator = ellip_mod._default_t01_integrator("modeled_center")
    intersector = CTXFootprintComparisonAuditor(
        spice_api=fake_spice,
        archived_footprint={"_polygon": Polygon([(0, 0), (1, 0), (1, 1), (0, 1)])},
    )._build_intersector("modeled_center")

    def _pt(li: int, si: int):
        return intersector.intersect_line_sample(li, si, abcorr="NONE", radii_km=MARS_RADII_KM)

    ne = _pt(7167, 4999)
    se = _pt(0, 4999)
    sw = _pt(0, 0)
    nw = _pt(7167, 0)
    ctr = _pt(3583, 2499)

    # Quantize east/west longitudes outward to 0.01 deg to mirror archived index behavior.
    ring = [
        (math.ceil(ne["east_lon_deg"] * 100.0) / 100.0, round(ne["planetocentric_lat_deg"], 4)),
        (math.ceil(se["east_lon_deg"] * 100.0) / 100.0, round(se["planetocentric_lat_deg"], 4)),
        (math.floor(sw["east_lon_deg"] * 100.0) / 100.0, round(sw["planetocentric_lat_deg"], 4)),
        (math.floor(nw["east_lon_deg"] * 100.0) / 100.0, round(nw["planetocentric_lat_deg"], 4)),
    ]
    c0a_poly = Polygon(ring)
    center_pt = Point(round(ctr["east_lon_deg"], 4), round(ctr["planetocentric_lat_deg"], 4))
    em_deg = _ellipsoid_emission_angle_deg(
        np.asarray(ctr["spoint_iau_mars_km"], dtype=float),
        np.asarray(ctr["srfvec_iau_mars_km"], dtype=float),
        MARS_RADII_KM,
    )
    assert integrator is not None
    return c0a_poly, center_pt, em_deg


def _write_fake_ode_and_kernels(
    tmp_path: Path,
    monkeypatch,
    c0a_poly: Polygon,
    center_pt: Point,
    em_deg: float,
    *,
    c0a_prj: str = VALID_PRJ,
    ga_prj: str = VALID_PRJ,
    ga_poly: Polygon | None = None,
    product_id: str = cmp_mod.PRODUCT_ID,
    dbf_center_lat: float | None = None,
    dbf_center_lon: float | None = None,
    dbf_rows_override: list[dict[str, str]] | None = None,
    include_members: tuple[str, ...] = ("c0a.prj", "ga.prj", "c0a.dbf", "ga.shp"),
) -> tuple[Path, Path]:
    spice_root = tmp_path / "spice"
    kernel_root = spice_root / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in cmp_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-stub")
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)

    ode_root = tmp_path / "ode"
    zip_path = ode_root / cmp_mod.ARCHIVED_ZIP_REL
    kml_path = ode_root / cmp_mod.ARCHIVED_KML_REL
    zip_path.parent.mkdir(parents=True, exist_ok=True)
    kml_path.parent.mkdir(parents=True, exist_ok=True)

    fields = [
        ("ProductId", "C", 32),
        ("ShpSource", "C", 24),
        ("CreateDate", "C", 24),
        ("ODEId", "C", 10),
        ("UTCstart", "C", 24),
        ("UTCend", "C", 24),
        ("CenterLat", "N", 12),
        ("CenterLon", "N", 12),
        ("EmAngle", "N", 10),
        ("InAngle", "N", 10),
        ("PhAngle", "N", 10),
        ("SolLong", "N", 10),
    ]
    base_row = {
        "ProductId": product_id,
        "ShpSource": "PDS Archive Index Table",
        "CreateDate": "2007-05-18T01:07:39.000",
        "ODEId": "9031059",
        "UTCstart": "2006-10-04T07:32:21.079",
        "UTCend": "2006-10-04T07:32:34.531",
        "CenterLat": f"{center_pt.y if dbf_center_lat is None else dbf_center_lat:.6f}",
        "CenterLon": f"{center_pt.x if dbf_center_lon is None else dbf_center_lon:.6f}",
        "EmAngle": f"{em_deg:.6f}",
        "InAngle": "46.650000",
        "PhAngle": "54.530000",
        "SolLong": "115.710000",
    }
    dbf_bytes = _build_dbf(
        fields,
        [base_row] if dbf_rows_override is None else dbf_rows_override,
    )

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        if "c0a.prj" in include_members:
            zf.writestr(f"{cmp_mod.PRODUCT_STEM}_c0a.prj", c0a_prj)
        if "ga.prj" in include_members:
            zf.writestr(f"{cmp_mod.PRODUCT_STEM}_ga.prj", ga_prj)
        if "c0a.dbf" in include_members:
            zf.writestr(f"{cmp_mod.PRODUCT_STEM}_c0a.dbf", dbf_bytes)
        if "ga.shp" in include_members:
            zf.writestr(f"{cmp_mod.PRODUCT_STEM}_ga.shp", b"stub-ga-shp")
    zip_bytes = buf.getvalue()
    kml_bytes = b"<kml>offline-stub</kml>"

    zip_path.write_bytes(zip_bytes)
    kml_path.write_bytes(kml_bytes)

    monkeypatch.setattr(cmp_mod, "ARCHIVED_ZIP_BYTES", len(zip_bytes))
    monkeypatch.setattr(
        cmp_mod, "ARCHIVED_ZIP_SHA256", hashlib.sha256(zip_bytes).hexdigest()
    )
    monkeypatch.setattr(cmp_mod, "ARCHIVED_KML_BYTES", len(kml_bytes))
    monkeypatch.setattr(
        cmp_mod, "ARCHIVED_KML_SHA256", hashlib.sha256(kml_bytes).hexdigest()
    )
    monkeypatch.setattr(fp_audit, "_zip_polygon", lambda raw, pid: c0a_poly)
    monkeypatch.setattr(fp_audit, "_kml_center", lambda raw: center_pt)
    monkeypatch.setattr(
        fp_audit, "_polygon", lambda raw: c0a_poly if ga_poly is None else ga_poly
    )
    return spice_root, ode_root


def test_file_zip_dbf_and_emission_helpers(tmp_path):
    target = tmp_path / "sample.bin"
    payload = b"hello-ctx"
    target.write_bytes(payload)
    digest = hashlib.sha256(payload).hexdigest()
    assert _verify_local_file(target, len(payload), digest, "sample") == payload

    with pytest.raises(CTXFootprintComparisonAuditError, match="Missing"):
        _verify_local_file(tmp_path / "missing.bin", 1, digest, "missing")
    with pytest.raises(CTXFootprintComparisonAuditError, match="byte count"):
        _verify_local_file(target, len(payload) + 1, digest, "sample")
    with pytest.raises(CTXFootprintComparisonAuditError, match="SHA-256"):
        _verify_local_file(target, len(payload), "0" * 64, "sample")

    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("present.txt", b"ok")
    with zipfile.ZipFile(io.BytesIO(buf.getvalue())) as zf:
        assert _read_zip_member(zf, "present.txt") == b"ok"
        with pytest.raises(CTXFootprintComparisonAuditError, match="Missing shapefile ZIP member"):
            _read_zip_member(zf, "absent.txt")
        info = zf.getinfo("present.txt")
        info.file_size = cmp_mod.MAX_ZIP_MEMBER_BYTES + 1
        with pytest.raises(CTXFootprintComparisonAuditError, match="exceeds byte limit"):
            _read_zip_member(zf, "present.txt")

    # DBF active + deleted record handling
    fields = [("Name", "C", 8), ("Val", "N", 8)]
    dbf_ok = _build_dbf(
        fields,
        [{"Name": "GONE", "Val": "1.0"}, {"Name": "KEEP", "Val": "2.5"}],
        deleted=[True, False],
    )
    rows = _parse_dbf(dbf_ok)
    assert rows == [{"Name": "KEEP", "Val": "2.5"}]
    assert _dbf_float(rows[0], "Val") == 2.5

    for bad_key_row in ({}, {"Val": "abc"}, {"Val": "nan"}):
        with pytest.raises(CTXFootprintComparisonAuditError):
            _dbf_float(bad_key_row, "Val")

    with pytest.raises(CTXFootprintComparisonAuditError, match="Truncated DBF header"):
        _parse_dbf(b"short")
    with pytest.raises(CTXFootprintComparisonAuditError, match="Invalid DBF header length"):
        _parse_dbf(struct.pack("<BBBBIHH", 3, 26, 12, 26, 1, 999, 10) + b"\x00" * 30)
    with pytest.raises(CTXFootprintComparisonAuditError, match="Invalid DBF record geometry"):
        _parse_dbf(struct.pack("<BBBBIHH", 3, 26, 12, 26, 0, 33, 10) + b"\x00" * 30)
    with pytest.raises(CTXFootprintComparisonAuditError, match="Malformed DBF field"):
        _parse_dbf(_build_dbf([("", "C", 4)], [{"": "abcd"}]))
    with pytest.raises(CTXFootprintComparisonAuditError, match="defines no attribute fields"):
        _parse_dbf(struct.pack("<BBBBIHH", 3, 26, 12, 26, 1, 33, 10) + b"\x00" * 20 + b"\x0d" + b" " * 10)
    bad_rec_len = bytearray(_build_dbf(fields, [{"Name": "A", "Val": "1"}]))
    struct.pack_into("<H", bad_rec_len, 10, 99)
    with pytest.raises(CTXFootprintComparisonAuditError, match="record length mismatch"):
        _parse_dbf(bytes(bad_rec_len))
    trunc_tbl = _build_dbf(fields, [{"Name": "A", "Val": "1"}])[:-3]
    with pytest.raises(CTXFootprintComparisonAuditError, match="Truncated DBF record table"):
        _parse_dbf(trunc_tbl)
    all_del = _build_dbf(fields, [{"Name": "GONE", "Val": "1"}], deleted=[True])
    with pytest.raises(CTXFootprintComparisonAuditError, match="no active records"):
        _parse_dbf(all_del)

    # Degenerate emission angle vector
    with pytest.raises(CTXFootprintComparisonAuditError, match="Degenerate vector"):
        _ellipsoid_emission_angle_deg(
            np.zeros(3), np.array([1.0, 0.0, 0.0]), MARS_RADII_KM
        )


def test_audit_ctx_footprint_comparison_end_to_end_and_flags(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    c0a_poly, center_pt, em_deg = _compute_synthetic_archived_geometry(fake_spice)
    spice_root, ode_root = _write_fake_ode_and_kernels(
        tmp_path, monkeypatch, c0a_poly, center_pt, em_deg
    )

    report = audit_ctx_footprint_comparison(
        spice_root=spice_root, ode_root=ode_root, spice_api=fake_spice
    )

    assert fake_spice.unloaded == list(reversed(fake_spice.furnished_order))
    assert fake_spice.ktotal("ALL") == 0
    assert report["audit_kind"] == "mro_ctx_t01_archived_footprint_comparison"
    assert report["product_id"] == cmp_mod.PRODUCT_ID
    assert report["archived_footprint"]["ga_matches_c0a_numerically"] is True
    assert len(report["comparisons"]) == 3

    for comp in report["comparisons"]:
        assert comp["polygon_iou"] > 0.90
        assert comp["relative_area_diff"] < 0.05
        assert comp["max_corner_ellipsoid_chord_m"] < 1000.0
        assert comp["center_comparison"]["ellipsoid_chord_diff_m"] < 500.0
        assert abs(comp["center_comparison"]["emission_angle_diff_deg"]) < 0.1
        assert comp["outward_0p01_deg_lon_all_match"] is True
        assert len(comp["corner_comparisons"]) == 4

    assert report["mar063_local_fingerprint_verified"] is True
    assert report["pck_local_fingerprint_verified"] is True
    assert report["archived_ode_footprint_fingerprints_verified"] is True
    assert report["mars_triaxial_radii_loaded"] is True
    assert report["mars_body_center_499_resolved"] is True
    assert report["triaxial_ellipsoid_intersection_completed"] is True
    assert report["archived_footprint_comparison_completed"] is True
    assert report["archived_corner_bijection_verified"] is True
    assert report["archived_crs_planetocentric_confirmed"] is True

    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["independent_nasa_spk_checksum_verified"] is False
    assert report["independent_nasa_pck_checksum_verified"] is False
    assert report["dem_terrain_intersection_completed"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False


def test_load_archived_footprint_defensive_errors(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    c0a_poly, center_pt, em_deg = _compute_synthetic_archived_geometry(fake_spice)

    # Distinct ga polygon yields ga_matches_c0a_numerically = False
    shifted_ga = Polygon([(x, y + 0.2) for x, y in list(c0a_poly.exterior.coords)[:-1]])
    _sroot, ode_root = _write_fake_ode_and_kernels(
        tmp_path / "ga_diff", monkeypatch, c0a_poly, center_pt, em_deg, ga_poly=shifted_ga
    )
    loaded = _load_archived_footprint(ode_root)
    assert loaded["ga_matches_c0a_numerically"] is False

    # Bad PRJ spheroid
    _sroot, ode_bad_prj = _write_fake_ode_and_kernels(
        tmp_path / "bad_prj", monkeypatch, c0a_poly, center_pt, em_deg, c0a_prj="GEOGCS[BAD]"
    )
    with pytest.raises(CTXFootprintComparisonAuditError, match="PRJ spheroid"):
        _load_archived_footprint(ode_bad_prj)

    # Wrong DBF ProductId
    _sroot, ode_bad_pid = _write_fake_ode_and_kernels(
        tmp_path / "bad_pid", monkeypatch, c0a_poly, center_pt, em_deg, product_id="OTHER_PRODUCT"
    )
    with pytest.raises(CTXFootprintComparisonAuditError, match="ProductId"):
        _load_archived_footprint(ode_bad_pid)

    # DBF center vs KML center mismatch
    _sroot, ode_bad_ctr = _write_fake_ode_and_kernels(
        tmp_path / "bad_ctr",
        monkeypatch,
        c0a_poly,
        center_pt,
        em_deg,
        dbf_center_lat=center_pt.y + 0.5,
    )
    with pytest.raises(CTXFootprintComparisonAuditError, match="DBF center does not match"):
        _load_archived_footprint(ode_bad_ctr)

    # Wrong DBF row count (2 rows)
    dup_row = {
        "ProductId": cmp_mod.PRODUCT_ID,
        "ShpSource": "PDS",
        "CreateDate": "2007",
        "ODEId": "1",
        "UTCstart": "u1",
        "UTCend": "u2",
        "CenterLat": f"{center_pt.y:.6f}",
        "CenterLon": f"{center_pt.x:.6f}",
        "EmAngle": f"{em_deg:.6f}",
        "InAngle": "46.65",
        "PhAngle": "54.53",
        "SolLong": "115.71",
    }
    _sroot, ode_two_rows = _write_fake_ode_and_kernels(
        tmp_path / "two_rows",
        monkeypatch,
        c0a_poly,
        center_pt,
        em_deg,
        dbf_rows_override=[dup_row, dup_row],
    )
    with pytest.raises(CTXFootprintComparisonAuditError, match="Expected 1 active DBF record"):
        _load_archived_footprint(ode_two_rows)

    # Parser failures & invalid vertex count / polygon
    _sroot, ode_ok = _write_fake_ode_and_kernels(
        tmp_path / "ok", monkeypatch, c0a_poly, center_pt, em_deg
    )
    monkeypatch.setattr(fp_audit, "_zip_polygon", lambda raw, pid: (_ for _ in ()).throw(ValueError("bad zip")))
    with pytest.raises(CTXFootprintComparisonAuditError, match="Failed parsing archived ODE footprint"):
        _load_archived_footprint(ode_ok)

    monkeypatch.setattr(fp_audit, "_zip_polygon", lambda raw, pid: c0a_poly)
    monkeypatch.setattr(fp_audit, "_polygon", lambda raw: (_ for _ in ()).throw(ValueError("bad ga")))
    with pytest.raises(CTXFootprintComparisonAuditError, match="Failed parsing archived ga.shp"):
        _load_archived_footprint(ode_ok)

    monkeypatch.setattr(fp_audit, "_polygon", lambda raw: c0a_poly)
    tri_poly = Polygon([(78.2, 20.0), (78.8, 20.0), (78.5, 20.7)])
    monkeypatch.setattr(fp_audit, "_zip_polygon", lambda raw, pid: tri_poly)
    with pytest.raises(CTXFootprintComparisonAuditError, match="4 unique archived footprint corners"):
        _load_archived_footprint(ode_ok)

    bowtie = Polygon([(78.2, 20.0), (78.8, 20.7), (78.8, 20.0), (78.2, 20.7)])
    monkeypatch.setattr(fp_audit, "_zip_polygon", lambda raw, pid: bowtie)
    with pytest.raises(CTXFootprintComparisonAuditError, match="invalid"):
        _load_archived_footprint(ode_ok)


def test_auditor_and_runner_defensive_checks(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    c0a_poly, center_pt, em_deg = _compute_synthetic_archived_geometry(fake_spice)
    spice_root, ode_root = _write_fake_ode_and_kernels(
        tmp_path, monkeypatch, c0a_poly, center_pt, em_deg
    )
    archived = _load_archived_footprint(ode_root)
    auditor = CTXFootprintComparisonAuditor(spice_api=fake_spice, archived_footprint=archived)

    with pytest.raises(CTXFootprintComparisonAuditError, match="Invalid archived footprint"):
        CTXFootprintComparisonAuditor(spice_api=fake_spice, archived_footprint={})
    with pytest.raises(CTXFootprintComparisonAuditError, match="non-empty sequence"):
        auditor.summarize(configs=())
    with pytest.raises(CTXFootprintComparisonAuditError):
        auditor.compare_configuration("invalid", "NONE")
    with pytest.raises(CTXFootprintComparisonAuditError):
        auditor.compare_configuration("modeled_center", "XLT")
    with pytest.raises(CTXFootprintComparisonAuditError):
        CTXFootprintComparisonAuditor(
            spice_api=_FakeSpice(bad_radii=True), archived_footprint=archived
        ).compare_configuration("modeled_center", "NONE")

    # Relative area mismatch (> 5%)
    big_poly = Polygon([(77.0, 19.0), (80.0, 19.0), (80.0, 22.0), (77.0, 22.0)])
    bad_area = {
        **archived,
        "_polygon": big_poly,
        "bounds_east_north": list(big_poly.bounds),
        "vertices_east_north": [[x, y] for x, y in list(big_poly.exterior.coords)[:-1]],
    }
    with pytest.raises(CTXFootprintComparisonAuditError, match="Relative footprint area mismatch"):
        CTXFootprintComparisonAuditor(
            spice_api=fake_spice, archived_footprint=bad_area
        ).compare_configuration("modeled_center", "NONE")

    # Corner bijection failure (two archived vertices near same corner)
    coords = archived["vertices_east_north"]
    dup_corner = {
        **archived,
        "vertices_east_north": [coords[0], coords[0], coords[2], coords[3]],
    }
    with pytest.raises(CTXFootprintComparisonAuditError, match="bijection"):
        CTXFootprintComparisonAuditor(
            spice_api=fake_spice, archived_footprint=dup_corner
        ).compare_configuration("modeled_center", "NONE")

    # Corner chord > 1000 m
    far_corner_verts = [
        [coords[0][0] + 0.03, coords[0][1]],
        coords[1],
        coords[2],
        coords[3],
    ]
    far_poly = Polygon(far_corner_verts)
    far_corner = {
        **archived,
        "_polygon": far_poly,
        "bounds_east_north": list(far_poly.bounds),
        "vertices_east_north": far_corner_verts,
    }
    with pytest.raises(CTXFootprintComparisonAuditError, match="Corner chord residual"):
        CTXFootprintComparisonAuditor(
            spice_api=fake_spice, archived_footprint=far_corner
        ).compare_configuration("modeled_center", "NONE")

    # Center chord > 500 m
    far_center = {
        **archived,
        "center_east_north": [
            archived["center_east_north"][0] + 0.02,
            archived["center_east_north"][1],
        ],
    }
    with pytest.raises(CTXFootprintComparisonAuditError, match="Center chord residual"):
        CTXFootprintComparisonAuditor(
            spice_api=fake_spice, archived_footprint=far_center
        ).compare_configuration("modeled_center", "NONE")

    # Emission angle diff > 1.0 deg
    bad_em = {**archived, "em_angle_deg": em_deg + 5.0}
    with pytest.raises(CTXFootprintComparisonAuditError, match="EmAngle"):
        CTXFootprintComparisonAuditor(
            spice_api=fake_spice, archived_footprint=bad_em
        ).compare_configuration("modeled_center", "NONE")

    # Kernel inventory, frame ID, pool restoration, exception teardown, verify error, symlink
    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXFootprintComparisonAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_footprint_comparison(
                spice_root=spice_root, ode_root=ode_root, spice_api=bad_spice
            )

    with pytest.raises(CTXFootprintComparisonAuditError, match="Unexpected frame identifier"):
        audit_ctx_footprint_comparison(
            spice_root=spice_root,
            ode_root=ode_root,
            spice_api=_FakeSpice(bad_frame="IAU_MARS"),
        )

    with pytest.raises(CTXFootprintComparisonAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_footprint_comparison(
            spice_root=spice_root,
            ode_root=ode_root,
            spice_api=_FakeSpice(leak_on_unload=True),
        )

    failing_sincpt = _FakeSpice(fail_sincpt=True)
    with pytest.raises(RuntimeError, match="simulated sincpt failure"):
        audit_ctx_footprint_comparison(
            spice_root=spice_root, ode_root=ode_root, spice_api=failing_sincpt
        )
    assert failing_sincpt.unloaded == list(reversed(failing_sincpt.furnished_order))

    def _fail_verify(path, size, sha):
        raise ValueError("kernel checksum mismatch")

    monkeypatch.setattr(t01_audit, "verify_kernel", _fail_verify)
    with pytest.raises(CTXFootprintComparisonAuditError, match="kernel checksum mismatch"):
        audit_ctx_footprint_comparison(
            spice_root=spice_root, ode_root=ode_root, spice_api=_FakeSpice()
        )

    monkeypatch.setattr(Path, "is_symlink", lambda self: True)
    with pytest.raises(CTXFootprintComparisonAuditError, match="Symbolic-link"):
        audit_ctx_footprint_comparison(
            spice_root=spice_root, ode_root=ode_root, spice_api=_FakeSpice()
        )