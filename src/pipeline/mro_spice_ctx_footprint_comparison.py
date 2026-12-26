"""Cross-comparison audit between 8-kernel SPICE ellipsoid and archived ODE footprint.

Compares Commit 31's triaxial Mars ellipsoid intercepts for product
T01_000883_2006_XI_20N281W against the locally archived PDS Geosciences ODE
shapefile ZIP (c0a/ga) and KML footprint derived from the PDS Archive Index
Table.

Evaluates corner bijection, ellipsoid chord and Mars-2000 spherical
great-circle residuals, polygon area ratio and IoU, outward 0.01 deg
longitude quantization diagnostics, DBF attribute parity (including surface
emission angle vs. EmAngle), and whether ga.shp numerically equals c0a.shp
across three configurations:
  - ("modeled_center", "NONE")
  - ("modeled_center", "LT+S")
  - ("nominal", "NONE")

Does not claim exact footprint parity, certify ODE's internal derivation
algorithm, apply DEM terrain elevation, verify independent NASA kernel
checksums, establish ISIS campt parity, or approve scientific processing.
"""

import hashlib
import io
import json
import math
import struct
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

from src.pipeline import ctx_footprint_audit as fp_audit
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import (
    CTXEllipsoidInterceptAuditError,
    CTXEllipsoidIntersector,
    ELLIPSOID_METHOD,
    KERNELS,
    MARS_BODY_CENTER_ID,
    MARS_BODY_CENTER_NAME,
    MAR_SPK_BYTES,
    MAR_SPK_NAME,
    MAR_SPK_SHA256,
)
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION as GEOMETRIC_ABCORR,
    CTXInertialLineGeometry,
    OBSERVER_BODY as BARYCENTER_BODY,
    ROOT,
    TARGET_BODY,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    CTXInertialRayAuditError,
    CTXInertialRayPropagator,
    TARGET_FRAME as INERTIAL_FRAME,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import (
    CTXMarsBodyCenterBridge,
    EXPECTED_SPK_KERNEL_COUNT,
)
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import (
    CTXMarsFixedFrameBridge,
    EXPECTED_FRAME_IDS,
    EXPECTED_TEXT_KERNEL_COUNT,
    MARS_FIXED_FRAME,
    MARS_FIXED_FRAME_ID,
    PCK_BYTES,
    PCK_NAME,
    PCK_SHA256,
)


PRODUCT_ID = "T01_000883_2006_XI_20N281W"
PRODUCT_STEM = "t01_000883_2006_xi_20n281w_img"
ODE_ROOT = Path("artifacts/ctx_ode")

ARCHIVED_ZIP_REL = Path("shapefiles") / f"{PRODUCT_STEM}.zip"
ARCHIVED_ZIP_BYTES = 26442
ARCHIVED_ZIP_SHA256 = (
    "c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda"
)

ARCHIVED_KML_REL = Path("kml") / f"{PRODUCT_STEM}.kml"
ARCHIVED_KML_BYTES = 3343
ARCHIVED_KML_SHA256 = (
    "cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862"
)

EXPECTED_PRJ_SPHEROID = "Mars_2000_Sphere_IAU_IAG"
MARS_SPHERE_RADIUS_KM = 3396.19
MAX_ZIP_MEMBER_BYTES = 1_048_576
LABEL_LINE_SAMPLES = 5056

COMPARISON_CONFIGS = (
    ("modeled_center", "NONE"),
    ("modeled_center", "LT+S"),
    ("nominal", "NONE"),
)

MAX_CORNER_CHORD_TOLERANCE_M = 1000.0
MAX_CENTER_CHORD_TOLERANCE_M = 500.0
MAX_RELATIVE_AREA_DIFF = 0.05
MAX_EMISSION_ANGLE_DIFF_DEG = 1.0
CENTER_ATTR_TOLERANCE_DEG = 1e-6


class CTXFootprintComparisonAuditError(RuntimeError):
    """Invalid archived footprint, SPICE comparison input, kernel, or pool state."""


def _sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _verify_local_file(
    path: Path, expected_bytes: int, expected_sha256: str, label: str
) -> bytes:
    if path.is_symlink():
        raise CTXFootprintComparisonAuditError(
            f"Symbolic-link {label} not permitted: {path}"
        )
    if not path.is_file():
        raise CTXFootprintComparisonAuditError(
            f"Missing {label}: {path}"
        )
    data = path.read_bytes()
    if len(data) != expected_bytes:
        raise CTXFootprintComparisonAuditError(
            f"Unexpected {label} byte count: expected {expected_bytes}, got {len(data)}"
        )
    actual_sha = _sha256_bytes(data)
    if actual_sha != expected_sha256:
        raise CTXFootprintComparisonAuditError(
            f"Unexpected {label} SHA-256: expected {expected_sha256}, got {actual_sha}"
        )
    return data


def _read_zip_member(zf: zipfile.ZipFile, member_name: str) -> bytes:
    try:
        info = zf.getinfo(member_name)
    except KeyError as exc:
        raise CTXFootprintComparisonAuditError(
            f"Missing shapefile ZIP member: {member_name}"
        ) from exc
    if info.file_size > MAX_ZIP_MEMBER_BYTES:
        raise CTXFootprintComparisonAuditError(
            f"Shapefile ZIP member exceeds byte limit: {member_name}"
        )
    return zf.read(info)


def _parse_dbf(dbf_bytes: bytes) -> list[dict[str, str]]:
    """Parse non-deleted ASCII attribute records from a standard dBASE III DBF."""
    if not isinstance(dbf_bytes, (bytes, bytearray)) or len(dbf_bytes) < 33:
        raise CTXFootprintComparisonAuditError("Truncated DBF header")
    _ver, _yy, _mm, _dd, num_recs, hdr_len, rec_len = struct.unpack(
        "<BBBBIHH", dbf_bytes[:12]
    )
    if hdr_len < 33 or hdr_len > len(dbf_bytes):
        raise CTXFootprintComparisonAuditError("Invalid DBF header length")
    if num_recs < 1 or rec_len < 2:
        raise CTXFootprintComparisonAuditError("Invalid DBF record geometry")

    fields = []
    pos = 32
    while pos + 32 <= hdr_len and dbf_bytes[pos] != 0x0D:
        desc = dbf_bytes[pos : pos + 32]
        name = desc[:11].split(b"\x00", 1)[0].decode("ascii", errors="replace").strip()
        field_len = int(desc[16])
        if not name or field_len <= 0:
            raise CTXFootprintComparisonAuditError("Malformed DBF field descriptor")
        fields.append((name, field_len))
        pos += 32

    if not fields:
        raise CTXFootprintComparisonAuditError("DBF defines no attribute fields")
    if 1 + sum(length for _name, length in fields) != rec_len:
        raise CTXFootprintComparisonAuditError("DBF record length mismatch")
    if hdr_len + num_recs * rec_len > len(dbf_bytes):
        raise CTXFootprintComparisonAuditError("Truncated DBF record table")

    rows = []
    for idx in range(num_recs):
        off = hdr_len + idx * rec_len
        rec = dbf_bytes[off : off + rec_len]
        if rec[:1] == b"*":
            continue
        cur = 1
        row = {}
        for name, field_len in fields:
            row[name] = rec[cur : cur + field_len].decode("ascii", errors="replace").strip()
            cur += field_len
        rows.append(row)

    if not rows:
        raise CTXFootprintComparisonAuditError("DBF contains no active records")
    return rows


def _dbf_float(attrs: dict[str, str], field: str) -> float:
    raw = attrs.get(field)
    if raw is None or raw == "":
        raise CTXFootprintComparisonAuditError(f"Missing DBF numeric field: {field}")
    try:
        val = float(raw)
    except ValueError as exc:
        raise CTXFootprintComparisonAuditError(
            f"Non-numeric DBF field {field}: {raw!r}"
        ) from exc
    if not math.isfinite(val):
        raise CTXFootprintComparisonAuditError(f"Non-finite DBF field: {field}")
    return val


def _latlon_to_ellipsoid_xyz(
    lat_deg: float, east_lon_deg: float, radii_km: np.ndarray
) -> np.ndarray:
    lat = math.radians(lat_deg)
    lon = math.radians(east_lon_deg)
    unit = np.array(
        [math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)],
        dtype=float,
    )
    scale = 1.0 / math.sqrt(float(np.sum((unit / radii_km) ** 2)))
    return unit * scale


def _spherical_distance_m(
    lat1_deg: float, lon1_deg: float, lat2_deg: float, lon2_deg: float, radius_km: float
) -> float:
    dlat = math.radians(lat2_deg - lat1_deg)
    dlon = math.radians(lon2_deg - lon1_deg)
    lat1 = math.radians(lat1_deg)
    lat2 = math.radians(lat2_deg)
    hav = (
        math.sin(dlat / 2.0) ** 2
        + math.cos(lat1) * math.cos(lat2) * math.sin(dlon / 2.0) ** 2
    )
    hav = max(0.0, min(1.0, hav))
    return 2.0 * radius_km * 1000.0 * math.asin(math.sqrt(hav))


def _ellipsoid_emission_angle_deg(
    spoint_km: np.ndarray, srfvec_km: np.ndarray, radii_km: np.ndarray
) -> float:
    normal = spoint_km / (radii_km * radii_km)
    n_norm = float(np.linalg.norm(normal))
    s_norm = float(np.linalg.norm(srfvec_km))
    if n_norm <= 0.0 or s_norm <= 0.0:
        raise CTXFootprintComparisonAuditError(
            "Degenerate vector in emission-angle calculation"
        )
    normal = normal / n_norm
    to_sc = -srfvec_km / s_norm
    dot = max(-1.0, min(1.0, float(np.dot(normal, to_sc))))
    return math.degrees(math.acos(dot))


def _load_archived_footprint(ode_root: Path) -> dict:
    ode_root = Path(ode_root)
    zip_path = ode_root / ARCHIVED_ZIP_REL
    kml_path = ode_root / ARCHIVED_KML_REL

    zip_bytes = _verify_local_file(
        zip_path, ARCHIVED_ZIP_BYTES, ARCHIVED_ZIP_SHA256, "archived ODE shapefile ZIP"
    )
    kml_bytes = _verify_local_file(
        kml_path, ARCHIVED_KML_BYTES, ARCHIVED_KML_SHA256, "archived ODE KML"
    )

    try:
        c0a_poly = fp_audit._zip_polygon(zip_bytes, PRODUCT_ID)
        kml_center = fp_audit._kml_center(kml_bytes)
    except Exception as exc:
        raise CTXFootprintComparisonAuditError(
            f"Failed parsing archived ODE footprint: {exc}"
        ) from exc

    with zipfile.ZipFile(io.BytesIO(zip_bytes)) as zf:
        c0a_prj = _read_zip_member(zf, f"{PRODUCT_STEM}_c0a.prj").decode(
            "utf-8", errors="replace"
        ).strip()
        ga_prj = _read_zip_member(zf, f"{PRODUCT_STEM}_ga.prj").decode(
            "utf-8", errors="replace"
        ).strip()
        dbf_bytes = _read_zip_member(zf, f"{PRODUCT_STEM}_c0a.dbf")
        ga_shp_bytes = _read_zip_member(zf, f"{PRODUCT_STEM}_ga.shp")

    if EXPECTED_PRJ_SPHEROID not in c0a_prj or EXPECTED_PRJ_SPHEROID not in ga_prj:
        raise CTXFootprintComparisonAuditError(
            "Unexpected archived shapefile PRJ spheroid definition"
        )

    rows = _parse_dbf(dbf_bytes)
    if len(rows) != 1:
        raise CTXFootprintComparisonAuditError(
            f"Expected 1 active DBF record, got {len(rows)}"
        )
    attrs = rows[0]
    if attrs.get("ProductId") != PRODUCT_ID:
        raise CTXFootprintComparisonAuditError(
            f"Unexpected DBF ProductId: {attrs.get('ProductId')!r}"
        )

    try:
        ga_poly = fp_audit._polygon(ga_shp_bytes)
    except Exception as exc:
        raise CTXFootprintComparisonAuditError(
            f"Failed parsing archived ga.shp variant: {exc}"
        ) from exc

    dbf_center_lat = _dbf_float(attrs, "CenterLat")
    dbf_center_lon = _dbf_float(attrs, "CenterLon") % 360.0
    kml_center_lat = float(kml_center.y)
    kml_center_lon = float(kml_center.x) % 360.0
    if (
        abs(dbf_center_lat - kml_center_lat) > CENTER_ATTR_TOLERANCE_DEG
        or abs(dbf_center_lon - kml_center_lon) > CENTER_ATTR_TOLERANCE_DEG
    ):
        raise CTXFootprintComparisonAuditError(
            "Archived DBF center does not match KML center"
        )

    c0a_ring = list(c0a_poly.exterior.coords)
    if len(c0a_ring) > 1 and c0a_ring[0] == c0a_ring[-1]:
        uniq_c0a = [(float(lon) % 360.0, float(lat)) for lon, lat in c0a_ring[:-1]]
    else:
        uniq_c0a = [(float(lon) % 360.0, float(lat)) for lon, lat in c0a_ring]
    if len(uniq_c0a) != 4:
        raise CTXFootprintComparisonAuditError(
            f"Expected 4 unique archived footprint corners, got {len(uniq_c0a)}"
        )
    if not c0a_poly.is_valid or not c0a_poly.area > 0.0:
        raise CTXFootprintComparisonAuditError("Archived footprint polygon is invalid")

    ga_ring = list(ga_poly.exterior.coords)
    ga_matches_c0a = bool(c0a_poly.equals_exact(ga_poly, 0.0))

    return {
        "zip_path": str(zip_path.as_posix()),
        "zip_bytes": ARCHIVED_ZIP_BYTES,
        "zip_local_sha256": ARCHIVED_ZIP_SHA256,
        "kml_path": str(kml_path.as_posix()),
        "kml_bytes": ARCHIVED_KML_BYTES,
        "kml_local_sha256": ARCHIVED_KML_SHA256,
        "c0a_prj": c0a_prj,
        "ga_prj": ga_prj,
        "shp_source": attrs.get("ShpSource", ""),
        "create_date": attrs.get("CreateDate", ""),
        "ode_id": attrs.get("ODEId", ""),
        "utc_start": attrs.get("UTCstart", ""),
        "utc_end": attrs.get("UTCend", ""),
        "em_angle_deg": _dbf_float(attrs, "EmAngle"),
        "in_angle_deg": _dbf_float(attrs, "InAngle"),
        "ph_angle_deg": _dbf_float(attrs, "PhAngle"),
        "sol_long_deg": _dbf_float(attrs, "SolLong"),
        "bounds_east_north": [float(v) for v in c0a_poly.bounds],
        "center_east_north": [kml_center_lon, kml_center_lat],
        "planar_area_sq_deg": float(c0a_poly.area),
        "vertices_east_north": [[lon, lat] for lon, lat in uniq_c0a],
        "ga_ring_east_north": [[float(lon) % 360.0, float(lat)] for lon, lat in ga_ring],
        "ga_matches_c0a_numerically": ga_matches_c0a,
        "_polygon": c0a_poly,
    }


@dataclass(frozen=True)
class CTXFootprintComparisonAuditor:
    """Compares 8-kernel SPICE ellipsoid footprints against archived ODE polygons."""

    spice_api: object
    archived_footprint: dict

    def __post_init__(self):
        if not isinstance(self.archived_footprint, dict) or "_polygon" not in self.archived_footprint:
            raise CTXFootprintComparisonAuditError(
                "Invalid archived footprint record"
            )

    def _build_intersector(self, timing_convention: str) -> CTXEllipsoidIntersector:
        try:
            integrator = _default_t01_integrator(timing_convention=timing_convention)
            propagator = CTXInertialRayPropagator(
                integrator=integrator,
                spice_api=self.spice_api,
                target_frame=INERTIAL_FRAME,
            )
            geometry = CTXInertialLineGeometry(
                propagator=propagator,
                target_body=TARGET_BODY,
                observer_body=BARYCENTER_BODY,
                aberration_correction=GEOMETRIC_ABCORR,
            )
            fixed_bridge = CTXMarsFixedFrameBridge(
                geometry=geometry,
                mars_fixed_frame=MARS_FIXED_FRAME,
            )
            body_bridge = CTXMarsBodyCenterBridge(
                bridge=fixed_bridge,
                body_center_body=MARS_BODY_CENTER_ID,
                body_center_name=MARS_BODY_CENTER_NAME,
            )
            return CTXEllipsoidIntersector(
                body_bridge=body_bridge,
                method=ELLIPSOID_METHOD,
            )
        except (CTXInertialRayAuditError, CTXEllipsoidInterceptAuditError) as exc:
            raise CTXFootprintComparisonAuditError(str(exc)) from exc

    def compare_configuration(
        self, timing_convention: str, abcorr: str
    ) -> dict:
        """Compare one (timing_convention, abcorr) ellipsoid footprint vs archived ODE."""
        intersector = self._build_intersector(timing_convention)
        try:
            radii_list = intersector.body_bridge.bridge.mars_radii_km()
        except Exception as exc:
            raise CTXFootprintComparisonAuditError(str(exc)) from exc
        radii = np.asarray(radii_list, dtype=float)

        geom = intersector.body_bridge.bridge.geometry
        line_count = geom.propagator.integrator.timing.line_count
        science_samples = (
            geom.propagator.integrator.ray_model.optical_model.layout.science_samples
        )
        max_line = line_count - 1
        max_sample = science_samples - 1
        mid_line = line_count // 2 - 1
        mid_sample = science_samples // 2 - 1

        corner_specs = (
            (f"L0_S0", 0, 0, "west"),
            (f"L0_S{max_sample}", 0, max_sample, "east"),
            (f"L{max_line}_S{max_sample}", max_line, max_sample, "east"),
            (f"L{max_line}_S0", max_line, 0, "west"),
        )

        spice_corners = {}
        try:
            for label, li, si, side in corner_specs:
                rec = intersector.intersect_line_sample(
                    li, si, abcorr=abcorr, radii_km=radii
                )
                spice_corners[label] = {
                    "record": rec,
                    "side": side,
                    "xyz": np.asarray(rec["spoint_iau_mars_km"], dtype=float),
                }
            center_rec = intersector.intersect_line_sample(
                mid_line, mid_sample, abcorr=abcorr, radii_km=radii
            )
        except CTXEllipsoidInterceptAuditError as exc:
            raise CTXFootprintComparisonAuditError(str(exc)) from exc

        corner_ring = [
            (
                spice_corners[label]["record"]["east_lon_deg"],
                spice_corners[label]["record"]["planetocentric_lat_deg"],
            )
            for label, _li, _si, _side in corner_specs
        ]
        spice_poly = Polygon(corner_ring)
        if not spice_poly.is_valid or not spice_poly.area > 0.0:
            raise CTXFootprintComparisonAuditError("SPICE corner polygon is invalid")

        archived_poly = self.archived_footprint["_polygon"]
        inter_area = float(spice_poly.intersection(archived_poly).area)
        union_area = float(spice_poly.union(archived_poly).area)
        iou = inter_area / union_area if union_area > 0.0 else 0.0
        area_diff = float(spice_poly.area) - float(archived_poly.area)
        rel_area_diff = abs(area_diff) / float(archived_poly.area)
        if rel_area_diff > MAX_RELATIVE_AREA_DIFF:
            raise CTXFootprintComparisonAuditError(
                f"Relative footprint area mismatch exceeds tolerance: {rel_area_diff}"
            )

        corner_comparisons = []
        matched_labels = set()
        outward_0p01_all_match = True
        max_corner_chord_m = 0.0
        max_corner_sphere_m = 0.0
        max_abs_d_elon = 0.0
        max_abs_d_lat_pc = 0.0

        for idx, (arch_lon, arch_lat) in enumerate(
            self.archived_footprint["vertices_east_north"]
        ):
            arch_xyz = _latlon_to_ellipsoid_xyz(arch_lat, arch_lon, radii)
            best_label = min(
                (label for label, _li, _si, _side in corner_specs),
                key=lambda lbl: float(np.linalg.norm(spice_corners[lbl]["xyz"] - arch_xyz)),
            )
            matched_labels.add(best_label)
            entry = spice_corners[best_label]
            srec = entry["record"]
            d_elon = srec["east_lon_deg"] - arch_lon
            d_lat_pc = srec["planetocentric_lat_deg"] - arch_lat
            chord_m = float(np.linalg.norm(entry["xyz"] - arch_xyz)) * 1000.0
            sphere_m = _spherical_distance_m(
                srec["planetocentric_lat_deg"],
                srec["east_lon_deg"],
                arch_lat,
                arch_lon,
                MARS_SPHERE_RADIUS_KM,
            )

            if entry["side"] == "west":
                quant_lon = math.floor(srec["east_lon_deg"] * 100.0) / 100.0
            else:
                quant_lon = math.ceil(srec["east_lon_deg"] * 100.0) / 100.0
            lon_match = abs(quant_lon - arch_lon) < 1e-9
            if not lon_match:
                outward_0p01_all_match = False

            max_corner_chord_m = max(max_corner_chord_m, chord_m)
            max_corner_sphere_m = max(max_corner_sphere_m, sphere_m)
            max_abs_d_elon = max(max_abs_d_elon, abs(d_elon))
            max_abs_d_lat_pc = max(max_abs_d_lat_pc, abs(d_lat_pc))

            corner_comparisons.append(
                {
                    "archived_vertex_index": idx,
                    "archived_east_lon_deg": arch_lon,
                    "archived_planetocentric_lat_deg": arch_lat,
                    "matched_spice_corner": best_label,
                    "spice_east_lon_deg": srec["east_lon_deg"],
                    "spice_planetocentric_lat_deg": srec["planetocentric_lat_deg"],
                    "spice_minus_archived_elon_deg": d_elon,
                    "spice_minus_archived_lat_pc_deg": d_lat_pc,
                    "ellipsoid_chord_diff_m": chord_m,
                    "spherical_great_circle_diff_m": sphere_m,
                    "edge_side": entry["side"],
                    "spice_outward_0p01_lon_deg": quant_lon,
                    "matches_outward_0p01_lon": lon_match,
                }
            )

        if len(matched_labels) != 4:
            raise CTXFootprintComparisonAuditError(
                f"Archived vertices did not form a bijection with SPICE corners: {sorted(matched_labels)}"
            )
        if max_corner_chord_m > MAX_CORNER_CHORD_TOLERANCE_M:
            raise CTXFootprintComparisonAuditError(
                f"Corner chord residual exceeds sanity limit: {max_corner_chord_m} m"
            )

        arch_clon, arch_clat = self.archived_footprint["center_east_north"]
        arch_cxyz = _latlon_to_ellipsoid_xyz(arch_clat, arch_clon, radii)
        spice_cxyz = np.asarray(center_rec["spoint_iau_mars_km"], dtype=float)
        center_chord_m = float(np.linalg.norm(spice_cxyz - arch_cxyz)) * 1000.0
        if center_chord_m > MAX_CENTER_CHORD_TOLERANCE_M:
            raise CTXFootprintComparisonAuditError(
                f"Center chord residual exceeds sanity limit: {center_chord_m} m"
            )
        center_sphere_m = _spherical_distance_m(
            center_rec["planetocentric_lat_deg"],
            center_rec["east_lon_deg"],
            arch_clat,
            arch_clon,
            MARS_SPHERE_RADIUS_KM,
        )

        center_em_deg = _ellipsoid_emission_angle_deg(
            spice_cxyz,
            np.asarray(center_rec["srfvec_iau_mars_km"], dtype=float),
            radii,
        )
        em_diff_deg = center_em_deg - self.archived_footprint["em_angle_deg"]
        if abs(em_diff_deg) > MAX_EMISSION_ANGLE_DIFF_DEG:
            raise CTXFootprintComparisonAuditError(
                f"Center emission angle differs from DBF EmAngle by {em_diff_deg} deg"
            )

        spice_bounds = [float(v) for v in spice_poly.bounds]
        bounds_diff = [
            s - a
            for s, a in zip(spice_bounds, self.archived_footprint["bounds_east_north"])
        ]

        return {
            "timing_convention": timing_convention,
            "aberration_correction": abcorr,
            "spice_bounds_east_north": spice_bounds,
            "bounds_diff_spice_minus_archived_deg": bounds_diff,
            "spice_planar_area_sq_deg": float(spice_poly.area),
            "area_diff_spice_minus_archived_sq_deg": area_diff,
            "relative_area_diff": rel_area_diff,
            "polygon_iou": iou,
            "max_corner_ellipsoid_chord_m": max_corner_chord_m,
            "max_corner_spherical_diff_m": max_corner_sphere_m,
            "max_abs_corner_d_elon_deg": max_abs_d_elon,
            "max_abs_corner_d_lat_pc_deg": max_abs_d_lat_pc,
            "outward_0p01_deg_lon_all_match": outward_0p01_all_match,
            "corner_comparisons": corner_comparisons,
            "center_comparison": {
                "spice_line_index": mid_line,
                "spice_science_index": mid_sample,
                "archived_east_lon_deg": arch_clon,
                "archived_planetocentric_lat_deg": arch_clat,
                "spice_east_lon_deg": center_rec["east_lon_deg"],
                "spice_planetocentric_lat_deg": center_rec["planetocentric_lat_deg"],
                "spice_minus_archived_elon_deg": center_rec["east_lon_deg"] - arch_clon,
                "spice_minus_archived_lat_pc_deg": center_rec["planetocentric_lat_deg"]
                - arch_clat,
                "ellipsoid_chord_diff_m": center_chord_m,
                "spherical_great_circle_diff_m": center_sphere_m,
                "center_ellipsoid_emission_angle_deg": center_em_deg,
                "archived_dbf_em_angle_deg": self.archived_footprint["em_angle_deg"],
                "emission_angle_diff_deg": em_diff_deg,
            },
        }

    def summarize(
        self,
        configs: tuple[tuple[str, str], ...] = COMPARISON_CONFIGS,
    ) -> dict:
        """Run footprint comparisons across requested (timing_convention, abcorr) pairs."""
        if (
            not isinstance(configs, (tuple, list))
            or len(configs) == 0
            or any(
                not isinstance(item, (tuple, list)) or len(item) != 2
                for item in configs
            )
        ):
            raise CTXFootprintComparisonAuditError(
                "configs must be a non-empty sequence of (timing_convention, abcorr) pairs"
            )

        comparisons = [
            self.compare_configuration(conv, abcorr)
            for conv, abcorr in configs
        ]
        archived_public = {
            k: v for k, v in self.archived_footprint.items() if not k.startswith("_")
        }

        return {
            "audit_kind": "mro_ctx_t01_archived_footprint_comparison",
            "product_id": PRODUCT_ID,
            "source_frame": "MRO_CTX",
            "inertial_frame": INERTIAL_FRAME,
            "mars_fixed_frame": MARS_FIXED_FRAME,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "observer_body": MARS_BODY_CENTER_ID,
            "observer_name": MARS_BODY_CENTER_NAME,
            "surface_method": ELLIPSOID_METHOD,
            "spice_science_samples": 5000,
            "attached_label_line_samples": LABEL_LINE_SAMPLES,
            "mar_spk_kernel": {
                "filename": MAR_SPK_NAME,
                "bytes": MAR_SPK_BYTES,
                "local_sha256": MAR_SPK_SHA256,
            },
            "pck_kernel": {
                "filename": PCK_NAME,
                "bytes": PCK_BYTES,
                "local_sha256": PCK_SHA256,
            },
            "mars_sphere_radius_km": MARS_SPHERE_RADIUS_KM,
            "archived_footprint": archived_public,
            "comparisons": comparisons,
            "mar063_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "archived_ode_footprint_fingerprints_verified": True,
            "mars_triaxial_radii_loaded": True,
            "mars_body_center_499_resolved": True,
            "triaxial_ellipsoid_intersection_completed": True,
            "archived_footprint_comparison_completed": True,
            "archived_corner_bijection_verified": True,
            "archived_crs_planetocentric_confirmed": True,
            "archived_footprint_parity_verified": False,
            "archived_ga_variant_planetographic_verified": False,
            "archived_derivation_method_verified": False,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "dem_terrain_intersection_completed": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_footprint_comparison(
    spice_root=ROOT,
    ode_root=ODE_ROOT,
    *,
    configs: tuple[tuple[str, str], ...] = COMPARISON_CONFIGS,
    spice_api=None,
) -> dict:
    """Load 8 verified SPICE kernels and archived ODE footprint, compare, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    archived = _load_archived_footprint(Path(ode_root))

    spice_root = Path(spice_root)
    kernel_root = spice_root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXFootprintComparisonAuditError(
                "Symbolic-link kernel not permitted"
            )
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXFootprintComparisonAuditError(str(exc)) from exc
        paths.append(path)

    loaded = []
    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(KERNELS)
            or spice_api.ktotal("CK") != 1
            or spice_api.ktotal("SPK") != EXPECTED_SPK_KERNEL_COUNT
            or spice_api.ktotal("TEXT") != EXPECTED_TEXT_KERNEL_COUNT
        ):
            raise CTXFootprintComparisonAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXFootprintComparisonAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        auditor = CTXFootprintComparisonAuditor(
            spice_api=spice_api,
            archived_footprint=archived,
        )
        summary = auditor.summarize(configs=configs)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXFootprintComparisonAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_footprint_comparison(), indent=2))


if __name__ == "__main__":
    main()