"""3D MRO CTX SPICE ray intersection against the MOLA MEG128 planetary radius DEM.

Extends Commits 31-33 atop the 8-kernel SPICE environment to intersect
3D MRO CTX rays for T01_000883_2006_XI_20N281W against the locally staged
MGS MOLA MEGDR 128 ppd planetary-radius grid (megr44n000hb.img,
0-90 deg E x 0-44 deg N, IAU2000 body-fixed planetocentric, SignedMSB2,
R_km = (3396000 + DN) / 1000).

For ("modeled_center", "NONE") and ("modeled_center", "LT+S"), evaluates
scene center (line=3583, science_index=2499) and all four scene corners
via bracketed first-crossing bisection along the 3D IAU_MARS ray,
quantifies elevation relative to the pck00008.tpc triaxial ellipsoid and
horizontal parallax shifts (ellipsoid -> DEM), compares the DEM footprint
against the archived ODE c0a footprint (center/corner chords and polygon
IoU), and audits center illumination angles (abcorr="NONE") against both
the smooth ellipsoid normal and the local MOLA DEM surface normal.

For non-NONE aberration modes ("LT+S"), rays are propagated from the
sincpt() ellipsoid target epoch (trgepc) without re-iterating the ~3-7 us
differential light-time across the ~0.8-2.0 km elevation delta.

Does not certify CTX-to-MOLA image registration, independently verify
upstream NASA MOLA/SPK/PCK checksums, capture sub-463 m topography beyond
MOLA MEG128, compare de421.bsp ephemerides, establish ISIS campt parity,
or approve scientific processing.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from shapely.geometry import Polygon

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
    SUPPORTED_ABERRATION_MODES,
)
from src.pipeline.mro_spice_ctx_footprint_comparison import (
    ARCHIVED_KML_BYTES,
    ARCHIVED_KML_SHA256,
    ARCHIVED_ZIP_BYTES,
    ARCHIVED_ZIP_SHA256,
    CTXFootprintComparisonAuditError,
    ODE_ROOT,
    PRODUCT_ID,
    _load_archived_footprint,
    _spherical_distance_m,
)
from src.pipeline.mro_spice_ctx_illumination_audit import (
    SUN_BODY_NAME,
    _validated_sun_position,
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


MOLA_ROOT = ROOT / "mola_meg128"
MOLA_PRODUCT_ID = "MEGR44N000HB"
MOLA_PDS4_LID = "urn:nasa:pds:mgs_mola_topography_derived:data_meg128:megr44n000hb"

MOLA_IMG_NAME = "megr44n000hb.img"
MOLA_IMG_BYTES = 129761280
MOLA_IMG_SHA256 = (
    "b180ccf90aa8dd76f1fcadbcc53f8269250b488fab150160c7e3b0dc047ce3da"
)

MOLA_XML_NAME = "megr44n000hb.xml"
MOLA_XML_BYTES = 15222
MOLA_XML_SHA256 = (
    "554e9919edcbdc4e54ff5f42742b5e90f8be7a4c6ab46211babe1dcfe43744d4"
)

MOLA_LBL_NAME = "megr44n000hb.lbl"
MOLA_LBL_BYTES = 4575
MOLA_LBL_SHA256 = (
    "3c8cc46bb0ee3e9ca9509ac465689fe5904b7210f24e625e0275c76fbbbaa79d"
)

MOLA_FILES = (
    (MOLA_IMG_NAME, MOLA_IMG_BYTES, MOLA_IMG_SHA256),
    (MOLA_XML_NAME, MOLA_XML_BYTES, MOLA_XML_SHA256),
    (MOLA_LBL_NAME, MOLA_LBL_BYTES, MOLA_LBL_SHA256),
)

MOLA_LINES = 5632
MOLA_SAMPLES = 11520
MOLA_PIXELS_PER_DEG = 128.0
MOLA_OFFSET_M = 3396000.0
MOLA_SCALING_FACTOR = 1.0
MOLA_NORTH_LAT_DEG = 44.0
MOLA_SOUTH_LAT_DEG = 0.0
MOLA_WEST_LON_DEG = 0.0
MOLA_EAST_LON_DEG = 90.0

DEFAULT_DEM_CONFIGS = (
    ("modeled_center", "NONE"),
    ("modeled_center", "LT+S"),
)

DEM_BRACKET_HALF_WIDTH_KM = 30.0
DEM_BRACKET_STEPS = 241
DEM_BISECTION_MAX_ITER = 80
DEM_RADIAL_RESIDUAL_TOLERANCE_M = 1e-6
MAX_PARALLAX_SHIFT_SANITY_M = 5000.0


class CTXMolaDemInterceptAuditError(RuntimeError):
    """Invalid DEM data, ray-terrain intersection, kernel inventory, or pool state."""


def _ellipsoid_radius_km(lat_deg: float, radii_km: np.ndarray) -> float:
    """Planetocentric radius on an oblate ellipsoid (a == b, c) at lat_deg."""
    radii = np.asarray(radii_km, dtype=float)
    if radii.shape != (3,) or not np.all(np.isfinite(radii)) or np.any(radii <= 0.0):
        raise CTXMolaDemInterceptAuditError("Invalid Mars ellipsoid radii")
    if abs(float(radii[0]) - float(radii[1])) > 1e-6:
        raise CTXMolaDemInterceptAuditError(
            "Oblate ellipsoid radius helper requires equal equatorial semi-axes"
        )
    if not math.isfinite(lat_deg) or lat_deg < -90.0 or lat_deg > 90.0:
        raise CTXMolaDemInterceptAuditError(f"Invalid latitude: {lat_deg}")
    phi = math.radians(lat_deg)
    a = float(radii[0])
    c = float(radii[2])
    return 1.0 / math.sqrt((math.cos(phi) / a) ** 2 + (math.sin(phi) / c) ** 2)


def _angle_between_unit_deg(u_a: np.ndarray, u_b: np.ndarray) -> float:
    dot = max(-1.0, min(1.0, float(np.dot(u_a, u_b))))
    return math.degrees(math.acos(dot))


class MolaMeg128RadiusGrid:
    """Bilinear planetary-radius grid for MOLA MEG128 (or synthetic test tiles)."""

    def __init__(
        self,
        data: np.ndarray,
        *,
        north_lat_deg: float = MOLA_NORTH_LAT_DEG,
        west_lon_deg: float = MOLA_WEST_LON_DEG,
        pixels_per_deg: float = MOLA_PIXELS_PER_DEG,
        offset_m: float = MOLA_OFFSET_M,
        scaling_factor: float = MOLA_SCALING_FACTOR,
    ):
        if not isinstance(data, np.ndarray) or data.ndim != 2:
            raise CTXMolaDemInterceptAuditError("MOLA DEM grid must be a 2D array")
        if data.shape[0] < 2 or data.shape[1] < 2:
            raise CTXMolaDemInterceptAuditError(
                "MOLA DEM grid must be at least 2x2 pixels"
            )
        if not math.isfinite(pixels_per_deg) or pixels_per_deg <= 0.0:
            raise CTXMolaDemInterceptAuditError("pixels_per_deg must be positive")
        if not math.isfinite(offset_m) or offset_m <= 0.0:
            raise CTXMolaDemInterceptAuditError("offset_m must be positive")
        if not math.isfinite(scaling_factor) or scaling_factor <= 0.0:
            raise CTXMolaDemInterceptAuditError("scaling_factor must be positive")

        self._data = data
        self.lines, self.samples = int(data.shape[0]), int(data.shape[1])
        self.north_lat_deg = float(north_lat_deg)
        self.west_lon_deg = float(west_lon_deg)
        self.pixels_per_deg = float(pixels_per_deg)
        self.offset_m = float(offset_m)
        self.scaling_factor = float(scaling_factor)
        self.south_lat_deg = self.north_lat_deg - (self.lines / self.pixels_per_deg)
        self.east_lon_deg = self.west_lon_deg + (self.samples / self.pixels_per_deg)
        self._closed = False

    @classmethod
    def from_meg128_img(cls, img_path: Path) -> "MolaMeg128RadiusGrid":
        path = Path(img_path)
        if not path.is_file():
            raise CTXMolaDemInterceptAuditError(f"MOLA DEM image missing: {path}")
        if path.stat().st_size != MOLA_IMG_BYTES:
            raise CTXMolaDemInterceptAuditError(
                f"Unexpected MOLA DEM byte size: {path.stat().st_size}"
            )
        mmap = np.memmap(
            path, dtype=">i2", mode="r", shape=(MOLA_LINES, MOLA_SAMPLES)
        )
        return cls(mmap)

    def close(self) -> None:
        if self._closed:
            return
        self._closed = True
        raw_mmap = getattr(self._data, "_mmap", None)
        if raw_mmap is not None:
            raw_mmap.close()
        self._data = None  # type: ignore[assignment]

    def __enter__(self) -> "MolaMeg128RadiusGrid":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.close()

    def _ensure_open(self) -> None:
        if self._closed or self._data is None:
            raise CTXMolaDemInterceptAuditError("MOLA DEM grid is closed")

    def radius_km(self, lat_deg: float, lon_deg: float) -> float:
        """Bilinearly interpolate planetary radius (km) at planetocentric (lat, east lon)."""
        self._ensure_open()
        if not (math.isfinite(lat_deg) and math.isfinite(lon_deg)):
            raise CTXMolaDemInterceptAuditError("Non-finite query coordinates")

        lon_norm = lon_deg % 360.0
        r = (self.north_lat_deg - lat_deg) * self.pixels_per_deg - 0.5
        c = (lon_norm - self.west_lon_deg) * self.pixels_per_deg - 0.5
        r0 = int(math.floor(r))
        c0 = int(math.floor(c))
        if r0 < 0 or r0 + 1 >= self.lines or c0 < 0 or c0 + 1 >= self.samples:
            raise CTXMolaDemInterceptAuditError(
                f"Point (lat={lat_deg:.6f}, lon={lon_norm:.6f}) outside MOLA tile bounds"
            )

        dr = r - r0
        dc = c - c0
        v00 = float(self._data[r0, c0])
        v01 = float(self._data[r0, c0 + 1])
        v10 = float(self._data[r0 + 1, c0])
        v11 = float(self._data[r0 + 1, c0 + 1])
        dn = (
            v00 * (1.0 - dr) * (1.0 - dc)
            + v01 * (1.0 - dr) * dc
            + v10 * dr * (1.0 - dc)
            + v11 * dr * dc
        )
        radius_km = (self.offset_m + self.scaling_factor * dn) / 1000.0
        if not math.isfinite(radius_km) or radius_km <= 0.0:
            raise CTXMolaDemInterceptAuditError(
                f"Invalid interpolated MOLA radius: {radius_km}"
            )
        return radius_km

    def surface_normal_iau(
        self, lat_deg: float, lon_deg: float
    ) -> tuple[np.ndarray, float]:
        """Outward unit normal in IAU_MARS via central differences of R(phi, lambda)."""
        h_deg = 1.0 / self.pixels_per_deg
        h_rad = math.radians(h_deg)
        r_km = self.radius_km(lat_deg, lon_deg)
        dr_dphi = (
            self.radius_km(lat_deg + h_deg, lon_deg)
            - self.radius_km(lat_deg - h_deg, lon_deg)
        ) / (2.0 * h_rad)
        dr_dlam = (
            self.radius_km(lat_deg, lon_deg + h_deg)
            - self.radius_km(lat_deg, lon_deg - h_deg)
        ) / (2.0 * h_rad)

        phi = math.radians(lat_deg)
        lam = math.radians(lon_deg % 360.0)
        cos_phi = math.cos(phi)
        if abs(cos_phi) < 1e-8:
            raise CTXMolaDemInterceptAuditError(
                "Surface normal central difference singular near pole"
            )

        e_r = np.array(
            [cos_phi * math.cos(lam), cos_phi * math.sin(lam), math.sin(phi)],
            dtype=float,
        )
        e_phi = np.array(
            [-math.sin(phi) * math.cos(lam), -math.sin(phi) * math.sin(lam), cos_phi],
            dtype=float,
        )
        e_lam = np.array([-math.sin(lam), math.cos(lam), 0.0], dtype=float)
        normal = (
            e_r
            - (dr_dphi / r_km) * e_phi
            - (dr_dlam / (r_km * cos_phi)) * e_lam
        )
        norm = float(np.linalg.norm(normal))
        if not math.isfinite(norm) or norm <= 0.0:
            raise CTXMolaDemInterceptAuditError("Degenerate DEM surface normal")
        return normal / norm, r_km

    def bbox_radius_stats_km(
        self,
        south_lat_deg: float,
        north_lat_deg: float,
        west_lon_deg: float,
        east_lon_deg: float,
    ) -> dict:
        """Compute min/median/max planetary radius (km) over a lat/lon window."""
        self._ensure_open()
        if south_lat_deg >= north_lat_deg or west_lon_deg >= east_lon_deg:
            raise CTXMolaDemInterceptAuditError("Invalid bounding box bounds")
        r_min = max(0, int(math.floor((self.north_lat_deg - north_lat_deg) * self.pixels_per_deg)))
        r_max = min(self.lines, int(math.ceil((self.north_lat_deg - south_lat_deg) * self.pixels_per_deg)) + 1)
        c_min = max(0, int(math.floor((west_lon_deg - self.west_lon_deg) * self.pixels_per_deg)))
        c_max = min(self.samples, int(math.ceil((east_lon_deg - self.west_lon_deg) * self.pixels_per_deg)) + 1)
        if r_min >= r_max or c_min >= c_max:
            raise CTXMolaDemInterceptAuditError("Empty MOLA bounding box window")
        sub = np.asarray(self._data[r_min:r_max, c_min:c_max], dtype=float)
        radii_km = (self.offset_m + self.scaling_factor * sub) / 1000.0
        return {
            "window_rows": int(sub.shape[0]),
            "window_cols": int(sub.shape[1]),
            "min_radius_km": float(np.min(radii_km)),
            "median_radius_km": float(np.median(radii_km)),
            "max_radius_km": float(np.max(radii_km)),
        }


def _intersect_ray_with_dem(
    origin_km: np.ndarray,
    ray_unit: np.ndarray,
    s_ellip_km: float,
    dem_grid: MolaMeg128RadiusGrid,
    *,
    bracket_half_width_km: float = DEM_BRACKET_HALF_WIDTH_KM,
    bracket_steps: int = DEM_BRACKET_STEPS,
) -> dict:
    """Find first crossing of origin_km + s * ray_unit with MOLA radius surface."""
    orig = np.asarray(origin_km, dtype=float)
    ray = np.asarray(ray_unit, dtype=float)
    if orig.shape != (3,) or not np.all(np.isfinite(orig)):
        raise CTXMolaDemInterceptAuditError("Invalid ray origin vector")
    if ray.shape != (3,) or not np.all(np.isfinite(ray)):
        raise CTXMolaDemInterceptAuditError("Invalid ray direction vector")
    ray_norm = float(np.linalg.norm(ray))
    if abs(ray_norm - 1.0) > 1e-6:
        raise CTXMolaDemInterceptAuditError("Ray direction must be unit length")
    if not math.isfinite(s_ellip_km) or s_ellip_km <= 0.0:
        raise CTXMolaDemInterceptAuditError("s_ellip_km must be positive")
    if bracket_steps < 3:
        raise CTXMolaDemInterceptAuditError("bracket_steps must be >= 3")

    def _signed_height_km(s_km: float) -> float:
        p = orig + s_km * ray
        r_mag = float(np.linalg.norm(p))
        lat = math.degrees(math.asin(max(-1.0, min(1.0, float(p[2]) / r_mag))))
        lon = math.degrees(math.atan2(float(p[1]), float(p[0]))) % 360.0
        return r_mag - dem_grid.radius_km(lat, lon)

    s_start = max(1.0, s_ellip_km - bracket_half_width_km)
    s_stop = s_ellip_km + bracket_half_width_km
    samples_s = np.linspace(s_start, s_stop, bracket_steps)

    prev_s = float(samples_s[0])
    prev_f = _signed_height_km(prev_s)
    bracket = None
    for s_cur_raw in samples_s[1:]:
        s_cur = float(s_cur_raw)
        cur_f = _signed_height_km(s_cur)
        if prev_f >= 0.0 and cur_f <= 0.0:
            bracket = (prev_s, s_cur, prev_f, cur_f)
            break
        prev_s, prev_f = s_cur, cur_f

    if bracket is None:
        raise CTXMolaDemInterceptAuditError(
            "No first-crossing MOLA DEM intersection found within slant-range bracket"
        )

    lo, hi, f_lo, _f_hi = bracket
    iterations = 0
    for iterations in range(1, DEM_BISECTION_MAX_ITER + 1):
        mid = 0.5 * (lo + hi)
        f_mid = _signed_height_km(mid)
        if abs(f_mid) < 1e-12 or (hi - lo) < 1e-12:
            lo = hi = mid
            break
        if (f_lo >= 0.0 and f_mid >= 0.0) or (f_lo < 0.0 and f_mid < 0.0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid

    s_hit = 0.5 * (lo + hi)
    p_hit = orig + s_hit * ray
    r_hit = float(np.linalg.norm(p_hit))
    lat_hit = math.degrees(math.asin(max(-1.0, min(1.0, float(p_hit[2]) / r_hit))))
    lon_hit = math.degrees(math.atan2(float(p_hit[1]), float(p_hit[0]))) % 360.0
    residual_m = abs(_signed_height_km(s_hit)) * 1000.0
    if residual_m > DEM_RADIAL_RESIDUAL_TOLERANCE_M:
        raise CTXMolaDemInterceptAuditError(
            f"MOLA DEM root residual exceeds tolerance: {residual_m} m"
        )

    return {
        "spoint_iau_mars_km": p_hit,
        "slant_range_km": s_hit,
        "planetocentric_lat_deg": lat_hit,
        "east_lon_deg": lon_hit,
        "mola_radius_km": r_hit,
        "radial_residual_m": residual_m,
        "bisection_iterations": iterations,
    }


@dataclass(frozen=True)
class CTXMolaDemIntersector:
    """Intersects T01 3D SPICE rays with MOLA MEG128 and compares vs ellipsoid/ODE."""

    spice_api: object
    dem_grid: MolaMeg128RadiusGrid
    archived_footprint: dict

    def __post_init__(self):
        if not isinstance(self.dem_grid, MolaMeg128RadiusGrid):
            raise CTXMolaDemInterceptAuditError("dem_grid must be MolaMeg128RadiusGrid")
        if not isinstance(self.archived_footprint, dict):
            raise CTXMolaDemInterceptAuditError("Invalid archived footprint record")
        for key in (
            "center_east_north",
            "vertices_east_north",
            "_polygon",
            "em_angle_deg",
            "in_angle_deg",
            "ph_angle_deg",
        ):
            if key not in self.archived_footprint:
                raise CTXMolaDemInterceptAuditError(
                    f"Missing archived footprint field: {key}"
                )
        if not callable(getattr(self.spice_api, "spkpos", None)):
            raise CTXMolaDemInterceptAuditError("SPICE API must expose spkpos")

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
            raise CTXMolaDemInterceptAuditError(str(exc)) from exc

    def _evaluate_point(
        self,
        intersector: CTXEllipsoidIntersector,
        line_index: int,
        science_index: int,
        abcorr: str,
        radii: np.ndarray,
    ) -> dict:
        if abcorr not in SUPPORTED_ABERRATION_MODES:
            raise CTXMolaDemInterceptAuditError(
                f"Unsupported aberration correction mode: {abcorr}"
            )
        try:
            ellip = intersector.intersect_line_sample(
                line_index, science_index, abcorr=abcorr, radii_km=radii
            )
        except CTXEllipsoidInterceptAuditError as exc:
            raise CTXMolaDemInterceptAuditError(str(exc)) from exc

        sp_e = np.asarray(ellip["spoint_iau_mars_km"], dtype=float)
        srfvec_e = np.asarray(ellip["srfvec_iau_mars_km"], dtype=float)
        origin = sp_e - srfvec_e
        s_ellip = float(np.linalg.norm(srfvec_e))
        ray_u = srfvec_e / s_ellip

        dem_hit = _intersect_ray_with_dem(origin, ray_u, s_ellip, self.dem_grid)
        lat_e = float(ellip["planetocentric_lat_deg"])
        lon_e = float(ellip["east_lon_deg"])
        lat_d = float(dem_hit["planetocentric_lat_deg"])
        lon_d = float(dem_hit["east_lon_deg"])
        r_dem = float(dem_hit["mola_radius_km"])
        r_ellip_at_d = _ellipsoid_radius_km(lat_d, radii)

        elev_vs_ellip_m = (r_dem - r_ellip_at_d) * 1000.0
        slant_delta_m = (float(dem_hit["slant_range_km"]) - s_ellip) * 1000.0
        parallax_shift_m = _spherical_distance_m(
            lat_e, lon_e, lat_d, lon_d, r_ellip_at_d
        )
        if parallax_shift_m > MAX_PARALLAX_SHIFT_SANITY_M:
            raise CTXMolaDemInterceptAuditError(
                f"Parallax shift exceeds sanity limit: {parallax_shift_m} m"
            )

        return {
            "line_index": line_index,
            "science_index": science_index,
            "epoch_et_tdb_seconds": ellip["epoch_et_tdb_seconds"],
            "ellipsoid_target_epoch_et_tdb_seconds": ellip["target_epoch_et_tdb_seconds"],
            "ellipsoid_lat_deg": lat_e,
            "ellipsoid_east_lon_deg": lon_e,
            "dem_lat_deg": lat_d,
            "dem_east_lon_deg": lon_d,
            "mola_radius_km": r_dem,
            "ellipsoid_radius_at_dem_lat_km": r_ellip_at_d,
            "elevation_vs_ellipsoid_m": elev_vs_ellip_m,
            "slant_range_ellipsoid_km": s_ellip,
            "slant_range_dem_km": float(dem_hit["slant_range_km"]),
            "slant_range_delta_m": slant_delta_m,
            "ellipsoid_to_dem_shift_m": parallax_shift_m,
            "delta_east_lon_deg": lon_d - lon_e,
            "delta_lat_deg": lat_d - lat_e,
            "radial_residual_m": float(dem_hit["radial_residual_m"]),
            "bisection_iterations": int(dem_hit["bisection_iterations"]),
            "_origin_iau_km": origin,
            "_spoint_dem_km": dem_hit["spoint_iau_mars_km"],
        }

    def summarize(
        self,
        configs: tuple[tuple[str, str], ...] = DEFAULT_DEM_CONFIGS,
    ) -> dict:
        """Audit MOLA MEG128 ray intersections, ODE IoU shifts, and DEM slope angles."""
        if (
            not isinstance(configs, (tuple, list))
            or len(configs) == 0
            or any(
                not isinstance(item, (tuple, list)) or len(item) != 2
                for item in configs
            )
        ):
            raise CTXMolaDemInterceptAuditError(
                "configs must be a non-empty sequence of (timing_convention, abcorr) pairs"
            )

        intersectors: dict[str, CTXEllipsoidIntersector] = {}
        for conv, _abcorr in configs:
            if conv not in intersectors:
                intersectors[conv] = self._build_intersector(conv)

        first_conv = configs[0][0]
        base = intersectors[first_conv]
        try:
            radii_list = base.body_bridge.bridge.mars_radii_km()
        except Exception as exc:
            raise CTXMolaDemInterceptAuditError(str(exc)) from exc
        radii = np.asarray(radii_list, dtype=float)

        geom = base.body_bridge.bridge.geometry
        line_count = geom.propagator.integrator.timing.line_count
        science_samples = geom.propagator.integrator.ray_model.optical_model.layout.science_samples
        mid_line = line_count // 2 - 1
        mid_sample = science_samples // 2 - 1

        arch_center_lon, arch_center_lat = (
            float(self.archived_footprint["center_east_north"][0]),
            float(self.archived_footprint["center_east_north"][1]),
        )
        arch_verts = [
            (float(v[0]), float(v[1]))
            for v in self.archived_footprint["vertices_east_north"]
        ]
        arch_poly = self.archived_footprint["_polygon"]
        arch_em = float(self.archived_footprint["em_angle_deg"])
        arch_in = float(self.archived_footprint["in_angle_deg"])
        arch_ph = float(self.archived_footprint["ph_angle_deg"])

        corner_specs = (
            (
                f"L{line_count - 1}_S{science_samples - 1}",
                line_count - 1,
                science_samples - 1,
            ),
            (f"L0_S{science_samples - 1}", 0, science_samples - 1),
            ("L0_S0", 0, 0),
            (f"L{line_count - 1}_S0", line_count - 1, 0),
        )

        config_results = []
        max_radial_residual_m = 0.0
        all_lats = []
        all_lons = []

        for conv, abcorr in configs:
            intersector = intersectors[conv]
            center = self._evaluate_point(
                intersector, mid_line, mid_sample, abcorr, radii
            )
            r_center = center["ellipsoid_radius_at_dem_lat_km"]
            center_e_to_ode = _spherical_distance_m(
                center["ellipsoid_lat_deg"],
                center["ellipsoid_east_lon_deg"],
                arch_center_lat,
                arch_center_lon,
                r_center,
            )
            center_d_to_ode = _spherical_distance_m(
                center["dem_lat_deg"],
                center["dem_east_lon_deg"],
                arch_center_lat,
                arch_center_lon,
                r_center,
            )
            max_radial_residual_m = max(
                max_radial_residual_m, center["radial_residual_m"]
            )
            all_lats.append(center["dem_lat_deg"])
            all_lons.append(center["dem_east_lon_deg"])

            center_illumination = None
            if abcorr == GEOMETRIC_ABCORR:
                sun_iau = _validated_sun_position(
                    self.spice_api.spkpos(
                        SUN_BODY_NAME,
                        center["epoch_et_tdb_seconds"],
                        MARS_FIXED_FRAME,
                        GEOMETRIC_ABCORR,
                        MARS_BODY_CENTER_ID,
                    ),
                    "spkpos(SUN, center)",
                )
                origin_c = center["_origin_iau_km"]
                sp_d = center["_spoint_dem_km"]
                u_obs = (origin_c - sp_d) / float(np.linalg.norm(origin_c - sp_d))
                u_sun = (sun_iau - sp_d) / float(np.linalg.norm(sun_iau - sp_d))

                u_n_dem, _r_n = self.dem_grid.surface_normal_iau(
                    center["dem_lat_deg"], center["dem_east_lon_deg"]
                )
                n_el = sp_d / (radii * radii)
                u_n_el = n_el / float(np.linalg.norm(n_el))

                local_slope_deg = _angle_between_unit_deg(u_n_dem, u_n_el)
                em_el = _angle_between_unit_deg(u_n_el, u_obs)
                in_el = _angle_between_unit_deg(u_n_el, u_sun)
                em_dem = _angle_between_unit_deg(u_n_dem, u_obs)
                in_dem = _angle_between_unit_deg(u_n_dem, u_sun)
                ph_dem = _angle_between_unit_deg(u_obs, u_sun)

                center_illumination = {
                    "local_mola_slope_deg": local_slope_deg,
                    "dem_point_with_ellipsoid_normal_deg": {
                        "emission": em_el,
                        "incidence": in_el,
                        "phase": ph_dem,
                        "diff_vs_dbf": {
                            "emission": em_el - arch_em,
                            "incidence": in_el - arch_in,
                            "phase": ph_dem - arch_ph,
                        },
                    },
                    "dem_point_with_mola_slope_normal_deg": {
                        "emission": em_dem,
                        "incidence": in_dem,
                        "phase": ph_dem,
                        "diff_vs_dbf": {
                            "emission": em_dem - arch_em,
                            "incidence": in_dem - arch_in,
                            "phase": ph_dem - arch_ph,
                        },
                    },
                }

            center_clean = {
                k: v for k, v in center.items() if not k.startswith("_")
            }
            center_clean["ellipsoid_to_ode_center_m"] = center_e_to_ode
            center_clean["dem_to_ode_center_m"] = center_d_to_ode

            corners_out = []
            el_ring = []
            dem_ring = []
            for label, li, si in corner_specs:
                crec = self._evaluate_point(intersector, li, si, abcorr, radii)
                r_c = crec["ellipsoid_radius_at_dem_lat_km"]
                nearest_arch = min(
                    arch_verts,
                    key=lambda v: _spherical_distance_m(
                        crec["ellipsoid_lat_deg"],
                        crec["ellipsoid_east_lon_deg"],
                        v[1],
                        v[0],
                        r_c,
                    ),
                )
                e_to_ode = _spherical_distance_m(
                    crec["ellipsoid_lat_deg"],
                    crec["ellipsoid_east_lon_deg"],
                    nearest_arch[1],
                    nearest_arch[0],
                    r_c,
                )
                d_to_ode = _spherical_distance_m(
                    crec["dem_lat_deg"],
                    crec["dem_east_lon_deg"],
                    nearest_arch[1],
                    nearest_arch[0],
                    r_c,
                )
                max_radial_residual_m = max(
                    max_radial_residual_m, crec["radial_residual_m"]
                )
                all_lats.append(crec["dem_lat_deg"])
                all_lons.append(crec["dem_east_lon_deg"])
                el_ring.append(
                    (crec["ellipsoid_east_lon_deg"], crec["ellipsoid_lat_deg"])
                )
                dem_ring.append((crec["dem_east_lon_deg"], crec["dem_lat_deg"]))

                clean = {k: v for k, v in crec.items() if not k.startswith("_")}
                clean["corner_label"] = label
                clean["matched_ode_vertex_east_north"] = list(nearest_arch)
                clean["ellipsoid_to_ode_corner_m"] = e_to_ode
                clean["dem_to_ode_corner_m"] = d_to_ode
                corners_out.append(clean)

            el_poly = Polygon(el_ring)
            dem_poly = Polygon(dem_ring)
            if not (el_poly.is_valid and dem_poly.is_valid):
                raise CTXMolaDemInterceptAuditError(
                    "Invalid footprint polygon constructed from corner intercepts"
                )
            iou_el = float(
                el_poly.intersection(arch_poly).area / el_poly.union(arch_poly).area
            )
            iou_dem = float(
                dem_poly.intersection(arch_poly).area / dem_poly.union(arch_poly).area
            )

            elevs = [center_clean["elevation_vs_ellipsoid_m"]] + [
                c["elevation_vs_ellipsoid_m"] for c in corners_out
            ]
            shifts = [center_clean["ellipsoid_to_dem_shift_m"]] + [
                c["ellipsoid_to_dem_shift_m"] for c in corners_out
            ]

            cfg_record = {
                "timing_convention": conv,
                "aberration_correction": abcorr,
                "fixed_ellipsoid_trgepc_approximation": abcorr != GEOMETRIC_ABCORR,
                "elevation_vs_ellipsoid_range_m": [min(elevs), max(elevs)],
                "ellipsoid_to_dem_shift_range_m": [min(shifts), max(shifts)],
                "ellipsoid_vs_ode_iou": iou_el,
                "dem_vs_ode_iou": iou_dem,
                "dem_planar_area_sq_deg": float(dem_poly.area),
                "archived_planar_area_sq_deg": float(arch_poly.area),
                "center": center_clean,
                "corners": corners_out,
            }
            if center_illumination is not None:
                cfg_record["center_illumination_none"] = center_illumination
            config_results.append(cfg_record)

        bbox_stats = self.dem_grid.bbox_radius_stats_km(
            min(all_lats), max(all_lats), min(all_lons), max(all_lons)
        )

        return {
            "audit_kind": "mro_ctx_t01_mola_meg128_dem_intercept_audit",
            "product_id": PRODUCT_ID,
            "source_frame": "MRO_CTX",
            "inertial_frame": INERTIAL_FRAME,
            "mars_fixed_frame": MARS_FIXED_FRAME,
            "mars_fixed_frame_id": MARS_FIXED_FRAME_ID,
            "observer_body": MARS_BODY_CENTER_ID,
            "observer_name": MARS_BODY_CENTER_NAME,
            "ellipsoid_method": ELLIPSOID_METHOD,
            "mola_dem_product": {
                "product_id": MOLA_PRODUCT_ID,
                "pds4_lid": MOLA_PDS4_LID,
                "img_filename": MOLA_IMG_NAME,
                "img_bytes": MOLA_IMG_BYTES,
                "img_local_sha256": MOLA_IMG_SHA256,
                "xml_filename": MOLA_XML_NAME,
                "xml_bytes": MOLA_XML_BYTES,
                "xml_local_sha256": MOLA_XML_SHA256,
                "lbl_filename": MOLA_LBL_NAME,
                "lbl_bytes": MOLA_LBL_BYTES,
                "lbl_local_sha256": MOLA_LBL_SHA256,
                "grid_lines": self.dem_grid.lines,
                "grid_samples": self.dem_grid.samples,
                "pixels_per_deg": self.dem_grid.pixels_per_deg,
                "offset_m": self.dem_grid.offset_m,
                "scaling_factor": self.dem_grid.scaling_factor,
                "bounds_east_north_deg": {
                    "west": self.dem_grid.west_lon_deg,
                    "east": self.dem_grid.east_lon_deg,
                    "south": self.dem_grid.south_lat_deg,
                    "north": self.dem_grid.north_lat_deg,
                },
            },
            "t01_bbox_mola_radius_stats_km": bbox_stats,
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
            "archived_ode_fingerprints": {
                "zip_bytes": ARCHIVED_ZIP_BYTES,
                "zip_local_sha256": ARCHIVED_ZIP_SHA256,
                "kml_bytes": ARCHIVED_KML_BYTES,
                "kml_local_sha256": ARCHIVED_KML_SHA256,
            },
            "max_dem_radial_residual_m": max_radial_residual_m,
            "configurations": config_results,
            "mar063_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "archived_ode_footprint_fingerprints_verified": True,
            "mola_meg128_local_fingerprints_verified": True,
            "mola_meg128_radius_grid_loaded": True,
            "mars_triaxial_radii_loaded": True,
            "mars_body_center_499_resolved": True,
            "triaxial_ellipsoid_intersection_completed": True,
            "dem_terrain_intersection_completed": True,
            "dem_vs_ellipsoid_parallax_quantified": True,
            "dem_local_slope_illumination_audited": any(
                c == GEOMETRIC_ABCORR for _t, c in configs
            ),
            "ctx_mola_alignment_verified": False,
            "independent_nasa_mola_checksum_verified": False,
            "archived_footprint_parity_verified": False,
            "archived_illumination_parity_verified": False,
            "archived_ga_variant_planetographic_verified": False,
            "archived_derivation_method_verified": False,
            "de421_planetary_ephemeris_compared": False,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_mola_dem_intercept(
    spice_root=ROOT,
    ode_root=ODE_ROOT,
    mola_root=MOLA_ROOT,
    *,
    configs: tuple[tuple[str, str], ...] = DEFAULT_DEM_CONFIGS,
    spice_api=None,
    dem_grid: MolaMeg128RadiusGrid | None = None,
) -> dict:
    """Verify 8 SPICE kernels + MOLA MEG128 files, run DEM intersection, restore pool."""
    if spice_api is None:
        import spiceypy as spice_api

    try:
        archived = _load_archived_footprint(Path(ode_root))
    except CTXFootprintComparisonAuditError as exc:
        raise CTXMolaDemInterceptAuditError(str(exc)) from exc

    mola_dir = Path(mola_root)
    for filename, size, sha in MOLA_FILES:
        path = mola_dir / filename
        if path.is_symlink():
            raise CTXMolaDemInterceptAuditError(
                f"Symbolic-link MOLA file not permitted: {filename}"
            )
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXMolaDemInterceptAuditError(str(exc)) from exc

    spice_root = Path(spice_root)
    kernel_root = spice_root / "mro_spice" / "kernels"
    paths = []
    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXMolaDemInterceptAuditError("Symbolic-link kernel not permitted")
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXMolaDemInterceptAuditError(str(exc)) from exc
        paths.append(path)

    owns_grid = dem_grid is None
    active_grid = (
        MolaMeg128RadiusGrid.from_meg128_img(mola_dir / MOLA_IMG_NAME)
        if owns_grid
        else dem_grid
    )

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
            raise CTXMolaDemInterceptAuditError("Unexpected furnished kernel inventory")

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXMolaDemInterceptAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        auditor = CTXMolaDemIntersector(
            spice_api=spice_api,
            dem_grid=active_grid,
            archived_footprint=archived,
        )
        summary = auditor.summarize(configs=configs)
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)
        if owns_grid and active_grid is not None:
            active_grid.close()

    if spice_api.ktotal("ALL") != 0:
        raise CTXMolaDemInterceptAuditError("SPICE kernel pool not restored")

    return summary


def main() -> None:
    print(json.dumps(audit_ctx_mola_dem_intercept(), indent=2))


if __name__ == "__main__":
    main()