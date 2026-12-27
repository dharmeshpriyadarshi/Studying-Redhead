"""Offline tests for 3D MRO CTX SPICE ray intersection against MOLA MEG128 DEM."""

import math
from pathlib import Path

import numpy as np
import pytest
from shapely.geometry import Polygon

from src.pipeline import mro_spice_ctx_mola_dem_intercept as dem_mod
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import _analytic_ellipsoid_intercept
from src.pipeline.mro_spice_ctx_footprint_comparison import (
    CTXFootprintComparisonAuditError,
)
from src.pipeline.mro_spice_ctx_mola_dem_intercept import (
    CTXMolaDemInterceptAuditError,
    CTXMolaDemIntersector,
    MolaMeg128RadiusGrid,
    _angle_between_unit_deg,
    _ellipsoid_radius_km,
    _intersect_ray_with_dem,
    audit_ctx_mola_dem_intercept,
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
ROLL_DEG = 8.0

_SUN_LAT = math.radians(20.0)
_SUN_LON = math.radians(125.0)
SUN_J2000_KM = 2.42e8 * np.array(
    [
        math.cos(_SUN_LAT) * math.cos(_SUN_LON),
        math.cos(_SUN_LAT) * math.sin(_SUN_LON),
        math.sin(_SUN_LAT),
    ],
    dtype=float,
)


def _rot_z(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c = math.cos(rad)
    s = math.sin(rad)
    return np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]], dtype=float)


def _rot_x(angle_deg: float) -> np.ndarray:
    rad = math.radians(angle_deg)
    c = math.cos(rad)
    s = math.sin(rad)
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]], dtype=float)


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


def _off_nadir_pointing_rotation(et: float) -> np.ndarray:
    u_r, u_n, u_e = _polar_basis(et)
    return np.column_stack([u_n, u_e, -u_r]) @ _rot_x(ROLL_DEG)


def _j2000_to_iau_mars(et: float) -> np.ndarray:
    return _rot_z(-(et - START_ET) * MARS_SPIN_RATE_DEG_S)


def _make_synthetic_dem_grid(
    *,
    base_dn: float = -3500.0,
    slope_per_row_m: float = 8.0,
    slope_per_col_m: float = 10.0,
) -> MolaMeg128RadiusGrid:
    rows, cols = 384, 384
    r_idx = np.arange(rows, dtype=float)[:, None]
    c_idx = np.arange(cols, dtype=float)[None, :]
    dn = base_dn + slope_per_row_m * (r_idx - 192.0) + slope_per_col_m * (c_idx - 192.0)
    return MolaMeg128RadiusGrid(
        np.rint(dn).astype(">i2"),
        north_lat_deg=22.0,
        west_lon_deg=77.0,
        pixels_per_deg=128.0,
        offset_m=3396000.0,
        scaling_factor=1.0,
    )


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
        fail_spkpos_sun: bool = False,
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
        self.fail_spkpos_sun = fail_spkpos_sun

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
            return _off_nadir_pointing_rotation(et)
        if src == "J2000" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et)
        if src == "MRO_CTX" and dst == "IAU_MARS":
            return _j2000_to_iau_mars(et) @ _off_nadir_pointing_rotation(et)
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
        if targ == "SUN" and obs == "499" and ref == "IAU_MARS":
            if self.fail_spkpos_sun:
                raise RuntimeError("simulated SUN spkpos failure")
            sun_iau = rot @ SUN_J2000_KM
            return sun_iau, float(np.linalg.norm(sun_iau)) / C_KM_S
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
        rot = _j2000_to_iau_mars(et)
        state_4, _ = _polar_orbit_state(et)
        origin_iau = rot @ (state_4[:3] - BARY_TO_MARS_J2000_KM)
        ray_iau = (rot @ _off_nadir_pointing_rotation(et)) @ np.asarray(
            dvec, dtype=float
        )
        ray_iau = ray_iau / np.linalg.norm(ray_iau)
        if abcorr != "NONE":
            ray_iau = _rot_z(0.0001) @ ray_iau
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


def _baseline_archived_footprint(
    fake_spice: _FakeSpice, dem_grid: MolaMeg128RadiusGrid
) -> dict:
    dummy = {
        "center_east_north": (78.5, 20.4),
        "vertices_east_north": [
            (78.7, 20.8),
            (78.8, 20.0),
            (78.3, 20.0),
            (78.2, 20.7),
        ],
        "_polygon": Polygon([(78.7, 20.8), (78.8, 20.0), (78.3, 20.0), (78.2, 20.7)]),
        "em_angle_deg": 8.32,
        "in_angle_deg": 46.65,
        "ph_angle_deg": 54.53,
    }
    auditor = CTXMolaDemIntersector(
        spice_api=fake_spice, dem_grid=dem_grid, archived_footprint=dummy
    )
    intersector = auditor._build_intersector("modeled_center")
    c = intersector.intersect_line_sample(3583, 2499, abcorr="NONE", radii_km=MARS_RADII_KM)
    verts = []
    for li, si in ((7167, 4999), (0, 4999), (0, 0), (7167, 0)):
        p = intersector.intersect_line_sample(li, si, abcorr="NONE", radii_km=MARS_RADII_KM)
        verts.append((p["east_lon_deg"] + 0.001, p["planetocentric_lat_deg"] + 0.0005))
    return {
        "center_east_north": (
            c["east_lon_deg"] - 0.001,
            c["planetocentric_lat_deg"] + 0.0005,
        ),
        "vertices_east_north": verts,
        "_polygon": Polygon(verts),
        "em_angle_deg": 8.32,
        "in_angle_deg": 46.65,
        "ph_angle_deg": 54.53,
    }


def _setup_fake_files(tmp_path: Path, monkeypatch, archived_dict: dict):
    spice_root = tmp_path / "spice"
    kernel_root = spice_root / "mro_spice" / "kernels"
    for kind, filename, _size, _sha in dem_mod.KERNELS:
        target = kernel_root / kind / filename
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(b"offline-kernel")

    mola_root = tmp_path / "mola_meg128"
    mola_root.mkdir(parents=True, exist_ok=True)
    for filename, _size, _sha in dem_mod.MOLA_FILES:
        (mola_root / filename).write_bytes(b"offline-mola")

    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    monkeypatch.setattr(
        dem_mod, "_load_archived_footprint", lambda ode_root: archived_dict
    )
    return spice_root, mola_root


def test_ellipsoid_radius_and_mola_grid_operations(tmp_path, monkeypatch):
    assert math.isclose(_ellipsoid_radius_km(0.0, MARS_RADII_KM), 3396.19)
    assert math.isclose(_ellipsoid_radius_km(90.0, MARS_RADII_KM), 3376.2)
    assert math.isclose(_angle_between_unit_deg(np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0])), 90.0)

    for bad_radii in (
        np.array([3396.19, 3376.2]),
        np.array([3396.19, -1.0, 3376.2]),
        np.array([3396.19, 3395.0, 3376.2]),
    ):
        with pytest.raises(CTXMolaDemInterceptAuditError):
            _ellipsoid_radius_km(20.0, bad_radii)
    for bad_lat in (float("nan"), -91.0, 91.0):
        with pytest.raises(CTXMolaDemInterceptAuditError, match="latitude"):
            _ellipsoid_radius_km(bad_lat, MARS_RADII_KM)

    # Grid constructor validation
    with pytest.raises(CTXMolaDemInterceptAuditError, match="2D array"):
        MolaMeg128RadiusGrid(np.zeros(4, dtype=">i2"))
    with pytest.raises(CTXMolaDemInterceptAuditError, match="2x2"):
        MolaMeg128RadiusGrid(np.zeros((1, 4), dtype=">i2"))
    with pytest.raises(CTXMolaDemInterceptAuditError, match="pixels_per_deg"):
        MolaMeg128RadiusGrid(np.zeros((4, 4), dtype=">i2"), pixels_per_deg=0.0)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="offset_m"):
        MolaMeg128RadiusGrid(np.zeros((4, 4), dtype=">i2"), offset_m=0.0)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="scaling_factor"):
        MolaMeg128RadiusGrid(np.zeros((4, 4), dtype=">i2"), scaling_factor=-1.0)

    # Exact bilinear interpolation and flat normal
    arr = np.array(
        [[100, 200, 300, 400], [100, 200, 300, 400], [100, 200, 300, 400], [100, 200, 300, 400]],
        dtype=">i2",
    )
    grid = MolaMeg128RadiusGrid(
        arr, north_lat_deg=24.0, west_lon_deg=76.0, pixels_per_deg=1.0, offset_m=3396000.0
    )
    # Pixel (r=1, c=1) center is lat=22.5, lon=77.5 -> DN=200
    assert math.isclose(grid.radius_km(22.5, 77.5), 3396.2)
    # Midpoint between c=1 (200) and c=2 (300) at lon=78.0 -> DN=250
    assert math.isclose(grid.radius_km(22.5, 78.0), 3396.25)
    # Negative longitude wrap (-282.5 == 77.5 E)
    assert math.isclose(grid.radius_km(22.5, -282.5), 3396.2)

    u_n, r_n = grid.surface_normal_iau(22.5, 77.5)
    assert math.isclose(float(np.linalg.norm(u_n)), 1.0, abs_tol=1e-12)
    assert math.isclose(r_n, 3396.2)

    with pytest.raises(CTXMolaDemInterceptAuditError, match="Non-finite"):
        grid.radius_km(float("nan"), 77.5)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="outside MOLA tile bounds"):
        grid.radius_km(30.0, 77.5)

    neg_grid = MolaMeg128RadiusGrid(
        np.full((4, 4), -20000, dtype=">i2"),
        north_lat_deg=24.0,
        west_lon_deg=76.0,
        pixels_per_deg=1.0,
        offset_m=10000.0,
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Invalid interpolated MOLA radius"):
        neg_grid.radius_km(22.5, 77.5)

    pole_grid = MolaMeg128RadiusGrid(
        np.zeros((6, 6), dtype=">i2"),
        north_lat_deg=92.0,
        west_lon_deg=0.0,
        pixels_per_deg=1.0,
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="singular near pole"):
        pole_grid.surface_normal_iau(90.0, 2.5)

    # Bounding box stats & error branches
    stats = grid.bbox_radius_stats_km(21.0, 23.0, 76.5, 79.5)
    assert stats["min_radius_km"] <= stats["median_radius_km"] <= stats["max_radius_km"]
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Invalid bounding box"):
        grid.bbox_radius_stats_km(23.0, 21.0, 76.5, 79.5)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Empty MOLA bounding box"):
        grid.bbox_radius_stats_km(50.0, 55.0, 76.5, 79.5)

    # Real memmap open/close via from_meg128_img on a tiny temporary tile
    with pytest.raises(CTXMolaDemInterceptAuditError, match="missing"):
        MolaMeg128RadiusGrid.from_meg128_img(tmp_path / "does_not_exist.img")

    bad_size_file = tmp_path / "wrong_size.img"
    bad_size_file.write_bytes(b"\x00" * 16)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Unexpected MOLA DEM byte size"):
        MolaMeg128RadiusGrid.from_meg128_img(bad_size_file)

    small_img = tmp_path / "small_megr.img"
    small_arr = np.full((4, 4), -1000, dtype=">i2")
    small_img.write_bytes(small_arr.tobytes())
    monkeypatch.setattr(dem_mod, "MOLA_LINES", 4)
    monkeypatch.setattr(dem_mod, "MOLA_SAMPLES", 4)
    monkeypatch.setattr(dem_mod, "MOLA_IMG_BYTES", small_arr.nbytes)
    with MolaMeg128RadiusGrid.from_meg128_img(small_img) as mm_grid:
        assert mm_grid.lines == 4 and mm_grid.samples == 4
    # Calling close() a second time is idempotent; querying after close raises
    mm_grid.close()
    with pytest.raises(CTXMolaDemInterceptAuditError, match="closed"):
        mm_grid.radius_km(43.99, 0.01)


def test_intersect_ray_with_dem_and_guard_errors(monkeypatch):
    # Flat sphere DEM at radius 3394.0 km covering lat 19..22, lon 77..80
    flat_grid = _make_synthetic_dem_grid(
        base_dn=-2000.0, slope_per_row_m=0.0, slope_per_col_m=0.0
    )
    phi = math.radians(20.5)
    lam = math.radians(78.5)
    u_r = np.array(
        [math.cos(phi) * math.cos(lam), math.cos(phi) * math.sin(lam), math.sin(phi)]
    )
    origin = 3672.0 * u_r
    ray_down = -u_r

    hit = _intersect_ray_with_dem(origin, ray_down, 278.0, flat_grid)
    assert math.isclose(hit["mola_radius_km"], 3394.0, abs_tol=1e-9)
    assert math.isclose(hit["slant_range_km"], 278.0, abs_tol=1e-9)
    assert hit["radial_residual_m"] < 1e-6

    with pytest.raises(CTXMolaDemInterceptAuditError, match="origin"):
        _intersect_ray_with_dem(np.array([1.0, 2.0]), ray_down, 278.0, flat_grid)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="direction vector"):
        _intersect_ray_with_dem(origin, np.array([1.0, 2.0]), 278.0, flat_grid)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="unit length"):
        _intersect_ray_with_dem(origin, 2.0 * ray_down, 278.0, flat_grid)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="positive"):
        _intersect_ray_with_dem(origin, ray_down, -1.0, flat_grid)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="bracket_steps"):
        _intersect_ray_with_dem(origin, ray_down, 278.0, flat_grid, bracket_steps=2)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="No first-crossing"):
        _intersect_ray_with_dem(
            origin, ray_down, 200.0, flat_grid, bracket_half_width_km=5.0
        )

    monkeypatch.setattr(dem_mod, "DEM_BISECTION_MAX_ITER", 1)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="root residual"):
        _intersect_ray_with_dem(origin, ray_down, 278.05, flat_grid)


def test_audit_ctx_mola_dem_intercept_end_to_end_and_flags(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    dem_grid = _make_synthetic_dem_grid()
    archived = _baseline_archived_footprint(fake_spice, dem_grid)
    spice_root, mola_root = _setup_fake_files(tmp_path, monkeypatch, archived)

    report = audit_ctx_mola_dem_intercept(
        spice_root=spice_root,
        ode_root=tmp_path,
        mola_root=mola_root,
        spice_api=fake_spice,
        dem_grid=dem_grid,
    )

    assert fake_spice.unloaded == list(reversed(fake_spice.furnished_order))
    assert fake_spice.ktotal("ALL") == 0
    assert report["audit_kind"] == "mro_ctx_t01_mola_meg128_dem_intercept_audit"
    assert report["product_id"] == dem_mod.PRODUCT_ID
    assert report["mola_dem_product"]["product_id"] == dem_mod.MOLA_PRODUCT_ID
    assert report["max_dem_radial_residual_m"] < 1e-6
    assert len(report["configurations"]) == 2

    cfg_none, cfg_lts = report["configurations"]
    assert cfg_none["aberration_correction"] == "NONE"
    assert cfg_none["fixed_ellipsoid_trgepc_approximation"] is False
    assert cfg_none["center"]["elevation_vs_ellipsoid_m"] < -500.0
    assert cfg_none["center"]["ellipsoid_to_dem_shift_m"] > 50.0
    assert 0.5 < cfg_none["dem_vs_ode_iou"] <= 1.0
    assert len(cfg_none["corners"]) == 4
    assert "center_illumination_none" in cfg_none
    assert cfg_none["center_illumination_none"]["local_mola_slope_deg"] > 0.5

    assert cfg_lts["aberration_correction"] == "LT+S"
    assert cfg_lts["fixed_ellipsoid_trgepc_approximation"] is True
    assert "center_illumination_none" not in cfg_lts

    # LT+S-only run sets dem_local_slope_illumination_audited = False
    lts_report = audit_ctx_mola_dem_intercept(
        spice_root=spice_root,
        ode_root=tmp_path,
        mola_root=mola_root,
        configs=(("modeled_center", "LT+S"),),
        spice_api=_FakeSpice(),
        dem_grid=dem_grid,
    )
    assert lts_report["dem_local_slope_illumination_audited"] is False

    # Owned grid lifecycle: from_meg128_img -> close() called in finally
    owned_grid = _make_synthetic_dem_grid()
    monkeypatch.setattr(
        MolaMeg128RadiusGrid, "from_meg128_img", classmethod(lambda cls, p: owned_grid)
    )
    audit_ctx_mola_dem_intercept(
        spice_root=spice_root,
        ode_root=tmp_path,
        mola_root=mola_root,
        configs=(("modeled_center", "NONE"),),
        spice_api=_FakeSpice(),
    )
    assert owned_grid._closed is True

    # True software/numerical flags
    assert report["mar063_local_fingerprint_verified"] is True
    assert report["pck_local_fingerprint_verified"] is True
    assert report["archived_ode_footprint_fingerprints_verified"] is True
    assert report["mola_meg128_local_fingerprints_verified"] is True
    assert report["mola_meg128_radius_grid_loaded"] is True
    assert report["mars_triaxial_radii_loaded"] is True
    assert report["mars_body_center_499_resolved"] is True
    assert report["triaxial_ellipsoid_intersection_completed"] is True
    assert report["dem_terrain_intersection_completed"] is True
    assert report["dem_vs_ellipsoid_parallax_quantified"] is True
    assert report["dem_local_slope_illumination_audited"] is True

    # False scientific/alignment/checksum/parity/ephemeris/ISIS/approval flags
    assert report["ctx_mola_alignment_verified"] is False
    assert report["independent_nasa_mola_checksum_verified"] is False
    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_illumination_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["de421_planetary_ephemeris_compared"] is False
    assert report["independent_nasa_spk_checksum_verified"] is False
    assert report["independent_nasa_pck_checksum_verified"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False


def test_intersector_defensive_validation_and_runner_errors(tmp_path, monkeypatch):
    fake_spice = _FakeSpice()
    dem_grid = _make_synthetic_dem_grid()
    archived = _baseline_archived_footprint(fake_spice, dem_grid)

    with pytest.raises(CTXMolaDemInterceptAuditError, match="MolaMeg128RadiusGrid"):
        CTXMolaDemIntersector(
            spice_api=fake_spice, dem_grid="bad", archived_footprint=archived  # type: ignore[arg-type]
        )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Invalid archived footprint"):
        CTXMolaDemIntersector(
            spice_api=fake_spice, dem_grid=dem_grid, archived_footprint="bad"  # type: ignore[arg-type]
        )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Missing archived footprint"):
        CTXMolaDemIntersector(
            spice_api=fake_spice, dem_grid=dem_grid, archived_footprint={"em_angle_deg": 8.0}
        )

    class _NoSpkpos(_FakeSpice):
        spkpos = None  # type: ignore[assignment]

    with pytest.raises(CTXMolaDemInterceptAuditError, match="spkpos"):
        CTXMolaDemIntersector(
            spice_api=_NoSpkpos(), dem_grid=dem_grid, archived_footprint=archived
        )

    auditor = CTXMolaDemIntersector(
        spice_api=fake_spice, dem_grid=dem_grid, archived_footprint=archived
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="non-empty sequence"):
        auditor.summarize(configs=())
    with pytest.raises(CTXMolaDemInterceptAuditError):
        auditor.summarize(configs=(("bad_conv", "NONE"),))
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Unsupported aberration"):
        auditor.summarize(configs=(("modeled_center", "XLT"),))
    with pytest.raises(CTXMolaDemInterceptAuditError):
        CTXMolaDemIntersector(
            spice_api=_FakeSpice(bad_radii=True),
            dem_grid=dem_grid,
            archived_footprint=archived,
        ).summarize(configs=(("modeled_center", "NONE"),))

    intersector = auditor._build_intersector("modeled_center")
    with pytest.raises(CTXMolaDemInterceptAuditError):
        auditor._evaluate_point(intersector, 7168, 2499, "NONE", MARS_RADII_KM)

    bowtie = Polygon([(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0)])
    with monkeypatch.context() as mp:
        mp.setattr(dem_mod, "Polygon", lambda _ring: bowtie)
        with pytest.raises(
            CTXMolaDemInterceptAuditError, match="Invalid footprint polygon"
        ):
            auditor.summarize(configs=(("modeled_center", "NONE"),))

    monkeypatch.setattr(dem_mod, "MAX_PARALLAX_SHIFT_SANITY_M", 1.0)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Parallax shift exceeds"):
        auditor.summarize(configs=(("modeled_center", "NONE"),))
    monkeypatch.setattr(dem_mod, "MAX_PARALLAX_SHIFT_SANITY_M", 5000.0)

    # Runner guards
    spice_root, mola_root = _setup_fake_files(tmp_path, monkeypatch, archived)

    for bad_spice in (
        _FakeSpice(extra_all=1),
        _FakeSpice(ck_count=2),
        _FakeSpice(spk_count=1),
        _FakeSpice(text_count=4),
    ):
        with pytest.raises(
            CTXMolaDemInterceptAuditError, match="Unexpected furnished kernel inventory"
        ):
            audit_ctx_mola_dem_intercept(
                spice_root=spice_root,
                ode_root=tmp_path,
                mola_root=mola_root,
                spice_api=bad_spice,
                dem_grid=dem_grid,
            )

    with pytest.raises(CTXMolaDemInterceptAuditError, match="Unexpected frame identifier"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(bad_frame="IAU_MARS"),
            dem_grid=dem_grid,
        )

    with pytest.raises(CTXMolaDemInterceptAuditError, match="SPICE kernel pool not restored"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(leak_on_unload=True),
            dem_grid=dem_grid,
        )

    # Exception during summarize still unloads kernels and closes owned grid
    failing_spice = _FakeSpice(fail_spkpos_sun=True)
    owned_grid = _make_synthetic_dem_grid()
    monkeypatch.setattr(
        MolaMeg128RadiusGrid, "from_meg128_img", classmethod(lambda cls, p: owned_grid)
    )
    with pytest.raises(RuntimeError, match="simulated SUN spkpos failure"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            configs=(("modeled_center", "NONE"),),
            spice_api=failing_spice,
        )
    assert failing_spice.unloaded == list(reversed(failing_spice.furnished_order))
    assert owned_grid._closed is True

    # MOLA file verification failure
    def fail_on_mola(path, size, sha):
        if Path(path).name == dem_mod.MOLA_IMG_NAME:
            raise ValueError("bad mola sha")

    monkeypatch.setattr(t01_audit, "verify_kernel", fail_on_mola)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="bad mola sha"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=dem_grid,
        )

    # SPICE kernel verification failure
    def fail_on_kernel(path, size, sha):
        if Path(path).name == dem_mod.MAR_SPK_NAME:
            raise ValueError("bad spk sha")

    monkeypatch.setattr(t01_audit, "verify_kernel", fail_on_kernel)
    with pytest.raises(CTXMolaDemInterceptAuditError, match="bad spk sha"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=dem_grid,
        )

    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)

    # Symlink rejection on MOLA file and SPICE kernel
    monkeypatch.setattr(
        Path, "is_symlink", lambda self: self.name == dem_mod.MOLA_IMG_NAME
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Symbolic-link MOLA"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=dem_grid,
        )

    monkeypatch.setattr(
        Path, "is_symlink", lambda self: self.name == dem_mod.MAR_SPK_NAME
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="Symbolic-link kernel"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=dem_grid,
        )
    monkeypatch.setattr(Path, "is_symlink", lambda self: False)

    monkeypatch.setattr(
        dem_mod,
        "_load_archived_footprint",
        lambda ode_root: (_ for _ in ()).throw(
            CTXFootprintComparisonAuditError("broken ode archive")
        ),
    )
    with pytest.raises(CTXMolaDemInterceptAuditError, match="broken ode archive"):
        audit_ctx_mola_dem_intercept(
            spice_root=spice_root,
            ode_root=tmp_path,
            mola_root=mola_root,
            spice_api=_FakeSpice(),
            dem_grid=dem_grid,
        )