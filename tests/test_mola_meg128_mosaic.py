"""Offline deterministic tests for multi-tile MOLA MEG128 mosaic and seam stitching."""

import hashlib
import json
import math

import numpy as np
import pytest

from src.pipeline import mola_meg128_mosaic as mod


def _make_linear_tile(
    spec: mod.CanonicalMeg128Tile,
    *,
    lines: int,
    samples: int,
    ppd: float,
    slope_lat_m_per_deg: float = 10.0,
    slope_lon_m_per_deg: float = 5.0,
    base_m: float = -1000.0,
    periodic_lon: bool = False,
) -> np.ndarray:
    """Create a synthetic tile matching exact MEG128 pixel-center coordinates."""
    r = np.arange(lines, dtype=np.float64)[:, None]
    c = np.arange(samples, dtype=np.float64)[None, :]
    lats = spec.north_lat_deg - (r + 0.5) / ppd
    lons = spec.west_lon_deg + (c + 0.5) / ppd
    if periodic_lon:
        dn = (
            base_m
            + slope_lat_m_per_deg * lats
            + 500.0 * np.cos(np.radians(lons))
            + 300.0 * np.sin(np.radians(lons))
        )
        return dn
    return base_m + slope_lat_m_per_deg * lats + slope_lon_m_per_deg * lons


def test_cross_tile_bilinear_ew_ns_and_four_tile_corner():
    """Exact bilinear closure across E-W (90E), N-S (0N equator), and 4-tile corner."""
    ppd = 2.0
    t_lines = int(round(44.0 * ppd))     # 88
    t_samples = int(round(90.0 * ppd))   # 180

    tile_names = (
        "megr44n000hb.img",  # 0..44N,   0..90E
        "megr44n090hb.img",  # 0..44N,  90..180E
        "megr00n000hb.img",  # -44..0N,  0..90E
        "megr00n090hb.img",  # -44..0N, 90..180E
    )
    tiles = {
        name: _make_linear_tile(
            mod.CANONICAL_MEG128_TILES[name],
            lines=t_lines,
            samples=t_samples,
            ppd=ppd,
        )
        for name in tile_names
    }

    with mod.MolaMeg128Mosaic.from_arrays(
        tiles, tile_lines=t_lines, tile_samples=t_samples, ppd=ppd
    ) as mos:
        assert mos.loaded_tile_names == sorted(tile_names)

        # Query directly on the 90E seam, the 0N equator seam, and the (0N, 90E) 4-tile corner
        q_lats = np.array([20.0, 20.0, 0.0, 0.0, 0.1, -0.1, 0.0])
        q_lons = np.array([90.0, 89.9, 45.0, 90.0, 89.95, 90.05, 90.0])
        got_km = mos.radius_km(q_lats, q_lons)
        expected_km = (mod.MOLA_RADIUS_OFFSET_M - 1000.0 + 10.0 * q_lats + 5.0 * q_lons) / 1000.0
        assert np.allclose(got_km, expected_km, rtol=0.0, atol=1e-12)

        # Seam audit should pass for both E-W (90E) and N-S (0N) seams
        ew_report = mos.audit_seam_continuity("megr44n000hb.img", "megr44n090hb.img")
        ns_report = mos.audit_seam_continuity("megr44n000hb.img", "megr00n000hb.img")
        assert ew_report["seam_type"] == "longitude_seam"
        assert ew_report["seam_coordinate_deg"] == 90.0
        assert ew_report["seam_statistically_consistent_with_interior"] is True
        assert ns_report["seam_type"] == "latitude_seam"
        assert ns_report["seam_coordinate_deg"] == 0.0
        assert ns_report["seam_statistically_consistent_with_interior"] is True

        full_audit = mod.audit_mola_mosaic_seams(mosaic=mos)
        assert full_audit["tile_count"] == 4
        assert full_audit["adjacent_seams_audited"] == 4
        assert full_audit["all_audited_seams_consistent"] is True
        assert full_audit["cross_tile_bilinear_interpolation_verified"] is True
        assert full_audit["global_mola_mosaic_certified"] is False
        assert full_audit["scientific_processing_approved"] is False


def test_prime_meridian_0e_360e_wraparound_and_negative_lons():
    """Seamless bilinear stitching across 270..360E -> 0..90E prime meridian."""
    ppd = 2.0
    t_lines = int(round(44.0 * ppd))
    t_samples = int(round(90.0 * ppd))

    names = ("megr44n270hb.img", "megr44n000hb.img")
    tiles = {
        name: _make_linear_tile(
            mod.CANONICAL_MEG128_TILES[name],
            lines=t_lines,
            samples=t_samples,
            ppd=ppd,
            periodic_lon=True,
        )
        for name in names
    }
    with mod.MolaMeg128Mosaic.from_arrays(
        tiles, tile_lines=t_lines, tile_samples=t_samples, ppd=ppd
    ) as mos:
        # 0.0 deg E, 360.0 deg E, and -0.001 deg E must match cleanly across the wrap seam
        r_zero = float(mos.radius_km(22.0, 0.0))
        r_360 = float(mos.radius_km(22.0, 360.0))
        r_neg = float(mos.radius_km(22.0, -0.1))
        r_pos_wrap = float(mos.radius_km(22.0, 359.9))
        assert math.isclose(r_zero, r_360, rel_tol=0.0, abs_tol=1e-12)
        assert math.isclose(r_neg, r_pos_wrap, rel_tol=0.0, abs_tol=1e-12)

        # Seam audit across prime meridian (270 -> 000)
        pm = mos.audit_seam_continuity("megr44n270hb.img", "megr44n000hb.img")
        assert pm["seam_type"] == "longitude_seam"
        assert pm["seam_coordinate_deg"] == 0.0
        assert pm["seam_statistically_consistent_with_interior"] is True


def test_constant_surface_seam_audit_and_fail_closed_guards():
    """Verify constant-surface std==0 branch and all fail-closed error guards."""
    ppd = 2.0
    t_lines, t_samples = 88, 180
    flat_w = np.full((t_lines, t_samples), -500, dtype=">i2")
    flat_e = np.full((t_lines, t_samples), -500, dtype=">i2")

    mos = mod.MolaMeg128Mosaic.from_arrays(
        {"megr44n000hb.img": flat_w, "megr44n090hb.img": flat_e},
        tile_lines=t_lines,
        tile_samples=t_samples,
        ppd=ppd,
    )
    rep = mos.audit_seam_continuity("megr44n000hb.img", "megr44n090hb.img")
    assert rep["cross_seam_step"]["neighbor_corr"] == 1.0
    assert rep["seam_statistically_consistent_with_interior"] is True

    # Query crossing into unloaded tile (south of 0N or east of 180E) fails closed
    with pytest.raises(mod.MolaMeg128MosaicError, match="unloaded MOLA MEG128 tile"):
        mos.radius_km(np.array([-0.05]), np.array([45.0]))
    with pytest.raises(mod.MolaMeg128MosaicError, match="unloaded MOLA MEG128 tile"):
        mos.radius_km(np.array([20.0]), np.array([180.05]))

    # Out-of-bounds polar latitude & non-finite coordinates
    with pytest.raises(mod.MolaMeg128MosaicError, match="non-polar"):
        mos.radius_km(np.array([88.1]), np.array([45.0]))
    with pytest.raises(mod.MolaMeg128MosaicError, match="non-polar"):
        mos.radius_km(np.array([-88.1]), np.array([45.0]))
    with pytest.raises(mod.MolaMeg128MosaicError, match="Non-finite"):
        mos.radius_km(np.array([float("nan")]), np.array([45.0]))

    # Invalid seam audit arguments
    with pytest.raises(mod.MolaMeg128MosaicError, match="Unknown tile name"):
        mos.audit_seam_continuity("bad.img", "megr44n000hb.img")
    with pytest.raises(mod.MolaMeg128MosaicError, match="Both tiles must be loaded"):
        mos.audit_seam_continuity("megr44n000hb.img", "megr00n000hb.img")
    with pytest.raises(mod.MolaMeg128MosaicError, match="not directly adjacent"):
        mos.audit_seam_continuity("megr44n090hb.img", "megr44n000hb.img")

    # Closed mosaic raises cleanly
    mos.close()
    mos.close()  # idempotent
    with pytest.raises(mod.MolaMeg128MosaicError, match="closed"):
        mos.radius_km(20.0, 45.0)

    # Constructor & factory validation guards
    with pytest.raises(mod.MolaMeg128MosaicError, match="At least one"):
        mod.MolaMeg128Mosaic({})
    with pytest.raises(mod.MolaMeg128MosaicError, match="outside grid"):
        mod.MolaMeg128Mosaic({(9, 0): flat_w}, tile_lines=t_lines, tile_samples=t_samples, ppd=ppd)
    with pytest.raises(mod.MolaMeg128MosaicError, match="shape"):
        mod.MolaMeg128Mosaic({(1, 0): np.zeros((4, 4))}, tile_lines=t_lines, tile_samples=t_samples, ppd=ppd)
    with pytest.raises(mod.MolaMeg128MosaicError, match="must not be empty"):
        mod.MolaMeg128Mosaic.from_arrays({})
    with pytest.raises(mod.MolaMeg128MosaicError, match="Unknown canonical"):
        mod.MolaMeg128Mosaic.from_arrays({"not_a_tile.img": flat_w})


def test_from_directory_verification_error_cleanup_and_writer(tmp_path, monkeypatch):
    """Exercise from_directory auto-discovery, digest/size validation, writer, and main."""
    with pytest.raises(mod.MolaMeg128MosaicError, match="does not exist"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path / "missing_dir")
    with pytest.raises(mod.MolaMeg128MosaicError, match="No canonical"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path)
    with pytest.raises(mod.MolaMeg128MosaicError, match="must not be empty"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path, tile_filenames=[])
    with pytest.raises(mod.MolaMeg128MosaicError, match="Unknown canonical"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path, tile_filenames=["bogus.img"])
    with pytest.raises(mod.MolaMeg128MosaicError, match="Missing MOLA"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path, tile_filenames=["megr44n000hb.img"])

    # Patch canonical registry temporarily with tiny 44x90 (1 px/deg) synthetic tiles on disk
    arr_w = np.full((44, 90), 100, dtype=">i2")
    arr_e = np.full((44, 90), 100, dtype=">i2")
    p_w = tmp_path / "megr44n000hb.img"
    p_e = tmp_path / "megr44n090hb.img"
    p_w.write_bytes(arr_w.tobytes())
    p_e.write_bytes(arr_e.tobytes())
    sha_w = hashlib.sha256(arr_w.tobytes()).hexdigest()
    sha_e = hashlib.sha256(arr_e.tobytes()).hexdigest()

    tiny_tiles = {
        "megr44n000hb.img": mod.CanonicalMeg128Tile(
            "megr44n000hb.img", 1, 0, 44.0, 0.0, 0.0, 90.0,
            expected_bytes=arr_w.nbytes, expected_sha256=sha_w, lines=44, samples=90, ppd=1.0,
        ),
        "megr44n090hb.img": mod.CanonicalMeg128Tile(
            "megr44n090hb.img", 1, 1, 44.0, 0.0, 90.0, 180.0,
            expected_bytes=arr_e.nbytes, expected_sha256=sha_e, lines=44, samples=90, ppd=1.0,
        ),
    }
    monkeypatch.setattr(mod, "CANONICAL_MEG128_TILES", tiny_tiles)
    monkeypatch.setattr(mod, "TILE_BY_CELL", {(t.lat_band_idx, t.lon_quad_idx): t for t in tiny_tiles.values()})

    # Size mismatch triggers cleanup of first opened memmap
    p_e.write_bytes(b"\x00\x01")
    with pytest.raises(mod.MolaMeg128MosaicError, match="Unexpected size"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path)

    # SHA-256 mismatch triggers cleanup
    p_e.write_bytes(np.full((44, 90), 200, dtype=">i2").tobytes())
    with pytest.raises(mod.MolaMeg128MosaicError, match="SHA-256 mismatch"):
        mod.MolaMeg128Mosaic.from_directory(tmp_path, verify_digests=True)

    # Valid tiles -> full audit + writer + main
    p_e.write_bytes(arr_e.tobytes())
    out_json = tmp_path / "nested" / "mola_mosaic_seam_audit.json"
    written = mod.write_mola_mosaic_seam_audit(output_path=out_json, mola_root=tmp_path)
    assert written == out_json
    loaded = json.loads(out_json.read_text(encoding="utf-8"))
    assert loaded["tile_count"] == 2
    assert loaded["adjacent_seams_audited"] == 1
    assert loaded["all_audited_seams_consistent"] is True
    assert loaded["scientific_processing_approved"] is False

    monkeypatch.setattr(mod, "audit_mola_mosaic_seams", lambda: loaded)
    mod.main()