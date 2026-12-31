"""Offline deterministic tests for the T01 CTX-to-MOLA alignment diagnostic."""

import base64
import json
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_ctx_mola_alignment_diagnostic as mod


def _synthetic_terrain(rows: int, cols: int) -> np.ndarray:
    """Asymmetric synthetic terrain patch with distinct hills and craters."""
    yy, xx = np.meshgrid(
        np.linspace(-1.0, 1.0, rows),
        np.linspace(-1.0, 1.0, cols),
        indexing="ij",
    )
    hill_a = 0.90 * np.exp(-((yy - 0.25) ** 2 / 0.08 + (xx + 0.30) ** 2 / 0.06))
    hill_b = 0.55 * np.exp(-((yy + 0.40) ** 2 / 0.05 + (xx - 0.20) ** 2 / 0.10))
    crater = -0.45 * np.exp(-((yy + 0.05) ** 2 / 0.03 + (xx - 0.35) ** 2 / 0.03))
    tilt = 0.18 * yy - 0.12 * xx
    return 3392.0 + hill_a + hill_b + crater + tilt


def _hillshade_from_patch(patch_km: np.ndarray) -> np.ndarray:
    dz_dy, dz_dx = np.gradient(patch_km)
    az = np.radians(mod.SUN_AZIMUTH_DEG)
    alt = np.radians(90.0 - mod.SUN_INCIDENCE_DEG)
    slope = np.arctan(np.hypot(dz_dx, dz_dy))
    aspect = np.arctan2(-dz_dx, dz_dy)
    return np.clip(
        np.sin(alt) * np.cos(slope)
        + np.cos(alt) * np.sin(slope) * np.cos(az - aspect),
        0.0,
        1.0,
    )


def test_block_resize_and_resample_nearest_shapes_and_values():
    # Non-divisible shape: verify exact np.array_split bin means ([4, 3, 3] x [3, 3, 2, 2])
    arr = np.arange(100, dtype=np.float64).reshape(10, 10)
    resized = mod._block_resize(arr, 3, 4)

    assert resized.shape == (3, 4)
    assert resized[0, 0] == pytest.approx(arr[0:4, 0:3].mean())
    assert resized[-1, -1] == pytest.approx(arr[7:10, 8:10].mean())

    # Exact-divisor shape: unweighted mean of bin means equals global mean identically
    even = np.arange(144, dtype=np.float64).reshape(12, 12)
    even_resized = mod._block_resize(even, 3, 4)
    assert even_resized.shape == (3, 4)
    assert even_resized.mean() == pytest.approx(even.mean())

    nearest = mod._resample_nearest(arr, 4, 5)
    assert nearest.shape == (4, 5)
    assert nearest[0, 0] == arr[0, 0]
    assert nearest[-1, -1] == arr[-1, -1]


def test_corr_2d_extremes_and_zero_variance_guard():
    a = np.array([[1.0, 2.0], [3.0, 5.0]])
    assert mod._corr_2d(a, a) == pytest.approx(1.0)
    assert mod._corr_2d(a, -a) == pytest.approx(-1.0)
    assert mod._corr_2d(np.ones((4, 4)), a) == 0.0


def test_shift_surface_recovers_known_offset_and_handles_empty_overlap():
    base = _synthetic_terrain(40, 32)
    shifted = np.zeros_like(base)
    # Place base shifted so src[ys, xs] aligns with dst[ys - dy, xs - dx] for dy=-2, dx=3
    dy_true, dx_true = -2, 3
    shifted[:-2, 3:] = base[2:, :-3]

    surf = mod._shift_surface(shifted, base, max_shift=4)
    assert len(surf["shifts"]) == 9
    assert len(surf["grid"]) == 9
    assert len(surf["grid"][0]) == 9
    assert surf["best_shift"]["dy"] == dy_true
    assert surf["best_shift"]["dx"] == dx_true
    assert surf["best_shift"]["corr"] > 0.99
    assert surf["best_shift_approx_km"]["dy_km"] == round(
        dy_true * mod.MOLA_SCALE_KM_PER_PX, 3
    )
    assert surf["best_shift_approx_km"]["dx_km"] == round(
        dx_true * mod.MOLA_SCALE_KM_PER_PX, 3
    )

    # Exercise ys1 <= ys0 / xs1 <= xs0 zero-overlap branch on a tiny grid
    tiny = np.array([[1.0, 2.0], [3.0, 4.0]])
    tiny_surf = mod._shift_surface(tiny, tiny, max_shift=3)
    assert tiny_surf["grid"][0][0] == 0.0


def test_to_u8_b64_normal_and_constant_arrays():
    grad = np.linspace(10.0, 50.0, 16).reshape(4, 4)
    raw = np.frombuffer(
        base64.b64decode(mod._to_u8_b64(grad, p_low=0.0, p_high=100.0)),
        dtype=np.uint8,
    )
    assert raw.size == 16
    assert int(raw.min()) == 0
    assert int(raw.max()) == 255

    const = np.full((3, 3), 7.5)
    raw_const = np.frombuffer(
        base64.b64decode(mod._to_u8_b64(const)),
        dtype=np.uint8,
    )
    assert raw_const.size == 9
    assert np.all(raw_const == 0)


def test_build_alignment_diagnostic_synthetic_end_to_end(monkeypatch, tmp_path):
    patch_km = _synthetic_terrain(mod.GRID_ROWS, mod.GRID_COLS)
    hillshade = _hillshade_from_patch(patch_km)

    south = mod.T01_BOUNDS_EAST_NORTH["south_lat_deg"]
    north = mod.T01_BOUNDS_EAST_NORTH["north_lat_deg"]
    west = mod.T01_BOUNDS_EAST_NORTH["west_lon_deg"]
    east = mod.T01_BOUNDS_EAST_NORTH["east_lon_deg"]

    closed_flag = {"closed": False}

    class FakeMolaGrid:
        def bbox_radius_stats_km(self, s_lat, n_lat, w_lon, e_lon):
            assert s_lat == south and n_lat == north
            assert w_lon == west and e_lon == east
            return {"window_rows": 102, "window_cols": 78}

        def radius_km(self, lat, lon):
            ri = int(
                np.clip(
                    np.rint((lat - south) / (north - south) * (mod.GRID_ROWS - 1)),
                    0,
                    mod.GRID_ROWS - 1,
                )
            )
            ci = int(
                np.clip(
                    np.rint((lon - west) / (east - west) * (mod.GRID_COLS - 1)),
                    0,
                    mod.GRID_COLS - 1,
                )
            )
            return float(patch_km[ri, ci])

        def close(self):
            closed_flag["closed"] = True

    monkeypatch.setattr(
        mod.dem_mod.MolaMeg128RadiusGrid,
        "from_meg128_img",
        classmethod(lambda cls, path: FakeMolaGrid()),
    )

    # Build a small synthetic EDR (202 lines x 5056 samples) embedding the synthetic hillshade
    n_lines = mod.GRID_ROWS * 2
    edr_arr = np.full((n_lines, mod.EDR_LINE_SAMPLES), 10, dtype=np.uint8)
    hs_u8 = np.rint(
        40.0 + 180.0 * (hillshade - hillshade.min()) / (hillshade.max() - hillshade.min())
    ).astype(np.uint8)
    active_w = mod.ACTIVE_COL_END - mod.ACTIVE_COL_START
    edr_arr[:, mod.ACTIVE_COL_START : mod.ACTIVE_COL_END] = mod._resample_nearest(
        hs_u8, n_lines, active_w
    )

    edr_file = tmp_path / "synthetic_t01.img"
    edr_arr.tofile(edr_file)
    mola_file = tmp_path / "synthetic_mola.img"
    mola_file.write_bytes(b"")

    payload = mod.build_alignment_diagnostic(mola_img=mola_file, edr_path=edr_file)

    assert closed_flag["closed"] is True
    assert payload["audit_kind"] == "mro_ctx_mola_alignment_diagnostic"
    assert payload["product_id"] == mod.PRODUCT_ID
    assert payload["ctx_mola_alignment_verified"] is False
    assert payload["scientific_processing_approved"] is False

    # Verify grid dimensions and exact 101x79 decoded layer byte lengths
    assert payload["grid_dimensions"]["rows"] == mod.GRID_ROWS
    assert payload["grid_dimensions"]["cols"] == mod.GRID_COLS
    assert payload["grid_dimensions"]["ctx_source_lines"] == n_lines
    assert payload["terrain_stats"]["bbox_window_rows"] == 102
    assert payload["terrain_stats"]["relief_km"] > 0.5

    expected_bytes = mod.GRID_ROWS * mod.GRID_COLS
    for key in (
        "ctx_brightness",
        "mola_hillshade",
        "mola_elevation",
        "ctx_edge",
        "mola_edge",
    ):
        decoded = base64.b64decode(payload["layers_u8_b64"][key])
        assert len(decoded) == expected_bytes

    # Synthetic CTX matches synthetic hillshade at (0, 0) and unrotated wins
    b_surf = payload["correlations"]["brightness_vs_hillshade"]
    assert b_surf["best_shift"]["dy"] == 0
    assert b_surf["best_shift"]["dx"] == 0
    assert b_surf["best_shift"]["corr"] > 0.99

    ori = {item["orientation"]: item for item in payload["correlations"]["orientation_checks"]}
    assert set(ori.keys()) == {"unrotated", "flip_y", "flip_x", "rot90_ccw", "rot90_cw"}
    assert ori["unrotated"]["best_corr"] > ori["flip_y"]["best_corr"]
    assert ori["unrotated"]["best_corr"] > ori["flip_x"]["best_corr"]

    ledger = {item["id"]: item["verified"] for item in payload["verification_ledger"]}
    assert ledger["ctx_mola_alignment_verified"] is False
    assert ledger["scientific_processing_approved"] is False


def test_write_alignment_diagnostic_and_main(monkeypatch, tmp_path, capsys):
    stub_payload = {
        "audit_kind": "mro_ctx_mola_alignment_diagnostic",
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }
    monkeypatch.setattr(mod, "build_alignment_diagnostic", lambda: stub_payload)

    out_file = tmp_path / "nested" / "ctx_mola_alignment_diagnostic.json"
    written = mod.write_alignment_diagnostic(output_path=out_file)

    assert written == out_file
    loaded = json.loads(out_file.read_text(encoding="utf-8"))
    assert loaded == stub_payload

    monkeypatch.setattr(mod, "DEFAULT_OUTPUT_PATH", tmp_path / "default.json")
    monkeypatch.setattr(
        mod,
        "write_alignment_diagnostic",
        lambda output_path=None: out_file,
    )
    mod.main()
    captured = capsys.readouterr().out
    assert "Wrote " in captured
    assert "bytes" in captured