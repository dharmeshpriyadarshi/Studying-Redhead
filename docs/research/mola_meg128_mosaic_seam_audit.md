# Multi-Tile MOLA MEG128 Mosaic & Seam-Continuity Audit

**Module:** `src/pipeline/mola_meg128_mosaic.py`
**Regression Suite:** `tests/test_mola_meg128_mosaic.py` (100% offline synthetic)
**Read-Only API Endpoint:** `GET /api/v1/audits/mola_mosaic_seam`
**Staged Tiles Audited:** `megr44n000hb.img` (`0-44 deg N`, `0-90 deg E`), `megr44n090hb.img` (`0-44 deg N`, `90-180 deg E`), and `megr88n090hb.img` (`44-88 deg N`, `90-180 deg E`)

---

## 1. Objective

Remove the single-tile MOLA MEG128 boundary restriction in the SPICE/DEM raycasting pipeline by building a verified multi-tile planetary-radius mosaic (`MolaMeg128Mosaic`) capable of seamless cross-tile bilinear interpolation across:

- East-west longitude tile boundaries (`90 deg E`, `180 deg E`, `270 deg E`),
- Prime-meridian wraparound (`0 deg E / 360 deg E` and negative east-longitude inputs),
- North-south latitude tile boundaries (`+44 deg N`, `0 deg` equator, `-44 deg S`), and
- 4-tile corner intersections, while failing closed (`MolaMeg128MosaicError`) if any bilinear corner crosses into an unloaded tile or polar bound (`|lat| >= 88 deg`).

---

## 2. Canonical Global Non-Polar MEG128 Tile Grid

MOLA MEG128 divides `-88 deg` to `+88 deg` latitude into `4` bands (`44 deg` = `5,632` rows each) and `0-360 deg E` into `4` quadrants (`90 deg` = `11,520` columns each) at exact `128.0 px/deg` pixel-center spacing (`OFFSET = 3396000 m`, `SCALING_FACTOR = 1`, big-endian `int16`). Mapping any `(lat, lon)` directly into global continuous indices `r = (88.0 - lat) * 128.0 - 0.5` and `c = (lon % 360.0) * 128.0 - 0.5` allows all four bilinear corners `(r0, c0)`, `(r0, c1)`, `(r1, c0)`, `(r1, c1)` (with `c` modulo `46,080`) to resolve across adjacent tiles with zero duplicated overlap pixels and zero gap.

---

## 3. Authentic Local `90.0 deg E` Seam Continuity Results

Running `write_mola_mosaic_seam_audit()` against the two SHA-256-verified NASA MOLA MEG128 tiles staged locally (`megr44n000hb.img` and `megr44n090hb.img`) produced `artifacts/mola_meg128/mola_mosaic_seam_audit.json` (`1,504` bytes):

| Transition (`5,632` rows, `0-44 deg N`) | Mean `|dh|` | Median | p95 | p99 | Max | Neighbor Corr |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Interior West (`W:11518 -> W:11519`) | `4.6989 m` | `2.0 m` | `18.0 m` | `53.0 m` | `116.0 m` | `0.9999938` |
| **Cross-Seam `90 deg E` (`W:11519 -> E:0`)** | **`4.7589 m`** | **`2.0 m`** | **`18.0 m`** | **`56.0 m`** | **`145.0 m`** | **`0.9999934`** |
| Interior East (`E:0 -> E:1`) | `4.8350 m` | `2.0 m` | `18.0 m` | `59.0 m` | `160.0 m` | `0.9999929` |

### Quantitative Verification Checks

1. **Seam consistency ratio:** `cross_seam_mean / max(interior_a_mean, interior_b_mean) = 0.9843` (`<= 1.25` threshold), confirming no artificial vertical step across the `90.0 deg E` tile boundary.
2. **Bilinear midpoint linearity:** Maximum deviation across `25` test points straddling `90.0 deg E` (`±1e-5 deg`) is **`4.547e-10 m` (`0.45 nm`)**.
3. **Exact parity with single-tile lookup:** Maximum difference between `MolaMeg128Mosaic.radius_km()` and the prior single-tile lookup across interior test coordinates on both `megr44n000hb.img` and `megr44n090hb.img` is **`0.000e+00 m`**.
4. **Pipeline integration:** `src/pipeline/mro_spice_ctx_multiscene_alignment_audit.py` now loads canonical MOLA MEG128 tiles through `MolaMeg128Mosaic.from_directory()`, allowing multi-tile ray-to-DEM intersections without tile-edge failures whenever adjacent tiles are staged locally.

---


### Authentic `44.0 deg N` Latitude Seam Results (`megr88n090hb.img` <-> `megr44n090hb.img`)

Staging `megr88n090hb.img` (`129,761,280` B, SHA-256 `054b827a...`) unlocked our first authentic NASA **north-south latitude seam** check across `11,520` columns (`90-180 deg E`):

- **Interior North mean step:** `4.8187 m`
- **Cross-Seam `44.0 deg N` mean step:** **`4.7365 m`** (ratio **`0.9829`**, neighbor correlation **`0.999781`**, bilinear midpoint linearity **`4.547e-10 m`**)
- **Interior South mean step:** `4.6040 m`
---

## 4. Explicit Scientific Restraint & Remaining Scope

- **Staged coverage:** `3` of the `16` canonical non-polar MEG128 tiles (`megr44n000hb.img`, `megr44n090hb.img`, and `megr88n090hb.img`, sharing `1` longitude seam at `90.0 deg E` and `1` latitude seam at `44.0 deg N`) have been empirically audited on authentic NASA rasters. Latitude seams (`0 deg` equator, `±44 deg`), prime-meridian wrap (`0/360 deg E`), and polar stereographic MOLA products (`|lat| >= 88 deg`) are verified on deterministic offline synthetic tiles only.
- **Certification flags locked:** `global_mola_mosaic_certified = false` and `scientific_processing_approved = false`.
