# Studying Redhead

**Auditable Martian SPICE/DEM Alignment, Radiometric Calibration, and Research Workbench**
*(Foundational Data Engineering & Verification Layer for Planetary Anomaly Detection)*

> **Scientific Status Notice:** This repository enforces strict scientific restraint.
> No planetary dataset in this workspace is currently certified for automated machine-learning inference (`planetary_data_scientifically_certified = false`, `scientific_processing_approved = false`, `ctx_mola_alignment_verified = false`). All ML/VAE training and 3D anomaly inference remain intentionally blocked until native-scale pixel registration, broader radiometric validation, and external USGS ISIS parity checks pass.

---

## 1. Overview

**Studying Redhead** is a reproducible planetary data engineering and verification platform targeting NASA Planetary Data System (PDS) datasets for Mars -- specifically **Mars Reconnaissance Orbiter (MRO) Context Camera (CTX)** imagery (`~5.6-11.3 m/px`) and **Mars Global Surveyor (MGS) MOLA MEG128** planetary-radius topography (`128 px/deg`, `~463 m/px`).

Rather than jumping directly to black-box deep learning on unverified planetary rasters, the project treats **geometric provenance, radiometric integrity, and explicit failure modes** as first-class engineering gates:

1. **Reconstruct camera-to-ground geometry from first principles** using an 8-kernel NAIF SPICE chain (`MRO_CTX -> J2000 -> IAU_MARS`), zero-spline per-block-line `spkpos + pxform` evaluation (`<= 1.64 nm` closure vs. `spice.sincpt`), and direct vectorized 3D ray intersection against a seam-stitched multi-tile MOLA MEG128 planetary-radius mosaic (`MolaMeg128Mosaic`).
2. **Apply documented PDS3 radiometric calibration** (`ctxcal.txt`: `ctxdec.txt` SQROOT decompanding, mode-aware dark subtraction excluding hot column 14 and detecting zero-filled dark references, and `(SAMPLE_FIRST_PIXEL - 16)`-aligned / `SPATIAL_SUMMING`-averaged `ctxflat.txt` flat-field division).
3. **Measure alignment honestly across multiple scenes, tiles, and modes** with masked shift-correlation surfaces, sub-pixel peak estimation, and orientation sanity checks -- exposing every metric, preview raster, and locked approval flag through a **read-only FastAPI service** and an interactive **3-route Alignment Workbench**.
4. **Prevent data leakage and uncertified inference** via deterministic spatial-block splitting (`src/pipeline/spatial_split.py`), fail-closed API approval guards, and an offline CI test suite (`838` tests, `93.44%` branch-aware coverage).

---

## 2. Current Position & Confidence Ledger

The table below reflects the repository's verified state across **4 `MROX_0005` observations**, **2 seam-stitched MOLA MEG128 tiles** (`megr44n000hb.img`, `megr44n090hb.img`), and **3 CTX readout modes** (full `5056` `sum=1`, truncated `4096` `sum=1`, and windowed `1280` `sum=2` / `sfp=1248`):

| Layer / Check | Status | Confidence & Evidence Boundary |
| --- | :---: | --- |
| **Offline pipeline, API & spatial-split CI** | Verified | `838` passing offline tests; `93.44%` branch-aware coverage; GitHub Actions quality workflow (`research-quality.yml`). |
| **PDS3 EDR integrity & mode-aware `ctxcal.txt`** | Verified | All 4 staged EDRs pass byte-size, SHA-256, and embedded PDS3 `uint32` `CHECKSUM` checks; `ctxflat.txt` flattens `~25%` vignetting across `sum=1` and `sum=2` modes; zero-filled dark columns on `T01_000880` detected explicitly. |
| **MROX_0005 catalog parity (`43/43` rows)** | Verified | All 43 `MROX_0005/index/index.tab` rows audited within published rounding (including `SPATIAL_SUMMING=2` line-period scaling). |
| **Zero-spline SPICE + MOLA DEM raycasting** | Verified (numerical) | Per-block-line `spkpos + pxform` closes to `<= 1.64 nm` against `spice.sincpt` across all 18 interior check points; vectorized DEM bisection closes to `<= 3.3e-8 m`. |
| **Multi-tile MOLA MEG128 mosaic & `90 deg E` seam** | Verified (`90E` local + synthetic) | `MolaMeg128Mosaic` stitches canonical `4x4` non-polar tiles with `0.000 m` parity vs. single-tile lookup; authentic `90 deg E` seam (`5,632` rows) matches interior steps (`0.9843` mean ratio, `0.45 nm` bilinear midpoint linearity). |
| **Multi-scene / multi-tile sub-MOLA alignment** | Observed (4/4 scenes) | All 4 scenes lock to **`(0, 0)`** on local-contrast high-pass and gradient metrics (`39.6-95.3 m` grad sub-px on `463 m/px` MOLA grid); all 3 high-relief scenes lock to `(0, 0)` on full Lambertian and beat smooth-ellipsoid projection. |
| **Tile-straddling & southern/polar MOLA tiles** | Open | Mosaic engine supports arbitrary non-polar seams, but real tile-straddling CTX strips and southern/polar MOLA tiles are not yet staged locally. |
| **Pixel-level CTX-to-MOLA alignment (`ctx_mola_alignment_verified`)** | Locked (`false`) | MOLA MEG128 (`~463 m/px`) is `~41-82x` coarser than native CTX (`~5.6-11.3 m/px`); native-scale registration is not yet established. |
| **External USGS ISIS parity (`isis_execution_verified`)** | Locked (`false`) | Independent `campt` / `ctxcal` / `cam2map` cross-check not yet executed. |
| **Scientific processing & ML approval (`scientific_processing_approved`)** | Locked (`false`) | Read-only API enforces `503` if any audit claims `true`; VAE training and anomaly inference remain disabled. |

---

## 3. Key Quantitative Findings (4-Scene Multi-Tile / Multi-Mode Audit)

Authentic local execution of `src/pipeline/mro_spice_ctx_multiscene_alignment_audit.py` across 4 verified `MROX_0005` observations, 8 SPICE kernels, and 2 MOLA MEG128 tiles established:

| Scene (`MROX_0005`) | MOLA Tile & Relief | Mode (`L x S`, `sum`, `sfp`) | `sincpt` Max Err | Cal. Lambert `(dy, dx)` | Cal. High-Pass `(dy, dx)` | Cal. Gradient `(dy, dx)` |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| **`T01_000883`** *(Nili Fossae, `8.32 deg` Em)* | `megr44n000hb` (`1.59 km`) | `7168x5056`, `sum=1`, `sfp=0` | `0.21 nm` | **`+0.2995` `(0,0)`** (`93.7 m`) | **`+0.2263` `(0,0)`** (`113.5 m`) | **`+0.3183` `(0,0)`** (`39.6 m`) |
| **`T01_000885`** *(Henry Crater rim, `15.95 deg` Em)* | `megr44n000hb` (`3.14 km`) | `21504x5056`, `sum=1`, `sfp=0` | `0.41 nm` | **`+0.6995` `(0,0)`** (`155.0 m`) | **`+0.5826` `(0,0)`** (`75.9 m`) | **`+0.5028` `(0,0)`** (`70.5 m`) |
| **`T01_000867_2005`** *(Elysium plains, `0.60 deg` Em)* | `megr44n090hb` (`0.12 km`, flat) | `5120x4096`, `sum=1`, `sfp=0` | `0.42 nm` | `-0.1806` *(albedo-dominated)* | **`+0.2116` `(0,0)`** (`170.2 m`) | **`+0.2088` `(0,0)`** (`40.2 m`) |
| **`T01_000880`** *(N. Cerberus, `763 km`, `0.09 deg` Em)* | `megr44n090hb` (`5.62 km`) | `63488x1280`, `sum=2`, `sfp=1248` | `1.64 nm` | **`+0.4614` `(0,0)`** (`111.3 m`) | **`+0.5579` `(0,0)`** (`98.3 m`) | **`+0.6181` `(0,0)`** (`95.3 m`) |

1. **Multi-kilometer unwarped drift collapsed to `(0, 0)`:** On `T01_000883` and `T01_000885`, unwarped bounding-box baselines drift `~3.7-4.3 km`; zero-spline SPICE/DEM + `ctxcal.txt` collapses every high-relief scene to `(0, 0)` across Lambertian, high-pass, and gradient metrics.
2. **Flat-fielding & 3D DEM parallax are physically necessary:** Without `ctxflat.txt`, lens vignetting biases `T01_000885` by `4.73 km` (`(-6, -8)`) and halves Lambertian correlation (`+0.369` vs. `+0.700`). Replacing the smooth ellipsoid with MOLA MEG128 ray intersection improves Lambertian correlation on all 3 high-relief scenes (and boosts `T01_000885` high-pass by `+0.065`).
3. **Physical low-relief boundary documented:** On `T01_000867_2005` (`0.116 km` relief, `0.26 deg` median slope), regional surface albedo dominates broad-scale brightness (`-0.1806`), while local-contrast high-pass and gradient magnitude lock cleanly to `(0, 0)` (`40.2 m` grad sub-px).
4. **Seamless `90 deg E` MOLA tile continuity verified:** Across all `5,632` rows (`0-44 deg N`) shared by `megr44n000hb.img` and `megr44n090hb.img`, the cross-seam step (`4.7589 m` mean, `r = 0.9999934`) falls strictly between the adjacent West (`4.6989 m`) and East (`4.8350 m`) interior steps (`0.9843` ratio, `0.45 nm` bilinear midpoint linearity).

Full numerical tables, kernel manifests, and caveats are documented across the **40 reports** in [`docs/research/`](docs/research/), including [`mola_meg128_mosaic_seam_audit.md`](docs/research/mola_meg128_mosaic_seam_audit.md), [`mro_spice_ctx_multiscene_alignment_audit.md`](docs/research/mro_spice_ctx_multiscene_alignment_audit.md), [`mro_spice_ctx_warped_alignment_audit.md`](docs/research/mro_spice_ctx_warped_alignment_audit.md), [`mro_spice_ctx_mola_dem_intercept.md`](docs/research/mro_spice_ctx_mola_dem_intercept.md), [`ctx_edr_radiometric_audit.md`](docs/research/ctx_edr_radiometric_audit.md), and [`scientific_limitations.md`](docs/research/scientific_limitations.md).

---

## 4. Read-Only Research API & Interactive Workbench

The repository ships a **read-only FastAPI server** (`src/api/app.py`) and a zero-build vanilla JS/HTML/CSS inspection interface (`src/api/static/`) that never mutates planetary data, never downloads external files, and fails closed (`HTTP 503`) if any audit JSON lacks or violates `scientific_processing_approved: false`.

### Web Routes
- **`/` (`problem.html`) -- The Problem:** Editorial summary of the resolution mismatch, off-nadir geometry, and scientific motivation.
- **`/workbench` (`workbench.html`) -- CTX / MOLA Alignment Workbench:**
  - Live **4-Scene Selector** (`T01_000883` Nili Fossae, `T01_000885` Henry Crater rim, `T01_000867_2005` Elysium flat plains, `T01_000880` N. Cerberus `sum=2`) plus **`Unwarped Box` <-> `SPICE/DEM Projected`** comparison toggle.
  - Swipe, blend, flip, and side-by-side canvas modes with cursor lat/lon/radius/DN telemetry and stride-aware pixel shifts.
  - Interactive `17 x 17` shift-correlation heatmap (`dy, dx in [-8, +8]`) with pixel nudge controls.
  - Orientation sanity table, locked verification ledger (`Approve scientific alignment` disabled), and raw audit JSON inspector.
- **`/guide` (`guide.html`) -- Field Guide:** Plain-language reference for hillshades, IoU overlap, DN calibration, MOLA planetary radii, and verification guardrails.

### Read-Only JSON Endpoints
- `GET /api/v1/health` -- Service liveness check.
- `GET /api/v1/capabilities` -- Explicitly declares implemented metadata/audit modules vs. unavailable inference/certification capabilities.
- `GET /api/v1/sources` -- Deterministic planetary source catalog from `configs/planetary_sources.yaml`.
- `GET /api/v1/audits/{audit_id}` -- Serves allowlisted local audit bundles (`mola_scientific`, `ctx_discovery`, `ctx_footprint`, `ctx_pds3_label`, `ctx_observation_screen`, `ctx_cross_audit`, `ctx_mola_alignment`, `ctx_warped_alignment`, `ctx_multiscene_alignment`, `mola_mosaic_seam`) with path-containment, `1 MB` size limit, and approval-flag enforcement.

---

## 5. Repository Architecture

```text
Studying Redhead/
|-- .github/workflows/
|   +-- research-quality.yml       # Automated offline CI quality gates
|-- configs/
|   |-- config.yaml                # Active pipeline profile (earth_smoke_test)
|   +-- planetary_sources.yaml     # Curated Mars PDS source registry
|-- docs/research/                 # 40 technical audit & policy reports
|-- src/
|   |-- api/
|   |   |-- app.py                 # Read-only FastAPI metadata & static server
|   |   +-- static/                # 3-route Workbench UI (HTML/CSS/JS, no build step)
|   |-- pipeline/                  # SPICE geometry, MOLA mosaic/DEM, CTX radiometry,
|   |                              # multi-scene alignment, spatial splits, quality gates
|   |-- utils/                     # Shared utilities
|   |-- exception.py               # Structured custom exception handling
|   +-- logger.py                  # Persistent execution logging
|-- tests/                         # 838 offline unit, API, and synthetic SPICE tests
|-- requirements.txt               # Pinned runtime dependencies
|-- requirements.lock.txt          # Full locked runtime dependency manifest
|-- requirements-dev.txt           # Testing & coverage tooling
|-- pytest.ini                     # Pytest configuration
+-- [Untracked / Gitignored Local Data]
    |-- artifacts/                 # Local NASA SPICE kernels, MOLA tiles, CTX EDRs, JSON audits
    |-- data/                      # Local raw/interim/processed geospatial datasets
    |-- logs/                      # Runtime logs
    +-- venv/                      # Local Python virtual environment
```

> **Data Hygiene Policy:** Multi-megabyte NASA SPICE kernels, MOLA MEG128 rasters, CTX EDR images, and generated audit artifacts live exclusively in gitignored local storage (`artifacts/`, `data/`) and are never committed to Git. All CI tests run 100% offline using deterministic synthetic rasters and injectable SPICE stubs.

---

## 6. Technology Stack

- **Planetary Geometry & Geospatial Computing:** Python `3.11`, `spiceypy==8.4.0`, `rasterio==1.3.9`, `geopandas==0.14.3`, `numpy==1.26.4`, `scipy==1.12.0`
- **API & Interactive Workbench:** `fastapi==0.165.0`, `uvicorn==0.54.0`, vanilla HTML5 Canvas / CSS3 / ES6+ JavaScript
- **Configuration, Visualization & HTTP:** `PyYAML==6.0.1`, `matplotlib==3.11.2`, `requests==2.32.5`
- **Quality Assurance & CI:** `pytest`, `pytest-cov` (`--cov-branch --cov-fail-under=85`), GitHub Actions
- **Deferred (Gated Behind Scientific Certification):** PyTorch / Variational Autoencoders (unsupervised anomaly detection), WebGL 3D terrain rendering, Docker deployment

---

## 7. Quick Start & Quality Gates

### Environment Setup (Windows PowerShell)

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
python -m pip install -r requirements.lock.txt -r requirements-dev.txt
```

### Run Mandatory Verification & Quality Gates (100% Offline)

```powershell
python -m pip check
python -m compileall -q src tests
python -m src.pipeline.research_quality
python -m pytest tests\test_spatial_split.py -k deterministic -q
python -m pytest --cov=src --cov-branch --cov-fail-under=85 --cov-report=term-missing -q
```

### Launch the Local Research API & Workbench

```powershell
python -m uvicorn src.api.app:app --host 127.0.0.1 --port 8000
```

Then open:
- `http://127.0.0.1:8000/` -- The Problem
- `http://127.0.0.1:8000/workbench` -- CTX / MOLA Alignment Workbench
- `http://127.0.0.1:8000/guide` -- Field Guide

*(Note: The Workbench loads local gitignored audit artifacts from `artifacts/ctx_ode/` and `artifacts/mola_meg128/`. When local NASA data is staged, generate them with `python -m src.pipeline.mro_ctx_mola_alignment_diagnostic`, `python -c "from src.pipeline.mro_spice_ctx_multiscene_alignment_audit import write_multiscene_alignment_audit; write_multiscene_alignment_audit()"`, and `python -c "from src.pipeline.mola_meg128_mosaic import write_mola_mosaic_seam_audit; write_mola_mosaic_seam_audit()"`. When absent, the UI degrades cleanly to an explicit empty state.)*

---

## 8. Earth Observation Transferability

The pipeline's core data-engineering safeguards -- reproducible dependency locking, geospatial CRS policy enforcement, deterministic spatial-block train/validation/test splitting (`src/pipeline/spatial_split.py`, preventing spatial autocorrelation leakage), and strict audit contracts -- are validated continuously under the repository's `earth_smoke_test` profile and transfer directly to terrestrial remote-sensing workflows (landslide mapping, flood assessment, and surface change monitoring).

---

## 9. Roadmap

- **Phase 1 -- Geometry, Radiometry, Auditability & Workbench *(Complete)*:**
  - [x] Curated planetary source catalog, PDS3 label audits, and spatial-split safeguards
  - [x] 8-kernel MRO SPICE geometry chain (`MRO_CTX -> J2000 -> IAU_MARS`) & MOLA MEG128 3D DEM ray intersection
  - [x] `ctxcal.txt` radiometric audit & `MROX_0005` 43/43 index parity
  - [x] Zero-spline multi-scene SPICE/DEM alignment across 4 observations, 2 MOLA tiles, and 3 CTX readout modes (`4/4` local-contrast `(0, 0)`, `<= 1.64 nm` `sincpt` closure)
  - [x] Read-only FastAPI research API & 3-route Workbench with live 4-scene selector and `Unwarped Box <-> SPICE/DEM Projected` toggle
- **Phase 1.5 -- Global Tile Seams, Native-Scale Registration & External Parity *(In Progress)*:**
  - [x] Multi-tile MOLA MEG128 mosaic (`MolaMeg128Mosaic`) with cross-tile bilinear seam stitching and authentic `90 deg E` continuity audit
  - [ ] Native-scale (`~6 m/px`) cross-orbit CTX-to-CTX stereo alignment verification beyond the `463 m/px` MOLA posting limit
  - [ ] Independent USGS ISIS (`campt` / `ctxcal` / `cam2map`) reference parity audit
- **Phase 2 -- Unsupervised Planetary Anomaly Detection & 3D Visualization *(Gated)*:**
  - [ ] Certified co-registered multi-modal tile generation
  - [ ] Spatially split Variational Autoencoder (VAE) training and evaluation
  - [ ] Interactive 3D terrain & anomaly visualization
