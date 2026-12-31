# Studying Redhead

**Auditable Martian SPICE/DEM Alignment, Radiometric Calibration, and Research Workbench**
*(Foundational Data Engineering & Verification Layer for Planetary Anomaly Detection)*

> **Scientific Status Notice:** This repository enforces strict scientific restraint.
> No planetary dataset in this workspace is currently certified for automated machine-learning inference (`planetary_data_scientifically_certified = false`, `scientific_processing_approved = false`, `ctx_mola_alignment_verified = false`). All ML/VAE training and 3D anomaly inference remain intentionally blocked until multi-scene alignment, radiometric validation, and external USGS ISIS parity checks pass.

---

## 1. Overview

**Studying Redhead** is a reproducible planetary data engineering and verification platform targeting NASA Planetary Data System (PDS) datasets for Mars—specifically **Mars Reconnaissance Orbiter (MRO) Context Camera (CTX)** imagery (`~5.6 m/px`) and **Mars Global Surveyor (MGS) MOLA MEG128** planetary-radius topography (`128 px/deg`, `~463 m/px`).

Rather than jumping directly to black-box deep learning on unverified planetary rasters, the project treats **geometric provenance, radiometric integrity, and explicit failure modes** as first-class engineering gates:

1. **Reconstruct camera-to-ground geometry from first principles** using an 8-kernel NAIF SPICE chain (`MRO_CTX -> J2000 -> IAU_MARS`) and 3D ray intersection against the MOLA MEG128 planetary-radius DEM.
2. **Apply documented PDS3 radiometric calibration** (`ctxcal.txt`: `ctxdec.txt` SQROOT decompanding, per-line even/odd dark subtraction excluding hot column 14, and `ctxflat.txt` flat-field division) and quantify optical artifacts directly.
3. **Measure alignment honestly** with masked shift-correlation surfaces, sub-pixel peak estimation, and orientation sanity checks—exposing every metric and locked approval flag through a **read-only FastAPI service** and an interactive **3-route Alignment Workbench**.
4. **Prevent data leakage and uncertified inference** via deterministic spatial-block splitting (`src/pipeline/spatial_split.py`), fail-closed API approval guards, and an offline CI test suite (`824` tests, `92.91%` branch-aware coverage).

---

## 2. Current Position & Confidence Ledger

The table below reflects the repository's exact verification state on the primary audited scene (`T01_000883_2006_XI_20N281W` over MOLA tile `MEGR44N000HB`):

| Layer / Check | Status | Confidence & Evidence Boundary |
| --- | :---: | --- |
| **Offline pipeline, API & spatial-split CI** | Verified | `824` passing offline tests; `92.91%` branch-aware coverage; GitHub Actions quality workflow (`research-quality.yml`). |
| **PDS3 EDR integrity & `ctxcal.txt` math** | Verified | Local T01 EDR (`36,246,464` bytes, `CHECKSUM = 0x9FD7A4D6`), attached label, `ctxdec.txt`, and `ctxflat.txt` verified; `~25%` lens vignetting dome flattened within `~0.8%`. |
| **MROX_0005 catalog parity (`43/43` rows)** | Verified | All 43 `MROX_0005/index/index.tab` rows audited within published rounding (including `SPATIAL_SUMMING=2` handling). |
| **8-kernel SPICE + MOLA DEM ray intersection** | Verified (numerical) | Sub-nanometer radial closure (`< 1 nm`), `105.5-280.4 m` terrain parallax quantified, `0.9812` DEM polygon IoU vs. archived ODE `c0a`. |
| **SPICE/DEM-warped sub-MOLA-pixel alignment** | Observed (T01 only) | Collapses `~3.5-4.3 km` unwarped drift to **`(0, 0)` integer shift** (`48.5-135.8 m` sub-pixel on `463 m/px` MOLA grid); `unrotated` orientation confirmed. |
| **Multi-observation generalization** | Open | Audited on `T01_000883_2006_XI_20N281W` only; second `MROX_0005` strip test pending. |
| **Pixel-level CTX-to-MOLA alignment (`ctx_mola_alignment_verified`)** | Locked (`false`) | MOLA MEG128 (`~463 m/px`) is `~82.4x` coarser than native CTX (`~5.6 m/px`); native-scale registration is not yet established. |
| **External USGS ISIS parity (`isis_execution_verified`)** | Locked (`false`) | Independent `campt` / `ctxcal` / `cam2map` cross-check not yet executed. |
| **Scientific processing & ML approval (`scientific_processing_approved`)** | Locked (`false`) | Read-only API enforces `503` if any audit claims `true`; VAE training and anomaly inference remain disabled. |

---

## 3. Key Quantitative Findings (`T01_000883_2006_XI_20N281W`)

Authentic local execution of `src/pipeline/mro_spice_ctx_warped_alignment_audit.py` against the staged T01 EDR, 8 SPICE kernels, and MOLA MEG128 planetary-radius DEM (`101 x 79` grid, `20.0016-20.7747 deg N`, `78.20-78.80 deg E`, `~1.55 km` topographic relief) established three concrete results:

1. **SPICE/DEM Spline Fidelity:** A `13 x 9` SPICE/DEM ray-intersection lattice mapped via bicubic `RectBivariateSpline` matched 4 held-out interior SPICE/DEM ray intercepts within **`8.957 m` max error** (`2.951 m` mean, tolerance `25.0 m` — under 2% of a single MOLA pixel).
2. **Optical Vignetting Bias Isolated:** Raw/dark-subtracted T01 retains a `~25%` center-bright vignetting dome (`366.90 / 458.98 / 362.64` across left/center/right thirds), inflating uncalibrated Lambertian correlation while biasing the peak `~1.02 km` off zero. Applying `ctxflat.txt` flattens the swath to `396.74 / 397.19 / 394.04` and improves every local-contrast alignment metric.
3. **Multi-Kilometer Drift Collapse to `(0, 0)`:**

| Comparison (`101 x 79` MOLA Grid, `0.463 km/px`) | Zero-Shift Corr | Peak Corr | Integer `(dy, dx)` | Sub-Pixel Residual |
| --- | ---: | ---: | :---: | ---: |
| Unwarped bounding box vs. simple hillshade *(baseline)* | `+0.1496` | `+0.2594` | `(-7, -6)` | `~4,270 m` |
| Unwarped bounding box vs. physical `IAU_MARS` Lambertian | `+0.3310` | `+0.3885` | `(-8, +3)` | `3,956.5 m` |
| SPICE/DEM raw (unflattened) vs. Lambertian | `+0.4485` | `+0.4587` | `(-2, -1)` | `1,020.6 m` |
| SPICE/Ellipsoid `ctxcal.txt` vs. Lambertian | `+0.2858` | `+0.2963` | `(+1, +1)` | `646.0 m` |
| **SPICE/DEM `ctxcal.txt` vs. Lambertian** | **`+0.2984`** | **`+0.2984`** | **`(0, 0)`** | **`118.4 m`** |
| **SPICE/DEM `ctxcal.txt` high-pass vs. Lambertian HP** | **`+0.2202`** | **`+0.2202`** | **`(0, 0)`** | **`135.8 m`** |
| **SPICE/DEM `ctxcal.txt` grad vs. Lambertian grad** | **`+0.3120`** | **`+0.3120`** | **`(0, 0)`** | **`48.5 m`** |

Full numerical tables, kernel manifests, and caveats are documented across the **38 reports** in [`docs/research/`](docs/research/), including [`mro_spice_ctx_warped_alignment_audit.md`](docs/research/mro_spice_ctx_warped_alignment_audit.md), [`mro_spice_ctx_mola_dem_intercept.md`](docs/research/mro_spice_ctx_mola_dem_intercept.md), [`ctx_edr_radiometric_audit.md`](docs/research/ctx_edr_radiometric_audit.md), and [`scientific_limitations.md`](docs/research/scientific_limitations.md).

---

## 4. Read-Only Research API & Interactive Workbench

The repository ships a **read-only FastAPI server** (`src/api/app.py`) and a zero-build vanilla JS/HTML/CSS inspection interface (`src/api/static/`) that never mutates planetary data, never downloads external files, and fails closed (`HTTP 503`) if any audit JSON lacks or violates `scientific_processing_approved: false`.

### Web Routes
- **`/` (`problem.html`) — The Problem:** Editorial summary of the resolution mismatch (`~82.4x`), off-nadir geometry, and scientific motivation.
- **`/workbench` (`workbench.html`) — CTX / MOLA Alignment Workbench:**
  - Live **`Unwarped Box` <-> `SPICE/DEM Projected`** toggle comparing the `~4.27 km` unwarped drift against the `(0, 0)` SPICE/DEM-projected swath over physical `IAU_MARS` Lambertian shading.
  - Swipe, blend, flip, and side-by-side canvas modes with cursor lat/lon/radius/DN telemetry.
  - Interactive `17 x 17` shift-correlation heatmap (`dy, dx in [-8, +8]`) with pixel nudge controls.
  - Orientation sanity table, locked verification ledger (`Approve scientific alignment` disabled), and raw audit JSON inspector.
- **`/guide` (`guide.html`) — Field Guide:** Plain-language reference for hillshades, IoU overlap, DN calibration, MOLA planetary radii, and verification guardrails.

### Read-Only JSON Endpoints
- `GET /api/v1/health` — Service liveness check.
- `GET /api/v1/capabilities` — Explicitly declares implemented metadata/audit modules vs. unavailable inference/certification capabilities.
- `GET /api/v1/sources` — Deterministic planetary source catalog from `configs/planetary_sources.yaml`.
- `GET /api/v1/audits/{audit_id}` — Serves allowlisted local audit bundles (`mola_scientific`, `ctx_discovery`, `ctx_footprint`, `ctx_pds3_label`, `ctx_observation_screen`, `ctx_cross_audit`, `ctx_mola_alignment`, `ctx_warped_alignment`) with path-containment, `1 MB` size limit, and approval-flag enforcement.

---

## 5. Repository Architecture

```text
Studying Redhead/
|-- .github/workflows/
|   +-- research-quality.yml       # Automated offline CI quality gates
|-- configs/
|   |-- config.yaml                # Active pipeline profile (earth_smoke_test)
|   +-- planetary_sources.yaml     # Curated Mars PDS source registry
|-- docs/research/                 # 38 technical audit & policy reports
|-- src/
|   |-- api/
|   |   |-- app.py                 # Read-only FastAPI metadata & static server
|   |   +-- static/                # 3-route Workbench UI (HTML/CSS/JS, no build step)
|   |-- pipeline/                  # SPICE geometry, MOLA DEM, CTX radiometry,
|   |                              # warped alignment, spatial splits, quality gates
|   |-- utils/                     # Shared utilities
|   |-- exception.py               # Structured custom exception handling
|   +-- logger.py                  # Persistent execution logging
|-- tests/                         # 824 offline unit, API, and synthetic SPICE tests
|-- requirements.txt               # Pinned runtime dependencies
|-- requirements.lock.txt          # Full locked runtime dependency manifest
|-- requirements-dev.txt           # Testing & coverage tooling
|-- pytest.ini                     # Pytest configuration
+-- [Untracked / Gitignored Local Data]
    |-- artifacts/                 # Local NASA SPICE kernels, MOLA DEM, CTX EDR, JSON audits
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
- `http://127.0.0.1:8000/` — The Problem
- `http://127.0.0.1:8000/workbench` — CTX / MOLA Alignment Workbench
- `http://127.0.0.1:8000/guide` — Field Guide

*(Note: The Workbench loads local gitignored audit artifacts from `artifacts/ctx_ode/`. When local NASA data is staged, generate them with `python -m src.pipeline.mro_ctx_mola_alignment_diagnostic` and `python -c "from src.pipeline.mro_spice_ctx_warped_alignment_audit import write_warped_alignment_audit; write_warped_alignment_audit()"`. When absent, the UI degrades cleanly to an explicit empty state.)*

---

## 8. Earth Observation Transferability

The pipeline's core data-engineering safeguards—reproducible dependency locking, geospatial CRS policy enforcement, deterministic spatial-block train/validation/test splitting (`src/pipeline/spatial_split.py`, preventing spatial autocorrelation leakage), and strict audit contracts—are validated continuously under the repository's `earth_smoke_test` profile and transfer directly to terrestrial remote-sensing workflows (landslide mapping, flood assessment, and surface change monitoring).

---

## 9. Roadmap

- **Phase 1 — Geometry, Radiometry, Auditability & Workbench *(Current — Core T01 Complete)*:**
  - [x] Curated planetary source catalog, PDS3 label audits, and spatial-split safeguards
  - [x] 8-kernel MRO SPICE geometry chain (`MRO_CTX -> J2000 -> IAU_MARS`) & MOLA MEG128 3D DEM ray intersection
  - [x] `ctxcal.txt` radiometric audit & `MROX_0005` 43/43 index parity
  - [x] SPICE/DEM-projected T01 alignment audit collapsing `~3.5-4.3 km` drift to `(0, 0)` (`48.5-118.4 m` sub-pixel)
  - [x] Read-only FastAPI research API & 3-route Workbench with live `Unwarped Box <-> SPICE/DEM Projected` toggle
- **Phase 1.5 — Generalization & External Parity *(Next)*:**
  - [ ] Multi-observation SPICE/DEM alignment generalization on additional `MROX_0005` CTX strips
  - [ ] Independent USGS ISIS (`campt` / `ctxcal` / `cam2map`) reference parity audit
  - [ ] Higher-resolution local alignment verification beyond the `463 m/px` MOLA posting limit
- **Phase 2 — Unsupervised Planetary Anomaly Detection & 3D Visualization *(Gated)*:**
  - [ ] Certified co-registered multi-modal tile generation
  - [ ] Spatially split Variational Autoencoder (VAE) training and evaluation
  - [ ] Interactive 3D terrain & anomaly visualization