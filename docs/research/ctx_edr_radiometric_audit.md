# T01 Raw CTX EDR Integrity, `MROX_0005` Index & `ctxcal.txt` Radiometric Audit

## 1. Research objective

Audit the authentic Mars Reconnaissance Orbiter CTX Experiment Data Record
(EDR) `T01_000883_2006_XI_20N281W.IMG` (volume `MROX_0005`) alongside its
pinned 5,056-byte attached PDS3 label and the volume's official `2007-05-25`
calibration and index files (`ctxcal.txt`, `ctxdec.txt`, `ctxflat.txt`,
`index.lbl`, `index.tab`).

This milestone establishes bit-level local integrity of the raw EDR via its
embedded PDS3 `CHECKSUM`, verifies header-to-`index.tab` consistency, executes
MSSS/PDS `ctxcal.txt` steps 0-7 in Python/NumPy, quantifies masked/dark
reference pixel behavior (including high-dark column `14` and along-track
drift), evaluates even-vs-odd readout parity before and after flattening, and
computes baseline radiance (`I`) and `I/F` statistics with propagated 1-sigma
calibration uncertainty.

## 2. Staged local artifacts and fingerprints

Retrieval note: `planetarydata.jpl.nasa.gov`'s `nginx` server returned
`HTTP 403` to `python-requests` `User-Agent` strings (likely UA filtering),
whereas `pds-imaging.jpl.nasa.gov` redirected (`302`) to the same host and
native `curl.exe` returned `HTTP 200 OK` (`Last-Modified: Fri, 18 May 2007
01:08:04 GMT`, `ETag: "22913c0-430b437210500"`).

| Artifact | Bytes | Local SHA-256 | Local MD5 |
| --- | ---: | --- | --- |
| `edr/T01_000883_2006_XI_20N281W.IMG` | `36246464` | `8cee74ccb8be88e1ca330aa75ba0031b85b016b2740aabe8d10dbb35ad48b017` | `4ff4b77b20671867b1d9e9b748a53b3d` |
| `pds3_labels/t01_000883_2006_xi_20n281w_attached_label.bin` | `5056` | `c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc` | n/a |
| `mrox_0005/calib/ctxcal.txt` | `3133` | `a9e140094e1297e2da1a7cba19543e063aa4e3f993f3ce30fb0c8ee5bbe1d976` | n/a |
| `mrox_0005/calib/ctxdec.txt` | `1584` | `11f64082ff7c16104497ec31325e2dc2e0e7d38cc3121b8d67cbf2bf81c11882` | n/a |
| `mrox_0005/calib/ctxflat.txt` | `92736` | `536a358ff885c89bf0576c15b1df1abb298afb666ddd31184fda82f800ae0877` | n/a |
| `mrox_0005/index/index.lbl` | `14647` | `3aa228bcca329911ae21604caa7a5e9d605248150cb4b5b8e01d51648e64c490` | n/a |
| `mrox_0005/index/index.tab` | `23865` | `cee21534eee8654f8478d2cf0badb8829e4dc025c9d2120518e1401fae72c429` | n/a |

## 3. Implementation and test artifacts

- Module: `src/pipeline/ctx_edr_radiometric_audit.py`
  - `CTXEdrRadiometricAuditError`
  - `_verify_pinned_file`, `_file_md5`, `_strip_pds3_text_header`, `_strip_quotes`, `_parse_leading_float`
  - `_parse_pds3_attached_label`, `_parse_ctxdec_table`, `_parse_ctxflat_table`
  - `_parse_index_lbl_columns`, `_parse_index_tab_t01_row`, `_cross_check_label_vs_index`
  - `_parity_stats`, `_quantile_summary`, `_contiguous_runs`, `_compute_radiometry_audit`
  - `audit_ctx_edr_radiometry`
- Offline regression suite: `tests/test_ctx_edr_radiometric_audit.py` (`4` tests)

## 4. Authentic local T01 results

### Attached label, PDS3 checksum & `index.tab` cross-check

- Attached 5,056-byte header matches pinned `t01_000883_2006_xi_20n281w_attached_label.bin` byte-for-byte.
- Embedded PDS3 `IMAGE` `CHECKSUM`: expected `0x9FD7A4D6`, computed `uint32` byte sum `0x9FD7A4D6` (`matched = true`).
- Image layout: `7168` lines x `5056` samples (`RECORD_BYTES = 5056`, `FILE_RECORDS = 7169`, `LABEL_RECORDS = 1`, `^IMAGE = 2`, 8-bit unsigned `SQROOT`, `SAMPLING_FACTOR = 1`, `SAMPLE_FIRST_PIXEL = 0`, `OFFSET_MODE_ID = "195/234/232"`, `LINE_EXPOSURE_DURATION = 1.877` ms, `FOCAL_PLANE_TEMPERATURE = 291.1` K, `ORBIT_NUMBER = 883`, `DATA_QUALITY_DESC = "OK"`).
- `MROX_0005` `index/index.tab`: `43` rows x `51` columns; all `13/13` cross-checked fields match the attached PDS3 label (`product_id`, `original_product_id`, `image_time_eq_start_time`, `lines`, `line_samples`, `spatial_summing`, `focal_plane_temperature_k`, `line_exposure_duration_ms`, `offset_mode_id`, `sample_first_pixel`, `data_quality_desc`, `orbit_number`, `sclk_start`).
- Archived geometry reference values read from `index.tab` (audited separately in follow-on geometry work): `EMISSION_ANGLE = 8.32` deg, `INCIDENCE_ANGLE = 46.65` deg, `PHASE_ANGLE = 54.53` deg, `CENTER_LONGITUDE = 281.5` deg W, `CENTER_LATITUDE = 20.61` deg, `TARGET_CENTER_DISTANCE = 3672.17` km, `SLANT_DISTANCE = 281.18` km, `SOLAR_DISTANCE = 242034088.6` km (`1.61789795180554` AU), `SOLAR_LONGITUDE = 115.71` deg, `LOCAL_TIME = 15.37` h.

### Raw 8-bit DN & calibration tables

- Raw 8-bit DN (`7168 x 5056`): `min = 6`, `p1 = 11.0`, `median = 75.0`, `p99 = 89.0`, `max = 101`, `mean = 73.995739`, `std = 9.608790`; `zero_count = 0`, `saturated_255_count = 0`.
- Raw active-window (`[38:5038)`) row means: `min = 72.6806`, `max = 77.7450` (no dropped active lines).
- `ctxdec.txt`: `256` strictly increasing integer entries spanning `1.0..4080.0` linear DN.
- `ctxflat.txt`: `5056` usable entries (`8` trailing unused zeros); `4999` non-zero divisors spanning the contiguous run `[39, 5037]` inclusive (`[38]` is masked to `0`).
  - Non-zero divisor quantiles: `min = 0.633793`, `p1 = 0.741648`, `median = 1.013040`, `p99 = 1.182795`, `max = 1.192845`, `mean = 1.0000004`.
  - Non-zero divisor parity: even (`n = 2499`) `0.994337`, odd (`n = 2500`) `1.005661`, `even - odd = -0.011324`.

### Dark reference pixels (`0..15`, linear decompanded DN) & drift

- Even excluding col `14`: global mean `20.724191` (`min = 17.857143`, `max = 23.428571`, `std = 0.737904`).
- Even including col `14`: global mean `21.132394` (`col 14` alone `23.989816`, shift `+0.408203` DN).
- Odd (`1..15`): global mean `19.532296` (`min = 16.625000`, `max = 22.250000`, `std = 0.759464`).
- Along-track drift (`512`-line windows):

| Window | Even excl. `14` mean (DN) | Odd mean (DN) |
| --- | ---: | ---: |
| Start (`0:512`) | `20.266183` | `19.119873` |
| Mid | `20.593750` | `19.423340` |
| End | `21.372768` | `20.134521` |

### Even/odd readout parity across calibration stages (linear DN)

| Stage | `[38, 5037]` even (`n=2500`) | odd (`n=2500`) | `even - odd` | `[39, 5037]` even (`n=2499`) | odd (`n=2500`) | `even - odd` |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Decompanded (no dark sub.) | `414.447726` | `418.023272` | `-3.575546` | `414.516713` | `418.023272` | `-3.506560` |
| Dark-sub. global (excl. `14`) | `393.723535` | `398.490976` | `-4.767441` | `393.792522` | `398.490976` | `-4.698454` |
| Flattened global (excl. `14`) | `395.731960` | `396.083474` | `-0.351514` | `395.890316` | `396.083474` | `-0.193158` |
| Flattened per-line (excl. `14`) | `395.731960` | `396.083474` | `-0.351514` | `395.890316` | `396.083474` | `-0.193158` |

- Global vs. per-line flattened difference (`[39, 5037]`): `mean = -5.58e-15` DN, `std = 0.773060` DN, `max_abs = 4.587138` DN.
- Flattened row mean range: `375.268385` to `425.484410` DN.

### Step 7 radiance `I` and `I/F` (`[39, 5037]`, `4999` columns)

Using `ctxcal.txt` constants `Response = 8.55 +/- 1.84 (DN/msec)/(W/m^2/micron/sr)`,
`Solar Irradiance = 1690.0 +/- 5.0 W/m^2/micron` at `1 AU`, `Exposure = 1.877 ms`,
`Summing = 1`, `D_sun = 242034088.6 km` (`1.61789795 AU`, `F = 205.510768 W/m^2/micron/sr`),
and `cos(46.65 deg) = 0.686453`:

| Metric | Min | P1 | Median | P99 | Max | Mean |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Flattened linear DN | `200.746664` | `313.424975` | `395.691979` | `481.174763` | `637.627678` | `395.986915` |
| Radiance `I` (`W/m^2/um/sr`) | `12.508866` | `19.530044` | `24.656241` | `29.982818` | `39.731666` | `24.674619` |
| Unnormalized `I/F` | `0.060867` | `0.095032` | `0.119975` | `0.145894` | `0.193331` | `0.120065` |

- Lambertian `(I/F) / cos(46.65 deg)` median: `0.174776`.
- Propagated 1-sigma absolute scale uncertainty: `+/- 21.522501%` (dominated by `1.84 / 8.55`).

## 5. Diagnostic findings

- Embedded PDS3 `IMAGE` `CHECKSUM = 0x9FD7A4D6` matches the `uint32` byte sum of the `7168 x 5056` pixel payload, confirming internal bit-level integrity of the staged file.
- `ctxcal.txt`'s warning about high-dark column `14` matches T01 empirically (`23.99` DN vs. `20.72` DN for even dark columns `0,2,...,12`; including column `14` shifts the even dark baseline by `+0.41` DN).
- Applying `ctxflat.txt` collapses the dark-subtracted even-minus-odd linear offset from `-4.698` DN to `-0.193` DN (`~0.049%`) over the `4999` non-zero columns `[39, 5037]`, matching the `~1.13%` even/odd gain asymmetry encoded in the flat table.
- Smooth along-track dark drift (`~+1.11` even / `+1.02` odd linear DN over `13.45` s) produces `std = 0.773` DN line-to-line variance between global and per-line dark subtraction (`max_abs = 4.587` DN), indicating per-line or smoothed local dark tracking generally matters for low-contrast radiometric work even though the scene mean is unchanged.
- Exploratory latitude check: `index.tab`'s `CENTER_LATITUDE = 20.61` deg closely matches planetographic conversion of Commit 34's ellipsoid center (`20.387574 deg -> 20.609464 deg`), making a formal `index.tab` vs. SPICE/DEM geometry & planetographic parity audit a strong candidate for Commit 38.

## 6. Status flags and scientific limitations

Verified within this software/archive-integrity layer:

- `edr_local_fingerprint_verified`: `true`
- `edr_attached_label_matches_pinned`: `true`
- `edr_pds3_checksum_verified`: `true`
- `mrox0005_calib_and_index_fingerprints_verified`: `true`
- `mrox0005_index_row_cross_checked`: `true`
- `ctxdec_table_verified`: `true`
- `ctxflat_table_verified`: `true`
- `ctxcal_radiometry_executed`: `true`
- `even_odd_parity_audited`: `true`

Remaining explicitly `false`:

- `independent_nasa_edr_manifest_checksum_verified`: `false`
- `historical_calibration_validated`: `false`
- `isis_mroctx2isis_ctxcal_parity_verified`: `false`
- `archived_footprint_parity_verified`: `false`
- `archived_illumination_parity_verified`: `false`
- `archived_ga_variant_planetographic_verified`: `false`
- `archived_derivation_method_verified`: `false`
- `ctx_mola_alignment_verified`: `false`
- `image_georegistration_verified`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- No external NASA MD5/SHA-256 manifest checksum was verified for `T01_000883_2006_XI_20N281W.IMG`; integrity relies on HTTPS/TLS transport, local SHA-256 pinning, and the embedded PDS3 `uint32` `CHECKSUM`.
- `ctxcal.txt` carries `+/- 21.52%` 1-sigma absolute radiometric scale uncertainty and reflects `MROX_0005`'s `2007-05-25` tables rather than updated in-flight CTX calibration or USGS ISIS `mroctx2isis` / `ctxcal` outputs.
- Column `38` is zeroed in `ctxflat.txt` (leaving `4999` usable samples in `[39, 5037]`), whereas `mro_spice_ctx_optics.py` spans `[38, 5037]` (`5000` samples); downstream image-to-DEM alignment should preserve that 1-pixel mask explicitly.
- Offline tests exercise synthetic `12 x 5056` EDR fixtures and tables; authentic `36,246,464`-byte verification ran locally via CLI and does not execute in CI.