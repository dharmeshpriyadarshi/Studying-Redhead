# MRO CTX Planetary Ephemeris Parity Audit (`mar063.bsp` vs. `de421.bsp`)

## 1. Research objective

Document the differential SPICE planetary ephemeris parity audit for
MRO CTX product `T01_000883_2006_XI_20N281W` comparing the Commit 31
8-kernel baseline (`mar063.bsp`) against NAIF's generic planetary
ephemeris `de421.bsp`.

Three isolated SPICE kernel-pool configurations are evaluated across
T01's start (`L0`), center (`L3583`), and end (`L7167`) epochs and five
scene points (`CENTER`, `L0_S0`, `L0_S4999`, `L7167_S0`, `L7167_S4999`)
under both `abcorr="NONE"` and `abcorr="LT+S"`:

1. **`mar063_only`** (8 kernels, `SPK = 2`): Commit 31 baseline.
2. **`mar063_plus_de421`** (9 kernels, `SPK = 3`): `de421.bsp` loaded last
   under SPICE last-loaded-wins priority.
3. **`de421_only`** (8 kernels, `SPK = 2`): `de421.bsp` replacing
   `mar063.bsp`.

This isolates heliocentric planetary ephemeris sensitivity (`4 -> 0`,
`10 -> 0`, `10 -> 499`, `L_s`) from Mars-system barycenter modeling
(`499 -> 4`, Phobos/Deimos mass offset) and quantifies whether planetary
ephemeris choice contributes measurably to T01's archived ODE footprint
or `c0a.dbf` illumination residuals.

## 2. Kernel fingerprints and SPK segment coverage

- CTX product: `T01_000883_2006_XI_20N281W` (`modeled_center`, `NONE` and `LT+S`)
- T01 ET (TDB) span: `start = 213219206.26228184` s, `center = 213219212.98757282` s, `end = 213219219.71474084` s
- **`mar063.bsp`**: `74976256` bytes, local SHA-256 `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1`
  - SPK body IDs (`spkobj`): `[3, 4, 10, 399, 401, 402, 499]`
  - Inspected DAF segments: `499 -> 4` (frame `1`, type `3`), `4 -> 0` (frame `1`, type `2`), `10 -> 0` (frame `1`, type `2`); coverage `[-1170158358.8168645, 788788865.1838697]` s (covers T01)
- **`de421.bsp`**: `16790528` bytes, local SHA-256 `08b20db2ae22488650641c5a9033e5bfda4b1c4b440cfeaf20f621cfa18ecdb3`
  - SPK body IDs (`spkobj`): `[1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 199, 299, 301, 399, 499]`
  - Inspected DAF segments: `4 -> 0` (frame `1`, type `2`), `10 -> 0` (frame `1`, type `2`), `499 -> 4` (frame `1`, type `2`); coverage `[-3169195200.0, 1696852800.0]` s (covers T01)
- **`pck00008.tpc`**: `112892` bytes, local SHA-256 `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b`
- Remaining 6 baseline kernels: Commit 28 verified local kernel inventory (`naif0008.tls`, `MRO_SCLKSCET.00018.65536.tsc`, `mro_v10.tf`, `mro_ctx_v11.ti`, `mro_sc_psp_061003_061009.bc`, `mro_psp1.bsp`)

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_ctx_de421_ephemeris_audit.py`
  - `CTXDe421EphemerisAuditError`
  - `_inspect_spk_metadata`, `_evaluate_ephemeris_mode`, `_compare_snapshots`
  - `CTXDe421EphemerisAuditor`
  - `audit_ctx_de421_ephemeris`
- Offline regression suite: `tests/test_mro_spice_ctx_de421_ephemeris_audit.py` (`4` tests)

## 4. Authentic local T01 results

### Mode summary (`CENTER`, `line=3583`)

| Mode | Kernels | SPKs | `\|499 wrt 4\|` pos (m) | `\|499 wrt 4\|` vel (mm/s) | `L_s` `NONE` (deg) | `L_s` `LT+S` (deg) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `mar063_only` | `8` | `2` | `3.144874` | `0.010846` | `115.710711030` | `115.706387043` |
| `mar063_plus_de421` | `9` | `3` | `0.000000` | `0.000000` | `115.710711067` | `115.706387080` |
| `de421_only` | `8` | `2` | `0.000000` | `0.000000` | `115.710711067` | `115.706387080` |

### State differences (`de421_only` / `mar063_plus_de421` minus `mar063_only`)

| State pair (`J2000`, `NONE`) | Center `\|d_pos\|` (m) | Center `\|d_vel\|` (mm/s) | Window max `\|d_pos\|` (m) |
| --- | ---: | ---: | ---: |
| `4_wrt_0` (Mars barycenter wrt SSB) | `7792.268582` | `0.004429` | `7792.268600` |
| `499_wrt_4` (Mars center wrt barycenter) | `3.144874` | `0.010846` | `3.144876` |
| `499_wrt_0` (Mars center wrt SSB) | `7791.935333` | `0.012287` | `7791.935407` |
| `10_wrt_0` (Sun wrt SSB) | `7733.981553` | `0.006291` | `7733.981592` |
| `10_wrt_499_j2000` (Sun wrt Mars center) | `121.660214` | `0.008852` | `121.660231` |
| `-74_wrt_4` (MRO wrt Mars barycenter) | `0.000000` | `0.000000` | `0.000000` |
| `-74_wrt_499` (MRO wrt Mars center) | `3.144874` | `0.010846` | `3.144876` |

- Mars-to-Sun pointing angular difference (`IAU_MARS`): `0.0` arcsec (`< 1e-6` arcsec across start, center, and end)
- Seasonal longitude (`L_s`) difference: `+0.000131455` arcsec (`NONE`), `+0.000131460` arcsec (`LT+S`)
- **`de421_only` vs. `mar063_plus_de421`**: exact **`0.0` m** and **`0.0` arcsec** across every state, `L_s`, intercept, and illumination angle

### Ellipsoid intercept & illumination differences (5 scene points, `de421` minus `mar063_only`)

| Aberration | `CENTER \|d_spoint\|` (m) | Max `\|d_spoint\|` (m) | Max `\|d_Em\|` (arcsec) | Max `\|d_In\|` (arcsec) | Max `\|d_Ph\|` (arcsec) |
| --- | ---: | ---: | ---: | ---: | ---: |
| `NONE` | `2.792302` | `2.890736` (`L7167_S0`) | `0.173980` | `0.156343` | `0.000006` |
| `LT+S` | `2.792269` | `2.890950` (`L7167_S0`) | `0.174175` | `0.156360` | `0.000261` |

## 5. Diagnostic findings

- **Heliocentric planetary ephemeris invariance:** Although `de421.bsp` and `mar063.bsp` differ by `~7.79` km for Mars barycenter (`4`) and `~7.73` km for the Sun (`10`) relative to the Solar System Barycenter (`0`), that offset is overwhelmingly a common-mode SSB frame shift that cancels to `121.66` m in the Mars-to-Sun relative vector (`10` wrt `499`, out of `~2.42e8` km). Resulting solar direction shifts are `< 1e-6` arcsec and `L_s` changes by only `+0.000131` arcsec (`+3.65e-8` deg), ruling out planetary ephemeris choice as a contributor to Commit 32's `~92` m ODE offset or Commit 33's `~0.013` deg `c0a.dbf` angle residual.
- **Mars-system satellite barycenter precedence:** `de421.bsp` omits Phobos (`401`) and Deimos (`402`) and encodes a zero-offset `499 -> 4` segment (`0.0` m), whereas `mar063.bsp` carries the real `3.144874` m (`0.010846` mm/s) Mars-center-to-barycenter offset. Loading `de421.bsp` after `mar063.bsp` completely supersedes `mar063.bsp` for `(4, 10, 499)` (`de421_only == mar063_plus_de421` to `0.0` m), shifting MRO's Mars-centered origin by `3.145` m, ground intercepts by `2.70-2.89` m, and `Em`/`In` by `0.15-0.17` arcsec (`<= 0.000048` deg).
- **Operational kernel ordering recommendation:** Keep `mar063.bsp` as the higher-priority Mars-system SPK (loaded after any generic planetary SPK if both are furnished) so the `3.145` m Mars-system barycenter offset is preserved.

## 6. Status flags and scientific limitations

Verified within this software/numerical layer:

- `mar063_local_fingerprint_verified`: `true`
- `de421_local_fingerprint_verified`: `true`
- `pck_local_fingerprint_verified`: `true`
- `de421_spk_coverage_verified`: `true`
- `de421_planetary_ephemeris_compared`: `true`
- `de421_zero_barycenter_offset_quantified`: `true`
- `de421_overlay_equals_swap_verified`: `true`
- `triaxial_ellipsoid_intersection_compared`: `true`
- `illumination_and_ls_compared`: `true`

Remaining explicitly `false`:

- `independent_nasa_de421_checksum_verified`: `false`
- `independent_nasa_spk_checksum_verified`: `false`
- `independent_nasa_pck_checksum_verified`: `false`
- `archived_footprint_parity_verified`: `false`
- `archived_illumination_parity_verified`: `false`
- `archived_ga_variant_planetographic_verified`: `false`
- `archived_derivation_method_verified`: `false`
- `ctx_mola_alignment_verified`: `false`
- `mars_fixed_geometry_verified`: `false`
- `independent_trajectory_accuracy_verified`: `false`
- `independent_pointing_accuracy_verified`: `false`
- `physical_timing_validated`: `false`
- `historical_calibration_validated`: `false`
- `isis_execution_verified`: `false`
- `scientific_processing_approved`: `false`

Key caveats:

- Local SHA-256 digests pin local file integrity for `de421.bsp`, `mar063.bsp`, and `pck00008.tpc`, but independent NASA upstream checksum manifests have not been verified.
- This audit compares planetary ephemeris sensitivity on the smooth `pck00008.tpc` triaxial ellipsoid; it does not establish archived 2007 ODE derivation parity, CTX-to-MOLA image co-registration (`ctx_mola_alignment_verified`), or USGS ISIS `campt` parity.
- Offline tests exercise `audit_ctx_de421_ephemeris` with a synthetic fake SPICE API implementing last-loaded-wins SPK precedence; authentic `mar063.bsp` + `de421.bsp` execution ran locally via CLI and does not run inside CI.