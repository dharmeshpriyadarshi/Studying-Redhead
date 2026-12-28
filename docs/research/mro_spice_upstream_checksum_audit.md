# Independent NASA/NAIF `MROSP_1000` Checksum & MOLA Collection Audit

## 1. Research objective

Verify local MD5 digests of the Commit 31 8-kernel MRO SPICE baseline and
both locally staged `de421.bsp` copies against NASA/NAIF's official PDS3
archive manifest for volume `MROSP_1000` (`checksum.tab` / `checksum.lbl`),
explain the MD5 divergence between NAIF's generic `de421.bsp` copy (Commit
35) and `MROSP_1000`'s `de421.bsp` copy, and confirm whether PDS4
collection metadata for MOLA `MEGR44N000HB` publishes an upstream checksum.

Product context: `T01_000883_2006_XI_20N281W` (`modeled_center`, T01 ET TDB
span `start = 213219206.26228184` s, `center = 213219212.98757282` s,
`end = 213219219.71474084` s).

## 2. Upstream manifests verified locally

- **`MROSP_1000` PDS3 checksum manifest** (`https://naif.jpl.nasa.gov/pub/naif/pds/data/mro-m-spice-6-v1.0/mrosp_1000/index/`):
  - `checksum.tab`: `1093792` bytes, local SHA-256 `9e3489541c5637e6bd603674cb36446c947c37077dd5184cdada3c8cf46eb89a`
  - `checksum.lbl`: `3520` bytes, local SHA-256 `07082ff8c7d0102f3227d9c8a7fc43a1abbfaa89404471fd0b79149083b82c44`
  - `VOLUME_ID`: `MROSP_1000`
  - `PRODUCT_CREATION_TIME`: `2026-11-24T12:40:07`
  - Fixed-length layout: `14392` records x `76` bytes (`MD5_CHECKSUM` bytes `1..32`, `FILE_SPECIFICATION_NAME` bytes `35..74`); all `14392` entries parsed cleanly.
- **PDS4 MOLA `data_meg128` collection manifests** (`https://pds-geosciences.wustl.edu/mgs/urn-nasa-pds-mgs_mola_topography_derived/meg128/`):
  - `collection_data_meg128.xml`: `5858` bytes, local SHA-256 `93ecc8c13565c4dcd6ed21bd60bf727aae4aaadfbabb4ed0a4b57cafe73f2b83` (`logical_identifier = urn:nasa:pds:mgs_mola_topography_derived:data_meg128`, `48` declared records, `0` `md5_checksum` tags)
  - `collection_data_meg128_inventory.csv`: `3552` bytes, local SHA-256 `505dd0e31f89cb009dd8640e5a20f73c732370efebf6002923143724a742cba0` (confirms `urn:nasa:pds:mgs_mola_topography_derived:data_meg128:megr44n000hb::1.1` with member status `P`)
  - Sidecar checksum probes (`megr44n000hb.md5`, `megr44n000hb.img.md5`, `meg128_checksum.txt`): all returned `HTTP 404` (`upstream_sidecar_md5_published = false`).

Note on documentation consistency: the Commit 35 report bullet briefly
listed older baseline kernel names (`naif0008.tls`, `mro_v10.tf`,
`MRO_SCLKSCET.00018.65536.tsc`). The exact 8 verified local baseline
kernels pinned in code and matched below are `naif0012.tls`,
`mro_sclkscet_00094_65536.tsc`, `mro_v16.tf`, `mro_ctx_v11.ti`,
`mro_sc_psp_061003_061009.bc`, `mro_psp1.bsp`, `pck00008.tpc`, and
`mar063.bsp`.

## 3. Implementation and test artifacts

- Module: `src/pipeline/mro_spice_upstream_checksum_audit.py`
  - `CTXUpstreamChecksumAuditError`
  - `_file_md5`, `_parse_checksum_lbl`, `_parse_checksum_tab`, `_parse_daf_file_record`
  - `_audit_mola_collection`, `_evaluate_single_spk_states`, `_compare_de421_states`
  - `audit_mro_spice_upstream_checksums`
- Offline regression suite: `tests/test_mro_spice_upstream_checksum_audit.py` (`4` tests)

## 4. Authentic local results

### Baseline 8 SPICE kernels vs. `MROSP_1000` `checksum.tab`

All `8/8` baseline kernels matched NASA/NAIF's `MROSP_1000` MD5 digest:

| Kind | Filename | Bytes | Local SHA-256 | Local & upstream MD5 | Manifest path | Match |
| --- | --- | ---: | --- | --- | --- | --- |
| `lsk` | `naif0012.tls` | `6558` | `c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5` | `483dab7f7104731a7fe0159a0b88701a` | `data/lsk/naif0012.tls` | `true` |
| `sclk` | `mro_sclkscet_00094_65536.tsc` | `29228` | `690523572c85b67942c0d91efab4df08f6ee790d611fb6c226e845ad60a515af` | `8ee764d54873ed8ee5236a30074bf5f9` | `data/sclk/mro_sclkscet_00094_65536.tsc` | `true` |
| `fk` | `mro_v16.tf` | `118674` | `aa7390e218910c9bd9733d1ab40800bc467e9ecc5cf7be9286ceb6afb552132e` | `80710616128629036f8bff422618a125` | `data/fk/mro_v16.tf` | `true` |
| `ik` | `mro_ctx_v11.ti` | `17812` | `965fb83b480d483c33a2def2aee287db4efedfe40243295f6754f7cf396c3978` | `52e45850a0c61c21e343aa66f2bf2cc2` | `data/ik/mro_ctx_v11.ti` | `true` |
| `ck` | `mro_sc_psp_061003_061009.bc` | `219461632` | `c2462cdd8d80dd6d346252afcc95725308b601268c7a62da17fb7f236d176efd` | `8aa3d157c50b572a2c8082ec01f11d4b` | `data/ck/mro_sc_psp_061003_061009.bc` | `true` |
| `spk` | `mro_psp1.bsp` | `197176320` | `50f32de03a2fd4acdcb0adf8e76d9e3faacbb9bf3411452bf14c08b7f5918c86` | `0ef2e9ac857933fda1c62c3377bbadf9` | `data/spk/mro_psp1.bsp` | `true` |
| `pck` | `pck00008.tpc` | `112892` | `2e47f98fbe0d82804ee642e0792bd58e6e30fae4649b7ef26601fc1c3732cc2b` | `a1d33c95519b1132aa88f0bc9bfc0cec` | `data/pck/pck00008.tpc` | `true` |
| `spk` | `mar063.bsp` | `74976256` | `57de9b0969f42756cb63b9a19300e58d5ab96afeed1ea89e6e20a3a1cadbdfb1` | `a85d3f24ef4cda6059703e83dd58311e` | `data/spk/mar063.bsp` | `true` |

### `de421.bsp` binary comparison (`data/spk/de421.bsp`)

Upstream `MROSP_1000` MD5: `d55c588903ba69f668027f2f2e5729b7`. Commit 35's
generic copy (`artifacts/mro_spice/kernels/spk/de421.bsp`) was retained
unchanged alongside the `MROSP_1000` copy
(`artifacts/mro_spice/manifests/de421_mrosp1000.bsp`, `PRODUCT_CREATION_TIME = 2020-02-26T10:44:47`,
`Last-Modified: Wed, 26 Feb 2020 18:44:50 GMT`).

| Copy | Bytes (records) | Local SHA-256 | Local MD5 | `LOCFMT` | `FWARD` / `BWARD` | `FREE` (8-byte words) | Matches `MROSP_1000` |
| --- | --- | --- | --- | --- | --- | ---: | --- |
| `de421_mrosp1000.bsp` | `16790528` (`16397`) | `e9dba310c5d392241c9f9a96ded72961de859af3394370f6e489ac4aa328cde6` | `d55c588903ba69f668027f2f2e5729b7` | `BIG-IEEE` | `5` / `5` | `2098773` | `true` |
| `de421.bsp` (generic) | `16790528` (`16397`) | `08b20db2ae22488650641c5a9033e5bfda4b1c4b440cfeaf20f621cfa18ecdb3` | `25814bb3622904d0c444c52a4051eaf7` | `LTL-IEEE` | `4` / `4` | `2098645` | `false` |

- Both files share `LOCIDW = 'DAF/SPK '`, `LOCIFN = 'NIO2SPK'`, `ND = 2`,
  and `NI = 6`.
- DAF header deltas (`MROSP_1000` minus generic): `fward_delta = 1`,
  `bward_delta = 1`, `free_double_word_delta = 128` (`1024` bytes = `1`
  additional comment-area record). All `16397` 1024-byte records differ
  byte-for-byte due to opposite IEEE byte order (`LTL-IEEE` vs. `BIG-IEEE`)
  plus the 1-record comment shift.
- Isolated single-SPK `spkezr` (`J2000`, `NONE`) comparison across T01's
  `start`, `center`, and `end` epochs for all five body pairs (`4_wrt_0`,
  `10_wrt_0`, `499_wrt_4`, `499_wrt_0`, `10_wrt_499`):
  - `overall_max_pos_diff_m`: `0.0` m
  - `overall_max_vel_diff_mm_s`: `0.0` mm/s
  - `state_equivalent_within_tolerance`: `true` (tolerances `1e-6` m,
    `1e-6` mm/s)

## 5. Diagnostic findings

- All `8` baseline MRO SPICE kernels used in Commits 31-35 match NASA/NAIF's
  official `MROSP_1000` `checksum.tab` MD5 digests bit-for-bit, resolving
  `independent_nasa_spk_checksum_verified` and
  `independent_nasa_pck_checksum_verified` within the TLS-retrieved manifest
  trust boundary.
- The MD5 mismatch flagged on Commit 35's generic `de421.bsp` arises from
  endianness (`LTL-IEEE` vs. `BIG-IEEE`) and a 1-record comment-area shift
  relative to `MROSP_1000`'s `de421.bsp`; evaluated states across the full
  T01 window agree to `0.0` m and `0.0` mm/s across all five inspected body
  pairs.
- `MROSP_1000`'s generic copy flag (`independent_nasa_de421_generic_checksum_verified`)
  remains honestly `false` because that specific `LTL-IEEE` binary does not
  match `MROSP_1000`'s `BIG-IEEE` MD5 digest.
- No upstream MD5/SHA-256 checksum was found for `megr44n000hb.img` in
  `collection_data_meg128.xml`, `megr44n000hb.xml`, `megr44n000hb.lbl`, or
  probed sidecar `.md5` paths, so `independent_nasa_mola_checksum_verified`
  remains `false`.

## 6. Status flags and scientific limitations

Verified within this software/manifest audit layer:

- `mrosp1000_checksum_manifest_local_fingerprints_verified`: `true`
- `independent_nasa_baseline_8_md5_verified`: `true`
- `independent_nasa_spk_checksum_verified`: `true`
- `independent_nasa_pck_checksum_verified`: `true`
- `independent_nasa_de421_mrosp1000_checksum_verified`: `true`
- `de421_generic_vs_mrosp1000_endian_shift_verified`: `true`
- `de421_generic_vs_mrosp1000_state_equivalent`: `true`
- `mola_meg128_collection_inventory_checked`: `true`

Remaining explicitly `false`:

- `independent_nasa_de421_generic_checksum_verified`: `false`
- `independent_nasa_mola_checksum_verified`: `false`
- `manifest_detached_signature_verified`: `false`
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

- Manifest authenticity relies on verified HTTPS/TLS retrieval from
  `naif.jpl.nasa.gov`; no detached PGP/PKI signature is published or
  verified here (`manifest_detached_signature_verified = false`).
- MD5 is retained strictly because PDS3 `MROSP_1000` publishes MD5 digests;
  local SHA-256 fingerprints pin each staged file for tamper detection
  against local drift.
- `de421.bsp` state equivalence was checked across T01's 13.5 s window
  (`start`, `center`, `end`) for five body pairs (`4`, `10`, `499`, `0`);
  it does not certify equivalence outside that window or across other
  bodies in `de421.bsp`.
- Offline tests use synthetic manifests, 1,024-byte DAF headers, PDS4
  XML/CSV fixtures, and a fake SPICE API; authentic binary verification ran
  locally via CLI and does not run inside CI.