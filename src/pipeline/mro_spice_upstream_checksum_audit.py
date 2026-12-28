"""Independent NASA/NAIF PDS3 checksum audit for MRO SPICE kernels and MOLA MEG128.

Verifies local MD5 digests of the Commit 31 8-kernel baseline (naif0012.tls,
mro_sclkscet_00094_65536.tsc, mro_v16.tf, mro_ctx_v11.ti,
mro_sc_psp_061003_061009.bc, mro_psp1.bsp, pck00008.tpc, mar063.bsp) plus
both staged de421.bsp copies against NASA/NAIF's official PDS3 volume
MROSP_1000 manifest (checksum.tab / checksum.lbl).

Commit 35's generic NAIF de421.bsp (LTL-IEEE, FWARD=4) is preserved
untouched alongside MROSP_1000's de421_mrosp1000.bsp (BIG-IEEE, FWARD=5).
This module parses the 1,024-byte DAF file record of each binary to confirm
the byte-order and 1-record comment-area shift, and compares J2000 geometric
states across T01's start, center, and end epochs in isolated single-SPK
pools.

Also audits the locally staged PDS4 MOLA MEG128 collection XML and inventory
CSV to confirm MEGR44N000HB membership and record that no upstream MD5/SHA-256
digest is published in those manifests.

Manifest authenticity relies on verified HTTPS/TLS retrieval from
naif.jpl.nasa.gov; no detached PGP/PKI signature is verified here. Does not
certify archived ODE parity, CTX-to-MOLA image registration, ISIS campt
parity, or scientific processing.
"""

import hashlib
import json
import math
import re
import struct
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_de421_ephemeris_audit import (
    DE421_SPK_BYTES,
    DE421_SPK_KIND,
    DE421_SPK_NAME,
    DE421_SPK_SHA256,
    DEFAULT_TIMING_CONVENTION,
)
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import KERNELS
from src.pipeline.mro_spice_ctx_footprint_comparison import PRODUCT_ID
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION as GEOMETRIC_ABCORR,
    ROOT,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    TARGET_FRAME as INERTIAL_FRAME,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mola_dem_intercept import (
    MOLA_PDS4_LID,
    MOLA_PRODUCT_ID,
    MOLA_ROOT,
)


MANIFEST_ROOT = ROOT / "mro_spice" / "manifests"
MROSP_VOLUME_ID = "MROSP_1000"

CHECKSUM_TAB_NAME = "checksum.tab"
CHECKSUM_TAB_BYTES = 1093792
CHECKSUM_TAB_SHA256 = (
    "9e3489541c5637e6bd603674cb36446c947c37077dd5184cdada3c8cf46eb89a"
)
CHECKSUM_TAB_EXPECTED_ROWS = 14392
CHECKSUM_TAB_RECORD_BYTES = 76

CHECKSUM_LBL_NAME = "checksum.lbl"
CHECKSUM_LBL_BYTES = 3520
CHECKSUM_LBL_SHA256 = (
    "07082ff8c7d0102f3227d9c8a7fc43a1abbfaa89404471fd0b79149083b82c44"
)

MROSP_DE421_NAME = "de421_mrosp1000.bsp"
MROSP_DE421_BYTES = 16790528
MROSP_DE421_SHA256 = (
    "e9dba310c5d392241c9f9a96ded72961de859af3394370f6e489ac4aa328cde6"
)
MROSP_DE421_MD5 = "d55c588903ba69f668027f2f2e5729b7"
GENERIC_DE421_MD5 = "25814bb3622904d0c444c52a4051eaf7"

MOLA_COLLECTION_XML_NAME = "collection_data_meg128.xml"
MOLA_COLLECTION_XML_BYTES = 5858
MOLA_COLLECTION_XML_SHA256 = (
    "93ecc8c13565c4dcd6ed21bd60bf727aae4aaadfbabb4ed0a4b57cafe73f2b83"
)

MOLA_INVENTORY_CSV_NAME = "collection_data_meg128_inventory.csv"
MOLA_INVENTORY_CSV_BYTES = 3552
MOLA_INVENTORY_CSV_SHA256 = (
    "505dd0e31f89cb009dd8640e5a20f73c732370efebf6002923143724a742cba0"
)
MOLA_EXPECTED_INVENTORY_LIDVID = f"{MOLA_PDS4_LID}::1.1"

DAF_RECORD_BYTES = 1024
STATE_EQUIVALENCE_POS_TOL_M = 1e-6
STATE_EQUIVALENCE_VEL_TOL_MM_S = 1e-6

DE421_COMPARISON_PAIRS = (
    ("4_wrt_0", "4", "0"),
    ("10_wrt_0", "10", "0"),
    ("499_wrt_4", "499", "4"),
    ("499_wrt_0", "499", "0"),
    ("10_wrt_499", "10", "499"),
)

_MD5_HEX_RE = re.compile(r"^[0-9a-f]{32}$")
_LBL_VALUE_RE_TEMPLATE = r'^\s*{key}\s*=\s*"?([^"\r\n]+?)"?\s*$'


class CTXUpstreamChecksumAuditError(RuntimeError):
    """Invalid upstream manifest, checksum mismatch, DAF header, or SPICE pool state."""


def _verify_pinned_file(path: Path, expected_bytes: int, expected_sha256: str, label: str) -> None:
    if path.is_symlink():
        raise CTXUpstreamChecksumAuditError(f"Symbolic-link {label} not permitted: {path.name}")
    try:
        t01_audit.verify_kernel(path, expected_bytes, expected_sha256)
    except Exception as exc:
        raise CTXUpstreamChecksumAuditError(str(exc)) from exc


def _file_md5(path: Path) -> str:
    digest = hashlib.md5()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _parse_checksum_lbl(lbl_path: Path) -> dict:
    text = Path(lbl_path).read_text(encoding="ascii")

    def _extract(key: str) -> str:
        match = re.search(
            _LBL_VALUE_RE_TEMPLATE.format(key=re.escape(key)),
            text,
            flags=re.MULTILINE,
        )
        if match is None:
            raise CTXUpstreamChecksumAuditError(f"checksum.lbl missing required key: {key}")
        return match.group(1).strip()

    volume_id = _extract("VOLUME_ID")
    creation_time = _extract("PRODUCT_CREATION_TIME")
    try:
        file_records = int(_extract("FILE_RECORDS"))
        record_bytes = int(_extract("RECORD_BYTES"))
    except ValueError as exc:
        raise CTXUpstreamChecksumAuditError(
            "checksum.lbl contains non-integer FILE_RECORDS or RECORD_BYTES"
        ) from exc

    if volume_id != MROSP_VOLUME_ID:
        raise CTXUpstreamChecksumAuditError(
            f"Unexpected VOLUME_ID in checksum.lbl: {volume_id}"
        )
    if record_bytes != CHECKSUM_TAB_RECORD_BYTES:
        raise CTXUpstreamChecksumAuditError(
            f"Unexpected RECORD_BYTES in checksum.lbl: {record_bytes}"
        )
    return {
        "volume_id": volume_id,
        "product_creation_time": creation_time,
        "file_records": file_records,
        "record_bytes": record_bytes,
    }


def _parse_checksum_tab(tab_path: Path, *, expected_rows: int | None = None) -> dict[str, str]:
    lines = Path(tab_path).read_text(encoding="ascii").splitlines()
    if expected_rows is not None and len(lines) != expected_rows:
        raise CTXUpstreamChecksumAuditError(
            f"checksum.tab row count mismatch: expected {expected_rows}, got {len(lines)}"
        )

    entries: dict[str, str] = {}
    for line_no, line in enumerate(lines, start=1):
        if len(line) < 35 or line[32:34] != "  ":
            raise CTXUpstreamChecksumAuditError(
                f"Malformed checksum.tab record at line {line_no}"
            )
        md5_hex = line[0:32].lower()
        rel_path = line[34:].strip()
        if not _MD5_HEX_RE.match(md5_hex) or not rel_path:
            raise CTXUpstreamChecksumAuditError(
                f"Invalid MD5 or path in checksum.tab at line {line_no}"
            )
        key = rel_path.replace("\\", "/").lower()
        if key in entries and entries[key] != md5_hex:
            raise CTXUpstreamChecksumAuditError(
                f"Conflicting duplicate MD5 entry in checksum.tab for {rel_path}"
            )
        entries[key] = md5_hex
    return entries


def _parse_daf_file_record(daf_path: Path) -> dict:
    path = Path(daf_path)
    file_size = path.stat().st_size
    if file_size < DAF_RECORD_BYTES or file_size % DAF_RECORD_BYTES != 0:
        raise CTXUpstreamChecksumAuditError(
            f"Invalid DAF file size for {path.name}: {file_size}"
        )
    with path.open("rb") as handle:
        rec = handle.read(DAF_RECORD_BYTES)

    locidw = rec[0:8].decode("ascii", errors="replace")
    locfmt = rec[88:96].decode("ascii", errors="replace").strip()
    if locidw.strip() != "DAF/SPK":
        raise CTXUpstreamChecksumAuditError(
            f"Unexpected DAF LOCIDW in {path.name}: {locidw!r}"
        )
    if locfmt == "LTL-IEEE":
        endian = "<"
    elif locfmt == "BIG-IEEE":
        endian = ">"
    else:
        raise CTXUpstreamChecksumAuditError(
            f"Unsupported DAF LOCFMT in {path.name}: {locfmt!r}"
        )

    nd, ni = struct.unpack(f"{endian}ii", rec[8:16])
    locifn = rec[16:76].decode("ascii", errors="replace").strip()
    fward, bward, free = struct.unpack(f"{endian}iii", rec[76:88])
    if nd != 2 or ni != 6:
        raise CTXUpstreamChecksumAuditError(
            f"Unexpected SPK descriptor integers (ND={nd}, NI={ni}) in {path.name}"
        )

    return {
        "filename": path.name,
        "bytes": file_size,
        "record_count": file_size // DAF_RECORD_BYTES,
        "locidw": locidw,
        "locfmt": locfmt,
        "locifn": locifn,
        "nd": nd,
        "ni": ni,
        "fward": fward,
        "bward": bward,
        "free": free,
    }


def _audit_mola_collection(mola_dir: Path) -> dict:
    xml_path = mola_dir / MOLA_COLLECTION_XML_NAME
    csv_path = mola_dir / MOLA_INVENTORY_CSV_NAME
    _verify_pinned_file(
        xml_path, MOLA_COLLECTION_XML_BYTES, MOLA_COLLECTION_XML_SHA256, "MOLA collection XML"
    )
    _verify_pinned_file(
        csv_path, MOLA_INVENTORY_CSV_BYTES, MOLA_INVENTORY_CSV_SHA256, "MOLA inventory CSV"
    )

    try:
        root = ET.fromstring(xml_path.read_bytes())
    except ET.ParseError as exc:
        raise CTXUpstreamChecksumAuditError(
            f"Failed to parse {MOLA_COLLECTION_XML_NAME}: {exc}"
        ) from exc

    logical_id = None
    records_count = None
    md5_tags = []
    for elem in root.iter():
        tag = elem.tag.split("}")[-1]
        text = (elem.text or "").strip()
        if tag == "logical_identifier" and text and logical_id is None:
            logical_id = text
        elif tag == "records" and text and records_count is None:
            try:
                records_count = int(text)
            except ValueError as exc:
                raise CTXUpstreamChecksumAuditError(
                    f"Non-integer records count in {MOLA_COLLECTION_XML_NAME}: {text}"
                ) from exc
        elif tag == "md5_checksum" and text:
            md5_tags.append(text)

    if logical_id != "urn:nasa:pds:mgs_mola_topography_derived:data_meg128":
        raise CTXUpstreamChecksumAuditError(
            f"Unexpected MOLA collection logical_identifier: {logical_id}"
        )

    csv_lines = [
        line.strip()
        for line in csv_path.read_text(encoding="ascii").splitlines()
        if line.strip()
    ]
    matching_rows = [
        line for line in csv_lines if MOLA_EXPECTED_INVENTORY_LIDVID.lower() in line.lower()
    ]
    if not matching_rows:
        raise CTXUpstreamChecksumAuditError(
            f"Missing {MOLA_EXPECTED_INVENTORY_LIDVID} in {MOLA_INVENTORY_CSV_NAME}"
        )
    status = matching_rows[0].split(",", 1)[0].strip()

    return {
        "mola_product_id": MOLA_PRODUCT_ID,
        "collection_xml_filename": MOLA_COLLECTION_XML_NAME,
        "collection_xml_bytes": MOLA_COLLECTION_XML_BYTES,
        "collection_xml_local_sha256": MOLA_COLLECTION_XML_SHA256,
        "collection_logical_identifier": logical_id,
        "collection_records_declared": records_count,
        "collection_md5_checksum_tag_count": len(md5_tags),
        "inventory_csv_filename": MOLA_INVENTORY_CSV_NAME,
        "inventory_csv_bytes": MOLA_INVENTORY_CSV_BYTES,
        "inventory_csv_local_sha256": MOLA_INVENTORY_CSV_SHA256,
        "inventory_lidvid": MOLA_EXPECTED_INVENTORY_LIDVID,
        "inventory_member_status": status,
        "upstream_sidecar_md5_published": False,
    }


def _evaluate_single_spk_states(
    spk_path: Path,
    spice_api,
    epoch_specs: tuple[tuple[str, float], ...],
) -> dict[str, dict[str, np.ndarray]]:
    absolute = str(Path(spk_path).resolve())
    loaded = False
    try:
        spice_api.furnsh(absolute)
        loaded = True
        if spice_api.ktotal("ALL") != 1 or spice_api.ktotal("SPK") != 1:
            raise CTXUpstreamChecksumAuditError(
                f"Unexpected kernel pool count while evaluating {Path(spk_path).name}"
            )
        results: dict[str, dict[str, np.ndarray]] = {}
        for label, et in epoch_specs:
            epoch_states: dict[str, np.ndarray] = {}
            for pair_key, targ, obs in DE421_COMPARISON_PAIRS:
                raw_state, _lt = spice_api.spkezr(
                    targ, et, INERTIAL_FRAME, GEOMETRIC_ABCORR, obs
                )
                arr = np.asarray(raw_state, dtype=float)
                if arr.shape != (6,) or not np.all(np.isfinite(arr)):
                    raise CTXUpstreamChecksumAuditError(
                        f"Invalid state returned for {pair_key} from {Path(spk_path).name}"
                    )
                epoch_states[pair_key] = arr
            results[label] = epoch_states
    finally:
        if loaded:
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXUpstreamChecksumAuditError(
            f"SPICE kernel pool not restored after evaluating {Path(spk_path).name}"
        )
    return results


def _compare_de421_states(
    generic_spk: Path,
    mrosp_spk: Path,
    spice_api,
    timing_convention: str,
) -> dict:
    for method in ("furnsh", "unload", "ktotal", "spkezr"):
        if not callable(getattr(spice_api, method, None)):
            raise CTXUpstreamChecksumAuditError(
                f"SPICE API missing required method: {method}"
            )

    try:
        integrator = _default_t01_integrator(timing_convention=timing_convention)
    except Exception as exc:
        raise CTXUpstreamChecksumAuditError(str(exc)) from exc

    line_count = integrator.timing.line_count
    mid_line = line_count // 2 - 1
    epoch_specs = (
        ("start", integrator.epoch_et_for_line(0)),
        ("center", integrator.epoch_et_for_line(mid_line)),
        ("end", integrator.epoch_et_for_line(line_count - 1)),
    )

    states_generic = _evaluate_single_spk_states(generic_spk, spice_api, epoch_specs)
    states_mrosp = _evaluate_single_spk_states(mrosp_spk, spice_api, epoch_specs)

    pair_max_deltas = {}
    overall_max_pos_m = 0.0
    overall_max_vel_mm_s = 0.0
    for pair_key, _targ, _obs in DE421_COMPARISON_PAIRS:
        pos_diffs = []
        vel_diffs = []
        for label, _et in epoch_specs:
            diff = states_mrosp[label][pair_key] - states_generic[label][pair_key]
            pos_diffs.append(float(np.linalg.norm(diff[:3])) * 1000.0)
            vel_diffs.append(float(np.linalg.norm(diff[3:])) * 1e6)
        max_pos_m = max(pos_diffs)
        max_vel_mm_s = max(vel_diffs)
        overall_max_pos_m = max(overall_max_pos_m, max_pos_m)
        overall_max_vel_mm_s = max(overall_max_vel_mm_s, max_vel_mm_s)
        pair_max_deltas[pair_key] = {
            "max_pos_diff_m": max_pos_m,
            "max_vel_diff_mm_s": max_vel_mm_s,
        }

    equivalent = (
        math.isfinite(overall_max_pos_m)
        and math.isfinite(overall_max_vel_mm_s)
        and overall_max_pos_m <= STATE_EQUIVALENCE_POS_TOL_M
        and overall_max_vel_mm_s <= STATE_EQUIVALENCE_VEL_TOL_MM_S
    )
    if not equivalent:
        raise CTXUpstreamChecksumAuditError(
            f"de421.bsp state divergence exceeded tolerance: "
            f"{overall_max_pos_m} m, {overall_max_vel_mm_s} mm/s"
        )

    return {
        "timing_convention": timing_convention,
        "t01_et_span_tdb_seconds": {label: et for label, et in epoch_specs},
        "pair_max_deltas": pair_max_deltas,
        "overall_max_pos_diff_m": overall_max_pos_m,
        "overall_max_vel_diff_mm_s": overall_max_vel_mm_s,
        "state_equivalent_within_tolerance": equivalent,
    }


def audit_mro_spice_upstream_checksums(
    spice_root=ROOT,
    mola_root=MOLA_ROOT,
    *,
    timing_convention: str = DEFAULT_TIMING_CONVENTION,
    spice_api=None,
) -> dict:
    """Verify 8 baseline SPICE kernels and de421.bsp copies against NAIF MROSP_1000."""
    if spice_api is None:
        import spiceypy as spice_api

    spice_base = Path(spice_root) / "mro_spice"
    kernel_root = spice_base / "kernels"
    manifest_dir = spice_base / "manifests"

    tab_path = manifest_dir / CHECKSUM_TAB_NAME
    lbl_path = manifest_dir / CHECKSUM_LBL_NAME
    mrosp_de421_path = manifest_dir / MROSP_DE421_NAME
    generic_de421_path = kernel_root / DE421_SPK_KIND / DE421_SPK_NAME

    _verify_pinned_file(tab_path, CHECKSUM_TAB_BYTES, CHECKSUM_TAB_SHA256, "checksum.tab")
    _verify_pinned_file(lbl_path, CHECKSUM_LBL_BYTES, CHECKSUM_LBL_SHA256, "checksum.lbl")
    _verify_pinned_file(
        mrosp_de421_path, MROSP_DE421_BYTES, MROSP_DE421_SHA256, "MROSP_1000 de421.bsp"
    )
    _verify_pinned_file(
        generic_de421_path, DE421_SPK_BYTES, DE421_SPK_SHA256, "generic de421.bsp"
    )

    lbl_meta = _parse_checksum_lbl(lbl_path)
    if lbl_meta["file_records"] != CHECKSUM_TAB_EXPECTED_ROWS:
        raise CTXUpstreamChecksumAuditError(
            f"checksum.lbl FILE_RECORDS mismatch: {lbl_meta['file_records']}"
        )
    manifest = _parse_checksum_tab(tab_path, expected_rows=lbl_meta["file_records"])

    baseline_results = []
    for kind, filename, expected_size, expected_sha in KERNELS:
        kpath = kernel_root / kind / filename
        _verify_pinned_file(kpath, expected_size, expected_sha, f"kernel {filename}")
        rel_path = f"data/{kind}/{filename}"
        upstream_md5 = manifest.get(rel_path.lower())
        if upstream_md5 is None:
            raise CTXUpstreamChecksumAuditError(
                f"Baseline kernel missing from checksum.tab: {rel_path}"
            )
        local_md5 = _file_md5(kpath)
        if local_md5 != upstream_md5:
            raise CTXUpstreamChecksumAuditError(
                f"MD5 mismatch for {rel_path}: local={local_md5}, upstream={upstream_md5}"
            )
        baseline_results.append(
            {
                "kind": kind,
                "filename": filename,
                "bytes": expected_size,
                "local_sha256": expected_sha,
                "local_md5": local_md5,
                "upstream_md5": upstream_md5,
                "manifest_path": rel_path,
                "matches_mrosp1000_md5": True,
            }
        )

    de421_manifest_path = "data/spk/de421.bsp"
    upstream_de421_md5 = manifest.get(de421_manifest_path)
    if upstream_de421_md5 is None:
        raise CTXUpstreamChecksumAuditError(
            f"de421.bsp entry missing from checksum.tab: {de421_manifest_path}"
        )

    mrosp_local_md5 = _file_md5(mrosp_de421_path)
    generic_local_md5 = _file_md5(generic_de421_path)
    if mrosp_local_md5 != upstream_de421_md5:
        raise CTXUpstreamChecksumAuditError(
            f"MROSP_1000 de421.bsp MD5 mismatch: local={mrosp_local_md5}, "
            f"upstream={upstream_de421_md5}"
        )

    generic_daf = _parse_daf_file_record(generic_de421_path)
    mrosp_daf = _parse_daf_file_record(mrosp_de421_path)
    endian_shift_verified = (
        generic_daf["record_count"] == mrosp_daf["record_count"]
        and generic_daf["locfmt"] == "LTL-IEEE"
        and mrosp_daf["locfmt"] == "BIG-IEEE"
        and mrosp_daf["fward"] - generic_daf["fward"] == 1
        and mrosp_daf["bward"] - generic_daf["bward"] == 1
        and mrosp_daf["free"] - generic_daf["free"] == DAF_RECORD_BYTES // 8
    )

    state_comparison = _compare_de421_states(
        generic_de421_path, mrosp_de421_path, spice_api, timing_convention
    )
    mola_audit = _audit_mola_collection(Path(mola_root))

    spk_matches = all(
        r["matches_mrosp1000_md5"] for r in baseline_results if r["kind"] == "spk"
    )
    pck_matches = all(
        r["matches_mrosp1000_md5"] for r in baseline_results if r["kind"] == "pck"
    )

    return {
        "audit_kind": "mro_spice_upstream_checksum_audit",
        "product_id": PRODUCT_ID,
        "manifest": {
            "volume_id": lbl_meta["volume_id"],
            "checksum_tab_filename": CHECKSUM_TAB_NAME,
            "checksum_tab_bytes": CHECKSUM_TAB_BYTES,
            "checksum_tab_local_sha256": CHECKSUM_TAB_SHA256,
            "checksum_lbl_filename": CHECKSUM_LBL_NAME,
            "checksum_lbl_bytes": CHECKSUM_LBL_BYTES,
            "checksum_lbl_local_sha256": CHECKSUM_LBL_SHA256,
            "product_creation_time": lbl_meta["product_creation_time"],
            "file_records": lbl_meta["file_records"],
            "entries_parsed": len(manifest),
        },
        "baseline_kernels": baseline_results,
        "de421_comparison": {
            "manifest_path": de421_manifest_path,
            "upstream_mrosp1000_md5": upstream_de421_md5,
            "mrosp1000_copy": {
                "filename": MROSP_DE421_NAME,
                "bytes": MROSP_DE421_BYTES,
                "local_sha256": MROSP_DE421_SHA256,
                "local_md5": mrosp_local_md5,
                "matches_mrosp1000_md5": True,
                "daf_header": mrosp_daf,
            },
            "generic_copy": {
                "filename": DE421_SPK_NAME,
                "bytes": DE421_SPK_BYTES,
                "local_sha256": DE421_SPK_SHA256,
                "local_md5": generic_local_md5,
                "matches_mrosp1000_md5": generic_local_md5 == upstream_de421_md5,
                "daf_header": generic_daf,
            },
            "fward_delta": mrosp_daf["fward"] - generic_daf["fward"],
            "bward_delta": mrosp_daf["bward"] - generic_daf["bward"],
            "free_double_word_delta": mrosp_daf["free"] - generic_daf["free"],
            "state_equivalence": state_comparison,
        },
        "mola_collection_audit": mola_audit,
        "mrosp1000_checksum_manifest_local_fingerprints_verified": True,
        "independent_nasa_baseline_8_md5_verified": len(baseline_results) == len(KERNELS),
        "independent_nasa_spk_checksum_verified": spk_matches,
        "independent_nasa_pck_checksum_verified": pck_matches,
        "independent_nasa_de421_mrosp1000_checksum_verified": True,
        "independent_nasa_de421_generic_checksum_verified": (
            generic_local_md5 == upstream_de421_md5
        ),
        "de421_generic_vs_mrosp1000_endian_shift_verified": endian_shift_verified,
        "de421_generic_vs_mrosp1000_state_equivalent": state_comparison[
            "state_equivalent_within_tolerance"
        ],
        "mola_meg128_collection_inventory_checked": True,
        "independent_nasa_mola_checksum_verified": False,
        "manifest_detached_signature_verified": False,
        "archived_footprint_parity_verified": False,
        "archived_illumination_parity_verified": False,
        "archived_ga_variant_planetographic_verified": False,
        "archived_derivation_method_verified": False,
        "ctx_mola_alignment_verified": False,
        "mars_fixed_geometry_verified": False,
        "independent_trajectory_accuracy_verified": False,
        "independent_pointing_accuracy_verified": False,
        "physical_timing_validated": False,
        "historical_calibration_validated": False,
        "isis_execution_verified": False,
        "scientific_processing_approved": False,
    }


def main() -> None:
    print(json.dumps(audit_mro_spice_upstream_checksums(), indent=2))


if __name__ == "__main__":
    main()