"""Offline tests for NASA/NAIF MROSP_1000 checksum and MOLA collection audit."""

import hashlib
import struct
from pathlib import Path

import numpy as np
import pytest

from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline import mro_spice_upstream_checksum_audit as up_mod
from src.pipeline.mro_spice_upstream_checksum_audit import (
    CTXUpstreamChecksumAuditError,
    _audit_mola_collection,
    _compare_de421_states,
    _file_md5,
    _parse_checksum_lbl,
    _parse_checksum_tab,
    _parse_daf_file_record,
    audit_mro_spice_upstream_checksums,
)


def _md5_bytes(payload: bytes) -> str:
    return hashlib.md5(payload).hexdigest()


def _make_daf_bytes(
    *,
    locidw: bytes = b"DAF/SPK ",
    locfmt: str = "LTL-IEEE",
    nd: int = 2,
    ni: int = 6,
    fward: int = 4,
    bward: int = 4,
    free: int = 2098645,
    locifn: bytes = b"NIO2SPK",
    total_bytes: int = 1024,
) -> bytes:
    endian = ">" if locfmt == "BIG-IEEE" else "<"
    rec = bytearray(total_bytes)
    rec[0:8] = locidw.ljust(8, b" ")[:8]
    rec[8:16] = struct.pack(f"{endian}ii", nd, ni)
    rec[16:76] = locifn.ljust(60, b" ")[:60]
    rec[76:88] = struct.pack(f"{endian}iii", fward, bward, free)
    rec[88:96] = locfmt.encode("ascii").ljust(8, b" ")[:8]
    return bytes(rec)


def _make_checksum_lbl(
    *,
    volume_id: str = "MROSP_1000",
    file_records: str = "9",
    record_bytes: str = "76",
    creation_time: str = "2026-11-24T12:40:07",
    include_volume_id: bool = True,
) -> str:
    lines = [
        "PDS_VERSION_ID        = PDS3",
        'RECORD_TYPE           = "FIXED_LENGTH"',
        f"FILE_RECORDS          = {file_records}",
        f"RECORD_BYTES          = {record_bytes}",
        '^TABLE                = "checksum.tab"',
    ]
    if include_volume_id:
        lines.append(f'VOLUME_ID             = "{volume_id}"')
    lines.extend(
        [
            f"PRODUCT_CREATION_TIME = {creation_time}",
            "END",
        ]
    )
    return "\n".join(lines) + "\n"


def _make_mola_xml(
    *,
    lid: str = "urn:nasa:pds:mgs_mola_topography_derived:data_meg128",
    records: str = "48",
    extra_md5: str | None = None,
) -> str:
    md5_elem = f"    <md5_checksum>{extra_md5}</md5_checksum>\n" if extra_md5 else ""
    return (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        '<Product_Collection xmlns="http://pds.nasa.gov/pds4/pds/v1">\n'
        "  <Identification_Area>\n"
        f"    <logical_identifier>{lid}</logical_identifier>\n"
        "  </Identification_Area>\n"
        "  <File_Area_Inventory>\n"
        "    <Inventory>\n"
        f"      <records>{records}</records>\n"
        f"{md5_elem}"
        "    </Inventory>\n"
        "  </File_Area_Inventory>\n"
        "</Product_Collection>\n"
    )


class _FakeSpice:
    def __init__(
        self,
        *,
        extra_all: int = 0,
        spk_delta: int = 0,
        leak_on_unload: bool = False,
        bad_shape: bool = False,
        nan_state: bool = False,
        diverge_mrosp: bool = False,
        fail_spkezr: bool = False,
    ):
        self.loaded: list[str] = []
        self.furnished: list[str] = []
        self.unloaded: list[str] = []
        self.extra_all = extra_all
        self.spk_delta = spk_delta
        self.leak_on_unload = leak_on_unload
        self.bad_shape = bad_shape
        self.nan_state = nan_state
        self.diverge_mrosp = diverge_mrosp
        self.fail_spkezr = fail_spkezr

    def furnsh(self, path: str) -> None:
        self.loaded.append(path)
        self.furnished.append(path)

    def unload(self, path: str) -> None:
        self.unloaded.append(path)
        if not self.leak_on_unload and path in self.loaded:
            self.loaded.remove(path)

    def ktotal(self, kind: str) -> int:
        if kind == "ALL":
            return len(self.loaded) + self.extra_all
        if kind == "SPK":
            spk_count = sum(1 for p in self.loaded if Path(p).suffix == ".bsp")
            return spk_count + self.spk_delta
        raise AssertionError(f"Unexpected ktotal kind: {kind}")

    def spkezr(self, targ: str, et: float, ref: str, abcorr: str, obs: str):
        assert ref == "J2000" and abcorr == "NONE"
        if self.fail_spkezr:
            raise RuntimeError("simulated spkezr failure")
        if self.bad_shape:
            return np.zeros(3, dtype=float), 0.0
        base = float(int(targ) * 10 + int(obs)) + et * 1e-9
        st = np.array([base, base + 1.0, base + 2.0, 0.1, -0.2, 0.3], dtype=float)
        if self.nan_state:
            st[0] = float("nan")
        if self.diverge_mrosp and self.loaded and Path(self.loaded[-1]).name == up_mod.MROSP_DE421_NAME:
            st[0] += 0.01  # 10 m shift
        return st, 1.0


def _setup_fixture_tree(
    tmp_path: Path,
    monkeypatch,
    *,
    generic_matches_mrosp: bool = False,
    corrupt_baseline_md5: bool = False,
    omit_baseline_entry: bool = False,
    omit_de421_entry: bool = False,
    corrupt_mrosp_md5: bool = False,
    lbl_file_records: int | None = None,
) -> tuple[Path, Path, int]:
    spice_root = tmp_path / "spice"
    spice_base = spice_root / "mro_spice"
    kernel_root = spice_base / "kernels"
    manifest_dir = spice_base / "manifests"
    manifest_dir.mkdir(parents=True, exist_ok=True)

    tab_lines: list[str] = []
    for idx, (kind, filename, _size, _sha) in enumerate(up_mod.KERNELS):
        kpath = kernel_root / kind / filename
        kpath.parent.mkdir(parents=True, exist_ok=True)
        payload = f"baseline-{kind}-{filename}".encode("ascii")
        kpath.write_bytes(payload)
        md5_hex = _md5_bytes(payload)
        if corrupt_baseline_md5 and idx == 0:
            md5_hex = "0" * 32
        if not (omit_baseline_entry and idx == 0):
            tab_lines.append(f"{md5_hex}  data/{kind}/{filename:<40s}")

    mrosp_bytes = _make_daf_bytes(
        locfmt="BIG-IEEE", fward=5, bward=5, free=2098773
    )
    generic_bytes = (
        mrosp_bytes
        if generic_matches_mrosp
        else _make_daf_bytes(locfmt="LTL-IEEE", fward=4, bward=4, free=2098645)
    )

    mrosp_path = manifest_dir / up_mod.MROSP_DE421_NAME
    mrosp_path.write_bytes(mrosp_bytes)

    generic_path = kernel_root / up_mod.DE421_SPK_KIND / up_mod.DE421_SPK_NAME
    generic_path.parent.mkdir(parents=True, exist_ok=True)
    generic_path.write_bytes(generic_bytes)

    de421_md5 = "f" * 32 if corrupt_mrosp_md5 else _md5_bytes(mrosp_bytes)
    if not omit_de421_entry:
        tab_lines.append(f"{de421_md5}  data/spk/de421.bsp{' ' * 24}")

    row_count = len(tab_lines)
    (manifest_dir / up_mod.CHECKSUM_TAB_NAME).write_text(
        "\n".join(tab_lines) + "\n", encoding="ascii", newline="\n"
    )
    declared_rows = row_count if lbl_file_records is None else lbl_file_records
    (manifest_dir / up_mod.CHECKSUM_LBL_NAME).write_text(
        _make_checksum_lbl(file_records=str(declared_rows)),
        encoding="ascii",
        newline="\n",
    )

    mola_root = tmp_path / "mola_meg128"
    mola_root.mkdir(parents=True, exist_ok=True)
    (mola_root / up_mod.MOLA_COLLECTION_XML_NAME).write_text(
        _make_mola_xml(), encoding="ascii", newline="\n"
    )
    csv_text = (
        "\n"
        f"P,{up_mod.MOLA_EXPECTED_INVENTORY_LIDVID}\n"
        "P,urn:nasa:pds:mgs_mola_topography_derived:data_meg128:megt44n000hb::1.1\n"
    )
    (mola_root / up_mod.MOLA_INVENTORY_CSV_NAME).write_text(
        csv_text, encoding="ascii", newline="\n"
    )

    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    monkeypatch.setattr(up_mod, "CHECKSUM_TAB_EXPECTED_ROWS", row_count)
    return spice_root, mola_root, row_count


def test_checksum_label_tab_and_daf_parsers(tmp_path):
    lbl_ok = tmp_path / "checksum.lbl"
    lbl_ok.write_text(_make_checksum_lbl(file_records="2"), encoding="ascii", newline="\n")
    meta = _parse_checksum_lbl(lbl_ok)
    assert meta["volume_id"] == "MROSP_1000"
    assert meta["file_records"] == 2
    assert meta["record_bytes"] == 76

    lbl_missing = tmp_path / "missing.lbl"
    lbl_missing.write_text(_make_checksum_lbl(include_volume_id=False), encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="missing required key: VOLUME_ID"):
        _parse_checksum_lbl(lbl_missing)

    lbl_nonint = tmp_path / "nonint.lbl"
    lbl_nonint.write_text(_make_checksum_lbl(file_records="abc"), encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="non-integer"):
        _parse_checksum_lbl(lbl_nonint)

    lbl_bad_vol = tmp_path / "bad_vol.lbl"
    lbl_bad_vol.write_text(_make_checksum_lbl(volume_id="OTHER_1000"), encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unexpected VOLUME_ID"):
        _parse_checksum_lbl(lbl_bad_vol)

    lbl_bad_rec = tmp_path / "bad_rec.lbl"
    lbl_bad_rec.write_text(_make_checksum_lbl(record_bytes="80"), encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unexpected RECORD_BYTES"):
        _parse_checksum_lbl(lbl_bad_rec)

    # checksum.tab parsing and duplicate handling
    d1 = "a" * 32
    d2 = "b" * 32
    tab_ok = tmp_path / "ok.tab"
    tab_ok.write_text(
        f"{d1}  data/lsk/naif0012.tls\n"
        f"{d1}  data/lsk/naif0012.tls\n",
        encoding="ascii",
        newline="\n",
    )
    entries = _parse_checksum_tab(tab_ok, expected_rows=2)
    assert entries == {"data/lsk/naif0012.tls": d1}
    assert _file_md5(tab_ok) == _md5_bytes(tab_ok.read_bytes())

    with pytest.raises(CTXUpstreamChecksumAuditError, match="row count mismatch"):
        _parse_checksum_tab(tab_ok, expected_rows=3)

    tab_short = tmp_path / "short.tab"
    tab_short.write_text("too short\n", encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Malformed checksum.tab"):
        _parse_checksum_tab(tab_short)

    tab_bad_md5 = tmp_path / "bad_md5.tab"
    tab_bad_md5.write_text(f"{'z' * 32}  data/lsk/naif0012.tls\n", encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Invalid MD5"):
        _parse_checksum_tab(tab_bad_md5)

    tab_dup_conflict = tmp_path / "dup.tab"
    tab_dup_conflict.write_text(
        f"{d1}  data/lsk/naif0012.tls\n{d2}  data/lsk/naif0012.tls\n",
        encoding="ascii",
        newline="\n",
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Conflicting duplicate MD5"):
        _parse_checksum_tab(tab_dup_conflict)

    # DAF file record parsing
    daf_ltl = tmp_path / "ltl.bsp"
    daf_ltl.write_bytes(_make_daf_bytes(locfmt="LTL-IEEE", fward=4, bward=4, free=2098645))
    info_ltl = _parse_daf_file_record(daf_ltl)
    assert info_ltl["locfmt"] == "LTL-IEEE" and info_ltl["fward"] == 4

    daf_big = tmp_path / "big.bsp"
    daf_big.write_bytes(_make_daf_bytes(locfmt="BIG-IEEE", fward=5, bward=5, free=2098773))
    info_big = _parse_daf_file_record(daf_big)
    assert info_big["locfmt"] == "BIG-IEEE" and info_big["fward"] == 5

    daf_bad_size = tmp_path / "badsize.bsp"
    daf_bad_size.write_bytes(b"\x00" * 512)
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Invalid DAF file size"):
        _parse_daf_file_record(daf_bad_size)

    daf_bad_id = tmp_path / "badid.bsp"
    daf_bad_id.write_bytes(_make_daf_bytes(locidw=b"DAF/CK  "))
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unexpected DAF LOCIDW"):
        _parse_daf_file_record(daf_bad_id)

    daf_bad_fmt = tmp_path / "badfmt.bsp"
    daf_bad_fmt.write_bytes(_make_daf_bytes(locfmt="VAX-GFLT"))
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unsupported DAF LOCFMT"):
        _parse_daf_file_record(daf_bad_fmt)

    daf_bad_ndni = tmp_path / "badndni.bsp"
    daf_bad_ndni.write_bytes(_make_daf_bytes(nd=3, ni=5))
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unexpected SPK descriptor"):
        _parse_daf_file_record(daf_bad_ndni)


def test_mola_collection_audit_and_error_paths(tmp_path, monkeypatch):
    monkeypatch.setattr(t01_audit, "verify_kernel", lambda path, size, sha: None)
    mola_dir = tmp_path / "mola"
    mola_dir.mkdir()
    xml_path = mola_dir / up_mod.MOLA_COLLECTION_XML_NAME
    csv_path = mola_dir / up_mod.MOLA_INVENTORY_CSV_NAME

    xml_path.write_text(_make_mola_xml(extra_md5="a" * 32), encoding="ascii", newline="\n")
    csv_path.write_text(
        f"P,{up_mod.MOLA_EXPECTED_INVENTORY_LIDVID}\n", encoding="ascii", newline="\n"
    )
    res = _audit_mola_collection(mola_dir)
    assert res["collection_md5_checksum_tag_count"] == 1
    assert res["inventory_member_status"] == "P"
    assert res["upstream_sidecar_md5_published"] is False

    xml_path.write_text("<broken", encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Failed to parse"):
        _audit_mola_collection(mola_dir)

    xml_path.write_text(_make_mola_xml(records="NaN"), encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Non-integer records"):
        _audit_mola_collection(mola_dir)

    xml_path.write_text(
        _make_mola_xml(lid="urn:nasa:pds:wrong"), encoding="ascii", newline="\n"
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Unexpected MOLA collection"):
        _audit_mola_collection(mola_dir)

    xml_path.write_text(_make_mola_xml(), encoding="ascii", newline="\n")
    csv_path.write_text("P,urn:nasa:pds:other::1.0\n", encoding="ascii", newline="\n")
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Missing"):
        _audit_mola_collection(mola_dir)


def test_audit_mro_spice_upstream_checksums_end_to_end_and_flags(tmp_path, monkeypatch):
    spice_root, mola_root, row_count = _setup_fixture_tree(tmp_path, monkeypatch)
    fake = _FakeSpice()

    report = audit_mro_spice_upstream_checksums(
        spice_root=spice_root, mola_root=mola_root, spice_api=fake
    )

    assert fake.ktotal("ALL") == 0
    assert len(fake.furnished) == 2
    assert fake.unloaded == fake.furnished
    assert report["audit_kind"] == "mro_spice_upstream_checksum_audit"
    assert report["manifest"]["entries_parsed"] == row_count
    assert len(report["baseline_kernels"]) == len(up_mod.KERNELS)
    assert all(k["matches_mrosp1000_md5"] for k in report["baseline_kernels"])

    de_cmp = report["de421_comparison"]
    assert de_cmp["mrosp1000_copy"]["matches_mrosp1000_md5"] is True
    assert de_cmp["generic_copy"]["matches_mrosp1000_md5"] is False
    assert de_cmp["fward_delta"] == 1
    assert de_cmp["bward_delta"] == 1
    assert de_cmp["free_double_word_delta"] == 128
    assert de_cmp["state_equivalence"]["overall_max_pos_diff_m"] == 0.0
    assert de_cmp["state_equivalence"]["overall_max_vel_diff_mm_s"] == 0.0
    assert report["mola_collection_audit"]["collection_md5_checksum_tag_count"] == 0

    # 8 True flags
    assert report["mrosp1000_checksum_manifest_local_fingerprints_verified"] is True
    assert report["independent_nasa_baseline_8_md5_verified"] is True
    assert report["independent_nasa_spk_checksum_verified"] is True
    assert report["independent_nasa_pck_checksum_verified"] is True
    assert report["independent_nasa_de421_mrosp1000_checksum_verified"] is True
    assert report["de421_generic_vs_mrosp1000_endian_shift_verified"] is True
    assert report["de421_generic_vs_mrosp1000_state_equivalent"] is True
    assert report["mola_meg128_collection_inventory_checked"] is True

    # 15 False flags
    assert report["independent_nasa_de421_generic_checksum_verified"] is False
    assert report["independent_nasa_mola_checksum_verified"] is False
    assert report["manifest_detached_signature_verified"] is False
    assert report["archived_footprint_parity_verified"] is False
    assert report["archived_illumination_parity_verified"] is False
    assert report["archived_ga_variant_planetographic_verified"] is False
    assert report["archived_derivation_method_verified"] is False
    assert report["ctx_mola_alignment_verified"] is False
    assert report["mars_fixed_geometry_verified"] is False
    assert report["independent_trajectory_accuracy_verified"] is False
    assert report["independent_pointing_accuracy_verified"] is False
    assert report["physical_timing_validated"] is False
    assert report["historical_calibration_validated"] is False
    assert report["isis_execution_verified"] is False
    assert report["scientific_processing_approved"] is False

    # Branch where generic copy matches MROSP_1000 byte-for-byte
    match_dir = tmp_path / "match_case"
    s2, m2, _ = _setup_fixture_tree(
        match_dir, monkeypatch, generic_matches_mrosp=True
    )
    rep_match = audit_mro_spice_upstream_checksums(
        spice_root=s2, mola_root=m2, spice_api=_FakeSpice()
    )
    assert rep_match["independent_nasa_de421_generic_checksum_verified"] is True
    assert rep_match["de421_generic_vs_mrosp1000_endian_shift_verified"] is False


def test_defensive_state_manifest_and_verification_errors(tmp_path, monkeypatch):
    spice_root, mola_root, _ = _setup_fixture_tree(tmp_path / "base", monkeypatch)
    manifest_dir = spice_root / "mro_spice" / "manifests"
    kernel_root = spice_root / "mro_spice" / "kernels"
    gen_spk = kernel_root / up_mod.DE421_SPK_KIND / up_mod.DE421_SPK_NAME
    mrosp_spk = manifest_dir / up_mod.MROSP_DE421_NAME

    class _MissingSpkezr(_FakeSpice):
        spkezr = None  # type: ignore[assignment]

    with pytest.raises(CTXUpstreamChecksumAuditError, match="missing required method"):
        _compare_de421_states(gen_spk, mrosp_spk, _MissingSpkezr(), "modeled_center")

    with pytest.raises(CTXUpstreamChecksumAuditError):
        _compare_de421_states(gen_spk, mrosp_spk, _FakeSpice(), "bad_timing")

    for bad_spice, pattern in (
        (_FakeSpice(extra_all=1), "Unexpected kernel pool count"),
        (_FakeSpice(spk_delta=1), "Unexpected kernel pool count"),
        (_FakeSpice(bad_shape=True), "Invalid state returned"),
        (_FakeSpice(nan_state=True), "Invalid state returned"),
        (_FakeSpice(leak_on_unload=True), "SPICE kernel pool not restored"),
        (_FakeSpice(diverge_mrosp=True), "state divergence exceeded tolerance"),
    ):
        with pytest.raises(CTXUpstreamChecksumAuditError, match=pattern):
            _compare_de421_states(gen_spk, mrosp_spk, bad_spice, "modeled_center")

    failing_spice = _FakeSpice(fail_spkezr=True)
    with pytest.raises(RuntimeError, match="simulated spkezr failure"):
        _compare_de421_states(gen_spk, mrosp_spk, failing_spice, "modeled_center")
    assert failing_spice.ktotal("ALL") == 0

    # Manifest / checksum / baseline guards
    s_lbl, m_lbl, _ = _setup_fixture_tree(
        tmp_path / "lbl_mismatch", monkeypatch, lbl_file_records=99
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="FILE_RECORDS mismatch"):
        audit_mro_spice_upstream_checksums(
            spice_root=s_lbl, mola_root=m_lbl, spice_api=_FakeSpice()
        )

    s_miss_b, m_miss_b, _ = _setup_fixture_tree(
        tmp_path / "miss_base", monkeypatch, omit_baseline_entry=True
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="Baseline kernel missing"):
        audit_mro_spice_upstream_checksums(
            spice_root=s_miss_b, mola_root=m_miss_b, spice_api=_FakeSpice()
        )

    s_bad_b, m_bad_b, _ = _setup_fixture_tree(
        tmp_path / "bad_base", monkeypatch, corrupt_baseline_md5=True
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="MD5 mismatch for data/"):
        audit_mro_spice_upstream_checksums(
            spice_root=s_bad_b, mola_root=m_bad_b, spice_api=_FakeSpice()
        )

    s_miss_d, m_miss_d, _ = _setup_fixture_tree(
        tmp_path / "miss_de421", monkeypatch, omit_de421_entry=True
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="de421.bsp entry missing"):
        audit_mro_spice_upstream_checksums(
            spice_root=s_miss_d, mola_root=m_miss_d, spice_api=_FakeSpice()
        )

    s_bad_d, m_bad_d, _ = _setup_fixture_tree(
        tmp_path / "bad_de421", monkeypatch, corrupt_mrosp_md5=True
    )
    with pytest.raises(CTXUpstreamChecksumAuditError, match="MROSP_1000 de421.bsp MD5 mismatch"):
        audit_mro_spice_upstream_checksums(
            spice_root=s_bad_d, mola_root=m_bad_d, spice_api=_FakeSpice()
        )

    # Pinned file verification and symlink rejection
    with monkeypatch.context() as mp:
        def _fail_verify(path, size, sha):
            if Path(path).name == up_mod.CHECKSUM_TAB_NAME:
                raise ValueError("bad manifest sha")

        mp.setattr(t01_audit, "verify_kernel", _fail_verify)
        with pytest.raises(CTXUpstreamChecksumAuditError, match="bad manifest sha"):
            audit_mro_spice_upstream_checksums(
                spice_root=spice_root, mola_root=mola_root, spice_api=_FakeSpice()
            )

    with monkeypatch.context() as mp:
        mp.setattr(
            Path, "is_symlink", lambda self: self.name == up_mod.CHECKSUM_TAB_NAME
        )
        with pytest.raises(CTXUpstreamChecksumAuditError, match="Symbolic-link"):
            audit_mro_spice_upstream_checksums(
                spice_root=spice_root, mola_root=mola_root, spice_api=_FakeSpice()
            )