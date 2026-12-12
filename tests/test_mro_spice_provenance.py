"""Offline regression tests for MRO SPICE geometry provenance."""

import hashlib
from datetime import datetime
from pathlib import Path

import pytest

from src.pipeline import mro_spice_provenance as spice


# --------------------------------------------------
# Synthetic fixture builders
# --------------------------------------------------

def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def make_label(
    filename="mro_psp1.bsp",
    kernel_type="SPK",
    overrides=None,
    extra_lines=(),
    terminator="END",
):
    fields = {
        "PDS_VERSION_ID": "PDS3",
        "DATA_SET_ID": '"MRO-M-SPICE-6-V1.0"',
        "PRODUCT_ID": f'"{filename}"',
        "KERNEL_TYPE_ID": kernel_type,
        "TARGET_NAME": "MARS",
        "START_TIME": "2006-09-01T00:00:00",
        "STOP_TIME": "2007-05-01T00:00:00",
    }

    fields.update(overrides or {})

    lines = [
        f"{key} = {value}"
        for key, value in fields.items()
    ]

    lines.extend(extra_lines)
    lines.append(terminator)

    return ("\r\n".join(lines) + "\r\n").encode("ascii")


def write_sample(tmp_path, filename, raw):
    path = tmp_path / filename
    path.write_bytes(raw)
    return path


def make_meta(references):
    lines = [
        "KPL/MK",
        r"\begindata",
        "KERNELS_TO_LOAD = (",
    ]

    lines.extend(
        f"'{reference}'"
        for reference in references
    )

    lines.extend([
        ")",
        r"\begintext",
    ])

    return ("\n".join(lines) + "\n").encode("ascii")


def dependencies():
    return [
        "$KERNELS/lsk/naif0012.tls",
        "$KERNELS/pck/pck00011.tpc",
        "$KERNELS/sclk/mro_sclkscet_00094_65536.tsc",
        "$KERNELS/fk/mro_v16.tf",
        "$KERNELS/ik/mro_ctx_v11.ti",
    ]


# --------------------------------------------------
# Fingerprint verification
# --------------------------------------------------

def test_accepts_correct_fingerprint(tmp_path):
    raw = b"synthetic SPICE metadata"

    path = write_sample(
        tmp_path, "sample.lbl", raw
    )

    assert spice.read_pinned(path, digest(raw)) == raw


def test_rejects_modified_fingerprint(tmp_path):
    raw = b"synthetic SPICE metadata"

    path = write_sample(
        tmp_path, "sample.lbl", raw
    )

    path.write_bytes(raw + b"modified")

    with pytest.raises(
        ValueError,
        match="SHA-256 mismatch",
    ):
        spice.read_pinned(path, digest(raw))


# --------------------------------------------------
# Detached PDS3 label verification
# --------------------------------------------------

def test_accepts_valid_spk_label(tmp_path):
    raw = make_label()

    path = write_sample(
        tmp_path, "mro_psp1.lbl", raw
    )

    result = spice.read_label(
        path,
        digest(raw),
        "mro_psp1.bsp",
        "SPK",
    )

    assert result["filename"] == "mro_psp1.bsp"
    assert result["kernel_type_id"] == "SPK"
    assert result["label_sha256"] == digest(raw)
    assert result["start_datetime"] < result["stop_datetime"]


def test_accepts_valid_ck_label_without_pointer(tmp_path):
    filename = "mro_sc_psp_061003_061009.bc"

    raw = make_label(
        filename=filename,
        kernel_type="CK",
    )

    path = write_sample(
        tmp_path, "sample_ck.lbl", raw
    )

    result = spice.read_label(
        path,
        digest(raw),
        filename,
        "CK",
    )

    assert result["kernel_type_id"] == "CK"
    assert result["filename"] == filename


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        (
            {"PDS_VERSION_ID": "PDS4"},
            "Unexpected PDS version",
        ),
        (
            {"DATA_SET_ID": '"WRONG"'},
            "Unexpected SPICE dataset",
        ),
        (
            {"PRODUCT_ID": '"WRONG.bsp"'},
            "Kernel product identity mismatch",
        ),
        (
            {"KERNEL_TYPE_ID": "CK"},
            "Kernel type mismatch",
        ),
        (
            {"TARGET_NAME": "EARTH"},
            "Unexpected SPICE target",
        ),
    ],
)
def test_rejects_invalid_label_metadata(
    tmp_path, overrides, message
):
    raw = make_label(overrides=overrides)

    path = write_sample(
        tmp_path, "invalid.lbl", raw
    )

    with pytest.raises(ValueError, match=message):
        spice.read_label(
            path,
            digest(raw),
            "mro_psp1.bsp",
            "SPK",
        )


def test_rejects_reversed_kernel_time_window(tmp_path):
    raw = make_label(overrides={
        "START_TIME": "2007-05-02T00:00:00",
        "STOP_TIME": "2007-05-01T00:00:00",
    })

    path = write_sample(
        tmp_path, "invalid_time.lbl", raw
    )

    with pytest.raises(
        ValueError,
        match="Invalid kernel label time interval",
    ):
        spice.read_label(
            path,
            digest(raw),
            "mro_psp1.bsp",
            "SPK",
        )


def test_rejects_duplicate_kernel_product_id(tmp_path):
    raw = make_label(
        extra_lines=[
            'PRODUCT_ID = "mro_psp1.bsp"',
        ]
    )

    path = write_sample(
        tmp_path, "duplicate.lbl", raw
    )

    with pytest.raises(ValueError):
        spice.read_label(
            path,
            digest(raw),
            "mro_psp1.bsp",
            "SPK",
        )


def test_rejects_missing_label_terminator(tmp_path):
    raw = make_label(terminator="FIN")

    path = write_sample(
        tmp_path, "missing_end.lbl", raw
    )

    with pytest.raises(
        ValueError,
        match="Missing PDS3 END",
    ):
        spice.read_label(
            path,
            digest(raw),
            "mro_psp1.bsp",
            "SPK",
        )


# --------------------------------------------------
# Meta-kernel verification
# --------------------------------------------------

def test_accepts_valid_meta_kernel(tmp_path):
    references = dependencies() + [
        "$KERNELS/spk/mro_psp1.bsp",
        "$KERNELS/ck/mro_sc_psp_061003_061009.bc",
    ]

    raw = make_meta(references)

    path = write_sample(
        tmp_path, "synthetic.tm", raw
    )

    result = spice.read_meta_kernel(
        path, digest(raw)
    )

    assert result["filename"] == "synthetic.tm"
    assert result["sha256"] == digest(raw)
    assert result["references"] == references


def test_rejects_invalid_meta_header(tmp_path):
    raw = make_meta(dependencies()).replace(
        b"KPL/MK", b"INVALID", 1
    )

    path = write_sample(
        tmp_path, "invalid.tm", raw
    )

    with pytest.raises(
        ValueError,
        match="Invalid meta-kernel header",
    ):
        spice.read_meta_kernel(
            path, digest(raw)
        )


def test_rejects_missing_meta_data_section(tmp_path):
    raw = make_meta(dependencies()).replace(
        b"\\begindata",
        b"\\begintext",
        1,
    )

    path = write_sample(
        tmp_path, "missing_data.tm", raw
    )

    with pytest.raises(
        ValueError,
        match="Missing meta-kernel data section",
    ):
        spice.read_meta_kernel(
            path, digest(raw)
        )


def test_rejects_duplicate_meta_reference(tmp_path):
    references = dependencies()

    raw = make_meta(
        references + [references[0]]
    )

    path = write_sample(
        tmp_path, "duplicate.tm", raw
    )

    with pytest.raises(
        ValueError,
        match="Duplicate kernel reference",
    ):
        spice.read_meta_kernel(
            path, digest(raw)
        )


def test_rejects_missing_kernel_inventory(tmp_path):
    raw = (
        "KPL/MK\n"
        "\\begindata\n"
        "UNRELATED = ( 'value' )\n"
        "\\begintext\n"
    ).encode("ascii")

    path = write_sample(
        tmp_path, "missing_inventory.tm", raw
    )

    with pytest.raises(
        ValueError,
        match="Unexpected kernel-load inventory",
    ):
        spice.read_meta_kernel(
            path, digest(raw)
        )


# --------------------------------------------------
# Supporting kernel dependency checks
# --------------------------------------------------

def test_extracts_supporting_dependencies():
    result = spice.inspect_dependencies({
        "references": dependencies()
    })

    assert result["lsk"].endswith("naif0012.tls")
    assert result["pck"].endswith("pck00011.tpc")
    assert result["fk"].endswith("mro_v16.tf")
    assert result["ctx_ik"].endswith("mro_ctx_v11.ti")
    assert result["sclk"].endswith(
        "mro_sclkscet_00094_65536.tsc"
    )


def test_rejects_missing_frame_kernel():
    references = [
        item for item in dependencies()
        if "/fk/" not in item
    ]

    with pytest.raises(
        ValueError,
        match="Expected one fk dependency",
    ):
        spice.inspect_dependencies({
            "references": references
        })


def test_rejects_ambiguous_frame_kernel():
    references = dependencies() + [
        "$KERNELS/fk/mro_v15.tf"
    ]

    with pytest.raises(
        ValueError,
        match="Expected one fk dependency",
    ):
        spice.inspect_dependencies({
            "references": references
        })


# --------------------------------------------------
# CK candidate classification and coverage
# --------------------------------------------------

def ck_inventory(name):
    return {
        name: {
            "label_sha256": "a" * 64,
            "declared_start": "2006-01-01T00:00:00",
            "declared_stop": "2007-01-01T00:00:00",
            "start_datetime": datetime(2006, 1, 1),
            "stop_datetime": datetime(2007, 1, 1),
        }
    }


@pytest.mark.parametrize(
    ("name", "expected_category"),
    [
        (
            "mro_sc_psp_061003_061009",
            "telemetry_based_filename_candidate",
        ),
        (
            "mro_sc_psp_060924_061013p",
            "predicted_filename_candidate",
        ),
    ],
)
def test_classifies_ck_candidate(
    name, expected_category
):
    meta = {
        "references": [
            f"$KERNELS/ck/{name}.bc"
        ]
    }

    result = spice.inspect_ck_candidate(
        name,
        ck_inventory(name),
        meta,
        datetime(2006, 10, 4),
        datetime(2006, 10, 5),
    )

    assert (
        result["classification_from_filename"]
        == expected_category
    )

    assert result[
        "declared_time_window_contains_observation"
    ] is True

    assert result["binary_segment_coverage_verified"] is False
    assert result["spacecraft_orientation_verified"] is False


def test_rejects_unreferenced_ck_candidate():
    name = "mro_sc_psp_061003_061009"

    with pytest.raises(
        ValueError,
        match="CK not referenced",
    ):
        spice.inspect_ck_candidate(
            name,
            ck_inventory(name),
            {"references": []},
            datetime(2006, 10, 4),
            datetime(2006, 10, 5),
        )


def test_rejects_uncovered_ck_observation():
    name = "mro_sc_psp_061003_061009"

    with pytest.raises(
        ValueError,
        match="CK label does not cover observation",
    ):
        spice.inspect_ck_candidate(
            name,
            ck_inventory(name),
            {
                "references": [
                    f"$KERNELS/ck/{name}.bc"
                ]
            },
            datetime(2007, 2, 1),
            datetime(2007, 2, 2),
        )


# --------------------------------------------------
# Integrated synthetic provenance report
# --------------------------------------------------

@pytest.fixture
def synthetic_sources(monkeypatch):
    times = {
        "P02_001754_2021_XI_22N281W": (
            "2006-12-11T03:06:05.008000",
            "2006-12-11T03:06:18.460000",
        ),
        "P03_002176_2024_XI_22N283W": (
            "2007-01-13T00:14:39.013000",
            "2007-01-13T00:15:17.449000",
        ),
        "T01_000883_2006_XI_20N281W": (
            "2006-10-04T07:32:21.079000",
            "2006-10-04T07:32:34.531000",
        ),
    }

    ctx_report = {
        "label_metadata_integrity_passed": True,
        "scientific_processing_approved": False,
        "products": [],
    }

    for identifier, pinned in spice.ctx_labels.EXPECTED.items():
        start, stop = times[identifier]

        ctx_report["products"].append({
            "product_id": identifier,
            "label_sha256": pinned["sha256"],
            "acquisition_start": start,
            "acquisition_stop": stop,
            "data_quality_desc": pinned["quality"],
            "quality_review_required":
                pinned["quality"] == "ERROR",
        })

    references = {
        name: dependencies().copy()
        for name in spice.META_KERNELS
    }

    for selection in spice.OBSERVATION_CANDIDATES.values():
        meta_refs = references[selection["meta_kernel"]]

        kernel_names = [
            f"$KERNELS/spk/{selection['spk']}.bsp",
            f"$KERNELS/ck/{selection['primary_ck']}.bc",
        ]

        if selection["alternative_ck"]:
            kernel_names.append(
                f"$KERNELS/ck/{selection['alternative_ck']}.bc"
            )

        for reference in kernel_names:
            if reference not in meta_refs:
                meta_refs.append(reference)

    bounds = {}

    def fake_label_reader(path, expected_hash, filename, kind):
        start, stop = bounds.get(
            filename,
            (
                datetime(2006, 1, 1),
                datetime(2008, 1, 1),
            ),
        )

        return {
            "filename": filename,
            "label_sha256": expected_hash,
            "label_bytes": 1504,
            "kernel_type_id": kind,
            "declared_start": start.isoformat(),
            "declared_stop": stop.isoformat(),
            "start_datetime": start,
            "stop_datetime": stop,
        }

    def fake_meta_reader(path, expected_hash):
        return {
            "filename": path.name,
            "sha256": expected_hash,
            "references": references[path.name],
        }

    monkeypatch.setattr(
        spice.ctx_labels,
        "build_report",
        lambda root: ctx_report,
    )

    monkeypatch.setattr(
        spice,
        "read_label",
        fake_label_reader,
    )

    monkeypatch.setattr(
        spice,
        "read_meta_kernel",
        fake_meta_reader,
    )

    return ctx_report, references, bounds


def test_build_report_preserves_safety(
    tmp_path, synthetic_sources
):
    report = spice.build_report(tmp_path)

    assert report["products_checked"] == 3
    assert report["spk_labels_verified"] == 2
    assert report["ck_labels_verified"] == 4
    assert report["meta_kernels_verified"] == 2

    assert report["spk_binary_coverage_verified"] is False
    assert report["ck_binary_coverage_verified"] is False
    assert report["camera_geometry_reconstructed"] is False
    assert report["scientific_processing_approved"] is False

    for observation in report["observations"]:
        assert observation["ready_for_scientific_processing"] is False
        assert observation["scientific_processing_approved"] is False


def test_build_report_rejects_unsafe_ctx_source(
    tmp_path, synthetic_sources
):
    ctx_report, _, _ = synthetic_sources

    ctx_report["scientific_processing_approved"] = True

    with pytest.raises(
        ValueError,
        match="Unsafe CTX scientific approval",
    ):
        spice.build_report(tmp_path)


def test_build_report_rejects_missing_observation(
    tmp_path, synthetic_sources
):
    ctx_report, _, _ = synthetic_sources

    ctx_report["products"].pop()

    with pytest.raises(
        ValueError,
        match="CTX observation inventory mismatch",
    ):
        spice.build_report(tmp_path)


def test_build_report_rejects_missing_spk_reference(
    tmp_path, synthetic_sources
):
    _, references, _ = synthetic_sources

    references["mro_2007_v12.tm"].remove(
        "$KERNELS/spk/mro_psp2.bsp"
    )

    with pytest.raises(
        ValueError,
        match="SPK missing from meta-kernel",
    ):
        spice.build_report(tmp_path)


def test_build_report_rejects_uncovered_spk(
    tmp_path, synthetic_sources
):
    _, _, bounds = synthetic_sources

    bounds["mro_psp2.bsp"] = (
        datetime(2008, 1, 1),
        datetime(2008, 5, 1),
    )

    with pytest.raises(
        ValueError,
        match="SPK label does not cover observation",
    ):
        spice.build_report(tmp_path)


def test_build_report_rejects_missing_ck_reference(
    tmp_path, synthetic_sources
):
    _, references, _ = synthetic_sources

    references["mro_2006_v12.tm"].remove(
        "$KERNELS/ck/mro_sc_psp_061205_061211.bc"
    )

    with pytest.raises(
        ValueError,
        match="CK not referenced by meta-kernel",
    ):
        spice.build_report(tmp_path)


def test_build_report_rejects_conflicting_fk_versions(
    tmp_path, synthetic_sources
):
    _, references, _ = synthetic_sources

    references["mro_2006_v12.tm"].append(
        "$KERNELS/fk/mro_v15.tf"
    )

    with pytest.raises(
        ValueError,
        match="Expected one fk dependency",
    ):
        spice.build_report(tmp_path)
