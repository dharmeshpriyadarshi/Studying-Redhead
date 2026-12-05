"""Synthetic, offline regression tests for CTX PDS3 label provenance."""

import hashlib
import json
from pathlib import Path

import pytest

from src.pipeline import ctx_pds3_label_audit as audit


PRODUCT_ID = "P02_001754_2021_XI_22N281W"
DATASET_ID = "MRO-M-CTX-2-EDR-L0-V1.0"
RECORD_BYTES = 5056


def make_label(
    product_id=PRODUCT_ID,
    quality="ERROR",
    overrides=None,
    extra_lines=(),
    terminator="END",
    trailing=b"",
):
    """Construct a synthetic 5056-byte PDS3 label."""

    fields = {
        "PDS_VERSION_ID": "PDS3",
        "FILE_NAME": f'"{product_id}.IMG"',
        "RECORD_TYPE": "FIXED_LENGTH",
        "RECORD_BYTES": str(RECORD_BYTES),
        "LABEL_RECORDS": "1",
        "FILE_RECORDS": "3",
        "^IMAGE": "2",
        "TARGET_NAME": "MARS",
        "INSTRUMENT_ID": "CTX",
        "DATA_SET_ID": f'"{DATASET_ID}"',
        "PRODUCT_ID": f'"{product_id}"',
        "PRODUCT_CREATION_TIME": "2007-05-21T04:16:38",
        "START_TIME": "2006-12-11T03:06:05.008",
        "STOP_TIME": "2006-12-11T03:06:18.460",
        "ORBIT_NUMBER": str(int(product_id.split("_")[1])),
        "LINES": "2",
        "LINE_SAMPLES": str(RECORD_BYTES),
        "SAMPLE_BITS": "8",
        "DATA_QUALITY_DESC": f'"{quality}"',
    }

    fields.update(overrides or {})

    lines = [
        f"{key} = {value}"
        for key, value in fields.items()
    ]

    lines.extend(extra_lines)
    lines.append(terminator)

    body = (
        "\r\n".join(lines) + "\r\n"
    ).encode("ascii") + trailing

    assert len(body) <= RECORD_BYTES

    return body.ljust(RECORD_BYTES, b" ")


def fake_product(product_id=PRODUCT_ID, volume="MROX_0022"):
    return {
        "product_id": product_id,
        "volume_id": volume,
        "dataset_id": DATASET_ID,
        "product_creation_time_as_reported":
            "2007-05-21T04:16:38.000",
    }


def fake_expected(raw, quality="ERROR", volume="MROX_0022"):
    return {
        "volume": volume,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "img_bytes": 3 * RECORD_BYTES,
        "quality": quality,
    }


def inspect(raw, quality="ERROR"):
    return audit.inspect_label(
        raw,
        fake_product(),
        fake_expected(raw, quality=quality),
    )


@pytest.mark.parametrize("quality", ["OK", "ERROR"])
def test_valid_synthetic_label(quality):
    raw = make_label(quality=quality)

    result = inspect(raw, quality=quality)

    assert result["label_bytes"] == RECORD_BYTES
    assert result["image_data_offset_bytes"] == RECORD_BYTES
    assert result["record_layout_matches_prior_http_size"]
    assert result["orbit_number"] == 1754
    assert result["data_quality_desc"] == quality

    assert result["quality_review_required"] == (
        quality != "OK"
    )

    assert result["image_georegistration_verified"] is False
    assert result["ctx_mola_alignment_verified"] is False
    assert result["scientific_processing_approved"] is False


def test_rejects_modified_label_hash():
    raw = make_label()
    expected = fake_expected(raw)

    changed = raw[:-1] + b"X"

    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        audit.inspect_label(
            changed, fake_product(), expected
        )


@pytest.mark.parametrize(
    ("overrides", "message"),
    [
        ({"PDS_VERSION_ID": "PDS4"}, "Unexpected PDS version"),
        ({"RECORD_TYPE": "STREAM"}, "Unexpected record type"),
        ({"TARGET_NAME": "EARTH"}, "Unexpected target"),
        ({"INSTRUMENT_ID": "MOLA"}, "Unexpected instrument"),
        ({"PRODUCT_ID": '"WRONG"'}, "Product ID mismatch"),
        ({"FILE_NAME": '"WRONG.IMG"'}, "IMG filename mismatch"),
        ({"DATA_SET_ID": '"WRONG"'}, "Dataset ID mismatch"),
        ({"RECORD_BYTES": "5055"}, "label byte length mismatch"),
        ({"LABEL_RECORDS": "2"}, "label byte length mismatch"),
        ({"^IMAGE": "3"}, "Image record pointer mismatch"),
        ({"LINE_SAMPLES": "5000"}, "sample layout inconsistent"),
        ({"SAMPLE_BITS": "16"}, "sample layout inconsistent"),
        ({"FILE_RECORDS": "999"}, "FILE_RECORDS mismatch"),
        ({"ORBIT_NUMBER": "9999"}, "Orbit number mismatch"),
        (
            {"START_TIME": "2006-12-11T03:06:20"},
            "Invalid acquisition time interval",
        ),
        (
            {"DATA_QUALITY_DESC": '"OK"'},
            "quality flag differs",
        ),
    ],
)
def test_rejects_invalid_metadata(overrides, message):
    raw = make_label(overrides=overrides)

    with pytest.raises(ValueError, match=message):
        inspect(raw)


def test_rejects_malformed_acquisition_time():
    raw = make_label(
        overrides={"START_TIME": "invalid-time"}
    )

    with pytest.raises(ValueError, match="Invalid isoformat"):
        inspect(raw)


def test_rejects_missing_end_marker():
    raw = make_label(terminator="FIN")

    with pytest.raises(ValueError, match="Missing PDS3 END"):
        inspect(raw)


def test_rejects_nonpadding_after_end():
    raw = make_label(trailing=b"UNEXPECTED")

    with pytest.raises(ValueError, match="Unexpected data after"):
        inspect(raw)


def test_rejects_duplicate_product_id():
    raw = make_label(
        extra_lines=[f'PRODUCT_ID = "{PRODUCT_ID}"']
    )

    with pytest.raises(
        ValueError,
        match="Expected exactly one PRODUCT_ID",
    ):
        inspect(raw)


def test_rejects_unexpected_quality_category():
    raw = make_label(quality="UNKNOWN")

    with pytest.raises(
        ValueError,
        match="Unrecognized CTX quality flag",
    ):
        inspect(raw, quality="UNKNOWN")


def test_rejects_img_size_mismatch():
    raw = make_label()
    expected = fake_expected(raw)
    expected["img_bytes"] += 1

    with pytest.raises(
        ValueError,
        match="image layout differs",
    ):
        audit.inspect_label(
            raw, fake_product(), expected
        )


def prepare_synthetic_archive(root, monkeypatch):
    """Build three synthetic labels and a matching ODE snapshot."""

    root.mkdir(parents=True, exist_ok=True)

    label_dir = root / "pds3_labels"
    label_dir.mkdir()

    raw_response = b'{"synthetic_ode_response": true}\n'

    (root / "ctx_ode_response.json").write_bytes(
        raw_response
    )

    products = []
    expected = {}

    for product_id, original in audit.EXPECTED.items():
        volume = original["volume"]
        quality = original["quality"]

        raw = make_label(
            product_id=product_id,
            quality=quality,
        )

        path = (
            label_dir
            / (
                product_id.lower()
                + "_attached_label.bin"
            )
        )

        path.write_bytes(raw)

        products.append(
            fake_product(
                product_id=product_id,
                volume=volume,
            )
        )

        expected[product_id] = fake_expected(
            raw,
            quality=quality,
            volume=volume,
        )

    discovery = {
        "raw_response_sha256":
            hashlib.sha256(raw_response).hexdigest(),
        "scientific_processing_approved": False,
        "products": products,
    }

    (root / "ctx_discovery_audit.json").write_text(
        json.dumps(discovery),
        encoding="utf-8",
    )

    monkeypatch.setattr(
        audit, "EXPECTED", expected
    )

    return discovery


def test_build_report_preserves_quality_warnings(
    tmp_path, monkeypatch
):
    root = tmp_path / "ctx_ode"

    prepare_synthetic_archive(
        root, monkeypatch
    )

    report = audit.build_report(root)

    assert report["products_checked"] == 3
    assert report["label_metadata_integrity_passed"] is True

    assert report["quality_warning_products"] == [
        PRODUCT_ID
    ]

    assert report["all_products_data_quality_ok"] is False
    assert report["image_georegistration_verified"] is False
    assert report["ctx_mola_alignment_verified"] is False
    assert report["scientific_processing_approved"] is False


def test_build_report_rejects_modified_ode_response(
    tmp_path, monkeypatch
):
    root = tmp_path / "ctx_ode"

    prepare_synthetic_archive(
        root, monkeypatch
    )

    (root / "ctx_ode_response.json").write_bytes(
        b'{"modified": true}\n'
    )

    with pytest.raises(
        ValueError,
        match="snapshot hash mismatch",
    ):
        audit.build_report(root)


def test_build_report_rejects_volume_mismatch(
    tmp_path, monkeypatch
):
    root = tmp_path / "ctx_ode"

    discovery = prepare_synthetic_archive(
        root, monkeypatch
    )

    discovery["products"][0]["volume_id"] = "MROX_WRONG"

    (root / "ctx_discovery_audit.json").write_text(
        json.dumps(discovery),
        encoding="utf-8",
    )

    with pytest.raises(
        ValueError,
        match="Archive volume mismatch",
    ):
        audit.build_report(root)


def test_build_report_rejects_missing_label(
    tmp_path, monkeypatch
):
    root = tmp_path / "ctx_ode"

    prepare_synthetic_archive(
        root, monkeypatch
    )

    path = (
        root / "pds3_labels"
        / (PRODUCT_ID.lower() + "_attached_label.bin")
    )

    path.unlink()

    with pytest.raises(FileNotFoundError):
        audit.build_report(root)