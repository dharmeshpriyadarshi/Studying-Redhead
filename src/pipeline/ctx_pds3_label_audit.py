"""Offline, fail-closed provenance audit of three archived CTX PDS3 labels."""

import hashlib
import json
import re
from datetime import datetime
from pathlib import Path

ROOT = Path("artifacts/ctx_ode")

EXPECTED = {
    "P02_001754_2021_XI_22N281W": {
        "volume": "MROX_0022",
        "sha256": "d390c9549565ab2968d8d3d3045382035ad6b055d8a7836cdd170adbc28b2356",
        "img_bytes": 36246464,
        "quality": "ERROR",
    },
    "P03_002176_2024_XI_22N283W": {
        "volume": "MROX_0039",
        "sha256": "7d93b24c4069531d8e8045eaa080929f2f6f25238694fed7171f845533400113",
        "img_bytes": 103551936,
        "quality": "OK",
    },
    "T01_000883_2006_XI_20N281W": {
        "volume": "MROX_0005",
        "sha256": "c9e61c25c74e04b52c587b85bfe3754f3114d6521df3ee62b4019e93ae17a9fc",
        "img_bytes": 36246464,
        "quality": "OK",
    },
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def parse_fields(raw):
    """Parse single-line keyword assignments from a bounded PDS3 label."""
    require(
        isinstance(raw, bytes) and 0 < len(raw) <= 32768,
        "Invalid label byte length.",
    )

    terminator = re.search(
        rb"(?m)^[ \t]*END[ \t]*\r?$",
        raw,
    )

    require(terminator is not None, "Missing PDS3 END marker.")

    padding = raw[terminator.end():]

    require(
        not padding.strip(b" \t\r\n\x00"),
        "Unexpected data after PDS3 END marker.",
    )

    text = raw[:terminator.start()].decode("latin-1")

    fields = {}

    for line in text.splitlines():
        match = re.match(
            r"^[ \t]*([A-Z][A-Z0-9_^]*|\^[A-Z0-9_]+)"
            r"[ \t]*=[ \t]*(.*)$",
            line,
        )

        if match:
            key = match.group(1)
            value = match.group(2).strip()

            fields.setdefault(key, []).append(value)

    return fields, terminator.end()


def value(fields, name):
    matches = fields.get(name, [])

    require(
        len(matches) == 1,
        f"Expected exactly one {name} field.",
    )

    result = matches[0]

    if result.startswith('"') and result.endswith('"'):
        result = result[1:-1]

    return result


def number(fields, name):
    result = value(fields, name)

    require(
        result.isdecimal(),
        f"Invalid integer field: {name}",
    )

    return int(result)


def inspect_label(raw, product, expected):
    """Validate metadata and record layout without reading image pixels."""

    product_id = product["product_id"]
    digest = hashlib.sha256(raw).hexdigest()

    require(
        digest == expected["sha256"],
        f"Archived label SHA-256 mismatch: {product_id}",
    )

    fields, end_offset = parse_fields(raw)

    require(value(fields, "PDS_VERSION_ID") == "PDS3",
            "Unexpected PDS version.")
    require(value(fields, "RECORD_TYPE") == "FIXED_LENGTH",
            "Unexpected record type.")
    require(value(fields, "TARGET_NAME") == "MARS",
            "Unexpected target.")
    require(value(fields, "INSTRUMENT_ID") == "CTX",
            "Unexpected instrument.")

    require(
        value(fields, "PRODUCT_ID") == product_id,
        "Product ID mismatch.",
    )

    require(
        value(fields, "FILE_NAME").upper() == product_id + ".IMG",
        "Embedded IMG filename mismatch.",
    )

    require(
        value(fields, "DATA_SET_ID") == product["dataset_id"],
        "Dataset ID mismatch.",
    )

    record_bytes = number(fields, "RECORD_BYTES")
    label_records = number(fields, "LABEL_RECORDS")
    pointer = number(fields, "^IMAGE")

    require(
        record_bytes > 0 and label_records > 0,
        "Invalid PDS3 record layout.",
    )

    require(
        len(raw) == record_bytes * label_records,
        "Attached label byte length mismatch.",
    )

    require(
        pointer == label_records + 1,
        "Image record pointer mismatch.",
    )

    lines = number(fields, "LINES")
    samples = number(fields, "LINE_SAMPLES")
    sample_bits = number(fields, "SAMPLE_BITS")

    require(
        lines > 0 and samples > 0 and sample_bits > 0,
        "Invalid image dimensions.",
    )

    require(
        samples * sample_bits == record_bytes * 8,
        "Image sample layout inconsistent with record size.",
    )

    file_records = number(fields, "FILE_RECORDS") \
        if "FILE_RECORDS" in fields else None

    if file_records is not None:
        require(
            file_records == label_records + lines,
            "FILE_RECORDS mismatch.",
        )

    calculated_bytes = (label_records + lines) * record_bytes

    require(
        calculated_bytes == expected["img_bytes"],
        "Declared image layout differs from prior HTTP range result.",
    )

    orbit = number(fields, "ORBIT_NUMBER")

    require(
        orbit == int(product_id.split("_")[1]),
        "Orbit number mismatch.",
    )

    created = datetime.fromisoformat(
        value(fields, "PRODUCT_CREATION_TIME")
    )

    ode_created = datetime.fromisoformat(
        product["product_creation_time_as_reported"]
    )

    require(
        created == ode_created,
        "Product creation time differs from ODE.",
    )

    start = datetime.fromisoformat(value(fields, "START_TIME"))
    stop = datetime.fromisoformat(value(fields, "STOP_TIME"))

    require(stop > start, "Invalid acquisition time interval.")

    quality = value(fields, "DATA_QUALITY_DESC")

    require(
        quality == expected["quality"],
        "Archived quality flag differs from pinned observation.",
    )

    require(
        quality in {"OK", "ERROR"},
        "Unrecognized CTX quality flag.",
    )

    return {
        "product_id": product_id,
        "volume_id": product["volume_id"],
        "label_sha256": digest,
        "label_bytes": len(raw),
        "label_end_offset": end_offset,
        "image_data_offset_bytes": (pointer - 1) * record_bytes,
        "prior_http_img_bytes": expected["img_bytes"],
        "record_layout_matches_prior_http_size": True,
        "orbit_number": orbit,
        "acquisition_start": start.isoformat(),
        "acquisition_stop": stop.isoformat(),
        "acquisition_duration_seconds": (
            stop - start
        ).total_seconds(),
        "image_lines": lines,
        "image_samples": samples,
        "sample_bits": sample_bits,
        "data_quality_desc": quality,
        "quality_review_required": quality != "OK",
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
    }


def build_report(root=ROOT):
    discovery = json.loads(
        (root / "ctx_discovery_audit.json").read_text(
            encoding="utf-8"
        )
    )

    raw_discovery = (
        root / "ctx_ode_response.json"
    ).read_bytes()

    require(
        hashlib.sha256(raw_discovery).hexdigest()
        == discovery["raw_response_sha256"],
        "ODE discovery source snapshot hash mismatch.",
    )

    products = discovery["products"]

    require(
        discovery["scientific_processing_approved"] is False,
        "Discovery scientific safety flag changed.",
    )

    require(
        len(products) == 3
        and {p["product_id"] for p in products} == set(EXPECTED),
        "Unexpected CTX discovery inventory.",
    )

    results = []

    for product in sorted(
        products, key=lambda item: item["product_id"]
    ):
        identifier = product["product_id"]
        expected = EXPECTED[identifier]

        require(
            product["volume_id"] == expected["volume"],
            f"Archive volume mismatch: {identifier}",
        )

        path = (
            root / "pds3_labels"
            / (identifier.lower() + "_attached_label.bin")
        )

        results.append(
            inspect_label(path.read_bytes(), product, expected)
        )

    warnings = [
        result["product_id"]
        for result in results
        if result["quality_review_required"]
    ]

    return {
        "audit_kind": "ctx_pds3_label_provenance",
        "products_checked": len(results),
        "label_metadata_integrity_passed": True,
        "quality_warning_products": warnings,
        "all_products_data_quality_ok": not warnings,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "products": results,
    }


def main():
    report = build_report()

    path = ROOT / "ctx_pds3_label_audit.json"
    temporary = ROOT / "ctx_pds3_label_audit.json.tmp"

    temporary.write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )

    temporary.replace(path)

    summary = {
        "products_checked": report["products_checked"],
        "label_metadata_integrity_passed":
            report["label_metadata_integrity_passed"],
        "quality_warning_products":
            report["quality_warning_products"],
        "all_products_data_quality_ok":
            report["all_products_data_quality_ok"],
        "scientific_processing_approved":
            report["scientific_processing_approved"],
    }

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()