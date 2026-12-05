
"""Offline regression tests for NASA ODE CTX footprint auditing."""

import hashlib
import io
import json
import struct
import zipfile
from pathlib import Path

import pytest

from src.pipeline import ctx_footprint_audit as fp


PRODUCTS = (
    ("P02_001754_2021_XI_22N281W", "MROX_0022"),
    ("P03_002176_2024_XI_22N283W", "MROX_0039"),
    ("T01_000883_2006_XI_20N281W", "MROX_0005"),
)


def rectangle(left, bottom):
    return [
        (left, bottom),
        (left + 0.3, bottom),
        (left + 0.3, bottom + 0.3),
        (left, bottom + 0.3),
        (left, bottom),
    ]


def make_shp(vertices):
    xs = [point[0] for point in vertices]
    ys = [point[1] for point in vertices]
    bounds = (min(xs), min(ys), max(xs), max(ys))

    record = bytearray(48 + len(vertices) * 16)

    struct.pack_into("<i", record, 0, 5)
    struct.pack_into("<4d", record, 4, *bounds)
    struct.pack_into("<2i", record, 36, 1, len(vertices))
    struct.pack_into("<i", record, 44, 0)

    for index, point in enumerate(vertices):
        struct.pack_into(
            "<2d", record, 48 + index * 16, *point
        )

    header = bytearray(100)
    total_length = 100 + 8 + len(record)

    struct.pack_into(">i", header, 0, 9994)
    struct.pack_into(">i", header, 24, total_length // 2)
    struct.pack_into("<i", header, 28, 1000)
    struct.pack_into("<i", header, 32, 5)
    struct.pack_into("<4d", header, 36, *bounds)

    return (
        bytes(header)
        + struct.pack(">2i", 1, len(record) // 2)
        + bytes(record)
    )


def make_archive(
    product_id,
    vertices,
    *,
    wkt=None,
    altered_variant=False,
):
    stem = product_id.lower() + "_img"
    buffer = io.BytesIO()

    with zipfile.ZipFile(
        buffer, "w", compression=zipfile.ZIP_DEFLATED
    ) as archive:

        for variant in fp.VARIANTS:
            shape = vertices

            if altered_variant and variant == "ga":
                shape = [
                    (lon + 0.1, lat)
                    for lon, lat in vertices
                ]

            prefix = f"{stem}_{variant}"

            # The current auditor checks the existence and ZIP
            # integrity of ancillary members, not DBF/SHX semantics.
            members = {
                "shp": make_shp(shape),
                "shx": b"synthetic-index-placeholder",
                "dbf": b"synthetic-attributes-placeholder",
                "prj": (
                    fp.MARS_WKT if wkt is None else wkt
                ).encode("utf-8"),
                "shp.xml": b"<metadata />",
            }

            for suffix, raw in members.items():
                archive.writestr(
                    f"{prefix}.{suffix}", raw
                )

    return buffer.getvalue()


def make_kml(lon, lat):
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<kml xmlns="http://www.opengis.net/kml/2.2">'
        '<Document><Placemark><Point><coordinates>'
        f"{lon},{lat},0"
        '</coordinates></Point></Placemark></Document>'
        '</kml>'
    ).encode("utf-8")


def save_discovery(directory, products, approved=False):
    (directory / "ctx_discovery_audit.json").write_text(
        json.dumps({
            "products": products,
            "scientific_processing_approved": approved,
        }),
        encoding="utf-8",
    )


@pytest.fixture
def sample_archive(tmp_path, monkeypatch):
    (tmp_path / "shapefiles").mkdir()
    (tmp_path / "kml").mkdir()

    expected = {}
    records = []

    for index, (product_id, volume_id) in enumerate(PRODUCTS):
        left = 75.2 + index
        bottom = 20.2
        stem = product_id.lower() + "_img"

        zipped = make_archive(
            product_id, rectangle(left, bottom)
        )

        kml = make_kml(
            left + 0.15,
            bottom + 0.15,
        )

        (tmp_path / "shapefiles" / f"{stem}.zip").write_bytes(
            zipped
        )

        (tmp_path / "kml" / f"{stem}.kml").write_bytes(
            kml
        )

        expected[product_id] = {
            "zip": hashlib.sha256(zipped).hexdigest(),
            "kml": hashlib.sha256(kml).hexdigest(),
        }

        files = []

        for extension, directory in (
            ("zip", "shapefiles"),
            ("kml", "kmlfiles"),
        ):
            filename = f"{stem}.{extension}"

            files.append({
                "type": "Derived",
                "file_name": filename,
                "url": (
                    "https://ode.rsl.wustl.edu/"
                    f"mars/datafile/{directory}/"
                    "mro-m-ctx-2-edr-l0-v1/"
                    f"{volume_id.lower()}/data/{filename}"
                ),
            })

        records.append({
            "product_id": product_id,
            "volume_id": volume_id,
            "files": files,
        })

    save_discovery(tmp_path, records)

    monkeypatch.setattr(fp, "EXPECTED", expected)

    return tmp_path


def test_three_products_and_disjoint_pairs(sample_archive):
    result = fp.audit_saved_footprints(sample_archive)

    assert len(result["products"]) == 3
    assert len(result["pairs"]) == 3
    assert result["ode_polygon_integrity_passed"] is True
    assert result["scientific_processing_approved"] is False
    assert result["ctx_mola_alignment_verified"] is False

    assert all(
        not pair["intersects"]
        for pair in result["pairs"]
    )

    assert all(
        product["centre_inside_polygon"]
        and product["variant_geometries_equal"]
        for product in result["products"]
    )


def test_report_saved_as_json(sample_archive):
    result = fp.audit_saved_footprints(sample_archive)

    path = sample_archive / "ctx_footprint_audit.json"

    assert path.is_file()
    assert json.loads(
        path.read_text(encoding="utf-8")
    ) == result


def test_missing_zip_rejected(sample_archive):
    product_id = PRODUCTS[0][0]
    path = (
        sample_archive / "shapefiles"
        / f"{product_id.lower()}_img.zip"
    )

    path.unlink()

    with pytest.raises(fp.CTXFootprintError):
        fp.audit_saved_footprints(sample_archive)


def test_modified_zip_hash_rejected(sample_archive):
    product_id = PRODUCTS[0][0]
    path = (
        sample_archive / "shapefiles"
        / f"{product_id.lower()}_img.zip"
    )

    path.write_bytes(path.read_bytes() + b"tampered")

    with pytest.raises(fp.CTXFootprintError):
        fp.audit_saved_footprints(sample_archive)


def test_scientific_approval_conflict_rejected(
    sample_archive,
):
    path = sample_archive / "ctx_discovery_audit.json"
    payload = json.loads(path.read_text(encoding="utf-8"))

    payload["scientific_processing_approved"] = True

    path.write_text(
        json.dumps(payload), encoding="utf-8"
    )

    with pytest.raises(fp.CTXFootprintError):
        fp.audit_saved_footprints(sample_archive)


def test_unexpected_product_rejected(sample_archive):
    path = sample_archive / "ctx_discovery_audit.json"
    payload = json.loads(path.read_text(encoding="utf-8"))

    payload["products"][0]["product_id"] = "UNKNOWN"

    path.write_text(
        json.dumps(payload), encoding="utf-8"
    )

    with pytest.raises(fp.CTXFootprintError):
        fp.audit_saved_footprints(sample_archive)


def test_unexpected_archive_url_rejected(sample_archive):
    path = sample_archive / "ctx_discovery_audit.json"
    payload = json.loads(path.read_text(encoding="utf-8"))

    payload["products"][0]["files"][0]["url"] = (
        "https://example.com/untrusted.zip"
    )

    path.write_text(
        json.dumps(payload), encoding="utf-8"
    )

    with pytest.raises(fp.CTXFootprintError):
        fp.audit_saved_footprints(sample_archive)


def test_wrong_mars_crs_rejected():
    product_id = PRODUCTS[0][0]

    raw = make_archive(
        product_id,
        rectangle(75.2, 20.2),
        wkt='GEOGCS["GCS_WGS_1984"]',
    )

    with pytest.raises(fp.CTXFootprintError):
        fp._zip_polygon(raw, product_id)


def test_variant_disagreement_rejected():
    product_id = PRODUCTS[0][0]

    raw = make_archive(
        product_id,
        rectangle(75.2, 20.2),
        altered_variant=True,
    )

    with pytest.raises(fp.CTXFootprintError):
        fp._zip_polygon(raw, product_id)


def test_invalid_shapefile_header_rejected():
    raw = bytearray(
        make_shp(rectangle(75.2, 20.2))
    )

    raw[3] = 0

    with pytest.raises(fp.CTXFootprintError):
        fp._polygon(bytes(raw))


def test_unclosed_ring_rejected():
    vertices = rectangle(75.2, 20.2)
    vertices[-1] = (75.5, 20.5)

    with pytest.raises(fp.CTXFootprintError):
        fp._polygon(make_shp(vertices))


def test_kml_entity_declaration_rejected():
    payload = (
        b'<!DOCTYPE kml [<!ENTITY x "unsafe">]>'
        + make_kml(75.35, 20.35)
    )

    with pytest.raises(fp.CTXFootprintError):
        fp._kml_center(payload)


def test_kml_out_of_range_rejected():
    with pytest.raises(fp.CTXFootprintError):
        fp._kml_center(make_kml(400, 20))


def test_kml_missing_point_rejected():
    payload = (
        '<kml xmlns="http://www.opengis.net/kml/2.2">'
        "<Document /></kml>"
    ).encode("utf-8")

    with pytest.raises(fp.CTXFootprintError):
        fp._kml_center(payload)


def test_kml_centre_outside_polygon_rejected(
    sample_archive,
):
    product_id = PRODUCTS[0][0]
    path = (
        sample_archive / "kml"
        / f"{product_id.lower()}_img.kml"
    )

    raw = make_kml(10, 10)
    path.write_bytes(raw)

    fp.EXPECTED[product_id]["kml"] = (
        hashlib.sha256(raw).hexdigest()
    )

    with pytest.raises(
        fp.CTXFootprintError,
        match="centre outside polygon",
    ):
        fp.audit_saved_footprints(sample_archive)
