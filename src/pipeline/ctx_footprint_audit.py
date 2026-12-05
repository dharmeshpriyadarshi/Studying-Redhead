
"""Offline validation of three NASA ODE CTX footprint archives.

Validates archived geographic representations, not the actual
registration or calibration of CTX imagery.
"""

import argparse
import hashlib
import io
import json
import math
import re
import struct
import zipfile
from pathlib import Path
from urllib.parse import urlsplit
from xml.etree import ElementTree as ET

from shapely.geometry import Point, Polygon, box

from src.pipeline.ctx_ode_discovery import _atomic_write


class CTXFootprintError(ValueError):
    """Invalid, missing, or inconsistent CTX footprint metadata."""


EXPECTED = {
    "P02_001754_2021_XI_22N281W": {
        "zip": "93691f38877d4834933fa62ac5b3109682e3f19986242de2f6e2efc15b3314b8",
        "kml": "9e6aa737f979a9ffa6c970e7852f16527147334ad0f55d52593c04f6390f45f7",
    },
    "P03_002176_2024_XI_22N283W": {
        "zip": "09b0b1ca4cc609996a03505c9363e7c8c3ba62aeb4e6555a1a97904584801486",
        "kml": "6972d351719c2b68ae79fefe1dd70646dc1e48d01db33695b304caa45525629b",
    },
    "T01_000883_2006_XI_20N281W": {
        "zip": "c931af4e3f7a055b175c519bf31fe61fde5108a6e4390f85f4fe63b71c043fda",
        "kml": "cb99782cc1ee2272b301792b5664eb19801d4bc4b7d0a85fb9b52a13c6c7a862",
    },
}

MARS_WKT = (
    'GEOGCS["GCS_Mars_2000_Sphere",'
    'DATUM["D_Mars_2000_Sphere",'
    'SPHEROID["Mars_2000_Sphere_IAU_IAG",3396190.0,0.0]],'
    'PRIMEM["Reference_Meridian",0.0],'
    'UNIT["Degree",0.0174532925199433]]'
)

KML_NS = "{http://www.opengis.net/kml/2.2}"
SEARCH_WINDOW = box(75, 20, 79, 23)
VARIANTS = ("c0a", "c180a", "ga")


def _bounded_file(path, maximum, sha256):
    if not path.is_file():
        raise CTXFootprintError(f"Missing local metadata: {path}")

    if not 0 < path.stat().st_size <= maximum:
        raise CTXFootprintError(f"Metadata size invalid: {path}")

    raw = path.read_bytes()

    if hashlib.sha256(raw).hexdigest() != sha256:
        raise CTXFootprintError(f"Metadata hash mismatch: {path}")

    return raw


def _polygon(raw):
    """Parse exactly one ordinary 2D shapefile polygon record."""

    try:
        if len(raw) < 100:
            raise CTXFootprintError("Truncated SHP header.")

        file_code = struct.unpack_from(">i", raw, 0)[0]
        declared = struct.unpack_from(">i", raw, 24)[0] * 2
        version = struct.unpack_from("<i", raw, 28)[0]
        kind = struct.unpack_from("<i", raw, 32)[0]

        if (file_code, declared, version, kind) != (
            9994, len(raw), 1000, 5
        ):
            raise CTXFootprintError("Unexpected SHP header.")

        if len(raw) < 108:
            raise CTXFootprintError("Missing SHP record.")

        number, words = struct.unpack_from(">2i", raw, 100)
        end = 108 + words * 2

        if number != 1 or words <= 0 or end != len(raw):
            raise CTXFootprintError(
                "Expected exactly one complete SHP record."
            )

        record = raw[108:end]

        if len(record) < 44:
            raise CTXFootprintError("Truncated polygon record.")

        record_kind = struct.unpack_from("<i", record, 0)[0]
        bbox = struct.unpack_from("<4d", record, 4)
        parts, count = struct.unpack_from("<2i", record, 36)

        if record_kind != 5 or parts != 1:
            raise CTXFootprintError(
                "Expected one simple polygon ring."
            )

        if not 4 <= count <= 10000:
            raise CTXFootprintError("Invalid vertex count.")

        if len(record) != 48 + 16 * count:
            raise CTXFootprintError(
                "Unexpected polygon record length."
            )

        if struct.unpack_from("<i", record, 44)[0] != 0:
            raise CTXFootprintError("Invalid ring start offset.")

        vertices = [
            struct.unpack_from("<2d", record, 48 + i * 16)
            for i in range(count)
        ]

        if any(
            not math.isfinite(value)
            for pair in vertices
            for value in pair
        ):
            raise CTXFootprintError("Nonfinite coordinate.")

        if any(
            not (-180 <= lon <= 180 and -90 <= lat <= 90)
            for lon, lat in vertices
        ):
            raise CTXFootprintError(
                "Coordinates outside geographic bounds."
            )

        if vertices[0] != vertices[-1]:
            raise CTXFootprintError("Polygon ring not closed.")

        polygon = Polygon(vertices)

        if (
            polygon.is_empty
            or not polygon.is_valid
            or polygon.area <= 0
        ):
            raise CTXFootprintError("Invalid polygon topology.")

        if any(
            not math.isclose(a, b, abs_tol=1e-7, rel_tol=0)
            for a, b in zip(bbox, polygon.bounds)
        ):
            raise CTXFootprintError(
                "SHP bounding box does not match geometry."
            )

        return polygon

    except struct.error as exc:
        raise CTXFootprintError(
            "Malformed SHP binary record."
        ) from exc


def _zip_polygon(raw, product_id):
    """Audit three representations without extracting the ZIP."""

    stem = product_id.lower() + "_img"

    try:
        archive = zipfile.ZipFile(io.BytesIO(raw))
    except zipfile.BadZipFile as exc:
        raise CTXFootprintError("Invalid ZIP archive.") from exc

    with archive:
        infos = archive.infolist()

        if len(infos) != 15:
            raise CTXFootprintError(
                "Unexpected shapefile archive inventory."
            )

        names = [info.filename for info in infos]

        if len(set(names)) != len(names):
            raise CTXFootprintError("Duplicate ZIP entries.")

        expected_names = {
            f"{stem}_{variant}.{suffix}"
            for variant in VARIANTS
            for suffix in (
                "shp", "shx", "dbf", "prj", "shp.xml"
            )
        }

        if set(names) != expected_names:
            raise CTXFootprintError(
                "Unexpected shapefile member names."
            )

        if (
            sum(item.file_size for item in infos) > 4_000_000
            or any(item.flag_bits & 1 for item in infos)
        ):
            raise CTXFootprintError(
                "Unsafe or oversized ZIP contents."
            )

        if archive.testzip() is not None:
            raise CTXFootprintError("ZIP integrity check failed.")

        polygons = {}

        for variant in VARIANTS:
            basename = f"{stem}_{variant}"

            wkt = archive.read(basename + ".prj").decode(
                "utf-8"
            ).strip()

            if wkt != MARS_WKT:
                raise CTXFootprintError(
                    "Unexpected Mars CRS definition."
                )

            polygons[variant] = _polygon(
                archive.read(basename + ".shp")
            )

    reference = polygons["c0a"]

    if any(
        not reference.equals(polygons[variant])
        for variant in VARIANTS[1:]
    ):
        raise CTXFootprintError(
            "Geographic footprint variants disagree."
        )

    return reference


def _kml_center(raw):
    if re.search(
        rb"<!\s*(?:DOCTYPE|ENTITY)\b",
        raw,
        flags=re.IGNORECASE,
    ):
        raise CTXFootprintError(
            "KML DTD/entity declarations not permitted."
        )

    try:
        root = ET.fromstring(raw)
    except ET.ParseError as exc:
        raise CTXFootprintError("Malformed KML XML.") from exc

    if root.tag != KML_NS + "kml":
        raise CTXFootprintError("Unexpected KML root.")

    points = list(root.iter(KML_NS + "Point"))

    if len(points) != 1:
        raise CTXFootprintError(
            "Expected one KML centre point."
        )

    coords = list(
        points[0].iter(KML_NS + "coordinates")
    )

    if len(coords) != 1:
        raise CTXFootprintError(
            "Missing KML centre coordinates."
        )

    tokens = (coords[0].text or "").split()

    if len(tokens) != 1:
        raise CTXFootprintError(
            "Unexpected KML coordinate count."
        )

    values = tokens[0].split(",")

    if len(values) not in (2, 3):
        raise CTXFootprintError(
            "Unexpected KML coordinate tuple."
        )

    try:
        lon, lat = map(float, values[:2])
    except ValueError as exc:
        raise CTXFootprintError(
            "Invalid KML centre coordinate."
        ) from exc

    if not (
        math.isfinite(lon)
        and math.isfinite(lat)
        and -180 <= lon <= 180
        and -90 <= lat <= 90
    ):
        raise CTXFootprintError(
            "KML centre outside geographic bounds."
        )

    return Point(lon, lat)


def _source_url(product, extension):
    filename = product["product_id"].lower() + (
        "_img." + extension
    )

    candidates = [
        entry for entry in product["files"]
        if entry["type"] == "Derived"
        and entry["file_name"].lower() == filename
    ]

    if len(candidates) != 1:
        raise CTXFootprintError(
            f"Missing unique {extension} metadata link."
        )

    directory = (
        "shapefiles" if extension == "zip"
        else "kmlfiles"
    )

    expected = (
        "https://ode.rsl.wustl.edu/mars/datafile/"
        + directory
        + "/mro-m-ctx-2-edr-l0-v1/"
        + product["volume_id"].lower()
        + "/data/"
        + filename
    )

    url = candidates[0]["url"]
    parsed = urlsplit(url)

    if (
        parsed.geturl() != expected
        or parsed.username is not None
        or parsed.password is not None
        or parsed.port is not None
    ):
        raise CTXFootprintError(
            "Unexpected ODE metadata URL."
        )

    return url


def audit_saved_footprints(
    directory=Path("artifacts/ctx_ode"),
):
    directory = Path(directory)

    discovery = json.loads(
        (directory / "ctx_discovery_audit.json")
        .read_text(encoding="utf-8")
    )

    products = discovery["products"]

    if (
        discovery["scientific_processing_approved"] is not False
        or len(products) != 3
        or {p["product_id"] for p in products} != set(EXPECTED)
    ):
        raise CTXFootprintError(
            "Discovery snapshot does not match this audit."
        )

    polygons = {}
    results = []

    for product in sorted(
        products, key=lambda p: p["product_id"]
    ):
        product_id = product["product_id"]
        lower = product_id.lower() + "_img"

        urls = {
            kind: _source_url(product, kind)
            for kind in ("zip", "kml")
        }

        zip_raw = _bounded_file(
            directory / "shapefiles" / (lower + ".zip"),
            250_000,
            EXPECTED[product_id]["zip"],
        )

        kml_raw = _bounded_file(
            directory / "kml" / (lower + ".kml"),
            131072,
            EXPECTED[product_id]["kml"],
        )

        polygon = _zip_polygon(zip_raw, product_id)
        centre = _kml_center(kml_raw)

        if not polygon.covers(centre):
            raise CTXFootprintError(
                f"KML centre outside polygon: {product_id}"
            )

        polygons[product_id] = polygon

        results.append({
            "product_id": product_id,
            "volume_id": product["volume_id"],
            "archive_urls": urls,
            "sha256": EXPECTED[product_id],
            "bounds_east_north": list(polygon.bounds),
            "centre_east_north": [
                centre.x, centre.y
            ],
            "polygon_valid": True,
            "variant_geometries_equal": True,
            "centre_inside_polygon": True,
            "intersects_search_window": (
                polygon.intersects(SEARCH_WINDOW)
            ),
            "covered_by_search_window": (
                SEARCH_WINDOW.covers(polygon)
            ),
            "planar_area_square_degrees": polygon.area,
        })

    pairs = []

    identifiers = sorted(polygons)

    for index, first in enumerate(identifiers):
        for second in identifiers[index + 1:]:
            left = polygons[first]
            right = polygons[second]
            overlap = left.intersection(right)

            pairs.append({
                "first": first,
                "second": second,
                "intersects": left.intersects(right),
                "planar_overlap_square_degrees": (
                    overlap.area
                ),
            })

    report = {
        "schema_version": 1,
        "source": "NASA PDS Orbital Data Explorer",
        "audit_kind": "ctx_footprint_integrity",
        "search_window_lonlat": [75, 20, 79, 23],
        "products": results,
        "pairs": pairs,
        "ode_polygon_integrity_passed": True,
        "image_georegistration_verified": False,
        "ctx_mola_alignment_verified": False,
        "footprint_derivation_method_verified": False,
        "scientific_processing_approved": False,
        "limitations": [
            "ODE polygons are search/display metadata.",
            "No independent CTX label/SPICE geometry check.",
            "No image pixels acquired or calibrated.",
            "Planar square-degree areas are not surface km2.",
            "No CTX-to-MOLA registration established.",
        ],
    }

    output = directory / "ctx_footprint_audit.json"

    _atomic_write(
        output,
        (
            json.dumps(report, indent=2, sort_keys=True)
            + "\n"
        ).encode("utf-8"),
    )

    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--directory",
        default="artifacts/ctx_ode",
    )
    args = parser.parse_args()

    report = audit_saved_footprints(args.directory)

    print(json.dumps({
        "products_checked": len(report["products"]),
        "pairs_checked": len(report["pairs"]),
        "overlapping_pairs": sum(
            pair["planar_overlap_square_degrees"] > 0
            for pair in report["pairs"]
        ),
        "ode_polygon_integrity_passed": (
            report["ode_polygon_integrity_passed"]
        ),
        "scientific_processing_approved": False,
    }, indent=2))


if __name__ == "__main__":
    try:
        main()
    except (CTXFootprintError, OSError, ValueError) as exc:
        raise SystemExit(
            f"CTX footprint audit failed: {exc}"
        ) from exc
