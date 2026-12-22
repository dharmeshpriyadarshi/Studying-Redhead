"""Reproducible T01 predicted-CK coverage audit.

Uses verified local NASA kernels and audited CTX metadata.
No network access, geometry reconstruction or file writes.
Run the CLI in a dedicated Python process.
"""

import hashlib
import json
import math
from pathlib import Path

from src.pipeline import mro_spice_provenance as provenance
from src.pipeline.mro_spice_observation_coverage import (
    assess_observation_ticks,
)


PROJECT_ROOT = Path(__file__).resolve().parents[2]
ARTIFACT_ROOT = PROJECT_ROOT / "artifacts"

PRODUCT_ID = "T01_000883_2006_XI_20N281W"
CK_OBJECT = -74000
SCLK_ID = -74

# Local acquisition fingerprints, not NASA-authenticated hashes.
KERNEL_SPECS = {
    "lsk": (
        "naif0012.tls",
        6558,
        "c4bc8c9e4028f2ee1acab4f1145169e4d2ad47"
        "e387c1812d16c70283787740d5",
    ),
    "sclk": (
        "mro_sclkscet_00094_65536.tsc",
        29228,
        "690523572c85b67942c0d91efab4df08"
        "f6ee790d611fb6c226e845ad60a515af",
    ),
    "fk": (
        "mro_v16.tf",
        118674,
        "aa7390e218910c9bd9733d1ab40800bc"
        "467e9ecc5cf7be9286ceb6afb552132e",
    ),
    "ck": (
        "mro_sc_psp_060924_061013p.bc",
        11784192,
        "ae277bc5882772b963fb70f2de051f4a"
        "ee6f209ebdd1bc472d8106c4eb8dc80a",
    ),
}


class T01AuditError(RuntimeError):
    """T01 provenance, integrity or runtime verification failed."""


def verify_kernel(path, expected_bytes, expected_hash):
    """Verify one acquired kernel without loading it into memory."""

    if not path.is_file():
        raise T01AuditError(f"Missing kernel: {path.name}")

    if path.stat().st_size != expected_bytes:
        raise T01AuditError(f"Kernel size mismatch: {path.name}")

    digest = hashlib.sha256()

    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)

    if digest.hexdigest() != expected_hash:
        raise T01AuditError(f"Kernel SHA-256 mismatch: {path.name}")

    if path.stat().st_size != expected_bytes:
        raise T01AuditError(f"Kernel changed during verification: {path.name}")

    return digest.hexdigest()


def audit_t01(
    root=ARTIFACT_ROOT,
    *,
    spice_api=None,
    window_factory=None,
):
    """Assess complete T01 coverage in its predicted CK.

    A positive result establishes reported interpolation coverage,
    not pointing accuracy or valid camera geometry.
    """

    root = Path(root)
    provenance_report = provenance.build_report(root)

    if (
        provenance_report.get("audit_kind")
        != "mro_ctx_spice_geometry_provenance"
        or provenance_report.get("scientific_processing_approved")
        is not False
    ):
        raise T01AuditError("Unexpected provenance state")

    matches = [
        item
        for item in provenance_report["observations"]
        if item["product_id"] == PRODUCT_ID
    ]

    if len(matches) != 1:
        raise T01AuditError("Expected exactly one audited T01 observation")

    observation = matches[0]
    alternative = observation["orientation_alternative_candidate"]

    if (
        observation["meta_kernel"] != "mro_2006_v12.tm"
        or alternative is None
        or alternative["filename"] != KERNEL_SPECS["ck"][0]
        or alternative["classification_from_filename"]
        != "predicted_filename_candidate"
        or observation["scientific_processing_approved"] is not False
    ):
        raise T01AuditError("Unexpected T01 predicted CK provenance")

    references = observation["supporting_kernel_references"]

    for kind in ("lsk", "sclk", "fk"):
        filename = KERNEL_SPECS[kind][0]

        if references[kind] != f"$KERNELS/{kind}/{filename}":
            raise T01AuditError(
                f"Unexpected supporting kernel: {kind}"
            )

    # Confirm every local artifact before invoking CSPICE.
    paths = {}
    fingerprints = {}

    for kind, (name, size, digest) in KERNEL_SPECS.items():
        path = root / "mro_spice" / "kernels" / kind / name

        fingerprints[kind] = verify_kernel(path, size, digest)
        paths[kind] = path

    if spice_api is None:
        import spiceypy as spice_api

    if window_factory is None:
        from spiceypy.utils.support_types import SPICEDOUBLE_CELL
        window_factory = SPICEDOUBLE_CELL

    # This utility must run in a dedicated process.
    if spice_api.ktotal("ALL") != 0:
        raise T01AuditError("SPICE kernel pool must initially be empty")

    loaded = []

    try:
        for kind in ("lsk", "sclk", "fk"):
            filename = str(paths[kind].resolve())
            spice_api.furnsh(filename)
            loaded.append(filename)

        if spice_api.ktotal("ALL") != 3:
            raise T01AuditError("Unexpected loaded-kernel count")

        actual_clock = int(spice_api.ckmeta(CK_OBJECT, "SCLK"))
        actual_spacecraft = int(spice_api.ckmeta(CK_OBJECT, "SPK"))

        if actual_clock != SCLK_ID or actual_spacecraft != -74:
            raise T01AuditError("Frame-to-clock association mismatch")

        ck_path = str(paths["ck"].resolve())

        objects = sorted(int(obj) for obj in spice_api.ckobj(ck_path))

        if objects != [CK_OBJECT]:
            raise T01AuditError("Unexpected CK object inventory")

        # Up to 10,000 disjoint coverage intervals.
        window = spice_api.ckcov(
            ck_path,
            CK_OBJECT,
            True,
            "INTERVAL",
            0.0,
            "SCLK",
            window_factory(20000),
        )

        intervals = []

        for index in range(int(spice_api.wncard(window))):
            left, right = spice_api.wnfetd(window, index)
            intervals.append((float(left), float(right)))

        epochs = {}

        for label, utc in (
            ("start", observation["acquisition_start"]),
            ("end", observation["acquisition_stop"]),
        ):
            et = float(spice_api.str2et(utc))
            ticks = float(spice_api.sce2c(SCLK_ID, et))
            recovered_et = float(spice_api.sct2e(SCLK_ID, ticks))

            if not all(
                math.isfinite(value)
                for value in (et, ticks, recovered_et)
            ):
                raise T01AuditError("Nonfinite time conversion")

            residual_ms = abs(recovered_et - et) * 1000

            if residual_ms > 10:
                raise T01AuditError("SCLK round-trip exceeds 10 ms")

            epochs[label] = {
                "utc": utc,
                "et_tdb_seconds": et,
                "encoded_sclk_ticks": ticks,
                "roundtrip_residual_ms": residual_ms,
            }

        assessment = assess_observation_ticks(
            epochs["start"]["encoded_sclk_ticks"],
            epochs["end"]["encoded_sclk_ticks"],
            intervals,
        )

        result = {
            "audit_kind": "mro_t01_predicted_ck_coverage",
            "product_id": PRODUCT_ID,
            "ctx_label_sha256": observation["ctx_label_sha256"],
            "meta_kernel": observation["meta_kernel"],
            "kernel_fingerprints": fingerprints,
            "ck_filename": KERNEL_SPECS["ck"][0],
            "ck_classification": "predicted",
            "ck_object_id": CK_OBJECT,
            "sclk_id": SCLK_ID,
            "angular_velocity_required": True,
            "coverage_tolerance_ticks": 0.0,
            "epochs": epochs,
            "coverage": assessment,
            "sclk_et_numerical_roundtrip_verified": True,
            "clock_correlation_accuracy_verified": False,
            "reconstructed_ck_coverage_verified": False,
            "spk_binary_coverage_verified": False,
            "spacecraft_attitude_accuracy_verified": False,
            "camera_geometry_reconstructed": False,
            "scientific_processing_approved": False,
        }

    finally:
        # Remove only kernels loaded by this audit.
        for filename in reversed(loaded):
            spice_api.unload(filename)

        if spice_api.ktotal("ALL") != 0:
            raise T01AuditError("SPICE kernel pool was not restored")

    return result


def main():
    print(json.dumps(audit_t01(), indent=2))


if __name__ == "__main__":
    main()
