"""Deterministic CTX line-timing foundations.

Distinguishes nominal line epochs from modeled line-center
epochs. Does not certify physical exposure timing or geometry.
"""

import hashlib
import json
import math
from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from src.pipeline import ctx_pds3_label_audit as pds3
from src.pipeline import mro_spice_t01_audit as t01_audit


class CTXTimingAuditError(RuntimeError):
    """Invalid CTX timing metadata or timing model input."""


@dataclass(frozen=True)
class CTXLineTiming:
    """Exact nominal timing model using zero-based line indices."""

    line_count: int
    exposure_ms: Decimal
    sampling_factor: int

    def __post_init__(self):
        if type(self.line_count) is not int or self.line_count <= 0:
            raise CTXTimingAuditError("Invalid line count")

        if (
            not isinstance(self.exposure_ms, Decimal)
            or not self.exposure_ms.is_finite()
            or self.exposure_ms <= 0
        ):
            raise CTXTimingAuditError("Invalid exposure duration")

        if (
            type(self.sampling_factor) is not int
            or self.sampling_factor not in (1, 2)
        ):
            raise CTXTimingAuditError("Invalid CTX sampling factor")

    @property
    def line_period_seconds(self):
        return (
            self.exposure_ms
            * Decimal(self.sampling_factor)
            / Decimal(1000)
        )

    @property
    def half_line_period_seconds(self):
        return self.line_period_seconds / Decimal(2)

    @property
    def first_to_last_offset_seconds(self):
        return self.nominal_offset_seconds(self.line_count - 1)

    @property
    def full_nominal_duration_seconds(self):
        return self.line_period_seconds * Decimal(self.line_count)

    def nominal_offset_seconds(self, line_index):
        """Return the nominal offset of a zero-based image line."""

        if (
            type(line_index) is not int
            or not 0 <= line_index < self.line_count
        ):
            raise CTXTimingAuditError("Invalid CTX line index")

        return self.line_period_seconds * Decimal(line_index)

    def modeled_center_offset_seconds(self, line_index):
        """Return the ISIS-style modeled line-center offset."""

        return (
            self.nominal_offset_seconds(line_index)
            + self.half_line_period_seconds
        )



ROOT = t01_audit.ARTIFACT_ROOT
PRODUCT_ID = t01_audit.PRODUCT_ID

LABEL_FILENAME = (
    "t01_000883_2006_xi_20n281w_attached_label.bin"
)

LABEL_BYTES = 5056
LABEL_SHA256 = pds3.EXPECTED[PRODUCT_ID]["sha256"]

TIME_KERNEL_SPECS = {
    kind: t01_audit.KERNEL_SPECS[kind]
    for kind in ("lsk", "sclk")
}

EXPECTED_LABEL_FIELDS = {
    "PDS_VERSION_ID": "PDS3",
    "PRODUCT_ID": PRODUCT_ID,
    "INSTRUMENT_ID": "CTX",
    "TARGET_NAME": "MARS",
    "DATA_SET_ID": "MRO-M-CTX-2-EDR-L0-V1.0",
    "START_TIME": "2006-10-04T07:32:21.079",
    "STOP_TIME": "2006-10-04T07:32:34.531",
    "SPACECRAFT_CLOCK_START_COUNT": "0844414359:228",
    "SPACECRAFT_CLOCK_STOP_COUNT": "N/A",
    "LINE_EXPOSURE_DURATION": "1.877 <MSEC>",
    "SAMPLING_FACTOR": "1",
    "LINES": "7168",
    "LINE_SAMPLES": "5056",
    "SAMPLE_FIRST_PIXEL": "0",
}


def _read_t01_timing_metadata(root):
    """Verify and parse the original attached T01 label."""

    path = (
        root / "ctx_ode" / "pds3_labels"
        / LABEL_FILENAME
    )

    if path.is_symlink() or not path.is_file():
        raise CTXTimingAuditError("Missing or invalid T01 label")

    if path.stat().st_size != LABEL_BYTES:
        raise CTXTimingAuditError("Unexpected T01 label size")

    raw = path.read_bytes()

    if len(raw) != LABEL_BYTES:
        raise CTXTimingAuditError("T01 label changed during read")

    digest = hashlib.sha256(raw).hexdigest()

    if digest != LABEL_SHA256:
        raise CTXTimingAuditError("T01 label SHA-256 mismatch")

    try:
        fields, _ = pds3.parse_fields(raw)

        for name, expected in EXPECTED_LABEL_FIELDS.items():
            if pds3.value(fields, name) != expected:
                raise CTXTimingAuditError(
                    f"Unexpected T01 label field: {name}"
                )

        exposure = Decimal(
            pds3.value(
                fields, "LINE_EXPOSURE_DURATION"
            ).split()[0]
        )

        timing = CTXLineTiming(
            line_count=pds3.number(fields, "LINES"),
            exposure_ms=exposure,
            sampling_factor=pds3.number(
                fields, "SAMPLING_FACTOR"
            ),
        )

    except (ValueError, ArithmeticError) as error:
        raise CTXTimingAuditError(
            "Invalid T01 timing metadata"
        ) from error

    metadata = {
        "product_id": PRODUCT_ID,
        "label_sha256": digest,
        "label_bytes": len(raw),
        "commanded_start_utc": pds3.value(
            fields, "START_TIME"
        ),
        "commanded_stop_utc": pds3.value(
            fields, "STOP_TIME"
        ),
        "sclk_start_count": pds3.value(
            fields, "SPACECRAFT_CLOCK_START_COUNT"
        ),
        "sclk_stop_count": pds3.value(
            fields, "SPACECRAFT_CLOCK_STOP_COUNT"
        ),
        "recorded_line_samples": pds3.number(
            fields, "LINE_SAMPLES"
        ),
        "sample_first_pixel": pds3.number(
            fields, "SAMPLE_FIRST_PIXEL"
        ),
        "line_count": timing.line_count,
        "line_exposure_ms": str(timing.exposure_ms),
        "sampling_factor": timing.sampling_factor,
    }

    return metadata, timing


def _sample_line(spice_api, timing, start_et, index):
    """Evaluate both timing conventions at a selected line."""

    nominal_offset = timing.nominal_offset_seconds(index)
    center_offset = timing.modeled_center_offset_seconds(index)

    nominal_et = start_et + float(nominal_offset)
    center_et = start_et + float(center_offset)

    if not (
        math.isfinite(nominal_et)
        and math.isfinite(center_et)
        and nominal_et < center_et
    ):
        raise CTXTimingAuditError("Invalid modeled line epochs")

    return {
        "line_index": index,
        "nominal_offset_seconds": str(nominal_offset),
        "modeled_center_offset_seconds": str(center_offset),
        "nominal_et_tdb_seconds": nominal_et,
        "modeled_center_et_tdb_seconds": center_et,
        "nominal_utc": spice_api.et2utc(
            nominal_et, "ISOC", 6
        ),
        "modeled_center_utc": spice_api.et2utc(
            center_et, "ISOC", 6
        ),
    }


def audit_ctx_timing(root=ROOT, *, spice_api=None):
    """Audit T01 clock-derived nominal and modeled line timing."""

    root = Path(root)

    if spice_api is None:
        import spiceypy as spice_api

    if spice_api.ktotal("ALL") != 0:
        raise CTXTimingAuditError(
            "SPICE kernel pool must initially be empty"
        )

    metadata, timing = _read_t01_timing_metadata(root)

    paths = {}
    fingerprints = {}

    for kind, (filename, size, digest) in TIME_KERNEL_SPECS.items():
        path = root / "mro_spice" / "kernels" / kind / filename

        if path.is_symlink():
            raise CTXTimingAuditError(
                "Symbolic-link kernel not permitted"
            )

        fingerprints[kind] = t01_audit.verify_kernel(
            path, size, digest
        )
        paths[kind] = path

    loaded = []

    try:
        for kind in ("lsk", "sclk"):
            absolute = str(paths[kind].resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if spice_api.ktotal("ALL") != 2:
            raise CTXTimingAuditError(
                "Unexpected furnished-kernel inventory"
            )

        utc_start = float(spice_api.str2et(
            metadata["commanded_start_utc"]
        ))

        utc_stop = float(spice_api.str2et(
            metadata["commanded_stop_utc"]
        ))

        clock_start = float(spice_api.scs2e(
            t01_audit.SCLK_ID,
            metadata["sclk_start_count"],
        ))

        if not (
            all(math.isfinite(value) for value in (
                utc_start, utc_stop, clock_start
            ))
            and utc_start < utc_stop
            and clock_start < utc_stop
        ):
            raise CTXTimingAuditError(
                "Invalid decoded observation interval"
            )

        indexes = (
            0,
            1,
            (timing.line_count - 1) // 2,
            timing.line_count // 2,
            timing.line_count - 1,
        )

        samples = [
            _sample_line(
                spice_api, timing, clock_start, index
            )
            for index in indexes
        ]

        last_nominal = samples[-1][
            "nominal_et_tdb_seconds"
        ]

        last_center = samples[-1][
            "modeled_center_et_tdb_seconds"
        ]

        modeled_end = (
            clock_start
            + float(timing.full_nominal_duration_seconds)
        )

        if not (
            math.isfinite(modeled_end)
            and last_nominal < last_center < modeled_end
        ):
            raise CTXTimingAuditError(
                "Invalid final-line timing order"
            )

        reconciliation = {
            "commanded_start_et_tdb_seconds": utc_start,
            "commanded_stop_et_tdb_seconds": utc_stop,
            "sclk_start_et_tdb_seconds": clock_start,
            "clock_start_minus_commanded_start_seconds": (
                clock_start - utc_start
            ),
            "commanded_duration_seconds": (
                utc_stop - utc_start
            ),
            "last_nominal_minus_commanded_stop_seconds": (
                last_nominal - utc_stop
            ),
            "last_center_minus_commanded_stop_seconds": (
                last_center - utc_stop
            ),
            "modeled_end_minus_commanded_stop_seconds": (
                modeled_end - utc_stop
            ),
        }

    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

        if spice_api.ktotal("ALL") != 0:
            raise CTXTimingAuditError(
                "SPICE kernel pool not restored"
            )

    return {
        "audit_kind": "mro_ctx_t01_line_timing",
        "product_id": PRODUCT_ID,
        "metadata": metadata,
        "kernel_fingerprints": fingerprints,
        "line_period_seconds": str(
            timing.line_period_seconds
        ),
        "half_line_period_seconds": str(
            timing.half_line_period_seconds
        ),
        "first_to_last_offset_seconds": str(
            timing.first_to_last_offset_seconds
        ),
        "full_nominal_duration_seconds": str(
            timing.full_nominal_duration_seconds
        ),
        "reconciliation": reconciliation,
        "sampled_line_epochs": samples,
        "local_label_fingerprint_verified": True,
        "local_time_kernel_fingerprints_verified": True,
        "clock_reconciliation_evaluated": True,
        "modeled_center_convention_evaluated": True,
        "kernel_pool_restored": True,
        "independent_nasa_checksums_verified": False,
        "independent_per_line_timing_accuracy_verified": False,
        "physical_exposure_center_convention_verified": False,
        "pixel_level_camera_geometry_verified": False,
        "scientific_processing_approved": False,
    }


def main():
    print(json.dumps(audit_ctx_timing(), indent=2))


if __name__ == "__main__":
    main()
