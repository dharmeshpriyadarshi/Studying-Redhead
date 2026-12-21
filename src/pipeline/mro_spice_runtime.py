"""Reproducible MRO SPICE runtime verification.

This module validates the previously acquired NASA LSK and
performs a controlled UTC/ET conversion.

Run the CLI in a dedicated Python process.

No network requests, downloads, or geometry reconstruction
are performed.
"""

import hashlib
import json
import math

from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[2]

LSK_PATH = (
    PROJECT_ROOT
    / "artifacts"
    / "mro_spice"
    / "kernels"
    / "lsk"
    / "naif0012.tls"
)

EXPECTED_BYTES = 6558

# Locally calculated acquisition fingerprint.
# This is not an independently authenticated NASA checksum.
EXPECTED_SHA256 = (
    "c4bc8c9e4028f2ee1acab4f1145169e4d2ad47"
    "e387c1812d16c70283787740d5"
)

EXPECTED_TOOLKIT = "CSPICE_N0067"

OBSERVATION_UTC = "2006-10-04T07:32:21.079"


class RuntimeVerificationError(RuntimeError):
    """SPICE runtime or kernel verification failed."""


def verify_lsk_runtime(path=LSK_PATH, *, spice_api=None):
    """Verify an LSK and perform a controlled time conversion.

    The SPICE kernel pool must contain no loaded kernels
    when this operation begins.

    Caller should execute this in a dedicated process.
    """

    kernel = Path(path)

    if not kernel.is_file():
        raise RuntimeVerificationError(
            "Required NASA LSK is missing"
        )

    raw = kernel.read_bytes()

    if len(raw) != EXPECTED_BYTES:
        raise RuntimeVerificationError(
            "Unexpected LSK byte count"
        )

    digest = hashlib.sha256(raw).hexdigest()

    if digest != EXPECTED_SHA256:
        raise RuntimeVerificationError(
            "LSK SHA-256 fingerprint mismatch"
        )

    try:
        content = raw.decode("ascii")
    except UnicodeDecodeError as exc:
        raise RuntimeVerificationError(
            "LSK is not ASCII text"
        ) from exc

    lines = content.splitlines()

    if not lines or lines[0].strip() != "KPL/LSK":
        raise RuntimeVerificationError(
            "Invalid LSK identification"
        )

    for marker in (
        r"\begindata",
        r"\begintext",
        "DELTET/DELTA_AT",
    ):
        if marker not in content:
            raise RuntimeVerificationError(
                f"Missing LSK structure: {marker}"
            )

    if spice_api is None:
        import spiceypy as spice_api

    # Never clear another component's loaded kernels.
    if spice_api.ktotal("ALL") != 0:
        raise RuntimeVerificationError(
            "SPICE loaded-kernel inventory must be empty"
        )

    toolkit = spice_api.tkvrsn("TOOLKIT")

    if toolkit != EXPECTED_TOOLKIT:
        raise RuntimeVerificationError(
            "Unexpected CSPICE toolkit version"
        )

    kernel_path = str(kernel.resolve())

    attempted_load = False

    try:
        attempted_load = True

        spice_api.furnsh(kernel_path)

        if spice_api.ktotal("ALL") != 1:
            raise RuntimeVerificationError(
                "Unexpected loaded-kernel count"
            )

        et = float(
            spice_api.str2et(OBSERVATION_UTC)
        )

        if not math.isfinite(et):
            raise RuntimeVerificationError(
                "Nonfinite ephemeris time"
            )

        recovered = spice_api.et2utc(
            et,
            "ISOC",
            3,
        )

        if recovered != OBSERVATION_UTC:
            raise RuntimeVerificationError(
                "UTC/ET round-trip mismatch"
            )

        result = {
            "kernel": kernel.name,
            "kernel_bytes": len(raw),
            "sha256": digest,
            "sha256_matches_local_fingerprint": True,
            "independent_nasa_checksum_verified": False,
            "cspice_toolkit": toolkit,
            "observation_utc": OBSERVATION_UTC,
            "ephemeris_time": et,
            "recovered_utc": recovered,
            "utc_et_roundtrip_verified": True,
            "spk_binary_coverage_verified": False,
            "ck_binary_coverage_verified": False,
            "scientific_processing_approved": False,
        }

    finally:
        if attempted_load:
            # Targeted unload rather than a global kclear().
            # This utility is intended for an isolated process.
            spice_api.unload(kernel_path)

            if spice_api.ktotal("ALL") != 0:
                raise RuntimeVerificationError(
                    "SPICE kernel inventory not restored"
                )

    return result


def main():
    report = verify_lsk_runtime()
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
