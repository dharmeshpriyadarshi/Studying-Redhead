"""Offline MRO SPICE acquisition inventory and safe byte-stream publisher.

This module intentionally makes no network requests.

HTTP retrieval is a separate step after dry-run and offline
regression verification.
"""

import hashlib
import json
import os
import re
import tempfile
from pathlib import Path

from src.pipeline import mro_spice_provenance as provenance


# HTTP HEAD Content-Length observations, not NASA-authenticated checksums.
# Recorded during the 2026-12-19 acquisition preflight.
# Recheck these values before substantial downloads.

PREFLIGHT_SIZES = {
    ("ck", "mro_sc_psp_060924_061013p.bc"): 11784192,
    ("ck", "mro_sc_psp_061003_061009.bc"): 219461632,
    ("ck", "mro_sc_psp_061205_061211.bc"): 205723648,
    ("ck", "mro_sc_psp_070109_070115.bc"): 207001600,
    ("fk", "mro_v15.tf"): 117638,
    ("fk", "mro_v16.tf"): 118674,
    ("ik", "mro_ctx_v11.ti"): 17812,
    ("lsk", "naif0011.tls"): 6384,
    ("lsk", "naif0012.tls"): 6558,
    ("pck", "pck00008.tpc"): 112892,
    ("sclk", "mro_sclkscet_00061_65536.tsc"): 22815,
    ("sclk", "mro_sclkscet_00094_65536.tsc"): 29228,
    ("spk", "mro_psp1.bsp"): 197176320,
    ("spk", "mro_psp2.bsp"): 132250624,
}


class IntegrityError(ValueError):
    """The byte stream or provenance inventory failed integrity checks."""


def build_manifest(report=None):
    """Reconcile HTTP sizes against the offline provenance inventory."""

    if report is None:
        report = provenance.build_report()

    if report.get("audit_kind") != "mro_ctx_spice_geometry_provenance":
        raise IntegrityError("Unexpected provenance audit kind")

    if report.get("products_checked") != 3:
        raise IntegrityError("Unexpected observation count")

    for flag in (
        "spk_binary_coverage_verified",
        "ck_binary_coverage_verified",
        "scientific_processing_approved",
    ):
        if report.get(flag) is not False:
            raise IntegrityError(
                f"Unexpected scientific approval state: {flag}"
            )

    observations = report["observations"]

    identifiers = [
        item["product_id"]
        for item in observations
    ]

    if (
        len(identifiers) != 3
        or set(identifiers) != set(provenance.OBSERVATION_CANDIDATES)
    ):
        raise IntegrityError("Unexpected CTX observation inventory")

    observed = set()

    for item in observations:

        observed.add((
            "spk",
            item["trajectory_candidate"]["filename"],
        ))

        observed.add((
            "ck",
            item["orientation_primary_candidate"]["filename"],
        ))

        alternative = item["orientation_alternative_candidate"]

        if alternative is not None:
            observed.add((
                "ck",
                alternative["filename"],
            ))

        for reference in item["supporting_kernel_references"].values():

            match = re.fullmatch(
                r"\$KERNELS/(lsk|pck|sclk|fk|ik)/"
                r"([A-Za-z0-9_.-]+)",
                reference,
            )

            if match is None:
                raise IntegrityError(
                    "Unexpected supporting kernel reference"
                )

            observed.add((
                match.group(1),
                match.group(2),
            ))

    if observed != set(PREFLIGHT_SIZES):
        raise IntegrityError(
            "Preflight file inventory differs from provenance"
        )

    return [
        {
            "kind": kind,
            "filename": name,
            "expected_bytes": size,
        }
        for (kind, name), size in sorted(PREFLIGHT_SIZES.items())
    ]


def publish_stream(
    response,
    destination,
    expected_bytes,
    *,
    expected_sha256=None,
    chunk_bytes=262144,
):
    """Validate a supplied HTTP response and publish without overwriting.

    This function does not make an HTTP request.

    It requires a complete HTTP 200 response, exact byte counts,
    and optionally a pinned expected SHA-256.

    Atomic hard-link creation prevents overwriting existing files.
    """

    target = Path(destination)

    if target.exists() or target.is_symlink():
        raise FileExistsError(
            f"Existing file must not be overwritten: {target}"
        )

    if type(expected_bytes) is not int or expected_bytes <= 0:
        raise ValueError("Expected byte count must be positive")

    if type(chunk_bytes) is not int or chunk_bytes <= 0:
        raise ValueError("Chunk byte count must be positive")

    if expected_sha256 is not None and not re.fullmatch(
        r"[a-f0-9]{64}",
        expected_sha256,
    ):
        raise ValueError(
            "Expected SHA-256 must be lowercase hexadecimal"
        )

    if response.status_code != 200:
        raise IntegrityError(
            "Only complete HTTP 200 responses are accepted"
        )

    headers = response.headers

    if headers.get("Content-Encoding", "identity").lower() != "identity":
        raise IntegrityError("Encoded responses are rejected")

    if headers.get("Content-Range") is not None:
        raise IntegrityError("Partial-range responses are rejected")

    length = headers.get("Content-Length")

    if length is None or not re.fullmatch(
        r"[0-9]+",
        str(length),
    ):
        raise IntegrityError(
            "A valid Content-Length is required"
        )

    if int(length) != expected_bytes:
        raise IntegrityError(
            "HTTP Content-Length differs from preflight size"
        )

    target.parent.mkdir(parents=True, exist_ok=True)

    temporary = None

    try:

        digest = hashlib.sha256()
        total = 0

        with tempfile.NamedTemporaryFile(
            mode="wb",
            prefix=".incoming_spice_",
            suffix=".part",
            dir=target.parent,
            delete=False,
        ) as handle:

            temporary = Path(handle.name)

            for chunk in response.iter_content(
                chunk_size=chunk_bytes
            ):

                if not isinstance(chunk, bytes):
                    raise IntegrityError(
                        "Unexpected response chunk type"
                    )

                total += len(chunk)

                if total > expected_bytes:
                    raise IntegrityError(
                        "Response exceeds declared byte count"
                    )

                handle.write(chunk)
                digest.update(chunk)

            handle.flush()
            os.fsync(handle.fileno())

        if total != expected_bytes:
            raise IntegrityError("Truncated response")

        sha256 = digest.hexdigest()

        if (
            expected_sha256 is not None
            and sha256 != expected_sha256
        ):
            raise IntegrityError(
                "SHA-256 differs from pinned expected value"
            )

        # Same-directory hard-link creation is atomic.
        # It fails if the destination already exists.
        #
        # If unsupported by the filesystem, fail safely.
        # Never fall back to an overwriting operation.

        os.link(temporary, target)

        return {
            "bytes": total,
            "sha256": sha256,
            "sha256_matched_pinned_value":
                expected_sha256 is not None,
        }

    finally:

        if temporary is not None:
            temporary.unlink(missing_ok=True)


def main():

    manifest = build_manifest()

    summary = {
        "files": len(manifest),
        "binary_files": sum(
            item["kind"] in ("spk", "ck")
            for item in manifest
        ),
        "size_mib": round(
            sum(
                item["expected_bytes"]
                for item in manifest
            ) / (1024 ** 2),
            2,
        ),
        "http_sizes_are_preflight_observations": True,
        "network_requests_performed": False,
        "downloads_performed": False,
        "scientific_processing_approved": False,
    }

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
