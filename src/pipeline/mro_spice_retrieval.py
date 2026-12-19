"""Controlled NASA MRO SPICE kernel retrieval.

Dry-run by default. Network downloads require --fetch.

The offline provenance inventory remains the authority for
eligible files and their previously observed HTTP sizes.

Acquisition does not establish scientific geometry validity.
"""

import argparse
import json
from pathlib import Path

import requests

from src.pipeline import mro_spice_acquisition as acquisition


NASA_BASE = (
    "https://naif.jpl.nasa.gov/pub/naif/pds/data/"
    "mro-m-spice-6-v1.0/mrosp_1000/data/"
)

DESTINATION_ROOT = Path(
    "artifacts/mro_spice/kernels"
)

REQUEST_HEADERS = {
    "Accept-Encoding": "identity",
    "User-Agent": "StudyingRedhead-Research/0.1",
}

REQUEST_TIMEOUT = (10, 45)


def select_kernel(kind, filename):
    """Select exactly one file from the verified acquisition inventory."""

    key = (kind, filename)

    if key not in acquisition.PREFLIGHT_SIZES:
        raise acquisition.IntegrityError(
            "Kernel is not in the fixed acquisition allowlist"
        )

    manifest = acquisition.build_manifest()

    matches = [
        item
        for item in manifest
        if (
            item["kind"] == kind
            and item["filename"] == filename
        )
    ]

    if len(matches) != 1:
        raise acquisition.IntegrityError(
            "Expected exactly one matching provenance entry"
        )

    selected = matches[0]

    if (
        selected["expected_bytes"]
        != acquisition.PREFLIGHT_SIZES[key]
    ):
        raise acquisition.IntegrityError(
            "Manifest size differs from pinned preflight"
        )

    return selected


def destination_for(kind, filename, root=DESTINATION_ROOT):
    """Construct the fixed kernel storage location."""

    if (kind, filename) not in acquisition.PREFLIGHT_SIZES:
        raise acquisition.IntegrityError(
            "Destination requested for unapproved kernel"
        )

    return Path(root) / kind / filename


def retrieve_kernel(
    kind,
    filename,
    *,
    root=DESTINATION_ROOT,
    expected_sha256=None,
    transport=None,
):
    """Retrieve one allowlisted file and publish it safely.

    No retry or automatic resume is performed.
    A failed transfer must not create a final kernel file.

    A newly calculated hash is a local fingerprint,
    not an independently authenticated NASA checksum.
    """

    selected = select_kernel(kind, filename)

    destination = destination_for(
        kind,
        filename,
        root,
    )

    # Reject existing files before initiating a transfer.
    if destination.exists() or destination.is_symlink():
        raise FileExistsError(
            f"Kernel already exists: {destination}"
        )

    url = NASA_BASE + kind + "/" + filename

    client = transport if transport is not None else requests

    with client.get(
        url,
        headers=REQUEST_HEADERS.copy(),
        stream=True,
        allow_redirects=False,
        timeout=REQUEST_TIMEOUT,
        verify=True,
    ) as response:

        result = acquisition.publish_stream(
            response,
            destination,
            selected["expected_bytes"],
            expected_sha256=expected_sha256,
        )

    return {
        "kernel_type": kind,
        "filename": filename,
        "destination": str(destination),
        "bytes": result["bytes"],
        "sha256": result["sha256"],
        "sha256_matched_pinned_value":
            result["sha256_matched_pinned_value"],
        "binary_coverage_verified": False,
        "scientific_processing_approved": False,
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Inspect or retrieve one allowlisted "
            "NASA MRO SPICE kernel."
        )
    )

    parser.add_argument(
        "--kind",
        required=True,
        choices=[
            "ck", "spk", "lsk", "pck",
            "sclk", "fk", "ik",
        ],
    )

    parser.add_argument(
        "--filename",
        required=True,
    )

    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Explicitly authorize the network download.",
    )

    args = parser.parse_args()

    selected = select_kernel(
        args.kind,
        args.filename,
    )

    if not args.fetch:

        summary = {
            "mode": "dry_run",
            "kernel_type": selected["kind"],
            "filename": selected["filename"],
            "expected_bytes": selected["expected_bytes"],
            "destination": str(
                destination_for(
                    args.kind,
                    args.filename,
                )
            ),
            "network_request_performed": False,
            "download_performed": False,
            "scientific_processing_approved": False,
        }

    else:

        result = retrieve_kernel(
            args.kind,
            args.filename,
        )

        summary = {
            "mode": "download",
            **result,
        }

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
