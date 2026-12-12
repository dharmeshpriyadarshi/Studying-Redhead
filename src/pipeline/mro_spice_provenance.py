"""Offline provenance inventory for MRO CTX observation geometry.

This module validates archived PDS3 labels and annual meta-kernel
references. It does not inspect binary SPK/CK coverage or reconstruct
camera geometry.
"""

import hashlib
import json
import re
from datetime import datetime
from pathlib import Path

from src.pipeline import ctx_pds3_label_audit as ctx_labels


ARTIFACT_ROOT = Path("artifacts")

DATASET_ID = "MRO-M-SPICE-6-V1.0"

SPK_LABELS = {
    "mro_psp1": (
        "723bc69f159275d63ead0f0d332e1e3d921760"
        "db639298065bc1c5daaae4337e"
    ),
    "mro_psp2": (
        "1fa3c51698ec96ac793cd041d01a41cdc4e"
        "7272d93613c35896197a733630036"
    ),
}

CK_LABELS = {
    "mro_sc_psp_061205_061211": (
        "2947d780f8f7f305c783879614c90d4b4a78"
        "cdad4324fa47d9387a40046e4a7c"
    ),
    "mro_sc_psp_070109_070115": (
        "f8a33c5254e83434aed8876450b1a500b3e"
        "8210febec5307c00c2988333a1bd2"
    ),
    "mro_sc_psp_061003_061009": (
        "0571f10886e962c194c199c6dcd910b0b6de"
        "28e425e33e42e464cc5e0746fa7b"
    ),
    "mro_sc_psp_060924_061013p": (
        "468d9107b5af62745eb75ccaf5c770af8ec9"
        "37f7c09d6c73ca33ea71f25d19b5"
    ),
}

META_KERNELS = {
    "mro_2006_v12.tm": (
        "741c4efc3697a50ce10b7c2f00d4d423058"
        "77fb6f493009762d509ecbaf0758d"
    ),
    "mro_2007_v12.tm": (
        "f763e8266dfc46a52b4447954cceaca219a"
        "0eeb819329b8369e9085d3ea6c89e"
    ),
}

OBSERVATION_CANDIDATES = {
    "P02_001754_2021_XI_22N281W": {
        "meta_kernel": "mro_2006_v12.tm",
        "spk": "mro_psp1",
        "primary_ck": "mro_sc_psp_061205_061211",
        "alternative_ck": None,
    },
    "P03_002176_2024_XI_22N283W": {
        "meta_kernel": "mro_2007_v12.tm",
        "spk": "mro_psp2",
        "primary_ck": "mro_sc_psp_070109_070115",
        "alternative_ck": None,
    },
    "T01_000883_2006_XI_20N281W": {
        "meta_kernel": "mro_2006_v12.tm",
        "spk": "mro_psp1",
        "primary_ck": "mro_sc_psp_061003_061009",
        "alternative_ck": "mro_sc_psp_060924_061013p",
    },
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_pinned(path, expected_sha256):
    """Read an existing file and verify its pinned fingerprint."""

    raw = path.read_bytes()

    digest = hashlib.sha256(raw).hexdigest()

    require(
        digest == expected_sha256,
        f"SHA-256 mismatch: {path.name}",
    )

    return raw


def read_label(path, expected_sha256, filename, kernel_type):
    """Validate a detached PDS3 SPICE label."""

    raw = read_pinned(path, expected_sha256)

    fields, _ = ctx_labels.parse_fields(raw)

    get = lambda name: ctx_labels.value(fields, name)

    require(
        get("PDS_VERSION_ID") == "PDS3",
        f"Unexpected PDS version: {filename}",
    )

    require(
        get("DATA_SET_ID") == DATASET_ID,
        f"Unexpected SPICE dataset: {filename}",
    )

    require(
        get("PRODUCT_ID") == filename,
        f"Kernel product identity mismatch: {filename}",
    )

    require(
        get("KERNEL_TYPE_ID") == kernel_type,
        f"Kernel type mismatch: {filename}",
    )

    require(
        get("TARGET_NAME") == "MARS",
        f"Unexpected SPICE target: {filename}",
    )

    start = datetime.fromisoformat(
        get("START_TIME")
    )

    stop = datetime.fromisoformat(
        get("STOP_TIME")
    )

    require(
        stop > start,
        f"Invalid kernel label time interval: {filename}",
    )

    return {
        "filename": filename,
        "label_sha256": expected_sha256,
        "label_bytes": len(raw),
        "kernel_type_id": kernel_type,
        "declared_start": start.isoformat(),
        "declared_stop": stop.isoformat(),
        "start_datetime": start,
        "stop_datetime": stop,
    }


def read_meta_kernel(path, expected_sha256):
    """Validate a pinned meta-kernel and extract its load inventory."""

    raw = read_pinned(path, expected_sha256)

    text = raw.decode("latin-1")

    require(
        text.lstrip().startswith("KPL/MK"),
        f"Invalid meta-kernel header: {path.name}",
    )

    require(
        r"\begindata" in text,
        f"Missing meta-kernel data section: {path.name}",
    )

    matches = re.findall(
        r"(?s)\bKERNELS_TO_LOAD\s*=\s*\((.*?)\)",
        text,
    )

    require(
        len(matches) == 1,
        f"Unexpected kernel-load inventory: {path.name}",
    )

    references = re.findall(
        r"'(\$KERNELS/[a-z]+/[A-Za-z0-9_.-]+)'",
        matches[0],
    )

    require(
        len(references) > 0,
        f"Empty kernel inventory: {path.name}",
    )

    require(
        len(references) == len(set(references)),
        f"Duplicate kernel reference: {path.name}",
    )

    return {
        "filename": path.name,
        "sha256": expected_sha256,
        "references": references,
    }


def unique_dependency(references, directory, pattern):
    """Select one unambiguous dependency from a meta-kernel."""

    prefix = f"$KERNELS/{directory}/"

    matches = [
        reference
        for reference in references
        if reference.startswith(prefix)
        and re.fullmatch(
            pattern,
            reference[len(prefix):],
        )
    ]

    require(
        len(matches) == 1,
        f"Expected one {directory} dependency matching {pattern}",
    )

    return matches[0]


def inspect_dependencies(meta):
    """Preserve each annual meta-kernel's dependency versions."""

    references = meta["references"]

    return {
        "lsk": unique_dependency(
            references, "lsk", r"naif\d+\.tls"
        ),
        "pck": unique_dependency(
            references, "pck", r"pck\d+\.tpc"
        ),
        "sclk": unique_dependency(
            references,
            "sclk",
            r"mro_sclkscet_[A-Za-z0-9_]+\.tsc",
        ),
        "fk": unique_dependency(
            references, "fk", r"mro_v\d+\.tf"
        ),
        "ctx_ik": unique_dependency(
            references, "ik", r"mro_ctx_v\d+\.ti"
        ),
    }


def window_contains(kernel, observation_start, observation_stop):
    """Check only detached-label time-window containment."""

    return (
        kernel["start_datetime"] <= observation_start
        and observation_stop <= kernel["stop_datetime"]
    )


def inspect_ck_candidate(
    name,
    ck_inventory,
    meta,
    observation_start,
    observation_stop,
):
    """Reconcile CK label coverage and meta-kernel membership."""

    kernel = ck_inventory[name]

    reference = f"$KERNELS/ck/{name}.bc"

    require(
        reference in meta["references"],
        f"CK not referenced by meta-kernel: {name}",
    )

    require(
        window_contains(
            kernel,
            observation_start,
            observation_stop,
        ),
        f"CK label does not cover observation: {name}",
    )

    category = (
        "predicted_filename_candidate"
        if name.endswith("p")
        else "telemetry_based_filename_candidate"
    )

    return {
        "filename": name + ".bc",
        "label_sha256": kernel["label_sha256"],
        "declared_start": kernel["declared_start"],
        "declared_stop": kernel["declared_stop"],
        "classification_from_filename": category,
        "declared_time_window_contains_observation": True,
        "binary_segment_coverage_verified": False,
        "spacecraft_orientation_verified": False,
    }


def build_report(root=ARTIFACT_ROOT):
    """Build a reproducible report from locally archived evidence."""

    root = Path(root)

    ctx_root = root / "ctx_ode"
    spice_root = root / "mro_spice"

    # Revalidate the existing CTX PDS3 evidence.
    ctx_report = ctx_labels.build_report(ctx_root)

    require(
        ctx_report["label_metadata_integrity_passed"] is True,
        "CTX label provenance validation failed.",
    )

    require(
        ctx_report["scientific_processing_approved"] is False,
        "Unsafe CTX scientific approval state.",
    )

    require(
        {
            item["product_id"]
            for item in ctx_report["products"]
        } == set(OBSERVATION_CANDIDATES),
        "CTX observation inventory mismatch.",
    )

    # Independently verify archived SPK labels.
    spk_inventory = {}

    for name, digest in SPK_LABELS.items():
        spk_inventory[name] = read_label(
            spice_root / (name + ".lbl"),
            digest,
            name + ".bsp",
            "SPK",
        )

    # Independently verify archived CK labels.
    ck_inventory = {}

    for name, digest in CK_LABELS.items():
        ck_inventory[name] = read_label(
            spice_root / "ck_labels" / (name + ".lbl"),
            digest,
            name + ".bc",
            "CK",
        )

    # Independently verify annual meta-kernels.
    meta_inventory = {}

    for name, digest in META_KERNELS.items():
        meta_inventory[name] = read_meta_kernel(
            spice_root / "metakernels" / name,
            digest,
        )

    observations = []

    for ctx in sorted(
        ctx_report["products"],
        key=lambda item: item["product_id"],
    ):
        identifier = ctx["product_id"]

        selection = OBSERVATION_CANDIDATES[identifier]

        start = datetime.fromisoformat(
            ctx["acquisition_start"]
        )

        stop = datetime.fromisoformat(
            ctx["acquisition_stop"]
        )

        require(
            stop > start,
            f"Invalid CTX observation interval: {identifier}",
        )

        meta = meta_inventory[
            selection["meta_kernel"]
        ]

        dependencies = inspect_dependencies(meta)

        spk_name = selection["spk"]
        spk = spk_inventory[spk_name]

        require(
            f"$KERNELS/spk/{spk_name}.bsp"
            in meta["references"],
            f"SPK missing from meta-kernel: {identifier}",
        )

        require(
            window_contains(spk, start, stop),
            f"SPK label does not cover observation: {identifier}",
        )

        primary_name = selection["primary_ck"]

        primary = inspect_ck_candidate(
            primary_name,
            ck_inventory,
            meta,
            start,
            stop,
        )

        require(
            primary["classification_from_filename"]
            == "telemetry_based_filename_candidate",
            f"Unexpected primary CK category: {identifier}",
        )

        alternative = None

        if selection["alternative_ck"] is not None:
            alternative = inspect_ck_candidate(
                selection["alternative_ck"],
                ck_inventory,
                meta,
                start,
                stop,
            )

            require(
                alternative["classification_from_filename"]
                == "predicted_filename_candidate",
                f"Unexpected alternative CK category: {identifier}",
            )

        observations.append({
            "product_id": identifier,
            "ctx_label_sha256": ctx["label_sha256"],
            "acquisition_start": ctx["acquisition_start"],
            "acquisition_stop": ctx["acquisition_stop"],
            "archived_ctx_quality": ctx["data_quality_desc"],
            "quality_review_required":
                ctx["quality_review_required"],
            "meta_kernel": meta["filename"],
            "meta_kernel_sha256": meta["sha256"],
            "trajectory_candidate": {
                "filename": spk_name + ".bsp",
                "label_sha256": spk["label_sha256"],
                "declared_start": spk["declared_start"],
                "declared_stop": spk["declared_stop"],
                "declared_time_window_contains_observation": True,
                "binary_segment_coverage_verified": False,
            },
            "orientation_primary_candidate": primary,
            "orientation_alternative_candidate": alternative,
            "supporting_kernel_references": dependencies,
            "spacecraft_clock_conversion_verified": False,
            "camera_geometry_reconstructed": False,
            "ready_for_scientific_processing": False,
            "scientific_processing_approved": False,
        })

    return {
        "audit_kind": "mro_ctx_spice_geometry_provenance",
        "products_checked": len(observations),
        "spk_labels_verified": len(spk_inventory),
        "ck_labels_verified": len(ck_inventory),
        "meta_kernels_verified": len(meta_inventory),
        "archived_label_time_windows_checked": True,
        "spk_binary_coverage_verified": False,
        "ck_binary_coverage_verified": False,
        "spacecraft_orientation_verified": False,
        "spacecraft_clock_conversion_verified": False,
        "camera_geometry_reconstructed": False,
        "ctx_mola_alignment_verified": False,
        "scientific_processing_approved": False,
        "observations": observations,
    }


def main():
    report = build_report()

    output = (
        ARTIFACT_ROOT
        / "mro_spice"
        / "ctx_geometry_provenance_audit.json"
    )

    temporary = output.with_suffix(".json.tmp")

    temporary.write_text(
        json.dumps(report, indent=2) + "\n",
        encoding="utf-8",
    )

    temporary.replace(output)

    summary = {
        "products_checked": report["products_checked"],
        "spk_labels_verified": report["spk_labels_verified"],
        "ck_labels_verified": report["ck_labels_verified"],
        "meta_kernels_verified":
            report["meta_kernels_verified"],
        "archived_label_time_windows_checked":
            report["archived_label_time_windows_checked"],
        "spk_binary_coverage_verified": False,
        "ck_binary_coverage_verified": False,
        "camera_geometry_reconstructed": False,
        "scientific_processing_approved": False,
    }

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
