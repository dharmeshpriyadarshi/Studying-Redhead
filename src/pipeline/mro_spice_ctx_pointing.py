"""Observation-specific MRO CTX reconstructed pointing audit.

Verifies navigation dependencies, CTX instrument metadata,
and sampled time-dependent attitude consistency.

Does not certify pointing accuracy or camera geometry.
"""

import json
import math
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_provenance as provenance
from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline import mro_spice_t01_navigation as navigation


ROOT = navigation.ROOT

KERNELS = (
    (
        "lsk", "naif0012.tls", 6558,
        "c4bc8c9e4028f2ee1acab4f1145169e4d2ad47e387c1812d16c70283787740d5",
    ),
    (
        "sclk", "mro_sclkscet_00094_65536.tsc", 29228,
        "690523572c85b67942c0d91efab4df08f6ee790d611fb6c226e845ad60a515af",
    ),
    (
        "fk", "mro_v16.tf", 118674,
        "aa7390e218910c9bd9733d1ab40800bc467e9ecc5cf7be9286ceb6afb552132e",
    ),
    (
        "ik", "mro_ctx_v11.ti", 17812,
        "965fb83b480d483c33a2def2aee287db4efedfe40243295f6754f7cf396c3978",
    ),
    (
        "ck", navigation.CK_NAME,
        navigation.CK_BYTES, navigation.CK_SHA256,
    ),
)

FRAMES = {
    "MRO_CTX": -74021,
    "MRO_SPACECRAFT": -74000,
    "MRO_MME_OF_DATE": -74900,
    "J2000": 1,
}

CALIBRATION_FIELDS = {
    "FOCAL_LENGTH": 1,
    "PIXEL_PITCH": 1,
    "BORESIGHT_SAMPLE": 1,
    "BORESIGHT_LINE": 1,
    "OD_K": 3,
    "PIXEL_SAMPLES": 1,
    "PIXEL_LINES": 1,
}


class CTXPointingAuditError(RuntimeError):
    """Invalid CTX pointing, provenance, or geometry evidence."""


def _rotation(value, label):
    matrix = np.asarray(value, dtype=float)

    if matrix.shape != (3, 3):
        raise CTXPointingAuditError(
            f"{label}: invalid matrix dimensions"
        )

    if not np.all(np.isfinite(matrix)):
        raise CTXPointingAuditError(
            f"{label}: nonfinite matrix"
        )

    error = float(
        np.max(np.abs(matrix @ matrix.T - np.eye(3)))
    )

    determinant = float(np.linalg.det(matrix))

    if error > 1e-8 or abs(determinant - 1.0) > 1e-8:
        raise CTXPointingAuditError(
            f"{label}: invalid rotation"
        )

    return matrix


def _instrument_metadata(spice):
    shape, frame, boresight, count, bounds = (
        spice.getfov(-74021, 4)
    )

    boresight = np.asarray(boresight, dtype=float)
    bounds = np.asarray(bounds, dtype=float)

    if (
        shape != "RECTANGLE"
        or frame != "MRO_CTX"
        or count != 4
        or bounds.shape != (4, 3)
        or boresight.shape != (3,)
        or not np.all(np.isfinite(bounds))
        or not np.all(np.isfinite(boresight))
        or not np.allclose(
            boresight, [0.0, 0.0, 1.0],
            rtol=0.0, atol=1e-12,
        )
    ):
        raise CTXPointingAuditError(
            "Unexpected CTX field-of-view definition"
        )

    calibration = {}

    for field, count_expected in CALIBRATION_FIELDS.items():
        keyword = f"INS-74021_{field}"

        values = [
            float(value)
            for value in spice.gdpool(keyword, 0, 16)
        ]

        if (
            len(values) != count_expected
            or not all(math.isfinite(v) for v in values)
        ):
            raise CTXPointingAuditError(
                f"Invalid CTX calibration entry: {keyword}"
            )

        calibration[field] = values

    if (
        calibration["FOCAL_LENGTH"][0] <= 0
        or calibration["PIXEL_PITCH"][0] <= 0
        or calibration["PIXEL_SAMPLES"] != [5000.0]
        or calibration["PIXEL_LINES"] != [1.0]
    ):
        raise CTXPointingAuditError(
            "Unexpected CTX detector or optical metadata"
        )

    return {
        "instrument_id": -74021,
        "frame": frame,
        "fov_shape": shape,
        "boresight": boresight.tolist(),
        "fov_boundary_vectors": bounds.tolist(),
        "calibration_metadata": calibration,
        "historical_calibration_validated": False,
    }


def _sample_epoch(spice, name, et, boresight):
    """Compare direct CK pointing and composed frame rotations."""

    if not math.isfinite(et):
        raise CTXPointingAuditError("Nonfinite observation ET")

    ticks = float(spice.sce2c(-74, et))

    result = spice.ckgpav(
        -74000,
        ticks,
        0.0,
        "MRO_MME_OF_DATE",
    )

    if len(result) == 3:
        cmat, av, returned_ticks = result
    elif len(result) == 4:
        cmat, av, returned_ticks, found = result
        if not found:
            raise CTXPointingAuditError(
                "Reconstructed CK record not found"
            )
    else:
        raise CTXPointingAuditError(
            "Unexpected CKGPAV result"
        )

    ck_matrix = _rotation(cmat, "Direct CK attitude")
    av = np.asarray(av, dtype=float)
    returned_ticks = float(returned_ticks)

    if (
        av.shape != (3,)
        or not np.all(np.isfinite(av))
        or not math.isfinite(ticks)
        or not math.isfinite(returned_ticks)
        or abs(returned_ticks - ticks) > 1e-3
    ):
        raise CTXPointingAuditError(
            "Invalid CK angular velocity or clock timestamp"
        )

    reference_to_spacecraft = _rotation(
        spice.pxform(
            "MRO_MME_OF_DATE",
            "MRO_SPACECRAFT",
            et,
        ),
        "Reference-to-spacecraft",
    )

    ck_difference = float(
        np.max(np.abs(ck_matrix - reference_to_spacecraft))
    )

    direct = _rotation(
        spice.pxform("MRO_CTX", "J2000", et),
        "CTX-to-J2000",
    )

    ctx_to_sc = _rotation(
        spice.pxform("MRO_CTX", "MRO_SPACECRAFT", et),
        "CTX-to-spacecraft",
    )

    sc_to_mme = _rotation(
        spice.pxform(
            "MRO_SPACECRAFT",
            "MRO_MME_OF_DATE",
            et,
        ),
        "Spacecraft-to-MME",
    )

    mme_to_j2000 = _rotation(
        spice.pxform("MRO_MME_OF_DATE", "J2000", et),
        "MME-to-J2000",
    )

    composed = mme_to_j2000 @ sc_to_mme @ ctx_to_sc

    composition_difference = float(
        np.max(np.abs(direct - composed))
    )

    if ck_difference > 1e-9 or composition_difference > 1e-9:
        raise CTXPointingAuditError(
            "CK and frame transformations disagree"
        )

    direction = direct @ boresight

    if not np.isclose(
        np.linalg.norm(direction),
        1.0,
        rtol=0.0,
        atol=1e-10,
    ):
        raise CTXPointingAuditError(
            "Invalid inertial boresight direction"
        )

    return {
        "epoch": name,
        "et_tdb_seconds": et,
        "requested_sclk_ticks": ticks,
        "returned_sclk_ticks": returned_ticks,
        "angular_velocity_rad_per_s": av.tolist(),
        "angular_velocity_magnitude_rad_per_s": float(
            np.linalg.norm(av)
        ),
        "ck_frame_matrix_max_difference": ck_difference,
        "rotation_composition_max_difference": (
            composition_difference
        ),
        "boresight_j2000": direction.tolist(),
        "ctx_to_j2000": direct.tolist(),
    }


def audit_ctx_pointing(root=ROOT, *, spice_api=None):
    """Audit T01 CTX reconstructed pointing using local kernels."""

    root = Path(root)

    if spice_api is None:
        import spiceypy as spice_api

    if spice_api.ktotal("ALL") != 0:
        raise CTXPointingAuditError(
            "SPICE kernel pool must initially be empty"
        )

    navigation_report = navigation.audit_navigation(
        root,
        spice_api=spice_api,
    )

    if not (
        navigation_report["spk_t01_coverage_verified"]
        and navigation_report[
            "reconstructed_ck_t01_coverage_verified"
        ]
        and navigation_report[
            "predicted_ck_t01_coverage_verified"
        ]
        and navigation_report[
            "scientific_processing_approved"
        ] is False
    ):
        raise CTXPointingAuditError(
            "Required T01 navigation coverage not established"
        )

    t01 = t01_audit.audit_t01(
        root,
        spice_api=spice_api,
    )

    if t01["product_id"] != navigation_report["product_id"]:
        raise CTXPointingAuditError(
            "T01 product identity mismatch"
        )

    report = provenance.build_report(root)

    matches = [
        observation
        for observation in report["observations"]
        if observation["product_id"] == t01["product_id"]
    ]

    if len(matches) != 1:
        raise CTXPointingAuditError(
            "Expected exactly one T01 provenance record"
        )

    references = matches[0]["supporting_kernel_references"]

    if (
        references["fk"] != "$KERNELS/fk/mro_v16.tf"
        or references["ctx_ik"]
        != "$KERNELS/ik/mro_ctx_v11.ti"
    ):
        raise CTXPointingAuditError(
            "Unexpected T01 frame or instrument dependency"
        )

    kernel_root = root / "mro_spice" / "kernels"
    paths = []

    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename

        if path.is_symlink():
            raise CTXPointingAuditError(
                "Symbolic-link kernel not permitted"
            )

        t01_audit.verify_kernel(path, size, sha)

        paths.append(path)

    start = float(
        t01["epochs"]["start"]["et_tdb_seconds"]
    )
    end = float(
        t01["epochs"]["end"]["et_tdb_seconds"]
    )

    if not (
        math.isfinite(start)
        and math.isfinite(end)
        and start < end
    ):
        raise CTXPointingAuditError(
            "Invalid T01 observation interval"
        )

    epochs = (
        ("START", start),
        ("MIDPOINT", (start + end) / 2.0),
        ("END", end),
    )

    loaded = []

    try:
        for path in paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != 5
            or spice_api.ktotal("CK") != 1
        ):
            raise CTXPointingAuditError(
                "Unexpected furnished kernel inventory"
            )

        for name, expected_id in FRAMES.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXPointingAuditError(
                    f"Unexpected frame identifier: {name}"
                )

        instrument = _instrument_metadata(spice_api)

        boresight = np.asarray(
            instrument["boresight"],
            dtype=float,
        )

        samples = [
            _sample_epoch(
                spice_api, name, et, boresight
            )
            for name, et in epochs
        ]

        first = np.asarray(
            samples[0]["boresight_j2000"],
            dtype=float,
        )
        last = np.asarray(
            samples[-1]["boresight_j2000"],
            dtype=float,
        )

        change = float(
            np.degrees(
                np.arccos(
                    np.clip(np.dot(first, last), -1.0, 1.0)
                )
            )
        )

    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXPointingAuditError(
            "SPICE kernel pool not restored"
        )

    return {
        "audit_kind": "mro_ctx_t01_reconstructed_pointing",
        "product_id": t01["product_id"],
        "instrument": instrument,
        "epochs": samples,
        "start_to_end_boresight_change_degrees": change,
        "trajectory_coverage_verified": True,
        "reconstructed_ck_coverage_verified": True,
        "direct_ck_pointing_evaluated": True,
        "angular_velocity_retrieved": True,
        "frame_composition_consistent": True,
        "independent_nasa_checksums_verified": False,
        "independent_pointing_accuracy_verified": False,
        "historical_calibration_applicability_verified": False,
        "pixel_level_camera_geometry_verified": False,
        "mars_fixed_geometry_verified": False,
        "scientific_processing_approved": False,
    }


def main():
    print(json.dumps(audit_ctx_pointing(), indent=2))


if __name__ == "__main__":
    main()
