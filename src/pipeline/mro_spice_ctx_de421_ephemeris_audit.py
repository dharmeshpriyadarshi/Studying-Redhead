"""Planetary ephemeris parity audit comparing mar063.bsp against NAIF de421.bsp for T01.

Extends Commits 31-33 by staging and auditing NAIF generic planetary ephemeris
de421.bsp (16,790,528 bytes) alongside the Commit 31 8-kernel SPICE baseline
(mar063.bsp) for MRO CTX product T01_000883_2006_XI_20N281W.

Executes three isolated SPICE kernel-pool evaluations across T01's start,
center, and end epochs plus 5 scene points (CENTER and 4 corners) under
abcorr="NONE" and abcorr="LT+S":

1. mar063_only (8 kernels, Commit 31 baseline; SPK=2)
2. mar063_plus_de421 (9 kernels, de421.bsp loaded last; SPK=3)
3. de421_only (8 kernels, de421.bsp replacing mar063.bsp; SPK=2)

Inspects DAF SPK segment descriptors for targets (4, 10, 499), quantifies
Solar System Barycenter (0), Mars-to-Sun (10 wrt 499), Mars body-center
offset (499 wrt 4), and MRO (-74 wrt 4 and -74 wrt 499) state differences,
and measures downstream impacts on seasonal longitude (L_s), triaxial
ellipsoid intercepts, and illumination angles (Em, In, Ph).

Does not independently verify upstream NASA checksums for de421.bsp,
mar063.bsp, or pck00008.tpc, certify archived ODE derivation parity,
verify CTX-to-MOLA image registration, establish ISIS campt parity, or
approve scientific processing.
"""

import json
import math
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from src.pipeline import mro_spice_t01_audit as t01_audit
from src.pipeline.mro_spice_ctx_ellipsoid_intercept import (
    ELLIPSOID_METHOD,
    KERNELS,
    MARS_BODY_CENTER_ID,
    MARS_BODY_CENTER_NAME,
    MAR_SPK_BYTES,
    MAR_SPK_NAME,
    MAR_SPK_SHA256,
    SUPPORTED_ABERRATION_MODES,
)
from src.pipeline.mro_spice_ctx_footprint_comparison import PRODUCT_ID
from src.pipeline.mro_spice_ctx_inertial_geometry import (
    ABERRATION_CORRECTION as GEOMETRIC_ABCORR,
    OBSERVER_BODY as BARYCENTER_BODY,
    ROOT,
    TARGET_BODY,
)
from src.pipeline.mro_spice_ctx_inertial_rays import (
    TARGET_FRAME as INERTIAL_FRAME,
    _default_t01_integrator,
)
from src.pipeline.mro_spice_ctx_mars_body_center import EXPECTED_SPK_KERNEL_COUNT
from src.pipeline.mro_spice_ctx_mars_fixed_bridge import (
    EXPECTED_FRAME_IDS,
    EXPECTED_TEXT_KERNEL_COUNT,
    MARS_FIXED_FRAME,
    MARS_FIXED_FRAME_ID,
    PCK_BYTES,
    PCK_NAME,
    PCK_SHA256,
)


DE421_SPK_KIND = "spk"
DE421_SPK_NAME = "de421.bsp"
DE421_SPK_BYTES = 16790528
DE421_SPK_SHA256 = (
    "08b20db2ae22488650641c5a9033e5bfda4b1c4b440cfeaf20f621cfa18ecdb3"
)

SSB_BODY_ID = "0"
SUN_BODY_ID = "10"
INSPECTED_TARGET_IDS = (4, 10, 499)

STATE_PAIR_SPECS = (
    ("4_wrt_0", BARYCENTER_BODY, SSB_BODY_ID),
    ("499_wrt_4", MARS_BODY_CENTER_ID, BARYCENTER_BODY),
    ("499_wrt_0", MARS_BODY_CENTER_ID, SSB_BODY_ID),
    ("10_wrt_0", SUN_BODY_ID, SSB_BODY_ID),
    ("10_wrt_499_j2000", SUN_BODY_ID, MARS_BODY_CENTER_ID),
    ("-74_wrt_4", TARGET_BODY, BARYCENTER_BODY),
    ("-74_wrt_499", TARGET_BODY, MARS_BODY_CENTER_ID),
)

DEFAULT_ABERRATION_MODES = ("NONE", "LT+S")
DEFAULT_TIMING_CONVENTION = "modeled_center"
OVERLAY_SWAP_EQUIVALENCE_TOL_M = 1e-6
MRO_BARYCENTER_INVARIANCE_TOL_M = 1e-6


class CTXDe421EphemerisAuditError(RuntimeError):
    """Invalid SPK inventory, coverage, state evaluation, or kernel pool state."""


def _validate_vector(vec, expected_len: int, label: str) -> np.ndarray:
    arr = np.asarray(vec, dtype=float)
    if arr.shape != (expected_len,) or not np.all(np.isfinite(arr)):
        raise CTXDe421EphemerisAuditError(
            f"Invalid {expected_len}-vector returned by {label}"
        )
    return arr


def _vector_angle_arcsec(v_a: np.ndarray, v_b: np.ndarray) -> float:
    na = float(np.linalg.norm(v_a))
    nb = float(np.linalg.norm(v_b))
    if not (math.isfinite(na) and math.isfinite(nb)) or na <= 0.0 or nb <= 0.0:
        raise CTXDe421EphemerisAuditError("Zero or non-finite vector in angle check")
    cos_ang = max(-1.0, min(1.0, float(np.dot(v_a, v_b) / (na * nb))))
    return math.degrees(math.acos(cos_ang)) * 3600.0


def _wrap_angle_diff_deg(deg_b: float, deg_a: float) -> float:
    return ((deg_b - deg_a + 180.0) % 360.0) - 180.0


def _state_delta_metrics(state_a: np.ndarray, state_b: np.ndarray) -> dict:
    diff = state_b - state_a
    return {
        "pos_diff_m": float(np.linalg.norm(diff[:3])) * 1000.0,
        "vel_diff_mm_s": float(np.linalg.norm(diff[3:])) * 1e6,
    }


def _inspect_spk_metadata(
    spk_path: Path,
    spice_api,
    et_start: float,
    et_end: float,
    *,
    required_targets: tuple[int, ...] = INSPECTED_TARGET_IDS,
) -> dict:
    """Inspect SPK body inventory and DAF segment coverage over [et_start, et_end]."""
    resolved = str(Path(spk_path).resolve())
    try:
        body_ids = sorted(int(x) for x in spice_api.spkobj(resolved))
    except Exception as exc:
        raise CTXDe421EphemerisAuditError(
            f"Failed to read spkobj for {Path(spk_path).name}: {exc}"
        ) from exc

    missing_bodies = [b for b in required_targets if b not in body_ids]
    if missing_bodies:
        raise CTXDe421EphemerisAuditError(
            f"SPK {Path(spk_path).name} missing required body IDs: {missing_bodies}"
        )

    segments = []
    handle = None
    try:
        handle = spice_api.dafopr(resolved)
        spice_api.dafbfs(handle)
        found = bool(spice_api.daffna())
        while found:
            dc, ic = spice_api.dafus(spice_api.dafgs(5), 2, 6)
            targ, cent, frame, dtype = (
                int(ic[0]),
                int(ic[1]),
                int(ic[2]),
                int(ic[3]),
            )
            t0, t1 = float(dc[0]), float(dc[1])
            if targ in required_targets:
                segments.append(
                    {
                        "target_id": targ,
                        "center_id": cent,
                        "frame_id": frame,
                        "data_type": dtype,
                        "et_start": t0,
                        "et_end": t1,
                        "covers_t01_window": bool(t0 <= et_start and t1 >= et_end),
                    }
                )
            found = bool(spice_api.daffna())
    except CTXDe421EphemerisAuditError:
        raise
    except Exception as exc:
        raise CTXDe421EphemerisAuditError(
            f"Failed to inspect DAF segments for {Path(spk_path).name}: {exc}"
        ) from exc
    finally:
        if handle is not None:
            spice_api.dafcls(handle)

    for target_id in required_targets:
        matching = [
            s
            for s in segments
            if s["target_id"] == target_id and s["covers_t01_window"]
        ]
        if not matching:
            raise CTXDe421EphemerisAuditError(
                f"SPK {Path(spk_path).name} lacks T01 coverage for target {target_id}"
            )

    return {
        "filename": Path(spk_path).name,
        "body_ids": body_ids,
        "inspected_segments": segments,
    }


def _evaluate_ephemeris_mode(
    mode_name: str,
    kernel_paths: list[Path],
    expected_spk_count: int,
    spice_api,
    integrator,
    abcorr_modes: tuple[str, ...],
) -> dict:
    """Furnish one SPICE kernel configuration, evaluate T01 states/intercepts, restore pool."""
    line_count = integrator.timing.line_count
    science_samples = integrator.ray_model.optical_model.layout.science_samples
    mid_line = line_count // 2 - 1
    mid_sample = science_samples // 2 - 1

    epoch_specs = (
        ("start", 0, integrator.epoch_et_for_line(0)),
        ("center", mid_line, integrator.epoch_et_for_line(mid_line)),
        ("end", line_count - 1, integrator.epoch_et_for_line(line_count - 1)),
    )
    point_specs = (
        ("CENTER", mid_line, mid_sample),
        ("L0_S0", 0, 0),
        (f"L0_S{science_samples - 1}", 0, science_samples - 1),
        (f"L{line_count - 1}_S0", line_count - 1, 0),
        (
            f"L{line_count - 1}_S{science_samples - 1}",
            line_count - 1,
            science_samples - 1,
        ),
    )

    loaded: list[str] = []
    try:
        for path in kernel_paths:
            absolute = str(path.resolve())
            spice_api.furnsh(absolute)
            loaded.append(absolute)

        if (
            spice_api.ktotal("ALL") != len(kernel_paths)
            or spice_api.ktotal("CK") != 1
            or spice_api.ktotal("SPK") != expected_spk_count
            or spice_api.ktotal("TEXT") != EXPECTED_TEXT_KERNEL_COUNT
        ):
            raise CTXDe421EphemerisAuditError(
                f"Unexpected furnished kernel inventory in mode {mode_name}"
            )

        for name, expected_id in EXPECTED_FRAME_IDS.items():
            if int(spice_api.namfrm(name)) != expected_id:
                raise CTXDe421EphemerisAuditError(
                    f"Unexpected frame identifier in mode {mode_name}: {name}"
                )

        epochs_out = {}
        for epoch_label, line_idx, et in epoch_specs:
            states = {}
            for pair_key, targ, obs in STATE_PAIR_SPECS:
                raw_state, _lt = spice_api.spkezr(
                    targ, et, INERTIAL_FRAME, GEOMETRIC_ABCORR, obs
                )
                states[pair_key] = _validate_vector(
                    raw_state, 6, f"spkezr({targ}, {obs}, {mode_name})"
                )
            raw_sun_iau, _lt = spice_api.spkpos(
                SUN_BODY_ID, et, MARS_FIXED_FRAME, GEOMETRIC_ABCORR, MARS_BODY_CENTER_ID
            )
            sun_iau = _validate_vector(
                raw_sun_iau, 3, f"spkpos(10, IAU_MARS, {mode_name})"
            )
            ls_deg = {}
            for abcorr in abcorr_modes:
                ls_rad = float(spice_api.lspcn(MARS_BODY_CENTER_NAME, et, abcorr))
                if not math.isfinite(ls_rad):
                    raise CTXDe421EphemerisAuditError(
                        f"Non-finite lspcn in mode {mode_name} ({abcorr})"
                    )
                ls_deg[abcorr] = math.degrees(ls_rad) % 360.0

            epochs_out[epoch_label] = {
                "line_index": line_idx,
                "epoch_et_tdb_seconds": et,
                "states": states,
                "sun_wrt_499_iau_km": sun_iau,
                "ls_deg": ls_deg,
            }

        intercepts_out = {}
        for abcorr in abcorr_modes:
            pts = {}
            for label, li, si in point_specs:
                et = integrator.epoch_et_for_line(li)
                ray_ctx = np.asarray(
                    integrator.sample_line_ray(li, si)["ray_mro_ctx"], dtype=float
                )
                sp_raw, trgepc, _srfvec = spice_api.sincpt(
                    ELLIPSOID_METHOD,
                    MARS_BODY_CENTER_NAME,
                    et,
                    MARS_FIXED_FRAME,
                    abcorr,
                    TARGET_BODY,
                    "MRO_CTX",
                    ray_ctx,
                )
                sp = _validate_vector(
                    sp_raw, 3, f"sincpt({label}, {abcorr}, {mode_name})"
                )
                _t, _sv, ph_rad, inc_rad, em_rad = spice_api.ilumin(
                    ELLIPSOID_METHOD,
                    MARS_BODY_CENTER_NAME,
                    et,
                    MARS_FIXED_FRAME,
                    abcorr,
                    TARGET_BODY,
                    sp,
                )
                vals = (float(trgepc), float(ph_rad), float(inc_rad), float(em_rad))
                if not all(math.isfinite(v) for v in vals):
                    raise CTXDe421EphemerisAuditError(
                        f"Non-finite ilumin output at {label} ({abcorr}, {mode_name})"
                    )
                pts[label] = {
                    "spoint_iau_km": sp,
                    "target_epoch_et_tdb_seconds": float(trgepc),
                    "phase_deg": math.degrees(float(ph_rad)),
                    "incidence_deg": math.degrees(float(inc_rad)),
                    "emission_deg": math.degrees(float(em_rad)),
                }
            intercepts_out[abcorr] = pts
    finally:
        for absolute in reversed(loaded):
            spice_api.unload(absolute)

    if spice_api.ktotal("ALL") != 0:
        raise CTXDe421EphemerisAuditError(
            f"SPICE kernel pool not restored after mode {mode_name}"
        )

    center_499 = epochs_out["center"]["states"]["499_wrt_4"]
    return {
        "mode": mode_name,
        "kernel_count": len(kernel_paths),
        "spk_count": expected_spk_count,
        "center_mars_barycenter_offset_m": float(np.linalg.norm(center_499[:3])) * 1000.0,
        "center_mars_barycenter_vel_mm_s": float(np.linalg.norm(center_499[3:])) * 1e6,
        "center_ls_deg": dict(epochs_out["center"]["ls_deg"]),
        "_epochs": epochs_out,
        "_intercepts": intercepts_out,
    }


def _compare_snapshots(
    snap_a: dict, snap_b: dict, abcorr_modes: tuple[str, ...]
) -> dict:
    """Compute state, solar-direction, L_s, and intercept/angle diffs (snap_b minus snap_a)."""
    epochs_a = snap_a["_epochs"]
    epochs_b = snap_b["_epochs"]

    center_state_deltas = {}
    max_window_state_deltas = {}
    for pair_key, _targ, _obs in STATE_PAIR_SPECS:
        center_state_deltas[pair_key] = _state_delta_metrics(
            epochs_a["center"]["states"][pair_key],
            epochs_b["center"]["states"][pair_key],
        )
        all_deltas = [
            _state_delta_metrics(
                epochs_a[ep]["states"][pair_key], epochs_b[ep]["states"][pair_key]
            )
            for ep in ("start", "center", "end")
        ]
        max_window_state_deltas[pair_key] = {
            "max_pos_diff_m": max(d["pos_diff_m"] for d in all_deltas),
            "max_vel_diff_mm_s": max(d["vel_diff_mm_s"] for d in all_deltas),
        }

    sun_angles = [
        _vector_angle_arcsec(
            epochs_a[ep]["sun_wrt_499_iau_km"], epochs_b[ep]["sun_wrt_499_iau_km"]
        )
        for ep in ("start", "center", "end")
    ]

    ls_diffs_arcsec = {}
    for abcorr in abcorr_modes:
        ls_diffs_arcsec[abcorr] = (
            _wrap_angle_diff_deg(
                epochs_b["center"]["ls_deg"][abcorr],
                epochs_a["center"]["ls_deg"][abcorr],
            )
            * 3600.0
        )

    intercept_diffs = {}
    for abcorr in abcorr_modes:
        pts_a = snap_a["_intercepts"][abcorr]
        pts_b = snap_b["_intercepts"][abcorr]
        max_pos_m = 0.0
        max_em_as = 0.0
        max_in_as = 0.0
        max_ph_as = 0.0
        per_point = {}
        for label in pts_a:
            pa = pts_a[label]
            pb = pts_b[label]
            pos_m = float(np.linalg.norm(pb["spoint_iau_km"] - pa["spoint_iau_km"])) * 1000.0
            d_em_as = (pb["emission_deg"] - pa["emission_deg"]) * 3600.0
            d_in_as = (pb["incidence_deg"] - pa["incidence_deg"]) * 3600.0
            d_ph_as = (pb["phase_deg"] - pa["phase_deg"]) * 3600.0
            max_pos_m = max(max_pos_m, pos_m)
            max_em_as = max(max_em_as, abs(d_em_as))
            max_in_as = max(max_in_as, abs(d_in_as))
            max_ph_as = max(max_ph_as, abs(d_ph_as))
            per_point[label] = {
                "spoint_diff_m": pos_m,
                "delta_emission_arcsec": d_em_as,
                "delta_incidence_arcsec": d_in_as,
                "delta_phase_arcsec": d_ph_as,
            }
        intercept_diffs[abcorr] = {
            "max_spoint_diff_m": max_pos_m,
            "max_abs_delta_emission_arcsec": max_em_as,
            "max_abs_delta_incidence_arcsec": max_in_as,
            "max_abs_delta_phase_arcsec": max_ph_as,
            "points": per_point,
        }

    return {
        "baseline_mode": snap_a["mode"],
        "compared_mode": snap_b["mode"],
        "center_state_deltas": center_state_deltas,
        "window_max_state_deltas": max_window_state_deltas,
        "center_mars_to_sun_angular_diff_arcsec": sun_angles[1],
        "max_mars_to_sun_angular_diff_arcsec": max(sun_angles),
        "center_ls_diff_arcsec": ls_diffs_arcsec,
        "intercept_and_illumination_deltas": intercept_diffs,
    }


@dataclass(frozen=True)
class CTXDe421EphemerisAuditor:
    """Orchestrates 3-mode mar063.bsp vs. de421.bsp parity comparisons for T01."""

    spice_api: object
    baseline_kernel_paths: tuple[Path, ...]
    mar063_path: Path
    de421_path: Path
    timing_convention: str = DEFAULT_TIMING_CONVENTION

    def __post_init__(self):
        for method in (
            "furnsh",
            "unload",
            "ktotal",
            "namfrm",
            "spkobj",
            "dafopr",
            "dafbfs",
            "daffna",
            "dafgs",
            "dafus",
            "dafcls",
            "spkezr",
            "spkpos",
            "lspcn",
            "sincpt",
            "ilumin",
        ):
            if not callable(getattr(self.spice_api, method, None)):
                raise CTXDe421EphemerisAuditError(
                    f"SPICE API missing required method: {method}"
                )
        if not self.baseline_kernel_paths:
            raise CTXDe421EphemerisAuditError("baseline_kernel_paths must be non-empty")

    def summarize(
        self,
        abcorr_modes: tuple[str, ...] = DEFAULT_ABERRATION_MODES,
    ) -> dict:
        if not isinstance(abcorr_modes, (tuple, list)) or len(abcorr_modes) == 0:
            raise CTXDe421EphemerisAuditError(
                "abcorr_modes must be a non-empty sequence"
            )
        for mode in abcorr_modes:
            if mode not in SUPPORTED_ABERRATION_MODES:
                raise CTXDe421EphemerisAuditError(
                    f"Unsupported aberration correction mode: {mode}"
                )

        try:
            integrator = _default_t01_integrator(
                timing_convention=self.timing_convention
            )
        except Exception as exc:
            raise CTXDe421EphemerisAuditError(str(exc)) from exc

        et_start = integrator.epoch_et_for_line(0)
        et_end = integrator.epoch_et_for_line(integrator.timing.line_count - 1)
        et_center = integrator.epoch_et_for_line(integrator.timing.line_count // 2 - 1)

        mar063_meta = _inspect_spk_metadata(
            self.mar063_path, self.spice_api, et_start, et_end
        )
        de421_meta = _inspect_spk_metadata(
            self.de421_path, self.spice_api, et_start, et_end
        )

        baseline_paths = list(self.baseline_kernel_paths)
        overlay_paths = baseline_paths + [self.de421_path]
        swap_paths = [
            self.de421_path if p.name == MAR_SPK_NAME else p for p in baseline_paths
        ]
        if not any(p == self.de421_path for p in swap_paths):
            raise CTXDe421EphemerisAuditError(
                f"Baseline kernel list did not contain {MAR_SPK_NAME}"
            )

        snap_base = _evaluate_ephemeris_mode(
            "mar063_only",
            baseline_paths,
            EXPECTED_SPK_KERNEL_COUNT,
            self.spice_api,
            integrator,
            tuple(abcorr_modes),
        )
        snap_overlay = _evaluate_ephemeris_mode(
            "mar063_plus_de421",
            overlay_paths,
            EXPECTED_SPK_KERNEL_COUNT + 1,
            self.spice_api,
            integrator,
            tuple(abcorr_modes),
        )
        snap_swap = _evaluate_ephemeris_mode(
            "de421_only",
            swap_paths,
            EXPECTED_SPK_KERNEL_COUNT,
            self.spice_api,
            integrator,
            tuple(abcorr_modes),
        )

        cmp_overlay_vs_base = _compare_snapshots(
            snap_base, snap_overlay, tuple(abcorr_modes)
        )
        cmp_swap_vs_base = _compare_snapshots(
            snap_base, snap_swap, tuple(abcorr_modes)
        )
        cmp_swap_vs_overlay = _compare_snapshots(
            snap_overlay, snap_swap, tuple(abcorr_modes)
        )

        mro_bary_diff_m = cmp_swap_vs_base["window_max_state_deltas"]["-74_wrt_4"][
            "max_pos_diff_m"
        ]
        if mro_bary_diff_m > MRO_BARYCENTER_INVARIANCE_TOL_M:
            raise CTXDe421EphemerisAuditError(
                f"Unexpected MRO-vs-Mars-barycenter shift: {mro_bary_diff_m} m"
            )

        max_overlay_vs_swap_m = max(
            cmp_swap_vs_overlay["intercept_and_illumination_deltas"][ab][
                "max_spoint_diff_m"
            ]
            for ab in abcorr_modes
        )
        overlay_equals_swap = max_overlay_vs_swap_m <= OVERLAY_SWAP_EQUIVALENCE_TOL_M
        if not overlay_equals_swap:
            raise CTXDe421EphemerisAuditError(
                f"de421_only diverged from mar063_plus_de421 by {max_overlay_vs_swap_m} m"
            )

        clean_modes = [
            {k: v for k, v in snap.items() if not k.startswith("_")}
            for snap in (snap_base, snap_overlay, snap_swap)
        ]

        return {
            "audit_kind": "mro_ctx_t01_de421_ephemeris_parity_audit",
            "product_id": PRODUCT_ID,
            "timing_convention": self.timing_convention,
            "aberration_modes": list(abcorr_modes),
            "t01_et_span_tdb_seconds": {
                "start": et_start,
                "center": et_center,
                "end": et_end,
            },
            "mar063_spk_kernel": {
                "filename": MAR_SPK_NAME,
                "bytes": MAR_SPK_BYTES,
                "local_sha256": MAR_SPK_SHA256,
                "metadata": mar063_meta,
            },
            "de421_spk_kernel": {
                "filename": DE421_SPK_NAME,
                "bytes": DE421_SPK_BYTES,
                "local_sha256": DE421_SPK_SHA256,
                "metadata": de421_meta,
            },
            "pck_kernel": {
                "filename": PCK_NAME,
                "bytes": PCK_BYTES,
                "local_sha256": PCK_SHA256,
            },
            "modes": clean_modes,
            "comparisons": {
                "mar063_plus_de421_vs_mar063_only": cmp_overlay_vs_base,
                "de421_only_vs_mar063_only": cmp_swap_vs_base,
                "de421_only_vs_mar063_plus_de421": cmp_swap_vs_overlay,
            },
            "mar063_local_fingerprint_verified": True,
            "de421_local_fingerprint_verified": True,
            "pck_local_fingerprint_verified": True,
            "de421_spk_coverage_verified": True,
            "de421_planetary_ephemeris_compared": True,
            "de421_zero_barycenter_offset_quantified": True,
            "de421_overlay_equals_swap_verified": overlay_equals_swap,
            "triaxial_ellipsoid_intersection_compared": True,
            "illumination_and_ls_compared": True,
            "independent_nasa_de421_checksum_verified": False,
            "independent_nasa_spk_checksum_verified": False,
            "independent_nasa_pck_checksum_verified": False,
            "archived_footprint_parity_verified": False,
            "archived_illumination_parity_verified": False,
            "archived_ga_variant_planetographic_verified": False,
            "archived_derivation_method_verified": False,
            "ctx_mola_alignment_verified": False,
            "mars_fixed_geometry_verified": False,
            "independent_trajectory_accuracy_verified": False,
            "independent_pointing_accuracy_verified": False,
            "physical_timing_validated": False,
            "historical_calibration_validated": False,
            "isis_execution_verified": False,
            "scientific_processing_approved": False,
        }


def audit_ctx_de421_ephemeris(
    spice_root=ROOT,
    *,
    abcorr_modes: tuple[str, ...] = DEFAULT_ABERRATION_MODES,
    timing_convention: str = DEFAULT_TIMING_CONVENTION,
    spice_api=None,
) -> dict:
    """Verify 8 baseline kernels + de421.bsp, run 3-mode ephemeris parity audit."""
    if spice_api is None:
        import spiceypy as spice_api

    kernel_root = Path(spice_root) / "mro_spice" / "kernels"
    baseline_paths = []
    mar063_path = None
    for kind, filename, size, sha in KERNELS:
        path = kernel_root / kind / filename
        if path.is_symlink():
            raise CTXDe421EphemerisAuditError(
                f"Symbolic-link kernel not permitted: {filename}"
            )
        try:
            t01_audit.verify_kernel(path, size, sha)
        except Exception as exc:
            raise CTXDe421EphemerisAuditError(str(exc)) from exc
        baseline_paths.append(path)
        if filename == MAR_SPK_NAME:
            mar063_path = path

    de421_path = kernel_root / DE421_SPK_KIND / DE421_SPK_NAME
    if de421_path.is_symlink():
        raise CTXDe421EphemerisAuditError(
            f"Symbolic-link kernel not permitted: {DE421_SPK_NAME}"
        )
    try:
        t01_audit.verify_kernel(de421_path, DE421_SPK_BYTES, DE421_SPK_SHA256)
    except Exception as exc:
        raise CTXDe421EphemerisAuditError(str(exc)) from exc

    auditor = CTXDe421EphemerisAuditor(
        spice_api=spice_api,
        baseline_kernel_paths=tuple(baseline_paths),
        mar063_path=mar063_path,
        de421_path=de421_path,
        timing_convention=timing_convention,
    )
    return auditor.summarize(abcorr_modes=abcorr_modes)


def main() -> None:
    print(json.dumps(audit_ctx_de421_ephemeris(), indent=2))


if __name__ == "__main__":
    main()