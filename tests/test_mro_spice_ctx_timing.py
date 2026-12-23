"""Offline regression tests for CTX line-timing foundations."""

import hashlib
import json
from decimal import Decimal
from pathlib import Path

import pytest

from src.pipeline import mro_spice_ctx_timing as audit
from src.pipeline.mro_spice_ctx_timing import (
    CTXLineTiming,
    CTXTimingAuditError,
)


@pytest.fixture
def timing():
    return CTXLineTiming(
        line_count=7168,
        exposure_ms=Decimal("1.877"),
        sampling_factor=1,
    )


def test_t01_timing_parameters(timing):
    assert timing.line_period_seconds == Decimal("0.001877")
    assert timing.half_line_period_seconds == Decimal("0.0009385")
    assert timing.first_to_last_offset_seconds == Decimal("13.452459")
    assert timing.full_nominal_duration_seconds == Decimal("13.454336")


@pytest.mark.parametrize(
    "index, nominal, center",
    [
        (0, "0.000000", "0.0009385"),
        (1, "0.001877", "0.0028155"),
        (3583, "6.725291", "6.7262295"),
        (3584, "6.727168", "6.7281065"),
        (7167, "13.452459", "13.4533975"),
    ],
)
def test_t01_line_offsets(timing, index, nominal, center):
    assert timing.nominal_offset_seconds(index) == Decimal(nominal)
    assert timing.modeled_center_offset_seconds(index) == Decimal(center)


def test_sampling_factor_two():
    timing = CTXLineTiming(2, Decimal("1.877"), 2)

    assert timing.line_period_seconds == Decimal("0.003754")
    assert timing.half_line_period_seconds == Decimal("0.001877")
    assert timing.modeled_center_offset_seconds(1) == Decimal("0.005631")


def test_single_line_observation():
    timing = CTXLineTiming(1, Decimal("1.877"), 1)

    assert timing.first_to_last_offset_seconds == Decimal("0")
    assert timing.full_nominal_duration_seconds == Decimal("0.001877")
    assert timing.modeled_center_offset_seconds(0) == Decimal("0.0009385")


@pytest.mark.parametrize(
    "line_count",
    [0, -1, 1.0, True, "7168"],
)
def test_invalid_line_count(line_count):
    with pytest.raises(CTXTimingAuditError):
        CTXLineTiming(line_count, Decimal("1.877"), 1)


@pytest.mark.parametrize(
    "exposure_ms",
    [
        Decimal("0"),
        Decimal("-1"),
        Decimal("NaN"),
        Decimal("Infinity"),
        Decimal("-Infinity"),
        1.877,
    ],
)
def test_invalid_exposure_duration(exposure_ms):
    with pytest.raises(CTXTimingAuditError):
        CTXLineTiming(7168, exposure_ms, 1)


@pytest.mark.parametrize(
    "sampling_factor",
    [0, 3, 1.0, "1", True],
)
def test_invalid_sampling_factor(sampling_factor):
    with pytest.raises(CTXTimingAuditError):
        CTXLineTiming(7168, Decimal("1.877"), sampling_factor)


@pytest.mark.parametrize(
    "line_index",
    [-1, 7168, 1.0, True, "1"],
)
def test_invalid_line_index(timing, line_index):
    with pytest.raises(CTXTimingAuditError):
        timing.nominal_offset_seconds(line_index)

    with pytest.raises(CTXTimingAuditError):
        timing.modeled_center_offset_seconds(line_index)



class FakeTimingSpice:
    """Controlled SPICE interface for offline timing tests."""

    def __init__(self):
        self.loaded = []
        self.furnished = []
        self.unloaded = []

        self.preloaded = False
        self.extra_inventory = False
        self.retain_loaded = False

        self.fail_load_number = None
        self.fail_method = None

        self.utc_start = 1000.0
        self.utc_stop = 1013.452
        self.clock_start = 999.99975

    def ktotal(self, kind):
        assert kind == "ALL"

        extra = int(
            self.extra_inventory and len(self.loaded) == 2
        )

        return (
            len(self.loaded)
            + int(self.preloaded)
            + extra
        )

    def furnsh(self, path):
        if len(self.loaded) + 1 == self.fail_load_number:
            raise RuntimeError("Synthetic kernel loading failure")

        assert Path(path).is_file()

        self.loaded.append(path)
        self.furnished.append(path)

    def unload(self, path):
        self.unloaded.append(path)

        if not self.retain_loaded:
            self.loaded.remove(path)

    def str2et(self, utc):
        assert len(self.loaded) == 2

        if self.fail_method == "str2et":
            raise RuntimeError("Synthetic str2et failure")

        values = {
            "2006-10-04T07:32:21.079": self.utc_start,
            "2006-10-04T07:32:34.531": self.utc_stop,
        }

        return values[utc]

    def scs2e(self, clock_id, count):
        assert len(self.loaded) == 2
        assert clock_id == -74
        assert count == "0844414359:228"

        if self.fail_method == "scs2e":
            raise RuntimeError("Synthetic scs2e failure")

        return self.clock_start

    def et2utc(self, et, format_code, precision):
        assert len(self.loaded) == 2
        assert format_code == "ISOC"
        assert precision == 6

        if self.fail_method == "et2utc":
            raise RuntimeError("Synthetic et2utc failure")

        return f"SYNTHETIC_UTC_{et:.6f}"


@pytest.fixture
def audit_environment(tmp_path, monkeypatch):
    """Create synthetic, genuinely hashed local artifacts."""

    label_path = (
        tmp_path / "ctx_ode" / "pds3_labels"
        / audit.LABEL_FILENAME
    )

    label_path.parent.mkdir(parents=True)

    def write_label(
        overrides=None,
        missing=None,
        duplicate=None,
        terminated=True,
    ):
        fields = {
            "PDS_VERSION_ID": "PDS3",
            "PRODUCT_ID": '"T01_000883_2006_XI_20N281W"',
            "INSTRUMENT_ID": "CTX",
            "TARGET_NAME": "MARS",
            "DATA_SET_ID": '"MRO-M-CTX-2-EDR-L0-V1.0"',
            "START_TIME": "2006-10-04T07:32:21.079",
            "STOP_TIME": "2006-10-04T07:32:34.531",
            "SPACECRAFT_CLOCK_START_COUNT": '"0844414359:228"',
            "SPACECRAFT_CLOCK_STOP_COUNT": '"N/A"',
            "LINE_EXPOSURE_DURATION": "1.877 <MSEC>",
            "SAMPLING_FACTOR": "1",
            "LINES": "7168",
            "LINE_SAMPLES": "5056",
            "SAMPLE_FIRST_PIXEL": "0",
        }

        fields.update(overrides or {})

        if missing is not None:
            fields.pop(missing)

        lines = [
            f"{name} = {value}"
            for name, value in fields.items()
        ]

        if duplicate is not None:
            lines.append(
                f"{duplicate} = {fields[duplicate]}"
            )

        if terminated:
            lines.append("END")

        raw = ("\n".join(lines) + "\n").encode("ascii")
        raw = raw.ljust(audit.LABEL_BYTES, b" ")

        label_path.write_bytes(raw)

        monkeypatch.setattr(
            audit,
            "LABEL_SHA256",
            hashlib.sha256(raw).hexdigest(),
        )

    write_label()

    kernels = {}
    specifications = {}

    for kind, (filename, _, _) in audit.TIME_KERNEL_SPECS.items():
        path = (
            tmp_path / "mro_spice" / "kernels"
            / kind / filename
        )

        path.parent.mkdir(parents=True, exist_ok=True)

        raw = f"SYNTHETIC:{kind}:{filename}".encode("ascii")
        path.write_bytes(raw)

        kernels[kind] = path

        specifications[kind] = (
            filename,
            len(raw),
            hashlib.sha256(raw).hexdigest(),
        )

    monkeypatch.setattr(
        audit,
        "TIME_KERNEL_SPECS",
        specifications,
    )

    return {
        "root": tmp_path,
        "label": label_path,
        "write_label": write_label,
        "kernels": kernels,
        "spice": FakeTimingSpice(),
    }


def run_audit(environment):
    return audit.audit_ctx_timing(
        environment["root"],
        spice_api=environment["spice"],
    )


def assert_pool_restored(spice):
    assert spice.loaded == []
    assert spice.unloaded == list(reversed(spice.furnished))
    assert spice.ktotal("ALL") == 0


def test_complete_synthetic_timing_audit(audit_environment):
    report = run_audit(audit_environment)

    assert report["audit_kind"] == "mro_ctx_t01_line_timing"
    assert report["product_id"] == audit.PRODUCT_ID

    assert report["metadata"]["line_count"] == 7168
    assert report["metadata"]["recorded_line_samples"] == 5056
    assert report["metadata"]["sclk_stop_count"] == "N/A"

    assert report["line_period_seconds"] == "0.001877"
    assert report["half_line_period_seconds"] == "0.0009385"
    assert report["full_nominal_duration_seconds"] == "13.454336"

    samples = report["sampled_line_epochs"]

    assert [sample["line_index"] for sample in samples] == [
        0, 1, 3583, 3584, 7167
    ]

    assert samples[0]["nominal_et_tdb_seconds"] == 999.99975
    assert samples[-1]["nominal_offset_seconds"] == "13.452459"
    assert samples[-1]["modeled_center_offset_seconds"] == "13.4533975"

    residuals = report["reconciliation"]

    assert residuals[
        "clock_start_minus_commanded_start_seconds"
    ] == pytest.approx(-0.00025, abs=1e-10, rel=0)

    assert residuals[
        "last_nominal_minus_commanded_stop_seconds"
    ] == pytest.approx(0.000209, abs=1e-10, rel=0)

    assert residuals[
        "last_center_minus_commanded_stop_seconds"
    ] == pytest.approx(0.0011475, abs=1e-10, rel=0)

    assert residuals[
        "modeled_end_minus_commanded_stop_seconds"
    ] == pytest.approx(0.002086, abs=1e-10, rel=0)

    for flag in (
        "local_label_fingerprint_verified",
        "local_time_kernel_fingerprints_verified",
        "clock_reconciliation_evaluated",
        "modeled_center_convention_evaluated",
        "kernel_pool_restored",
    ):
        assert report[flag] is True

    for flag in (
        "independent_nasa_checksums_verified",
        "independent_per_line_timing_accuracy_verified",
        "physical_exposure_center_convention_verified",
        "pixel_level_camera_geometry_verified",
        "scientific_processing_approved",
    ):
        assert report[flag] is False

    # Ensure the complete report is JSON-serializable.
    json.dumps(report, allow_nan=False)

    assert_pool_restored(audit_environment["spice"])


@pytest.mark.parametrize("failure", ["missing", "size", "hash"])
def test_invalid_label_integrity(audit_environment, failure):
    path = audit_environment["label"]

    if failure == "missing":
        path.unlink()
    elif failure == "size":
        path.write_bytes(path.read_bytes()[:-1])
    else:
        path.write_bytes(b"X" + path.read_bytes()[1:])

    with pytest.raises(CTXTimingAuditError):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


@pytest.mark.parametrize(
    "field, value",
    [
        ("PRODUCT_ID", '"WRONG_PRODUCT"'),
        ("DATA_SET_ID", '"WRONG_DATASET"'),
        ("LINES", "7169"),
        ("LINE_SAMPLES", "5000"),
        ("LINE_EXPOSURE_DURATION", "1.877 <SEC>"),
        ("SAMPLING_FACTOR", "2"),
        ("SAMPLE_FIRST_PIXEL", "1"),
        ("SPACECRAFT_CLOCK_START_COUNT", '"0000000000:000"'),
        ("SPACECRAFT_CLOCK_STOP_COUNT", '"0844414372:000"'),
    ],
)
def test_unexpected_pinned_label_values(
    audit_environment, field, value
):
    audit_environment["write_label"](
        overrides={field: value}
    )

    with pytest.raises(
        CTXTimingAuditError,
        match="Unexpected T01 label field",
    ):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


@pytest.mark.parametrize(
    "failure",
    ["missing", "duplicate", "unterminated"],
)
def test_invalid_pinned_label_structure(
    audit_environment, failure
):
    write_label = audit_environment["write_label"]

    if failure == "missing":
        write_label(missing="START_TIME")
    elif failure == "duplicate":
        write_label(duplicate="START_TIME")
    else:
        write_label(terminated=False)

    with pytest.raises(
        CTXTimingAuditError,
        match="Invalid T01 timing metadata",
    ):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


@pytest.mark.parametrize("kind", ["lsk", "sclk"])
@pytest.mark.parametrize("failure", ["missing", "size", "hash"])
def test_invalid_time_kernel(audit_environment, kind, failure):
    path = audit_environment["kernels"][kind]

    if failure == "missing":
        path.unlink()
    elif failure == "size":
        path.write_bytes(path.read_bytes()[:-1])
    else:
        path.write_bytes(b"X" + path.read_bytes()[1:])

    with pytest.raises(audit.t01_audit.T01AuditError):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


def test_preloaded_kernel_pool_rejected(audit_environment):
    spice = audit_environment["spice"]
    spice.preloaded = True

    with pytest.raises(
        CTXTimingAuditError,
        match="initially be empty",
    ):
        run_audit(audit_environment)

    assert spice.furnished == []
    assert spice.unloaded == []
    assert spice.ktotal("ALL") == 1


def test_cleanup_after_second_kernel_load_failure(
    audit_environment,
):
    spice = audit_environment["spice"]
    spice.fail_load_number = 2

    with pytest.raises(
        RuntimeError,
        match="Synthetic kernel loading failure",
    ):
        run_audit(audit_environment)

    assert len(spice.furnished) == 1
    assert_pool_restored(spice)


def test_unexpected_kernel_inventory(audit_environment):
    spice = audit_environment["spice"]
    spice.extra_inventory = True

    with pytest.raises(
        CTXTimingAuditError,
        match="Unexpected furnished-kernel inventory",
    ):
        run_audit(audit_environment)

    assert_pool_restored(spice)


@pytest.mark.parametrize(
    "field, value",
    [
        ("utc_start", float("nan")),
        ("utc_stop", float("inf")),
        ("clock_start", float("nan")),
        ("utc_stop", 999.0),
        ("clock_start", 1013.452),
    ],
)
def test_invalid_time_conversions(
    audit_environment, field, value
):
    spice = audit_environment["spice"]

    setattr(spice, field, value)

    with pytest.raises(
        CTXTimingAuditError,
        match="Invalid decoded observation interval",
    ):
        run_audit(audit_environment)

    assert_pool_restored(spice)


@pytest.mark.parametrize(
    "method",
    ["str2et", "scs2e", "et2utc"],
)
def test_cleanup_after_conversion_failure(
    audit_environment, method
):
    spice = audit_environment["spice"]
    spice.fail_method = method

    with pytest.raises(RuntimeError, match="Synthetic"):
        run_audit(audit_environment)

    assert_pool_restored(spice)


def test_collapsed_floating_point_line_epochs(audit_environment):
    spice = audit_environment["spice"]
    spice.clock_start = -1e30

    with pytest.raises(
        CTXTimingAuditError,
        match="Invalid modeled line epochs",
    ):
        run_audit(audit_environment)

    assert_pool_restored(spice)


def test_failed_kernel_pool_restoration(audit_environment):
    spice = audit_environment["spice"]
    spice.retain_loaded = True

    with pytest.raises(
        CTXTimingAuditError,
        match="SPICE kernel pool not restored",
    ):
        run_audit(audit_environment)

    assert spice.ktotal("ALL") != 0


def test_timing_cli_serialization(monkeypatch, capsys):
    monkeypatch.setattr(
        audit,
        "audit_ctx_timing",
        lambda: {"scientific_processing_approved": False},
    )

    audit.main()

    assert json.loads(capsys.readouterr().out) == {
        "scientific_processing_approved": False
    }


def test_label_changes_during_read(
    audit_environment, monkeypatch
):
    target = audit_environment["label"]
    original_read = Path.read_bytes

    def simulated_read(path):
        raw = original_read(path)

        if path == target:
            return raw[:-1]

        return raw

    monkeypatch.setattr(
        Path, "read_bytes", simulated_read
    )

    with pytest.raises(
        CTXTimingAuditError,
        match="T01 label changed during read",
    ):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


@pytest.mark.parametrize(
    "artifact",
    ["label", "lsk", "sclk"],
)
def test_symbolic_link_inputs_rejected(
    audit_environment, monkeypatch, artifact
):
    if artifact == "label":
        target = audit_environment["label"]
        expected_message = "Missing or invalid T01 label"
    else:
        target = audit_environment["kernels"][artifact]
        expected_message = "Symbolic-link kernel not permitted"

    original_is_symlink = Path.is_symlink

    def simulated_is_symlink(path):
        if path == target:
            return True

        return original_is_symlink(path)

    monkeypatch.setattr(
        Path, "is_symlink", simulated_is_symlink
    )

    with pytest.raises(
        CTXTimingAuditError,
        match=expected_message,
    ):
        run_audit(audit_environment)

    assert audit_environment["spice"].furnished == []


def test_invalid_final_line_timing_order(
    audit_environment, monkeypatch
):
    original_sample = audit._sample_line

    def inconsistent_sample(
        spice_api, timing, start_et, index
    ):
        sample = original_sample(
            spice_api, timing, start_et, index
        )

        if index == timing.line_count - 1:
            sample["modeled_center_et_tdb_seconds"] = (
                start_et
                + float(timing.full_nominal_duration_seconds)
            )

        return sample

    monkeypatch.setattr(
        audit, "_sample_line", inconsistent_sample
    )

    with pytest.raises(
        CTXTimingAuditError,
        match="Invalid final-line timing order",
    ):
        run_audit(audit_environment)

    assert_pool_restored(audit_environment["spice"])
