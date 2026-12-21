"""Offline tests for MRO SPICE runtime verification."""

import hashlib

import pytest

from src.pipeline import mro_spice_runtime as runtime


class FakeSpice:
    """Minimal synthetic SPICE runtime for isolated tests."""

    def __init__(self):
        self.loaded = 0
        self.load_calls = 0
        self.unload_calls = 0
        self.fail_conversion = False
        self.bad_roundtrip = False

    def ktotal(self, kind):
        assert kind == "ALL"
        return self.loaded

    def tkvrsn(self, kind):
        assert kind == "TOOLKIT"
        return runtime.EXPECTED_TOOLKIT

    def furnsh(self, path):
        self.load_calls += 1
        self.loaded += 1

    def unload(self, path):
        self.unload_calls += 1
        self.loaded -= 1

    def str2et(self, value):
        if self.fail_conversion:
            raise RuntimeError(
                "Synthetic SPICE conversion failure"
            )

        assert value == runtime.OBSERVATION_UTC
        return 213219206.26134333

    def et2utc(self, et, fmt, precision):
        assert fmt == "ISOC"
        assert precision == 3

        if self.bad_roundtrip:
            return "2006-10-04T07:32:22.079"

        return runtime.OBSERVATION_UTC


@pytest.fixture
def synthetic_lsk(tmp_path, monkeypatch):

    data = (
        b"KPL/LSK\n"
        b"\\begindata\n"
        b"DELTET/DELTA_AT = (10, @1972-JAN-1)\n"
        b"\\begintext\n"
    )

    kernel = tmp_path / "naif0012.tls"
    kernel.write_bytes(data)

    monkeypatch.setattr(
        runtime,
        "EXPECTED_BYTES",
        len(data),
    )

    monkeypatch.setattr(
        runtime,
        "EXPECTED_SHA256",
        hashlib.sha256(data).hexdigest(),
    )

    return kernel


def test_successful_runtime_verification(synthetic_lsk):

    fake = FakeSpice()

    report = runtime.verify_lsk_runtime(
        synthetic_lsk,
        spice_api=fake,
    )

    assert report["utc_et_roundtrip_verified"] is True
    assert report["scientific_processing_approved"] is False
    assert report["independent_nasa_checksum_verified"] is False

    assert fake.load_calls == 1
    assert fake.unload_calls == 1
    assert fake.loaded == 0


def test_missing_kernel_is_rejected(tmp_path):

    fake = FakeSpice()

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="missing",
    ):
        runtime.verify_lsk_runtime(
            tmp_path / "missing.tls",
            spice_api=fake,
        )

    assert fake.load_calls == 0


def test_modified_kernel_is_rejected(synthetic_lsk):

    synthetic_lsk.write_bytes(
        synthetic_lsk.read_bytes() + b"unexpected"
    )

    fake = FakeSpice()

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="byte count",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.load_calls == 0


def test_fingerprint_mismatch_is_rejected(
    synthetic_lsk, monkeypatch
):

    monkeypatch.setattr(
        runtime,
        "EXPECTED_SHA256",
        "0" * 64,
    )

    fake = FakeSpice()

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="SHA-256",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.load_calls == 0


def test_nonempty_kernel_pool_is_rejected(synthetic_lsk):

    fake = FakeSpice()
    fake.loaded = 2

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="must be empty",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.loaded == 2
    assert fake.load_calls == 0
    assert fake.unload_calls == 0


def test_conversion_error_cleans_up_kernel(synthetic_lsk):

    fake = FakeSpice()
    fake.fail_conversion = True

    with pytest.raises(
        RuntimeError,
        match="Synthetic SPICE conversion failure",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.loaded == 0
    assert fake.unload_calls == 1


def test_incorrect_roundtrip_is_rejected(synthetic_lsk):

    fake = FakeSpice()
    fake.bad_roundtrip = True

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="round-trip",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.loaded == 0
    assert fake.unload_calls == 1


def test_unexpected_toolkit_is_rejected(synthetic_lsk):

    fake = FakeSpice()

    fake.tkvrsn = lambda kind: "CSPICE_UNEXPECTED"

    with pytest.raises(
        runtime.RuntimeVerificationError,
        match="toolkit version",
    ):
        runtime.verify_lsk_runtime(
            synthetic_lsk,
            spice_api=fake,
        )

    assert fake.load_calls == 0
    assert fake.loaded == 0
