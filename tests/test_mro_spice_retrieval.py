"""Offline regression tests for NASA MRO SPICE retrieval."""

import hashlib
import sys

import pytest

from src.pipeline import mro_spice_acquisition as acquisition
from src.pipeline import mro_spice_retrieval as retrieval


KIND = "lsk"
FILENAME = "naif0012.tls"
EXPECTED_BYTES = acquisition.PREFLIGHT_SIZES[
    (KIND, FILENAME)
]


class FakeResponse:
    def __init__(
        self,
        data,
        *,
        status=200,
        headers=None,
        interrupt=False,
    ):
        self.data = data
        self.status_code = status
        self.headers = {
            "Content-Length": str(len(data)),
        }
        self.headers.update(headers or {})
        self.interrupt = interrupt
        self.closed = False

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.closed = True

    def iter_content(self, chunk_size):
        if self.interrupt:
            yield self.data[:10]
            raise OSError("simulated connection failure")

        for offset in range(0, len(self.data), chunk_size):
            yield self.data[offset:offset + chunk_size]


class FakeTransport:
    def __init__(self, response):
        self.response = response
        self.calls = []

    def get(self, url, **kwargs):
        self.calls.append((url, kwargs))
        return self.response


@pytest.fixture
def known_manifest(monkeypatch):
    item = {
        "kind": KIND,
        "filename": FILENAME,
        "expected_bytes": EXPECTED_BYTES,
    }

    monkeypatch.setattr(
        acquisition,
        "build_manifest",
        lambda: [item.copy()],
    )

    return item


def test_selects_known_kernel(known_manifest):
    selected = retrieval.select_kernel(
        KIND, FILENAME
    )

    assert selected == known_manifest


def test_rejects_unknown_kernel(known_manifest):
    with pytest.raises(
        acquisition.IntegrityError,
        match="allowlist",
    ):
        retrieval.select_kernel(
            "spk", "unknown.bsp"
        )


def test_rejects_manifest_size_mismatch(
    monkeypatch, known_manifest
):
    monkeypatch.setattr(
        acquisition,
        "build_manifest",
        lambda: [{
            **known_manifest,
            "expected_bytes": 1,
        }],
    )

    with pytest.raises(
        acquisition.IntegrityError,
        match="Manifest size",
    ):
        retrieval.select_kernel(
            KIND, FILENAME
        )


def test_rejects_missing_manifest_entry(
    monkeypatch, known_manifest
):
    monkeypatch.setattr(
        acquisition,
        "build_manifest",
        lambda: [],
    )

    with pytest.raises(
        acquisition.IntegrityError,
        match="exactly one",
    ):
        retrieval.select_kernel(
            KIND, FILENAME
        )


def test_rejects_duplicate_manifest_entry(
    monkeypatch, known_manifest
):
    monkeypatch.setattr(
        acquisition,
        "build_manifest",
        lambda: [
            known_manifest.copy(),
            known_manifest.copy(),
        ],
    )

    with pytest.raises(
        acquisition.IntegrityError,
        match="exactly one",
    ):
        retrieval.select_kernel(
            KIND, FILENAME
        )


def test_retrieves_complete_kernel(
    tmp_path, known_manifest
):
    data = b"KPL/LSK\n" + b"x" * (
        EXPECTED_BYTES - len(b"KPL/LSK\n")
    )

    response = FakeResponse(data)
    transport = FakeTransport(response)

    result = retrieval.retrieve_kernel(
        KIND,
        FILENAME,
        root=tmp_path,
        expected_sha256=hashlib.sha256(
            data
        ).hexdigest(),
        transport=transport,
    )

    target = tmp_path / KIND / FILENAME

    assert target.read_bytes() == data
    assert result["bytes"] == EXPECTED_BYTES
    assert result["sha256_matched_pinned_value"] is True
    assert result["binary_coverage_verified"] is False
    assert result["scientific_processing_approved"] is False
    assert response.closed is True

    assert len(transport.calls) == 1

    url, options = transport.calls[0]

    assert url == (
        retrieval.NASA_BASE
        + KIND + "/" + FILENAME
    )

    assert options["stream"] is True
    assert options["allow_redirects"] is False
    assert options["verify"] is True
    assert options["headers"]["Accept-Encoding"] == "identity"


def test_rejects_existing_file_without_network(
    tmp_path, known_manifest
):
    target = tmp_path / KIND / FILENAME
    target.parent.mkdir(parents=True)
    target.write_bytes(b"original")

    transport = FakeTransport(
        FakeResponse(b"x" * EXPECTED_BYTES)
    )

    with pytest.raises(FileExistsError):
        retrieval.retrieve_kernel(
            KIND,
            FILENAME,
            root=tmp_path,
            transport=transport,
        )

    assert target.read_bytes() == b"original"
    assert transport.calls == []


def test_rejects_redirect_response(
    tmp_path, known_manifest
):
    response = FakeResponse(
        b"",
        status=302,
        headers={"Location": "https://example.org/"},
    )

    with pytest.raises(
        acquisition.IntegrityError,
        match="HTTP 200",
    ):
        retrieval.retrieve_kernel(
            KIND,
            FILENAME,
            root=tmp_path,
            transport=FakeTransport(response),
        )

    assert response.closed is True
    assert not (tmp_path / KIND / FILENAME).exists()


def test_rejects_interrupted_download(
    tmp_path, known_manifest
):
    response = FakeResponse(
        b"x" * EXPECTED_BYTES,
        interrupt=True,
    )

    with pytest.raises(
        OSError,
        match="connection failure",
    ):
        retrieval.retrieve_kernel(
            KIND,
            FILENAME,
            root=tmp_path,
            transport=FakeTransport(response),
        )

    target = tmp_path / KIND / FILENAME

    assert not target.exists()
    assert response.closed is True
    assert not list(
        target.parent.glob(".incoming_spice_*")
    )


def test_rejects_wrong_checksum(
    tmp_path, known_manifest
):
    response = FakeResponse(
        b"x" * EXPECTED_BYTES
    )

    with pytest.raises(
        acquisition.IntegrityError,
        match="SHA-256",
    ):
        retrieval.retrieve_kernel(
            KIND,
            FILENAME,
            root=tmp_path,
            expected_sha256="0" * 64,
            transport=FakeTransport(response),
        )

    assert not (
        tmp_path / KIND / FILENAME
    ).exists()


def test_dry_run_never_requests_network(
    monkeypatch, capsys, known_manifest
):
    def forbidden_get(*args, **kwargs):
        raise AssertionError(
            "Dry-run attempted a network request"
        )

    monkeypatch.setattr(
        retrieval.requests,
        "get",
        forbidden_get,
    )

    monkeypatch.setattr(
        sys,
        "argv",
        [
            "mro_spice_retrieval",
            "--kind", KIND,
            "--filename", FILENAME,
        ],
    )

    retrieval.main()

    output = capsys.readouterr().out

    assert '"mode": "dry_run"' in output
    assert '"download_performed": false' in output
    assert '"network_request_performed": false' in output
