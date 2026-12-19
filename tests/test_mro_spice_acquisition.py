"""Offline regression tests for MRO SPICE acquisition."""

import hashlib

import pytest

from src.pipeline import mro_spice_acquisition as acq


class FakeResponse:
    """Synthetic HTTP response without network access."""

    status_code = 200

    def __init__(
        self,
        chunks,
        *,
        content_length=None,
        headers=None,
    ):
        self.chunks = chunks

        self.headers = {
            "Content-Length": str(content_length)
        }

        self.headers.update(headers or {})

    def iter_content(self, chunk_size):
        yield from self.chunks


def fake_report():
    """Construct a synthetic version of the expected inventory."""

    report = {
        "audit_kind": "mro_ctx_spice_geometry_provenance",
        "products_checked": 3,
        "spk_binary_coverage_verified": False,
        "ck_binary_coverage_verified": False,
        "scientific_processing_approved": False,
        "observations": [],
    }

    refs06 = {
        "lsk": "$KERNELS/lsk/naif0012.tls",
        "pck": "$KERNELS/pck/pck00008.tpc",
        "sclk": "$KERNELS/sclk/mro_sclkscet_00094_65536.tsc",
        "fk": "$KERNELS/fk/mro_v16.tf",
        "ctx_ik": "$KERNELS/ik/mro_ctx_v11.ti",
    }

    refs07 = {
        **refs06,
        "lsk": "$KERNELS/lsk/naif0011.tls",
        "sclk": "$KERNELS/sclk/mro_sclkscet_00061_65536.tsc",
        "fk": "$KERNELS/fk/mro_v15.tf",
    }

    selections = [
        (
            "P02_001754_2021_XI_22N281W",
            "mro_psp1.bsp",
            "mro_sc_psp_061205_061211.bc",
            None,
            refs06,
        ),
        (
            "P03_002176_2024_XI_22N283W",
            "mro_psp2.bsp",
            "mro_sc_psp_070109_070115.bc",
            None,
            refs07,
        ),
        (
            "T01_000883_2006_XI_20N281W",
            "mro_psp1.bsp",
            "mro_sc_psp_061003_061009.bc",
            "mro_sc_psp_060924_061013p.bc",
            refs06,
        ),
    ]

    for pid, spk, ck, alternative, references in selections:

        report["observations"].append({
            "product_id": pid,
            "trajectory_candidate": {
                "filename": spk
            },
            "orientation_primary_candidate": {
                "filename": ck
            },
            "orientation_alternative_candidate": (
                {"filename": alternative}
                if alternative else None
            ),
            "supporting_kernel_references": references,
        })

    return report


def test_manifest_matches_all_14_provenance_candidates():

    result = acq.build_manifest(fake_report())

    assert len(result) == 14

    assert len([
        item for item in result
        if item["kind"] in {"spk", "ck"}
    ]) == 6

    assert {
        (item["kind"], item["filename"])
        for item in result
    } == set(acq.PREFLIGHT_SIZES)


def test_manifest_rejects_unapproved_scientific_state():

    report = fake_report()

    report["scientific_processing_approved"] = True

    with pytest.raises(
        acq.IntegrityError,
        match="approval state",
    ):
        acq.build_manifest(report)


def test_manifest_rejects_unexpected_kernel():

    report = fake_report()

    report["observations"][0][
        "trajectory_candidate"
    ]["filename"] = "wrong.bsp"

    with pytest.raises(
        acq.IntegrityError,
        match="inventory differs",
    ):
        acq.build_manifest(report)


def test_stream_accepts_exact_complete_bytes(tmp_path):

    data = b"SPICE-test-only!"

    target = tmp_path / "spk" / "synthetic.bsp"

    response = FakeResponse(
        [data[:2], data[2:]],
        content_length=len(data),
    )

    result = acq.publish_stream(
        response,
        target,
        len(data),
        expected_sha256=hashlib.sha256(data).hexdigest(),
    )

    assert target.read_bytes() == data

    assert result["sha256_matched_pinned_value"] is True

    assert not list(
        target.parent.glob(".incoming_spice_*")
    )


def test_stream_allows_unpinned_hash_but_marks_it(tmp_path):

    data = b"abc"

    target = tmp_path / "synthetic.bc"

    result = acq.publish_stream(
        FakeResponse([data], content_length=3),
        target,
        3,
    )

    assert target.read_bytes() == data

    assert result["sha256_matched_pinned_value"] is False


def test_stream_refuses_existing_file(tmp_path):

    target = tmp_path / "synthetic.bc"

    target.write_bytes(b"original")

    with pytest.raises(FileExistsError):

        acq.publish_stream(
            FakeResponse(
                [b"other"],
                content_length=5,
            ),
            target,
            5,
        )

    assert target.read_bytes() == b"original"


@pytest.mark.parametrize(
    ("chunks", "declared", "expected", "bad_header"),
    [
        ([b"ab"], 3, 3, {}),
        ([b"abcd"], 3, 3, {}),
        ([b"abc"], 4, 3, {}),
        (
            [b"abc"],
            3,
            3,
            {"Content-Encoding": "gzip"},
        ),
        (
            [b"abc"],
            3,
            3,
            {"Content-Range": "bytes 0-2/10"},
        ),
        ([b"abc"], None, 3, {}),
    ],
)
def test_stream_rejects_bad_response(
    tmp_path,
    chunks,
    declared,
    expected,
    bad_header,
):

    response = FakeResponse(
        chunks,
        content_length=declared,
        headers=bad_header,
    )

    destination = tmp_path / "synthetic.bsp"

    with pytest.raises(acq.IntegrityError):

        acq.publish_stream(
            response,
            destination,
            expected,
        )

    assert not destination.exists()

    assert not list(
        tmp_path.glob(".incoming_spice_*")
    )


def test_stream_rejects_hash_mismatch(tmp_path):

    destination = tmp_path / "synthetic.bsp"

    with pytest.raises(
        acq.IntegrityError,
        match="SHA-256",
    ):

        acq.publish_stream(
            FakeResponse(
                [b"abc"],
                content_length=3,
            ),
            destination,
            3,
            expected_sha256="0" * 64,
        )

    assert not destination.exists()

    assert not list(
        tmp_path.glob(".incoming_spice_*")
    )


def test_stream_rejects_non_200(tmp_path):

    response = FakeResponse(
        [b"abc"],
        content_length=3,
    )

    response.status_code = 206

    with pytest.raises(
        acq.IntegrityError,
        match="HTTP 200",
    ):

        acq.publish_stream(
            response,
            tmp_path / "test.bsp",
            3,
        )


def test_stream_removes_temp_file_on_disconnect(tmp_path):

    def interrupted_stream():

        yield b"a"

        raise OSError("connection lost")

    with pytest.raises(
        OSError,
        match="connection lost",
    ):

        acq.publish_stream(
            FakeResponse(
                interrupted_stream(),
                content_length=2,
            ),
            tmp_path / "test.bc",
            2,
        )

    assert not list(
        tmp_path.glob(".incoming_spice_*")
    )

def test_atomic_publication_refuses_racing_target(
    tmp_path, monkeypatch
):
    """A destination created during publication must survive."""

    target = tmp_path / "racing_kernel.bsp"

    def competing_publication(source, destination):
        target.write_bytes(b"another process")
        raise FileExistsError(
            "simulated destination race"
        )

    monkeypatch.setattr(
        acq.os,
        "link",
        competing_publication,
    )

    response = FakeResponse(
        [b"abc"],
        content_length=3,
    )

    with pytest.raises(
        FileExistsError,
        match="simulated destination race",
    ):
        acq.publish_stream(
            response,
            target,
            3,
        )

    assert target.read_bytes() == b"another process"

    assert not list(
        tmp_path.glob(".incoming_spice_*")
    )
