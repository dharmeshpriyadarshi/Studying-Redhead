
"""Regression tests for validation report publication."""

from pathlib import Path

import pytest

from src.pipeline import data_validation as validation


def windows_access_denied(code=5):
    error = PermissionError(13, "Simulated Windows lock")
    error.winerror = code
    return error


def test_transient_rename_denial_recovers(
    tmp_path, monkeypatch
):
    """Verify bounded retries without real filesystem rename timing."""

    stage = tmp_path / "stage"
    destination = tmp_path / "published"
    stage.mkdir()

    attempts = 0
    delays = []

    def controlled_rename(self, target):
        nonlocal attempts

        assert self == stage
        assert Path(target) == destination

        attempts += 1

        if attempts <= 2:
            raise windows_access_denied()

        return destination

    monkeypatch.setattr(
        Path, "rename", controlled_rename
    )

    monkeypatch.setattr(
        validation, "sleep", delays.append
    )

    validation._publish_validation_report(
        stage, destination
    )

    assert attempts == 3
    assert delays == [0.10, 0.20]

    # The rename is deliberately simulated here.
    # Real publication is exercised by integration tests.
    assert stage.exists()
    assert not destination.exists()


def test_permanent_rename_denial_propagates(
    tmp_path, monkeypatch
):
    stage = tmp_path / "stage"
    destination = tmp_path / "published"
    stage.mkdir()

    attempts = 0

    def always_locked(self, target):
        nonlocal attempts
        attempts += 1
        raise windows_access_denied()

    monkeypatch.setattr(
        Path, "rename", always_locked
    )
    monkeypatch.setattr(
        validation, "sleep", lambda delay: None
    )

    with pytest.raises(PermissionError):
        validation._publish_validation_report(
            stage, destination
        )

    assert attempts == 5
    assert stage.exists()
    assert not destination.exists()


def test_unrelated_permission_error_not_retried(
    tmp_path, monkeypatch
):
    stage = tmp_path / "stage"
    destination = tmp_path / "published"
    stage.mkdir()

    attempts = 0

    def unrelated_error(self, target):
        nonlocal attempts
        attempts += 1
        raise windows_access_denied(code=19)

    monkeypatch.setattr(
        Path, "rename", unrelated_error
    )
    monkeypatch.setattr(
        validation, "sleep", lambda delay: None
    )

    with pytest.raises(PermissionError):
        validation._publish_validation_report(
            stage, destination
        )

    assert attempts == 1
    assert stage.exists()
    assert not destination.exists()
