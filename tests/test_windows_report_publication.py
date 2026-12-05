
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
    stage = tmp_path / "stage"
    destination = tmp_path / "published"
    stage.mkdir()
    (stage / "report.json").write_text(
        "verified", encoding="utf-8"
    )

    original_rename = Path.rename
    attempts = 0

    def temporarily_locked(self, target):
        nonlocal attempts

        if self == stage:
            attempts += 1

            if attempts <= 2:
                raise windows_access_denied()

        return original_rename(self, target)

    monkeypatch.setattr(
        Path, "rename", temporarily_locked
    )
    monkeypatch.setattr(
        validation, "sleep", lambda delay: None
    )

    validation._publish_validation_report(
        stage, destination
    )

    # Two failures are injected by this test.
    # Windows may also deny an actual filesystem rename.
    # Publication must succeed within the five-attempt bound.
    assert 3 <= attempts <= 5
    assert not stage.exists()
    assert (
        destination / "report.json"
    ).read_text(encoding="utf-8") == "verified"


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
