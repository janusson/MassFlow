"""Explicit stores built under older processing semantics are flagged, not trusted.

Release-verification regression (independent review of 0.1.0a1): an explicit
``.db`` built from mzML before processing-semantics revision 7 stores records
without scan polarity. A negative-mode spectrum whose unsigned ``charge state``
had been read as positive is stored as positive. With the corrected reader, a
negative-scan query is then (correctly) polarity-gated against that mislabelled
reference, and a true match disappears. Explicit stores are never reprocessed,
so ``prepare_library`` must say when a store predates the current revision.
"""

from __future__ import annotations

import logging
from pathlib import Path

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow import library
from MassFlow.config import InputConfig, MassFlowConfig, ProcessingConfig, ProjectConfig
from MassFlow.database import SpectralDatabase, record_library_build_provenance

pytestmark = [pytest.mark.core]


def _store_with_build(path: Path, revision: int | None) -> None:
    """Write a one-record SQLite store whose build row encodes ``revision``."""
    database = SpectralDatabase(path)
    try:
        database.add_spectra(
            iter(
                [
                    Spectrum(
                        mz=np.array([50.0, 60.0, 70.0], dtype=np.float64),
                        intensities=np.ones(3, dtype=np.float64),
                        metadata={"id": "ref_1", "precursor_mz": 200.0},
                    )
                ]
            ),
            category="library",
        )
        if revision is not None:
            processing = ProcessingConfig().model_dump(mode="json")
            original = library.PROCESSING_SEMANTICS_REVISION
            try:
                library.PROCESSING_SEMANTICS_REVISION = revision
                fingerprint = library.processing_fingerprint(ProcessingConfig())
            finally:
                library.PROCESSING_SEMANTICS_REVISION = original
            record_library_build_provenance(
                database,
                logger_tag="test",
                spectrum_count=1,
                category="library",
                storage_backend="sqlite",
                processing_config=processing,
                processing_fingerprint=fingerprint,
            )
    finally:
        database.close()


def _prepare(tmp_path: Path, store: Path) -> None:
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=tmp_path / "results"),
        input=InputConfig(input_path=tmp_path / "q.mgf", library_path=store),
    )
    library.prepare_library(config, tmp_path / "results")


def test_build_revision_is_recovered_from_recorded_fingerprint(tmp_path: Path) -> None:
    store = tmp_path / "rev6.db"
    _store_with_build(store, revision=6)
    database = SpectralDatabase(store)
    try:
        build = database.get_library_builds(limit=1)[0]
    finally:
        database.close()
    assert library.build_processing_revision(build) == 6


@pytest.mark.parametrize(
    ("revision", "expected_fragment"),
    [
        (6, "revision 6"),
        (None, "unrecorded or unknown processing-semantics revision"),
    ],
)
def test_explicit_store_predating_current_semantics_warns(
    tmp_path: Path,
    caplog: pytest.LogCaptureFixture,
    revision: int | None,
    expected_fragment: str,
) -> None:
    store = tmp_path / "legacy.db"
    _store_with_build(store, revision=revision)
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, store)
    assert expected_fragment in caplog.text
    assert "Rebuild it from its raw source" in caplog.text


def test_current_revision_store_is_silent(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    store = tmp_path / "current.db"
    _store_with_build(store, revision=library.PROCESSING_SEMANTICS_REVISION)
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, store)
    assert "processing-semantics revision" not in caplog.text


def test_appended_current_build_does_not_hide_older_records(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """The oldest build row decides: appending a new build keeps the warning."""
    store = tmp_path / "appended.db"
    _store_with_build(store, revision=6)
    database = SpectralDatabase(store)
    try:
        record_library_build_provenance(
            database,
            logger_tag="test",
            spectrum_count=1,
            category="library",
            storage_backend="sqlite",
            processing_config=ProcessingConfig().model_dump(mode="json"),
            processing_fingerprint=library.processing_fingerprint(ProcessingConfig()),
        )
    finally:
        database.close()
    assert library.store_processing_revision(store) == 6
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, store)
    assert "processing-semantics revision 6" in caplog.text


def test_merge_of_current_stores_is_attributed_and_silent(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    """``db merge`` records input revisions, so a merged store is not 'unknown'."""
    from typer.testing import CliRunner

    from MassFlow import cli

    inputs = []
    for name in ("a", "b"):
        path = tmp_path / f"{name}.db"
        _store_with_build(path, revision=library.PROCESSING_SEMANTICS_REVISION)
        inputs.append(path)
    merged = tmp_path / "merged.db"
    result = CliRunner().invoke(
        cli.app,
        [
            "db",
            "merge",
            "--inputs",
            str(inputs[0]),
            "--inputs",
            str(inputs[1]),
            "--output",
            str(merged),
        ],
    )
    assert result.exit_code == 0, result.output
    assert library.store_processing_revision(merged) == (
        library.PROCESSING_SEMANTICS_REVISION
    )
    # The CLI's logging setup clears root handlers; re-attach pytest's capture
    # so the assertions below cannot pass vacuously.
    logging.getLogger().addHandler(caplog.handler)
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, merged)
    assert "processing-semantics revision" not in caplog.text
    # Positive control for the capture itself: the same check on a legacy store.
    legacy = tmp_path / "legacy_control.db"
    _store_with_build(legacy, revision=6)
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, legacy)
    assert "processing-semantics revision 6" in caplog.text


def test_merge_with_a_legacy_input_warns(
    tmp_path: Path, caplog: pytest.LogCaptureFixture
) -> None:
    from typer.testing import CliRunner

    from MassFlow import cli

    current, legacy = tmp_path / "current.db", tmp_path / "legacy.db"
    _store_with_build(current, revision=library.PROCESSING_SEMANTICS_REVISION)
    _store_with_build(legacy, revision=6)
    merged = tmp_path / "merged.db"
    result = CliRunner().invoke(
        cli.app,
        [
            "db",
            "merge",
            "--inputs",
            str(current),
            "--inputs",
            str(legacy),
            "--output",
            str(merged),
        ],
    )
    assert result.exit_code == 0, result.output
    assert library.store_processing_revision(merged) == 6
    # The CLI's logging setup clears root handlers; re-attach pytest's capture
    # so the assertions below cannot pass vacuously.
    logging.getLogger().addHandler(caplog.handler)
    with caplog.at_level(logging.WARNING, logger="MassFlow.library"):
        _prepare(tmp_path, merged)
    assert "processing-semantics revision 6" in caplog.text
