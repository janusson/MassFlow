"""
SQL literal and identifier quoting for the database module.

``ATTACH DATABASE`` and ``CREATE TABLE`` do not accept bound parameters for
their file name / table name, so those values are embedded in the statement
text. These tests pin the escaping contract that keeps a path or a name from
terminating the literal and appending SQL, and exercise the real
``merge_from_sqlite`` fast path with an awkward on-disk path.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.database import (
    SpectralDatabase,
    quote_sqlite_identifier,
    quote_sqlite_string_literal,
)

pytestmark = [pytest.mark.core]


def _spectrum(identifier: str, precursor_mz: float) -> Spectrum:
    """Build a minimal spectrum accepted by ``add_spectra``."""
    return Spectrum(
        mz=np.array([100.0, 150.0], dtype=np.float64),
        intensities=np.array([1.0, 0.5], dtype=np.float64),
        metadata={
            "precursor_mz": precursor_mz,
            "id": identifier,
            "compound_name": identifier,
        },
    )


def test_string_literal_doubles_single_quotes() -> None:
    """A quote inside the value must not close the literal."""
    assert quote_sqlite_string_literal("plain.db") == "'plain.db'"
    assert quote_sqlite_string_literal("it's mine.db") == "'it''s mine.db'"
    assert quote_sqlite_string_literal("'); DROP TABLE spectra; --") == (
        "'''); DROP TABLE spectra; --'"
    )


def test_string_literal_rejects_nul() -> None:
    """NUL would truncate the literal at the C string boundary."""
    with pytest.raises(ValueError, match="NUL"):
        quote_sqlite_string_literal("bad\x00.db")


def test_identifier_doubles_double_quotes() -> None:
    """A double quote inside the name must not close the identifier."""
    assert quote_sqlite_identifier("spectra") == '"spectra"'
    assert quote_sqlite_identifier('we"ird') == '"we""ird"'
    with pytest.raises(ValueError, match="NUL"):
        quote_sqlite_identifier("bad\x00name")


def test_merge_from_sqlite_handles_quote_in_path(tmp_path: Path) -> None:
    """The bulk merge must succeed when the source path contains a quote."""
    source_directory = tmp_path / "lab's data"
    source_directory.mkdir()
    source_path = source_directory / "library's copy.db"

    source = SpectralDatabase(source_path)
    source.add_spectra(
        iter([_spectrum("ref-1", 195.0877), _spectrum("ref-2", 196.0910)]),
        category="source",
    )
    source.close()

    target = SpectralDatabase(tmp_path / "target.db")
    try:
        inserted = target.merge_from_sqlite(source_path, category="lab's library")
        assert inserted == 2
        assert target.get_total_spectra_count() == 2
        assert target.get_category_counts() == {"lab's library": 2}
    finally:
        target.close()


def test_merge_from_sqlite_does_not_execute_injected_statement(
    tmp_path: Path,
) -> None:
    """A quote in the path cannot append a statement to the ATTACH."""
    target = SpectralDatabase(tmp_path / "target.db")
    try:
        target.add_spectra(iter([_spectrum("keep-me", 195.0877)]), category="keep")
        assert target.get_total_spectra_count() == 1

        # The quoted path is treated as one literal file name, so the trailing
        # SQL never runs. SQLite creates an empty database at that literal
        # path, which merges zero rows: the point is that the target table
        # survives intact rather than being dropped.
        hostile = tmp_path / "missing.db'; DROP TABLE spectra; --"
        inserted = target.merge_from_sqlite(hostile)

        assert inserted == 0
        assert target.get_total_spectra_count() == 1
    finally:
        target.close()
