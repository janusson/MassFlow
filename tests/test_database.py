import sqlite3
from unittest.mock import patch

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.database import SpectralDatabase

pytestmark = pytest.mark.core


@pytest.fixture
def temp_db(tmp_path):
    """Create a temporary database file."""
    return tmp_path / "test_spectra.db"


@pytest.fixture
def sample_spectrum():
    mz = np.array([100.0, 200.0, 300.0], dtype="float")
    intensities = np.array([0.1, 0.5, 1.0], dtype="float")
    metadata = {
        "id": "test_id_1",
        "compound_name": "Test Compound",
        "precursor_mz": 200.0,
        "charge": 1,
        "ionmode": "positive",
        "adduct": "[M+H]+",
        "extra_data": {"foo": "bar"},
    }
    return Spectrum(mz=mz, intensities=intensities, metadata=metadata)


def test_init_creates_tables(temp_db):
    db = SpectralDatabase(temp_db)
    db.close()

    assert temp_db.exists()

    conn = sqlite3.connect(temp_db)
    cursor = conn.cursor()
    cursor.execute(
        "SELECT name FROM sqlite_master WHERE type='table' AND name='spectra'"
    )
    table = cursor.fetchone()
    conn.close()

    assert table is not None


def test_add_spectra(temp_db, sample_spectrum):
    db = SpectralDatabase(temp_db)
    count = db.add_spectra([sample_spectrum], category="test_cat")
    db.close()

    assert count == 1

    conn = sqlite3.connect(temp_db)
    cursor = conn.cursor()
    cursor.execute("SELECT * FROM spectra")
    row = cursor.fetchone()
    conn.close()

    assert row is not None
    # Check mapped columns
    # id, original_id, name, precursor_mz, charge, ionmode, adduct, category, metadata, peaks
    assert row[2] == "Test Compound"
    assert row[7] == "test_cat"


def test_get_spectra(temp_db, sample_spectrum):
    db = SpectralDatabase(temp_db)
    db.add_spectra([sample_spectrum], category="test_cat")

    # Retrieve all
    retrieved = list(db.get_spectra())
    assert len(retrieved) == 1
    spec = retrieved[0]

    assert spec.get("compound_name") == "Test Compound"
    assert np.allclose(spec.peaks.mz, sample_spectrum.peaks.mz)

    # Filter by category
    retrieved_cat = list(db.get_spectra(category="test_cat"))
    assert len(retrieved_cat) == 1

    retrieved_wrong = list(db.get_spectra(category="wrong"))
    assert len(retrieved_wrong) == 0

    # Filter by name pattern
    retrieved_name = list(db.get_spectra(name_pattern="%Compound%"))
    assert len(retrieved_name) == 1

    retrieved_wrong_name = list(db.get_spectra(name_pattern="%Missing%"))
    assert len(retrieved_wrong_name) == 0

    db.close()


def test_add_spectra_handling_none(temp_db, sample_spectrum):
    db = SpectralDatabase(temp_db)
    count = db.add_spectra([sample_spectrum, None], category="mixed")
    db.close()
    assert count == 1


def test_operations_on_closed_db(temp_db, sample_spectrum):
    db = SpectralDatabase(temp_db)
    db.close()

    with pytest.raises(ConnectionError, match="Database not connected"):
        db.add_spectra([sample_spectrum])

    with pytest.raises(ConnectionError, match="Database not connected"):
        list(db.get_spectra())

    with pytest.raises(ConnectionError, match="Database not connected"):
        db.get_total_spectra_count()

    with pytest.raises(ConnectionError, match="Database not connected"):
        db.get_category_counts()

    with pytest.raises(ConnectionError, match="Database not connected"):
        db.get_precursor_mz_range()


def test_decode_legacy_json_peaks_variations():
    """Test the decoding of various legacy JSON peak formats."""
    import json

    import numpy as np

    from MassFlow.database import _decode_legacy_peaks_payload

    # Test dictionary with "peaks" key
    payload_1 = {"peaks": [[100.0, 50.0], [200.0, 100.0]]}
    mz, intensity = _decode_legacy_peaks_payload(json.dumps(payload_1))
    assert np.array_equal(mz, np.array([100.0, 200.0]))

    # Test dictionary with "mz" and "intensity" lists
    payload_2 = {"mz": [100.0, 200.0], "intensity": [50.0, 100.0]}
    mz, intensity = _decode_legacy_peaks_payload(json.dumps(payload_2))
    assert np.array_equal(mz, np.array([100.0, 200.0]))

    # Test dictionary with "mz_array" and "intensity_array" lists
    payload_3 = {"mz_array": [100.0, 200.0], "intensity_array": [50.0, 100.0]}
    mz, intensity = _decode_legacy_peaks_payload(json.dumps(payload_3))
    assert np.array_equal(mz, np.array([100.0, 200.0]))

    # Test list of dicts
    payload_4 = [{"mz": 100.0, "intensity": 50.0}, {"mz": 200.0, "intensity": 100.0}]
    mz, intensity = _decode_legacy_peaks_payload(json.dumps(payload_4))
    assert np.array_equal(mz, np.array([100.0, 200.0]))

    # Test list of tuples (like [[mz, int], [mz, int]])
    payload_5 = [[100.0, 50.0], [200.0, 100.0]]
    mz, intensity = _decode_legacy_peaks_payload(json.dumps(payload_5))
    assert np.array_equal(mz, np.array([100.0, 200.0]))


def test_decode_legacy_peaks_payload_edge_cases():
    from MassFlow.database import _decode_legacy_peaks_payload
    import pytest

    # Test bytes not utf-8
    with pytest.raises(
        ValueError, match="Legacy peaks payload bytes are not valid UTF-8"
    ):
        _decode_legacy_peaks_payload(b"\xff\xfe\x00")

    # Test empty string
    mz, i = _decode_legacy_peaks_payload("")
    assert len(mz) == 0
    assert len(i) == 0

    # Test invalid json and literal
    with pytest.raises(
        ValueError,
        match="Legacy peaks payload is neither valid JSON nor a Python literal",
    ):
        _decode_legacy_peaks_payload("{invalid")

    # Test dict with mz_array and intensity_array
    mz, i = _decode_legacy_peaks_payload({"mz_array": [1.0], "intensity_array": [2.0]})
    assert len(mz) == 1
    assert len(i) == 1

    # Test dict with mismatched mz_array
    with pytest.raises(
        ValueError, match="Legacy peaks dictionary has mismatched array shapes"
    ):
        _decode_legacy_peaks_payload({"mz_array": [1.0, 2.0], "intensity_array": [2.0]})

    # Test empty list
    mz, i = _decode_legacy_peaks_payload([])
    assert len(mz) == 0

    # Test list of dicts missing keys
    with pytest.raises(
        ValueError, match="Legacy peaks list-of-dicts payload must contain 'mz'"
    ):
        _decode_legacy_peaks_payload([{"mz": 1.0}])

    # Test tuple with mismatched shapes
    with pytest.raises(
        ValueError, match="Legacy peaks tuple has mismatched array shapes"
    ):
        _decode_legacy_peaks_payload(([1.0], [1.0, 2.0]))

    # Test unsupported format
    with pytest.raises(
        ValueError, match="Legacy peaks payload format is not supported"
    ):
        _decode_legacy_peaks_payload(123)


# ---------------------------------------------------------------------------
# Merged record identity: duplicate original_ids must stay unambiguous
# ---------------------------------------------------------------------------


def _identity_spectrum(spec_id: str, precursor_mz: float, name: str) -> Spectrum:
    """A minimal spectrum carrying an explicit record ``id``."""
    return Spectrum(
        mz=np.array([100.0, precursor_mz], dtype=np.float64),
        intensities=np.array([0.5, 1.0], dtype=np.float64),
        metadata={
            "id": spec_id,
            "compound_name": name,
            "precursor_mz": precursor_mz,
            "charge": 1,
            "ionmode": "positive",
            "adduct": "[M+H]+",
        },
    )


def _store_with_spectra(path, spectra) -> None:
    db = SpectralDatabase(path)
    db.add_spectra(iter(spectra), category="library")
    db.close()


def test_merge_disambiguates_colliding_record_ids(tmp_path):
    """Two sources sharing an explicit id must not shadow each other."""
    a = tmp_path / "a.db"
    b = tmp_path / "b.db"
    _store_with_spectra(a, [_identity_spectrum("ref_001", 150.0, "CompoundA")])
    _store_with_spectra(
        b,
        [
            _identity_spectrum("ref_001", 160.0, "CompoundB"),
            _identity_spectrum("uniq_9", 170.0, "CompoundC"),
        ],
    )

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        merged.merge_from_sqlite(a)
        merged.merge_from_sqlite(b)

        ids = [
            row[0]
            for row in merged.conn.cursor()
            .execute("SELECT original_id FROM spectra ORDER BY id")
            .fetchall()
        ]
        # The first occurrence is preserved; the later duplicate is derived.
        assert ids[0] == "ref_001"
        assert ids[1] != "ref_001" and ids[1].startswith("ref_001")
        assert ids[2] == "uniq_9"
        assert len(set(ids)) == 3

        # The spectrum id travels with the record on every read path.
        by_id = {
            spec.get("id"): spec.get("compound_name") for spec in merged.get_spectra()
        }
        assert by_id == {
            "ref_001": "CompoundA",
            ids[1]: "CompoundB",
            "uniq_9": "CompoundC",
        }
        assert merged.get_spectrum_by_id("ref_001").get("compound_name") == "CompoundA"
        assert merged.get_spectrum_by_id(ids[1]).get("compound_name") == "CompoundB"
        assert merged.get_spectrum_by_id("uniq_9").get("compound_name") == "CompoundC"
    finally:
        merged.close()


def test_merge_leaves_unique_ids_untouched(tmp_path):
    """A merge without collisions must not rewrite any identifier."""
    a = tmp_path / "a.db"
    b = tmp_path / "b.db"
    _store_with_spectra(a, [_identity_spectrum("ref_001", 150.0, "CompoundA")])
    _store_with_spectra(b, [_identity_spectrum("ref_002", 160.0, "CompoundB")])

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        merged.merge_from_sqlite(a)
        merged.merge_from_sqlite(b)
        ids = {
            row[0]
            for row in merged.conn.cursor()
            .execute("SELECT original_id FROM spectra")
            .fetchall()
        }
        assert ids == {"ref_001", "ref_002"}
        assert merged.disambiguate_record_ids() == 0
    finally:
        merged.close()


def test_add_spectra_disambiguates_and_is_idempotent(tmp_path):
    """An append with colliding ids is disambiguated once, then stays stable."""
    db = SpectralDatabase(tmp_path / "merged.db")
    try:
        # ``add_spectra`` enforces the uniqueness invariant itself.
        db.add_spectra(
            iter(
                [
                    _identity_spectrum("dup", 150.0, "First"),
                    _identity_spectrum("dup", 160.0, "Second"),
                ]
            ),
            category="library",
        )
        ids = [
            row[0]
            for row in db.conn.cursor()
            .execute("SELECT original_id FROM spectra ORDER BY id")
            .fetchall()
        ]
        assert ids[0] == "dup"
        assert ids[1] != "dup" and ids[1].startswith("dup")
        # The invariant already holds, so a re-run is a no-op.
        assert db.disambiguate_record_ids() == 0
    finally:
        db.close()


# ---------------------------------------------------------------------------
# Transactional integrity and disambiguation policy
# ---------------------------------------------------------------------------


def _ids(db):
    assert db.conn is not None
    return [
        row[0]
        for row in db.conn.cursor()
        .execute("SELECT original_id FROM spectra ORDER BY id")
        .fetchall()
    ]


def test_failed_merge_rolls_back_new_rows(tmp_path):
    """A merge failure after the copy must leave no half-merged rows behind."""
    a = tmp_path / "a.db"
    b = tmp_path / "b.db"
    _store_with_spectra(a, [_identity_spectrum("ref_001", 150.0, "A")])
    _store_with_spectra(
        b,
        [
            _identity_spectrum("ref_001", 160.0, "B"),
            _identity_spectrum("keep", 170.0, "K"),
        ],
    )

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        merged.merge_from_sqlite(a)
        with patch.object(
            SpectralDatabase,
            "_disambiguate_duplicate_record_ids",
            side_effect=RuntimeError("injected"),
        ):
            with pytest.raises(RuntimeError, match="injected"):
                merged.merge_from_sqlite(b)
        # Only the first, successful merge persists.
        assert _ids(merged) == ["ref_001"]
    finally:
        merged.close()

    reopened = SpectralDatabase(tmp_path / "merged.db")
    try:
        assert _ids(reopened) == ["ref_001"]
    finally:
        reopened.close()


def test_failed_append_rolls_back_new_rows(tmp_path):
    """An append failure after insertion must leave the store unchanged."""
    db = SpectralDatabase(tmp_path / "lib.db")
    try:
        db.add_spectra(
            iter([_identity_spectrum("ref_001", 150.0, "A")]), category="library"
        )
        with patch.object(
            SpectralDatabase,
            "_disambiguate_duplicate_record_ids",
            side_effect=RuntimeError("injected"),
        ):
            with pytest.raises(RuntimeError, match="injected"):
                db.add_spectra(
                    iter(
                        [
                            _identity_spectrum("ref_001", 160.0, "B"),
                            _identity_spectrum("keep", 170.0, "K"),
                        ]
                    ),
                    category="library",
                )
        assert _ids(db) == ["ref_001"]
    finally:
        db.close()


def test_three_sources_with_colliding_ids_stay_unique(tmp_path):
    sources = []
    for index, precursor in enumerate([150.0, 160.0, 170.0]):
        path = tmp_path / f"s{index}.db"
        _store_with_spectra(path, [_identity_spectrum("dup", precursor, f"C{index}")])
        sources.append(path)

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        for path in sources:
            merged.merge_from_sqlite(path)
        ids = _ids(merged)
        assert len(ids) == 3
        assert len(set(ids)) == 3
        # The first source keeps its id; both later ones are derived, distinctly.
        assert ids[0] == "dup"
        assert ids[1] != ids[2]
        names = {
            spec.get("id"): spec.get("compound_name") for spec in merged.get_spectra()
        }
        assert names == {ids[0]: "C0", ids[1]: "C1", ids[2]: "C2"}
    finally:
        merged.close()


def test_merge_order_determines_which_source_keeps_its_id(tmp_path):
    """Store-local uniqueness is order-dependent; report it, do not hide it."""
    a = tmp_path / "a.db"
    b = tmp_path / "b.db"
    _store_with_spectra(a, [_identity_spectrum("dup", 150.0, "A")])
    _store_with_spectra(b, [_identity_spectrum("dup", 160.0, "B")])

    forward = SpectralDatabase(tmp_path / "fwd.db")
    reverse = SpectralDatabase(tmp_path / "rev.db")
    try:
        forward.merge_from_sqlite(a)
        forward.merge_from_sqlite(b)
        reverse.merge_from_sqlite(b)
        reverse.merge_from_sqlite(a)
        fwd = {
            spec.get("id"): spec.get("compound_name") for spec in forward.get_spectra()
        }
        rev = {
            spec.get("id"): spec.get("compound_name") for spec in reverse.get_spectra()
        }
        # The plain id belongs to whichever source was merged first.
        assert fwd["dup"] == "A"
        assert rev["dup"] == "B"
        # Either way both records survive under distinct identities.
        assert len(fwd) == 2 and len(rev) == 2
    finally:
        forward.close()
        reverse.close()


def test_derived_id_avoids_a_preexisting_suffix_like_id(tmp_path):
    """A pre-existing id that looks like a derived one is never clobbered."""
    db = SpectralDatabase(tmp_path / "lib.db")
    try:
        db.add_spectra(
            iter(
                [
                    _identity_spectrum("dup", 150.0, "First"),
                    _identity_spectrum("dup", 160.0, "Second"),
                    _identity_spectrum("dup#massflow-merge:2", 170.0, "SuffixLike"),
                ]
            ),
            category="library",
        )
        ids = _ids(db)
        assert len(ids) == 3
        assert len(set(ids)) == 3
        # The pre-existing suffix-like id is preserved, not overwritten.
        assert "dup#massflow-merge:2" in ids
    finally:
        db.close()


def test_disambiguate_repairs_a_legacy_store(tmp_path):
    """The public entry point repairs duplicates already persisted."""
    path = tmp_path / "legacy.db"
    db = SpectralDatabase(path)
    db.add_spectra(
        iter(
            [
                _identity_spectrum("one", 150.0, "A"),
                _identity_spectrum("two", 160.0, "B"),
            ]
        ),
        category="library",
    )
    db.close()

    conn = sqlite3.connect(path)
    conn.execute("UPDATE spectra SET original_id = 'dupe'")
    conn.commit()
    conn.close()

    db = SpectralDatabase(path)
    try:
        assert db.disambiguate_record_ids() == 1
        assert len(set(_ids(db))) == 2
    finally:
        db.close()


def test_missing_or_empty_ids_are_not_rewritten(tmp_path):
    db = SpectralDatabase(tmp_path / "lib.db")
    try:
        db.add_spectra(
            iter(
                [
                    _identity_spectrum("", 150.0, "A"),
                    _identity_spectrum("", 160.0, "B"),
                    _identity_spectrum("keep", 170.0, "C"),
                ]
            ),
            category="library",
        )
        # Missing identifiers are not record identities, so nothing to rewrite.
        assert db.disambiguate_record_ids() == 0
        assert "keep" in _ids(db)
    finally:
        db.close()


def test_merge_preserves_original_source_metadata(tmp_path):
    """Rewriting store identity must not discard source provenance."""
    source = tmp_path / "source.db"
    provenance_spec = _identity_spectrum("ref_001", 160.0, "B")
    provenance_spec.set("massflow_original_id", "source-42")
    provenance_spec.set("massflow_source_path", "/data/libA.msp")
    provenance_spec.set("massflow_source_sha256", "deadbeef")
    provenance_spec.set("massflow_source_index", 7)
    _store_with_spectra(source, [provenance_spec])

    other = tmp_path / "other.db"
    _store_with_spectra(other, [_identity_spectrum("ref_001", 150.0, "A")])

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        # ``other`` merges first and keeps ``ref_001``; ``source`` is derived.
        merged.merge_from_sqlite(other)
        merged.merge_from_sqlite(source)
        derived = [
            spec for spec in merged.get_spectra() if spec.get("id") != "ref_001"
        ][0]
        assert derived.get("massflow_original_id") == "source-42"
        assert derived.get("massflow_source_path") == "/data/libA.msp"
        assert derived.get("massflow_source_sha256") == "deadbeef"
        assert derived.get("massflow_source_index") == 7
    finally:
        merged.close()


def test_lookup_metadata_and_store_identity_agree(tmp_path):
    a = tmp_path / "a.db"
    b = tmp_path / "b.db"
    _store_with_spectra(a, [_identity_spectrum("dup", 150.0, "A")])
    _store_with_spectra(b, [_identity_spectrum("dup", 160.0, "B")])

    merged = SpectralDatabase(tmp_path / "merged.db")
    try:
        merged.merge_from_sqlite(a)
        merged.merge_from_sqlite(b)
        for spec in merged.get_spectra():
            spec_id = spec.get("id")
            assert merged.get_spectrum_by_id(spec_id).get("id") == spec_id
        assert merged.get_spectrum_by_id("dup").get("compound_name") == "A"
    finally:
        merged.close()


def test_add_spectra_midstream_failure_rolls_back(tmp_path):
    """A failure after rows were executed must not persist them (synthetic data)."""
    db = SpectralDatabase(tmp_path / "midstream.db")
    try:
        db.add_spectra(
            iter([_identity_spectrum("keep", 100.0, "A")]), category="library"
        )

        def failing_stream():
            yield _identity_spectrum("ghost", 200.0, "B")
            raise RuntimeError("injected mid-stream failure")

        with pytest.raises(RuntimeError, match="injected mid-stream failure"):
            # batch_size=1 forces the first row to be executed (uncommitted)
            # before the stream raises.
            db.add_spectra(failing_stream(), category="library", batch_size=1)

        # The unrelated commit below must not sweep up the failed append's row.
        db.disambiguate_record_ids()
        assert _ids(db) == ["keep"]
    finally:
        db.close()
