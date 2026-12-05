import json
import sqlite3
from unittest.mock import patch

import numpy as np
import pytest
from matchms import Spectrum

from MassFlow.database import AmbiguousSpectrumIdError, SpectralDatabase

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
        db.add_spectra(
            iter([_identity_spectrum("ref_001", 160.0, "B")]), category="library"
        )
        assert len(set(_ids(db))) == 2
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
        suffix_record = next(
            spectrum
            for spectrum in db.get_spectra()
            if spectrum.get("compound_name") == "SuffixLike"
        )
        assert suffix_record.get("id") == "dup#massflow-merge:2"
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
    rows = conn.execute("SELECT id, metadata FROM spectra ORDER BY id").fetchall()
    for row_id, metadata_json in rows:
        metadata = json.loads(metadata_json)
        metadata["id"] = "dupe"
        conn.execute(
            "UPDATE spectra SET original_id = ?, metadata = ? WHERE id = ?",
            ("dupe", json.dumps(metadata), row_id),
        )
    conn.commit()
    conn.close()

    db = SpectralDatabase(path)
    try:
        assert db.disambiguate_record_ids() == 1
        ids = _ids(db)
        assert len(set(ids)) == 2
        spectra_by_id = {spectrum.get("id"): spectrum for spectrum in db.get_spectra()}
        assert set(spectra_by_id) == set(ids)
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


def test_empty_identifier_is_absent_for_identity_lookups(tmp_path):
    """An empty key is "not found", never an ambiguous record identity."""
    path = tmp_path / "empty-ids.db"
    db = SpectralDatabase(path)
    try:
        db.add_spectra(
            iter(
                [
                    _identity_spectrum("keep", 150.0, "Keep"),
                    _identity_spectrum("blank", 160.0, "Blank"),
                ]
            ),
            category="library",
        )
        # Supported ingestion stores an absent id as NULL; a hand-edited or
        # historical store can also carry '' rows, which must stay non-entities.
        assert db.conn is not None
        db.conn.execute(
            "UPDATE spectra SET original_id = '' WHERE original_id = ?", ("blank",)
        )
        db.conn.commit()

        assert db.get_spectrum_by_id("") is None
        assert db.get_triage_profile("") is None
        mz_arrays, intensity_arrays = db.batch_get_arrays([""])
        assert mz_arrays == [] and intensity_arrays == []
        # A request mixing one real id and one empty key resolves only the id.
        mz_arrays, intensity_arrays = db.batch_get_arrays(["keep", ""])
        assert len(mz_arrays) == 1 and len(intensity_arrays) == 1
        # The empty row is still a spectrum, just not an addressable identity.
        assert len(list(db.get_spectra())) == 2
        assert db.get_spectrum_by_id("keep").get("compound_name") == "Keep"
        # Repair agrees: empty ids are not duplicates to rewrite.
        assert db.disambiguate_record_ids() == 0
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


def test_repeated_merge_preserves_source_id_for_prior_generated_id(tmp_path):
    first = _identity_spectrum("dup", 150.0, "First")
    first.set("massflow_original_id", "file-first")
    second = _identity_spectrum("dup", 160.0, "Second")
    second.set("massflow_original_id", "file-second")
    third = _identity_spectrum("dup#massflow-merge:2", 170.0, "Third")
    third.set("massflow_original_id", "file-third")
    for spectrum, label in (
        (first, "first"),
        (second, "second"),
        (third, "third"),
    ):
        spectrum.set("massflow_source_path", f"/data/{label}.mgf")
        spectrum.set("massflow_source_sha256", f"{label}-sha")
        spectrum.set("massflow_source_index", 0)

    paths = [tmp_path / f"{label}.db" for label in ("first", "second", "third")]
    for path, spectrum in zip(paths, (first, second, third)):
        _store_with_spectra(path, [spectrum])

    merged = SpectralDatabase(tmp_path / "repeated-merge.db")
    try:
        merged.merge_from_sqlite(paths[0])
        merged.merge_from_sqlite(paths[1])
        prior_generated_id = _ids(merged)[1]
        assert prior_generated_id == "dup#massflow-merge:2"
        merged.merge_from_sqlite(paths[2])

        by_source_id = {
            spectrum.get("massflow_original_id"): spectrum
            for spectrum in merged.get_spectra()
        }
        assert by_source_id["file-second"].get("id") == prior_generated_id
        assert by_source_id["file-third"].get("id") != prior_generated_id
        assert (
            by_source_id["file-third"].get("massflow_source_path") == "/data/third.mgf"
        )
        assert by_source_id["file-third"].get("massflow_source_sha256") == "third-sha"
        assert by_source_id["file-third"].get("massflow_source_index") == 0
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


def test_add_spectra_failure_before_first_batch_is_safe(tmp_path):
    db = SpectralDatabase(tmp_path / "prebatch-failure.db")

    def failing_stream():
        raise RuntimeError("injected before first batch")
        yield _identity_spectrum("unreachable", 150.0, "Never")

    try:
        with pytest.raises(RuntimeError, match="injected before first batch"):
            db.add_spectra(failing_stream(), category="library", batch_size=1)
        assert _ids(db) == []
        db.add_spectra(
            iter([_identity_spectrum("retry", 160.0, "Retry")]), category="library"
        )
        assert _ids(db) == ["retry"]
    finally:
        db.close()


def test_append_metadata_update_failure_rolls_back_all_rows(tmp_path):
    path = tmp_path / "append-update-failure.db"
    db = SpectralDatabase(path)
    try:
        assert db.conn is not None
        db.conn.execute(
            "CREATE TRIGGER fail_third_id BEFORE UPDATE ON spectra "
            "WHEN OLD.id = 3 BEGIN "
            "SELECT RAISE(ABORT, 'injected append metadata update'); END"
        )
        db.conn.commit()
        with pytest.raises(
            sqlite3.IntegrityError, match="injected append metadata update"
        ):
            db.add_spectra(
                iter(
                    [
                        _identity_spectrum("dup", 150.0, "A"),
                        _identity_spectrum("dup", 160.0, "B"),
                        _identity_spectrum("dup", 170.0, "C"),
                    ]
                ),
                category="library",
                batch_size=3,
            )
        assert _ids(db) == []
        db.conn.execute("DROP TRIGGER fail_third_id")
        db.conn.commit()
    finally:
        db.close()

    reopened = SpectralDatabase(path)
    try:
        assert _ids(reopened) == []
    finally:
        reopened.close()


def _make_legacy_duplicate_store(path, *, count=2):
    """Create valid historical rows whose internal IDs were duplicated by merge."""
    db = SpectralDatabase(path)
    db.add_spectra(
        iter(
            [
                _identity_spectrum(f"legacy_{index}", 150.0 + index, f"L{index}")
                for index in range(count)
            ]
        ),
        category="library",
    )
    assert db.conn is not None
    rows = db.conn.execute("SELECT id, metadata FROM spectra ORDER BY id").fetchall()
    for row_id, metadata_json in rows:
        metadata = json.loads(metadata_json)
        metadata["id"] = "legacy-duplicate"
        db.conn.execute(
            "UPDATE spectra SET original_id = ?, metadata = ? WHERE id = ?",
            ("legacy-duplicate", json.dumps(metadata), row_id),
        )
    db.conn.commit()
    db.close()


def test_open_is_non_mutating_and_legacy_identity_reads_fail_explicitly(tmp_path):
    path = tmp_path / "legacy-duplicates.db"
    _make_legacy_duplicate_store(path)

    db = SpectralDatabase(path)
    try:
        assert _ids(db) == ["legacy-duplicate", "legacy-duplicate"]
        with pytest.raises(AmbiguousSpectrumIdError, match="disambiguate_record_ids"):
            db.get_spectrum_by_id("legacy-duplicate")
        with pytest.raises(AmbiguousSpectrumIdError, match="disambiguate_record_ids"):
            list(db.get_spectra())
        with pytest.raises(AmbiguousSpectrumIdError, match="disambiguate_record_ids"):
            db.get_triage_profile("legacy-duplicate")
        with pytest.raises(AmbiguousSpectrumIdError, match="disambiguate_record_ids"):
            db.batch_get_arrays(["legacy-duplicate"])
        # Store open and failed reads never trigger repair.
        assert _ids(db) == ["legacy-duplicate", "legacy-duplicate"]
    finally:
        db.close()

    reopened = SpectralDatabase(path)
    try:
        assert _ids(reopened) == ["legacy-duplicate", "legacy-duplicate"]
        assert reopened.disambiguate_record_ids() == 1
        repaired = list(reopened.get_spectra())
        assert len(repaired) == 2
        assert len({spectrum.get("id") for spectrum in repaired}) == 2
        assert reopened.disambiguate_record_ids() == 0
    finally:
        reopened.close()


def test_unrelated_append_does_not_repair_legacy_duplicates_implicitly(tmp_path):
    """Legacy repair remains explicit even when a new unrelated record is added."""
    path = tmp_path / "legacy-append.db"
    _make_legacy_duplicate_store(path)
    db = SpectralDatabase(path)
    try:
        before = _ids(db)
        db.add_spectra(
            iter([_identity_spectrum("unrelated", 180.0, "New")]), category="library"
        )
        assert _ids(db) == before + ["unrelated"]
        with pytest.raises(AmbiguousSpectrumIdError, match="disambiguate_record_ids"):
            list(db.get_spectra())
    finally:
        db.close()


@pytest.mark.parametrize("operation", ["add", "merge", "repair"])
@pytest.mark.parametrize("caller_action", ["commit", "rollback"])
def test_write_methods_reject_caller_transaction(tmp_path, operation, caller_action):
    path = tmp_path / f"{operation}-{caller_action}.db"
    if operation == "repair":
        _make_legacy_duplicate_store(path)
    else:
        _store_with_spectra(path, [_identity_spectrum("existing", 150.0, "Existing")])
    db = SpectralDatabase(path)
    source_path = tmp_path / "merge-source.db"
    if operation == "merge":
        _store_with_spectra(
            source_path, [_identity_spectrum("incoming", 160.0, "Incoming")]
        )

    try:
        assert db.conn is not None
        db.conn.execute("UPDATE spectra SET category = 'caller-pending' WHERE id = 1")
        assert db.conn.in_transaction
        with pytest.raises(RuntimeError, match="owns its SQLite transaction"):
            if operation == "add":
                db.add_spectra(
                    iter([_identity_spectrum("incoming", 160.0, "Incoming")]),
                    category="library",
                )
            elif operation == "merge":
                db.merge_from_sqlite(source_path)
            else:
                db.disambiguate_record_ids()

        # The failed operation did not consume or roll back the caller's txn.
        assert db.conn.in_transaction
        if caller_action == "commit":
            db.conn.commit()
            expected_category = "caller-pending"
        else:
            db.conn.rollback()
            expected_category = "library"
        assert (
            db.conn.execute("SELECT category FROM spectra WHERE id = 1").fetchone()[0]
            == expected_category
        )
    finally:
        db.close()


def test_disambiguate_metadata_failure_rolls_back_and_retries(tmp_path):
    path = tmp_path / "repair-failure.db"
    _make_legacy_duplicate_store(path, count=3)
    db = SpectralDatabase(path)
    serializer = json.dumps
    calls = 0

    def fail_second_serialization(value):
        nonlocal calls
        calls += 1
        if calls == 2:
            raise RuntimeError("injected repair metadata failure")
        return serializer(value)

    try:
        with patch(
            "MassFlow.database._json_serialize_metadata",
            side_effect=fail_second_serialization,
        ):
            with pytest.raises(RuntimeError, match="injected repair metadata failure"):
                db.disambiguate_record_ids()

        assert _ids(db) == ["legacy-duplicate"] * 3
        assert db.conn is not None
        # A later commit cannot accidentally persist a partial ID rewrite.
        db.conn.execute("UPDATE spectra SET category = 'after-failure' WHERE id = 1")
        db.conn.commit()
        assert _ids(db) == ["legacy-duplicate"] * 3
    finally:
        db.close()

    reopened = SpectralDatabase(path)
    try:
        assert _ids(reopened) == ["legacy-duplicate"] * 3
        assert reopened.disambiguate_record_ids() == 2
        assert len(set(_ids(reopened))) == 3
    finally:
        reopened.close()


def test_merge_metadata_update_failure_rolls_back_all_changes(tmp_path):
    path = tmp_path / "legacy-merge-target.db"
    _make_legacy_duplicate_store(path, count=2)
    source_path = tmp_path / "incoming.db"
    _store_with_spectra(
        source_path, [_identity_spectrum("legacy-duplicate", 170.0, "Incoming")]
    )

    db = SpectralDatabase(path)
    try:
        assert db.conn is not None
        db.conn.execute(
            "CREATE TRIGGER fail_third_id BEFORE UPDATE ON spectra "
            "WHEN OLD.id = 3 BEGIN "
            "SELECT RAISE(ABORT, 'injected metadata update'); END"
        )
        db.conn.commit()
        with pytest.raises(sqlite3.IntegrityError, match="injected metadata update"):
            db.merge_from_sqlite(source_path)
        assert _ids(db) == ["legacy-duplicate", "legacy-duplicate"]
        db.conn.execute("DROP TRIGGER fail_third_id")
        db.conn.commit()
    finally:
        db.close()

    reopened = SpectralDatabase(path)
    try:
        assert _ids(reopened) == ["legacy-duplicate", "legacy-duplicate"]
    finally:
        reopened.close()


def test_append_commit_exception_rolls_back_before_reopen(tmp_path):
    class CommitFailureConnection:
        def __init__(self, connection):
            self._connection = connection

        def __getattr__(self, name):
            return getattr(self._connection, name)

        def commit(self):
            raise sqlite3.OperationalError("injected commit failure")

    path = tmp_path / "commit-failure.db"
    db = SpectralDatabase(path)
    real_connection = db.conn
    try:
        db.conn = CommitFailureConnection(real_connection)
        with pytest.raises(sqlite3.OperationalError, match="injected commit failure"):
            db.add_spectra(
                iter([_identity_spectrum("new", 160.0, "New")]), category="library"
            )
    finally:
        db.conn = real_connection
        db.close()

    reopened = SpectralDatabase(path)
    try:
        assert _ids(reopened) == []
    finally:
        reopened.close()


def test_merge_commit_exception_rolls_back_before_reopen(tmp_path):
    class CommitFailureConnection:
        def __init__(self, connection):
            self._connection = connection

        def __getattr__(self, name):
            return getattr(self._connection, name)

        def commit(self):
            raise sqlite3.OperationalError("injected merge commit failure")

    source_path = tmp_path / "commit-source.db"
    _store_with_spectra(
        source_path, [_identity_spectrum("incoming", 160.0, "Incoming")]
    )
    target_path = tmp_path / "merge-commit-failure.db"
    db = SpectralDatabase(target_path)
    real_connection = db.conn
    try:
        db.conn = CommitFailureConnection(real_connection)
        with pytest.raises(
            sqlite3.OperationalError, match="injected merge commit failure"
        ):
            db.merge_from_sqlite(source_path)
    finally:
        db.conn = real_connection
        db.close()

    reopened = SpectralDatabase(target_path)
    try:
        assert _ids(reopened) == []
    finally:
        reopened.close()


def test_original_id_provenance_fallback_distinguishes_missing_from_null(tmp_path):
    db = SpectralDatabase(tmp_path / "provenance-fallback.db")
    verified_duplicate = _identity_spectrum("verified", 151.0, "Verified")
    verified_duplicate.set("massflow_original_id", "file-record-7")
    verified_duplicate.set("massflow_source_path", "/data/source.mgf")
    verified_duplicate.set("massflow_source_sha256", "abc123")
    verified_duplicate.set("massflow_source_index", 7)

    explicit_null = _identity_spectrum("explicit-null", 153.0, "ExplicitNull")
    explicit_null.set("massflow_original_id", None)

    try:
        db.add_spectra(
            iter(
                [
                    _identity_spectrum("verified", 150.0, "VerifiedFirst"),
                    verified_duplicate,
                    _identity_spectrum("explicit-null", 152.0, "NullFirst"),
                    explicit_null,
                    _identity_spectrum("absent", 154.0, "AbsentFirst"),
                    _identity_spectrum("absent", 155.0, "AbsentSecond"),
                ]
            ),
            category="library",
        )
        by_name = {
            spectrum.get("compound_name"): spectrum for spectrum in db.get_spectra()
        }
        assert by_name["Verified"].get("massflow_original_id") == "file-record-7"
        assert by_name["Verified"].get("massflow_source_path") == "/data/source.mgf"
        assert by_name["Verified"].get("massflow_source_sha256") == "abc123"
        assert by_name["Verified"].get("massflow_source_index") == 7
        null_record = by_name["ExplicitNull"]
        assert "massflow_original_id" in null_record.metadata
        assert null_record.get("massflow_original_id") is None
        absent_record = by_name["AbsentSecond"]
        assert absent_record.get("massflow_original_id") == "absent"
    finally:
        db.close()


def test_original_id_index_is_additive_and_used_by_lookups(tmp_path):
    path = tmp_path / "indexed.db"
    db = SpectralDatabase(path)
    try:
        assert db.conn is not None
        indexes = {
            row["name"]
            for row in db.conn.execute("PRAGMA index_list(spectra)").fetchall()
        }
        assert "spectra_original_id_idx" in indexes
        plan = " ".join(
            str(row["detail"])
            for row in db.conn.execute(
                "EXPLAIN QUERY PLAN SELECT 1 FROM spectra "
                "WHERE original_id = ? LIMIT 1",
                ("probe",),
            ).fetchall()
        )
        assert "spectra_original_id_idx" in plan
    finally:
        db.close()


def test_open_adds_original_id_index_to_existing_schema(tmp_path):
    """Existing stores receive the non-unique lookup index without row changes."""
    path = tmp_path / "existing-unindexed.db"
    _store_with_spectra(
        path,
        [
            _identity_spectrum("keep-a", 150.0, "A"),
            _identity_spectrum("keep-b", 160.0, "B"),
        ],
    )
    connection = sqlite3.connect(path)
    connection.execute("DROP INDEX spectra_original_id_idx")
    connection.commit()
    connection.close()

    db = SpectralDatabase(path)
    try:
        assert _ids(db) == ["keep-a", "keep-b"]
        assert db.conn is not None
        index_names = {
            row["name"] for row in db.conn.execute("PRAGMA index_list(spectra)")
        }
        assert "spectra_original_id_idx" in index_names
    finally:
        db.close()


def test_merge_accepts_source_path_with_apostrophe(tmp_path):
    source = tmp_path / "operator's library.db"
    _store_with_spectra(source, [_identity_spectrum("shared", 150.0, "Source")])
    db = SpectralDatabase(tmp_path / "merged.db")
    try:
        assert db.merge_from_sqlite(source) == 1
        assert _ids(db) == ["shared"]
    finally:
        db.close()


def test_merge_serializes_duplicate_check_with_concurrent_append(tmp_path):
    source = tmp_path / "source.db"
    _store_with_spectra(source, [_identity_spectrum("shared", 150.0, "Source")])
    target = tmp_path / "target.db"
    db = SpectralDatabase(target)
    concurrent = SpectralDatabase(target)
    assert db.conn is not None and concurrent.conn is not None
    concurrent.conn.execute("PRAGMA busy_timeout = 0")
    attempted = False
    append_blocked = False

    def append_before_copy(statement: str) -> None:
        nonlocal attempted, append_blocked
        if not statement.startswith("INSERT INTO spectra ("):
            return
        attempted = True
        try:
            concurrent.add_spectra(
                iter([_identity_spectrum("shared", 160.0, "Concurrent")])
            )
        except sqlite3.OperationalError as error:
            append_blocked = error.sqlite_errorcode == sqlite3.SQLITE_BUSY

    try:
        db.conn.set_trace_callback(append_before_copy)
        assert db.merge_from_sqlite(source) == 1
        assert attempted
        if append_blocked:
            # A blocked writer can retry safely after the merge commits.
            concurrent.add_spectra(
                iter([_identity_spectrum("shared", 160.0, "Concurrent")])
            )
        assert len(set(_ids(db))) == 2
    finally:
        db.conn.set_trace_callback(None)
        concurrent.close()
        db.close()
