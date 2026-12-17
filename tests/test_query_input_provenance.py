"""Query-input fidelity: mzML identity/polarity and stable query labels.

Regression tests for two defects found during 0.1.0a1 release verification:

1. ``matchms.importing.load_from_mzml`` discards the mandatory mzML spectrum
   ``id`` (native ID) and the ``positive scan``/``negative scan`` polarity term.
   A negative-mode mzML query without a signed charge state therefore reached
   the polarity gate with unknown polarity and could be matched to a
   positive-mode ``[M+H]+`` reference -- a physically impossible pairing.
2. Fallback query labels (``<stem>_query_<n>``) were numbered *after*
   validation and processing drops, so one rejected spectrum relabelled every
   later query with the ordinal of a different source spectrum.

The mzML documents below are real, minimal PSI-MS mzML records (64-bit,
uncompressed binary arrays) parsed by the production loader; nothing is mocked.
"""

from __future__ import annotations

import base64
import csv
import struct
from pathlib import Path
from typing import Optional

import numpy as np
import pytest
from matchms import Spectrum
from matchms.exporting import save_as_mgf, save_as_msp
from pyteomics.mass import calculate_mass

from MassFlow import io, processing
from MassFlow.cheminformatics import compute_adduct_offset
from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.similarity import SimilarityEngine
from MassFlow.workflow import run_annotation_pipeline

pytestmark = [pytest.mark.core, pytest.mark.scientific]

# Caffeine (C8H10N4O2) [M+H]+ from pyteomics, plus its common fragment ions.
_PROTON_OFFSET = compute_adduct_offset("[M+H]+")
assert _PROTON_OFFSET is not None
CAFFEINE_MH_MZ = calculate_mass(formula="C8H10N4O2") + _PROTON_OFFSET
CAFFEINE_FRAGMENTS = [
    (42.0344, 150.0),
    (83.0608, 420.0),
    (110.0717, 850.0),
    (138.0662, 999.0),
]


_POLARITY_TERMS: dict[Optional[str], str] = {
    None: "",
    "positive": '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>',
    "negative": '<cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>',
    "both": '<cvParam cvRef="MS" accession="MS:1000130" name="positive scan" value=""/>'
    '<cvParam cvRef="MS" accession="MS:1000129" name="negative scan" value=""/>',
}


def _binary_array(values: list[float], accession: str, name: str) -> str:
    """Encode one little-endian 64-bit uncompressed mzML binary array."""
    encoded = base64.b64encode(struct.pack(f"<{len(values)}d", *values)).decode()
    return (
        f'<binaryDataArray encodedLength="{len(encoded)}">'
        '<cvParam cvRef="MS" accession="MS:1000523" name="64-bit float" value=""/>'
        '<cvParam cvRef="MS" accession="MS:1000576" name="no compression" value=""/>'
        f'<cvParam cvRef="MS" accession="{accession}" name="{name}" value=""/>'
        f"<binary>{encoded}</binary></binaryDataArray>"
    )


def _mzml_spectrum(
    index: int,
    native_id: str,
    *,
    polarity: Optional[str],
    charge: Optional[int],
    ms_level: int = 2,
    peaks: Optional[list[tuple[float, float]]] = None,
    precursor_mz: float = CAFFEINE_MH_MZ,
    scan_polarity: Optional[str] = None,
) -> str:
    """Render one mzML spectrum element with the requested polarity/charge terms.

    ``polarity`` is written at spectrum level, as the mzML 1.1 mapping requires.
    ``scan_polarity`` is written on the nested ``scan`` element, as pre-1.0 and
    mapping-violating writers do.
    """
    peak_list = CAFFEINE_FRAGMENTS if peaks is None else peaks
    mz_values = [mz for mz, _ in peak_list]
    intensity_values = [intensity for _, intensity in peak_list]
    polarity_term = _POLARITY_TERMS[polarity]
    charge_term = (
        ""
        if charge is None
        else f'<cvParam cvRef="MS" accession="MS:1000041" name="charge state" value="{charge}"/>'
    )
    precursor = (
        ""
        if ms_level == 1
        else (
            '<precursorList count="1"><precursor><selectedIonList count="1"><selectedIon>'
            f'<cvParam cvRef="MS" accession="MS:1000744" name="selected ion m/z" value="{precursor_mz!r}"/>'
            f"{charge_term}</selectedIon></selectedIonList></precursor></precursorList>"
        )
    )
    return (
        f'<spectrum index="{index}" id="{native_id}" defaultArrayLength="{len(mz_values)}">'
        f'<cvParam cvRef="MS" accession="MS:1000511" name="ms level" value="{ms_level}"/>'
        f"{polarity_term}"
        '<scanList count="1"><scan>'
        f"{_POLARITY_TERMS[scan_polarity]}"
        f'<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{1.0 + index}" '
        'unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>'
        "</scan></scanList>"
        f"{precursor}"
        '<binaryDataArrayList count="2">'
        f"{_binary_array(mz_values, 'MS:1000514', 'm/z array')}"
        f"{_binary_array(intensity_values, 'MS:1000515', 'intensity array')}"
        "</binaryDataArrayList></spectrum>"
    )


def _write_mzml(path: Path, spectra: list[str]) -> None:
    """Write a minimal mzML run containing the rendered spectra."""
    path.write_text(
        '<?xml version="1.0" encoding="utf-8"?>'
        '<mzML xmlns="http://psi.hupo.org/ms/mzml" version="1.1.0"><run id="run">'
        f'<spectrumList count="{len(spectra)}">{"".join(spectra)}</spectrumList>'
        "</run></mzML>"
    )


def _positive_caffeine_reference() -> Spectrum:
    """A positive-mode caffeine [M+H]+ library record."""
    return Spectrum(
        mz=np.array([mz for mz, _ in CAFFEINE_FRAGMENTS], dtype=np.float64),
        intensities=np.array([i for _, i in CAFFEINE_FRAGMENTS], dtype=np.float64),
        metadata={
            "id": "REF_CAFFEINE_POS",
            "compound_name": "caffeine",
            "formula": "C8H10N4O2",
            "precursor_mz": CAFFEINE_MH_MZ,
            "adduct": "[M+H]+",
            "charge": 1,
            "ionmode": "positive",
        },
    )


def test_mzml_loader_preserves_native_id_and_scan_polarity(tmp_path: Path) -> None:
    """Native IDs and scan polarity survive import; MS1 spectra are not queries."""
    path = tmp_path / "run.mzML"
    _write_mzml(
        path,
        [
            _mzml_spectrum(0, "scan=1", polarity="positive", charge=None, ms_level=1),
            _mzml_spectrum(1, "scan=2", polarity="positive", charge=1),
            _mzml_spectrum(2, "scan=3", polarity="negative", charge=None),
            _mzml_spectrum(3, "scan=4", polarity=None, charge=None),
            # Unsorted peaks: the importer keeps matchms' m/z sort contract.
            _mzml_spectrum(
                4,
                "scan=5",
                polarity="positive",
                charge=1,
                peaks=list(reversed(CAFFEINE_FRAGMENTS)),
            ),
        ],
    )

    spectra = list(io.load_spectra(path))

    assert [s.get("id") for s in spectra] == ["scan=2", "scan=3", "scan=4", "scan=5"]
    assert [s.get("ionmode") for s in spectra] == [
        "positive",
        "negative",
        None,
        "positive",
    ]
    # The reader keeps the declared charge state exactly as written; metadata
    # cleaning (matchms correct_charge) re-signs it later, during processing.
    assert [s.get("charge") for s in spectra] == [1, None, None, 1]
    for spectrum in spectra:
        assert spectrum.peaks.mz.dtype == np.float64
        assert spectrum.peaks.intensities.dtype == np.float64
        assert np.all(np.diff(spectrum.peaks.mz) > 0)
        assert spectrum.get("precursor_mz") == pytest.approx(CAFFEINE_MH_MZ, abs=0)
    np.testing.assert_array_equal(spectra[3].peaks.mz, spectra[0].peaks.mz)


@pytest.mark.parametrize(
    "polarity,charge,expected_hits",
    [
        ("positive", 1, 1),  # positive control
        ("negative", None, 0),  # no charge state: polarity only from the scan term
        ("negative", 1, 0),  # unsigned charge state must not override scan polarity
        (None, None, 1),  # genuinely unknown polarity keeps the open gate
    ],
)
def test_mzml_scan_polarity_blocks_cross_polarity_candidates(
    tmp_path: Path, polarity: Optional[str], charge: Optional[int], expected_hits: int
) -> None:
    """A negative-scan query cannot be matched to a positive [M+H]+ reference.

    The query peaks are identical to the reference, so only the polarity gate
    can prevent the (physically impossible) cosine = 1.0 candidate.
    """
    path = tmp_path / "query.mzML"
    _write_mzml(path, [_mzml_spectrum(0, "scan=7", polarity=polarity, charge=charge)])
    processing_config = ProcessingConfig(min_peaks=1, noise_threshold=0.0)
    queries = list(processing.process_spectra(io.load_spectra(path), processing_config))
    references = list(
        processing.process_spectra([_positive_caffeine_reference()], processing_config)
    )
    assert len(queries) == 1 and len(references) == 1

    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm="cosine",
            ms1_tolerance=0.02,
            ms2_tolerance=0.02,
            min_score=0.7,
            min_matched_peaks=3,
        )
    )
    results = engine.search(
        query_spectra=queries,
        reference_spectra=references,
        min_score=0.7,
        include_decoys=False,
    )

    assert len(results) == expected_hits
    if expected_hits:
        assert results[0]["query_id"] == "scan=7"
        assert float(results[0]["score"]) == pytest.approx(1.0, abs=1e-9)


def _caffeine_query(name: str, peaks: list[tuple[float, float]]) -> Spectrum:
    """An unlabelled MGF query (no ``id``), so the workflow assigns its label."""
    return Spectrum(
        mz=np.array([mz for mz, _ in peaks], dtype=np.float64),
        intensities=np.array([i for _, i in peaks], dtype=np.float64),
        metadata={"title": name, "precursor_mz": CAFFEINE_MH_MZ, "charge": 1},
    )


def test_rejected_query_does_not_relabel_later_queries(tmp_path: Path) -> None:
    """Fallback labels use the source ordinal, not the post-rejection position."""
    duplicated = sorted(CAFFEINE_FRAGMENTS + [CAFFEINE_FRAGMENTS[1]])
    query_path = tmp_path / "queries.mgf"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    # Source ordinal 0 carries an exact duplicate fragment row and is
    # quarantined at ingestion; ordinal 1 is a valid caffeine query.
    save_as_mgf(
        [
            _caffeine_query("rejected_duplicate_rows", duplicated),
            _caffeine_query("valid_caffeine", CAFFEINE_FRAGMENTS),
        ],
        str(query_path),
    )
    save_as_msp([_positive_caffeine_reference()], str(library_path))

    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="mgf"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(min_peaks=1, noise_threshold=0.0),
    )
    run_annotation_pipeline(config)

    with open(output_dir / "queries_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    hits = [row for row in rows if row.get("reference_name")]
    assert len(hits) == 1
    assert hits[0]["query_id"] == "queries_query_1"
    assert hits[0]["reference_name"] == "caffeine"


def test_mzml_native_ids_do_not_collide_as_library_record_ids(tmp_path: Path) -> None:
    """Native IDs are unique only within one run; library records stay globally unique.

    Two acquisitions both contain ``controllerType=0 controllerNumber=1 scan=1``.
    Building each into a store and merging them must not create duplicate record
    IDs (which made ``annotate`` fail). The native ID is kept as the record's
    original ID for traceability.
    """
    from typer.testing import CliRunner

    from MassFlow import cli
    from MassFlow.database import SpectralDatabase

    native_id = "controllerType=0 controllerNumber=1 scan=1"
    other_peaks = [(55.0, 300.0), (77.0, 999.0), (91.0, 500.0), (105.0, 200.0)]
    library_a, library_b = tmp_path / "libA.mzML", tmp_path / "libB.mzML"
    _write_mzml(
        library_a, [_mzml_spectrum(0, native_id, polarity="positive", charge=1)]
    )
    _write_mzml(
        library_b,
        [
            _mzml_spectrum(
                0, native_id, polarity="positive", charge=1, peaks=other_peaks
            )
        ],
    )
    query_path = tmp_path / "query.mzML"
    _write_mzml(
        query_path, [_mzml_spectrum(0, "scan=9", polarity="positive", charge=1)]
    )
    merged = tmp_path / "merged.db"
    config_path = tmp_path / "config.yaml"
    config_path.write_text(
        "project:\n"
        f"  output_directory: {tmp_path / 'results'}\n"
        "input:\n"
        f"  input_path: {query_path}\n"
        f"  library_path: {merged}\n"
        "  format: mzml\n"
        "processing:\n  min_peaks: 1\n"
        "similarity:\n  min_score: 0.5\n  min_matched_peaks: 2\n  fdr_threshold: 1.0\n"
    )
    runner = CliRunner()
    for source in (library_a, library_b):
        result = runner.invoke(
            cli.app,
            [
                "db",
                "build",
                "--input",
                str(source),
                "--output",
                str(source.with_suffix(".db")),
                "--config",
                str(config_path),
                "--category",
                "library",
            ],
        )
        assert result.exit_code == 0, result.output
    result = runner.invoke(
        cli.app,
        [
            "db",
            "merge",
            "--inputs",
            str(library_a.with_suffix(".db")),
            "--inputs",
            str(library_b.with_suffix(".db")),
            "--output",
            str(merged),
        ],
    )
    assert result.exit_code == 0, result.output

    database = SpectralDatabase(merged)
    try:
        records = list(database.get_spectra())
    finally:
        database.close()
    record_ids = [str(record.get("id")) for record in records]
    assert len(record_ids) == len(set(record_ids)) == 2
    assert all(rid.startswith("massflow:sha256:") for rid in record_ids)
    assert {record.get("massflow_original_id") for record in records} == {native_id}

    run_annotation_pipeline(MassFlowConfig.from_yaml(config_path))
    with open(tmp_path / "results" / "query_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    hits = [row for row in rows if row.get("reference_name")]
    assert len(hits) == 1
    assert hits[0]["query_id"] == "scan=9"
    assert float(hits[0]["score"]) == pytest.approx(1.0, abs=1e-9)


def test_fallback_label_colliding_with_a_real_id_is_deduplicated(
    tmp_path: Path,
) -> None:
    """A real ID equal to a fallback label must not merge two queries' rows."""
    query_path = tmp_path / "queries.mgf"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    labelled = _caffeine_query("labelled", CAFFEINE_FRAGMENTS)
    labelled.set("id", "queries_query_1")  # equals ordinal 1's fallback label
    save_as_mgf(
        [labelled, _caffeine_query("unlabelled", CAFFEINE_FRAGMENTS)], str(query_path)
    )
    save_as_msp([_positive_caffeine_reference()], str(library_path))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="mgf"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(min_peaks=1, noise_threshold=0.0),
    )
    run_annotation_pipeline(config)
    with open(output_dir / "queries_results.csv", newline="") as handle:
        query_ids = sorted({row["query_id"] for row in csv.DictReader(handle)})
    assert query_ids == ["queries_query_1", "queries_query_1_1"]


@pytest.mark.parametrize(
    "spectrum_polarity,scan_polarity,charge,expected_ionmode,expected_conflict",
    [
        # mzML 1.1 mapping: spectrum-level polarity (also via param groups).
        ("negative", None, 1, "negative", False),
        # Pre-1.0 / mapping-violating writers: polarity on the nested scan.
        (None, "negative", 1, "negative", False),
        (None, "positive", None, "positive", False),
        # Agreeing declarations at both levels are not a conflict.
        ("negative", "negative", None, "negative", False),
        # Contradictions are never resolved by picking the first declaration.
        ("positive", "negative", None, None, True),
        ("both", None, None, None, True),
        # A negative signed charge contradicts a positive scan.
        ("positive", None, -1, None, True),
        # An unsigned charge state 1 in negative mode is the converter norm.
        ("negative", None, 1, "negative", False),
    ],
)
def test_mzml_polarity_extraction_levels_and_conflicts(
    tmp_path: Path,
    spectrum_polarity: Optional[str],
    scan_polarity: Optional[str],
    charge: Optional[int],
    expected_ionmode: Optional[str],
    expected_conflict: bool,
) -> None:
    """Spectrum- and scan-level polarity are read; contradictions are quarantined."""
    path = tmp_path / "query.mzML"
    _write_mzml(
        path,
        [
            _mzml_spectrum(
                0,
                "scan=1",
                polarity=spectrum_polarity,
                scan_polarity=scan_polarity,
                charge=charge,
            )
        ],
    )
    reasons: list[str] = []
    loaded = list(io.load_spectra(path, rejection_reporter=reasons.append))
    if expected_conflict:
        assert loaded == []
        assert len(reasons) == 1 and reasons[0].startswith(
            "Conflicting polarity metadata"
        )
    else:
        assert reasons == []
        assert [s.get("ionmode") for s in loaded] == [expected_ionmode]


@pytest.mark.parametrize("placement", ["spectrum", "scan"])
def test_annotate_rejects_cross_polarity_pairs_end_to_end(
    tmp_path: Path, placement: str
) -> None:
    """A negative-mode mzML query never matches a positive [M+H]+ reference.

    The query carries identical fragments and the unsigned ``charge state=1``
    converters write in negative mode, so only polarity can reject the pair.
    A positive-mode control query from the same file must still match.
    """
    query_path = tmp_path / "queries.mzML"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    negative: dict[str, Optional[str]] = (
        {"polarity": "negative"}
        if placement == "spectrum"
        else {
            "polarity": None,
            "scan_polarity": "negative",
        }
    )
    _write_mzml(
        query_path,
        [
            _mzml_spectrum(0, "scan=1", charge=1, **negative),  # type: ignore[arg-type]
            _mzml_spectrum(1, "scan=2", polarity="positive", charge=1),
        ],
    )
    save_as_msp([_positive_caffeine_reference()], str(library_path))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="mzml"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(min_peaks=1, noise_threshold=0.0),
    )
    run_annotation_pipeline(config)
    with open(output_dir / "queries_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    hits = {row["query_id"]: row for row in rows if row.get("reference_name")}
    assert set(hits) == {"scan=2"}
    assert float(hits["scan=2"]["score"]) == pytest.approx(1.0, abs=1e-9)


def test_exported_source_identity_is_independent_of_display_labels(
    tmp_path: Path,
) -> None:
    """Deduplicated labels never stand in for source identity.

    Source records with IDs ``dup``, ``dup`` and ``dup_1`` receive the distinct
    display labels ``dup``, ``dup_1`` and ``dup_1_1``. The label ``dup_1``
    belongs to the *second* ``dup`` record, so each row must also carry the
    record's own source ID and position.
    """
    query_path = tmp_path / "queries.mgf"
    library_path = tmp_path / "library.msp"
    output_dir = tmp_path / "results"
    records = []
    for source_id in ("dup", "dup", "dup_1"):
        record = _caffeine_query(source_id, CAFFEINE_FRAGMENTS)
        record.set("id", source_id)
        records.append(record)
    unlabelled = _caffeine_query("no_id", CAFFEINE_FRAGMENTS)
    save_as_mgf(records + [unlabelled], str(query_path))
    save_as_msp([_positive_caffeine_reference()], str(library_path))
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=output_dir),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="mgf"
        ),
        similarity=SimilarityConfig(
            min_score=0.7, min_matched_peaks=3, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(min_peaks=1, noise_threshold=0.0),
    )
    run_annotation_pipeline(config)
    with open(output_dir / "queries_results.csv", newline="") as handle:
        rows = list(csv.DictReader(handle))
    identity = sorted(
        (row["query_source_index"], row["query_source_id"], row["query_id"])
        for row in rows
    )
    assert identity == [
        ("0", "dup", "dup"),
        ("1", "dup", "dup_1"),
        ("2", "dup_1", "dup_1_1"),
        ("3", "", "queries_query_3"),
    ]
