"""Raw precursor input-policy provenance and source identity regressions.

These are deterministic synthetic software fixtures, not identification-accuracy
or FDR calibration evidence. The existing finite guard must not be removed.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest
import yaml
from matchms import Spectrum

from MassFlow import library as library_module
from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.diagnostics import (
    DiagnosticReason,
    DiagnosticStage,
    RejectionEvent,
    raw_rejection_category,
)
from MassFlow.io import RawRejectionLedger, _validate_spectra_iterator
from MassFlow.workflow import run_annotation_pipeline

pytestmark = pytest.mark.core


def _spectrum(identifier: str, precursor_mz: object) -> Spectrum:
    return Spectrum(
        mz=np.array([100.0, 150.0, 200.0], dtype=np.float64),
        intensities=np.array([1.0, 2.0, 1.0], dtype=np.float64),
        metadata={"id": identifier, "precursor_mz": precursor_mz},
        metadata_harmonization=False,
    )


@pytest.mark.parametrize(
    ("value", "category"),
    [
        pytest.param(None, "precursor_missing", id="missing"),
        pytest.param(float("nan"), "precursor_nan", id="nan"),
        pytest.param(float("inf"), "precursor_positive_infinity", id="positive-inf"),
        pytest.param(float("-inf"), "precursor_negative_infinity", id="negative-inf"),
        pytest.param(0.0, "precursor_non_positive", id="zero"),
        pytest.param(-1.0, "precursor_non_positive", id="negative"),
        pytest.param("not-a-mass", "precursor_non_numeric", id="non-numeric"),
    ],
)
def test_invalid_precursors_have_distinct_raw_categories_and_source_ordinal(
    value: object, category: str
) -> None:
    source = Path("hypothetical.mgf")
    events: list[RejectionEvent] = []
    reasons: list[str] = []
    accepted = list(
        _validate_spectra_iterator(
            [_spectrum("accepted", 195.0), _spectrum("bad", value)],
            source,
            rejection_reporter=reasons.append,
            diagnostic_reporter=events.append,
        )
    )
    assert len(accepted) == 1
    assert len(events) == 1
    assert len(reasons) == 1
    event = events[0]
    assert event.stage is DiagnosticStage.INPUT_VALIDATION
    assert event.reason.value == category
    assert event.source_path == str(source)
    assert event.source_ordinal == 1
    assert event.spectrum_id == "bad"
    assert event.detail == reasons[0]


def test_finite_positive_precursor_is_retained() -> None:
    events: list[RejectionEvent] = []
    accepted = list(
        _validate_spectra_iterator(
            [_spectrum("positive", 195.088)],
            Path("positive.mgf"),
            diagnostic_reporter=events.append,
        )
    )
    assert len(accepted) == 1
    assert events == []


def test_rejection_ledger_retains_every_source_ordinal(tmp_path: Path) -> None:
    path = tmp_path / "raw-rejections.jsonl"
    specs = [_spectrum("good", 195.0)] + [
        _spectrum(f"invalid-{i}", float("nan")) for i in range(25)
    ]
    with RawRejectionLedger(path) as ledger:
        accepted = list(
            _validate_spectra_iterator(
                specs, Path("source.msp"), diagnostic_reporter=ledger.record
            )
        )
    assert len(accepted) == 1
    assert ledger.count == 25
    events = [json.loads(line) for line in path.read_text().splitlines()]
    assert [item["source_ordinal"] for item in events] == list(range(1, 26))
    assert [item["spectrum_id"] for item in events] == [
        f"invalid-{i}" for i in range(25)
    ]
    assert all(item["reason"] == "precursor_nan" for item in events)
    assert all(item["source_path"] == "source.msp" for item in events)


def test_reference_reason_grouping_avoids_source_value_cardinality() -> None:
    for value in ("bad-1", "bad-2", "bad-3"):
        assert (
            raw_rejection_category(
                RejectionEvent(
                    stage=DiagnosticStage.INPUT_VALIDATION,
                    reason=DiagnosticReason.PRECURSOR_NON_NUMERIC,
                    detail=f"Non-numeric precursor_mz: {value}",
                )
            )
            == "precursor_non_numeric"
        )
    assert (
        raw_rejection_category(
            RejectionEvent(
                stage=DiagnosticStage.INPUT_VALIDATION,
                reason=DiagnosticReason.INPUT_INVALID,
                detail="Duplicate fragment m/z values",
            )
        )
        == "Duplicate fragment m/z values"
    )


def _write_mgf(path: Path, precursor_values: list[tuple[str, str | None]]) -> None:
    lines: list[str] = []
    for name, precursor in precursor_values:
        lines.extend(["BEGIN IONS", f"TITLE={name}"])
        if precursor is not None:
            lines.append(f"PEPMASS={precursor}")
        lines.extend(["CHARGE=1+", "100.0 1.0", "150.0 2.0", "200.0 1.0", "END IONS"])
    path.write_text("\n".join(lines) + "\n")


def _config(tmp_path: Path, query: Path, library: Path) -> MassFlowConfig:
    return MassFlowConfig(
        project=ProjectConfig(output_directory=tmp_path / "results"),
        input=InputConfig(input_path=query, library_path=library, format="mgf"),
        processing=ProcessingConfig(min_peaks=1),
        similarity=SimilarityConfig(
            algorithm="cosine", min_matched_peaks=1, min_score=0.0, fdr_threshold=1.0
        ),
    )


def _read_report_and_ledger(report_path: Path) -> tuple[dict, list[dict]]:
    report = yaml.safe_load(report_path.read_text())
    provenance = report["raw_input_rejections"]
    ledger = Path(provenance["ledger_path"])
    assert ledger.is_file()
    assert (
        provenance["source_sha256"]
        == hashlib.sha256(Path(provenance["source_path"]).read_bytes()).hexdigest()
    )
    assert (
        provenance["ledger_sha256"] == hashlib.sha256(ledger.read_bytes()).hexdigest()
    )
    rows = [json.loads(line) for line in ledger.read_text().splitlines()]
    assert len(rows) == provenance["total"]
    return report, rows


def test_mixed_query_exports_rejection_reasons_and_record_ledger(
    tmp_path: Path,
) -> None:
    query = tmp_path / "mixed.mgf"
    library = tmp_path / "reference.mgf"
    _write_mgf(
        query,
        [("good", "195.088"), ("missing", None), ("zero", "0")],
    )
    _write_mgf(library, [("reference", "195.088")])
    result = run_annotation_pipeline(_config(tmp_path, query, library))[0]
    assert result.status in {"success", "degraded"}
    assert result.spectra_loaded == 1
    assert result.spectra_rejected == 2
    report, ledger = _read_report_and_ledger(
        tmp_path / "results" / "mixed_results.report.yaml"
    )
    assert report["raw_input_rejections"]["input_scan_complete"] is True
    assert report["raw_input_rejections"]["reason_counts"] == {
        "precursor_missing": 1,
        "precursor_non_positive": 1,
    }
    assert report["spectra_rejected"] == 2
    assert [row["source_ordinal"] for row in ledger] == [1, 2]
    assert (tmp_path / "results" / "mixed_results.csv").exists()


def test_all_invalid_query_exports_failure_and_ledger_without_csv(
    tmp_path: Path,
) -> None:
    query = tmp_path / "invalid.mgf"
    library = tmp_path / "reference.mgf"
    _write_mgf(query, [("missing", None), ("zero", "0")])
    _write_mgf(library, [("reference", "195.088")])
    result = run_annotation_pipeline(_config(tmp_path, query, library))[0]
    assert result.status == "failed"
    assert result.spectra_rejected == 2
    report, ledger = _read_report_and_ledger(
        tmp_path / "results" / "invalid_failed.report.yaml"
    )
    assert report["raw_input_rejections"]["input_scan_complete"] is True
    assert report["raw_input_rejections"]["reason_counts"] == {
        "precursor_missing": 1,
        "precursor_non_positive": 1,
    }
    assert len(ledger) == 2
    assert report["results_csv"] is None
    assert not (tmp_path / "results" / "invalid_results.csv").exists()


def test_reference_rejection_counts_survive_query_report_export(
    tmp_path: Path,
) -> None:
    query = tmp_path / "query.mgf"
    library = tmp_path / "reference.mgf"
    _write_mgf(query, [("query", "195.088")])
    _write_mgf(library, [("accepted-reference", "195.088")])
    # Append an actual open-format record with repeated fragment rows.
    with library.open("a") as handle:
        handle.write(
            "BEGIN IONS\n"
            "TITLE=duplicate-reference\n"
            "PEPMASS=195.088\n"
            "CHARGE=1+\n"
            "100.0 1.0\n"
            "100.0 1.0\n"
            "150.0 2.0\n"
            "200.0 1.0\n"
            "END IONS\n"
        )
    result = run_annotation_pipeline(_config(tmp_path, query, library))[0]
    assert result.status in {"success", "degraded"}
    report = yaml.safe_load(
        (tmp_path / "results" / "query_results.report.yaml").read_text()
    )
    assert report["library"]["build"]["raw_ingestion_rejections"] == {
        "Duplicate fragment m/z values": 1
    }
    assert report["spectra_rejected"] == 0
    assert "raw_input_rejections" not in report


def test_revision_six_managed_cache_refreshes_reference_rejection_categories(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A cache built by #136 must not preserve arbitrary values as category keys."""
    query = tmp_path / "query.mgf"
    reference = tmp_path / "reference.mgf"
    _write_mgf(query, [("query", "195.088")])
    _write_mgf(reference, [("reference", "195.088"), ("bad-1", "-1"), ("bad-2", "-2")])
    config = _config(tmp_path, query, reference)
    output_directory = config.output_directory
    output_directory.mkdir()
    # Recreate #136's fingerprint and its free-text count keys. The real raw
    # reader, cache builder and SQLite storage still write the legacy fixture.
    with monkeypatch.context() as legacy:
        legacy.setattr(library_module, "PROCESSING_SEMANTICS_REVISION", 6)
        legacy.setattr(
            library_module, "raw_rejection_category", lambda event: event.detail
        )
        _, count = library_module.prepare_library(config, output_directory)
    assert count == 1

    result = run_annotation_pipeline(config)[0]
    assert result.status in {"success", "degraded"}
    report = yaml.safe_load(
        (output_directory / "query_results.report.yaml").read_text()
    )
    assert report["library"]["store"]["spectrum_count"] == 1
    assert report["library"]["build"]["raw_ingestion_rejections"] == {
        "precursor_non_positive": 2
    }


def test_interrupted_scan_reports_rejections_observed_before_parser_error(
    tmp_path: Path,
) -> None:
    """A parser error after a rejection preserves the count and partial ledger."""
    query = tmp_path / "interrupted.mgf"
    reference = tmp_path / "reference.mgf"
    _write_mgf(
        query, [("valid", "195.088"), ("missing", None), ("parser-error", "broken")]
    )
    _write_mgf(reference, [("reference", "195.088")])
    config = _config(tmp_path, query, reference)

    result = run_annotation_pipeline(config)[0]
    assert result.status == "failed"
    report, ledger = _read_report_and_ledger(
        config.output_directory / "interrupted_failed.report.yaml"
    )
    assert report["raw_input_rejections"]["input_scan_complete"] is False
    assert report["raw_input_rejections"]["reason_counts"] == {"precursor_missing": 1}
    assert [row["source_ordinal"] for row in ledger] == [1]
    assert report["spectra_loaded"] == 1
    assert report["spectra_rejected"] == len(ledger) == 1
    assert report["results_csv"] is None
    assert not (config.output_directory / "interrupted_results.csv").exists()


def test_same_stem_queries_preserve_both_report_ledgers(tmp_path: Path) -> None:
    """A later annotation must not overwrite the ledger an earlier YAML links to."""
    reference = tmp_path / "reference.mgf"
    _write_mgf(reference, [("reference", "195.088")])
    for folder, invalid in (("first", None), ("second", "0")):
        query = tmp_path / folder / "query.mgf"
        query.parent.mkdir()
        _write_mgf(query, [("valid", "195.088"), ("invalid", invalid)])
        result = run_annotation_pipeline(_config(tmp_path, query, reference))[0]
        assert result.status in {"success", "degraded"}

    output_directory = tmp_path / "results"
    first, _ = _read_report_and_ledger(output_directory / "query_results.report.yaml")
    second, _ = _read_report_and_ledger(
        output_directory / "query_1_results.report.yaml"
    )
    first_raw = first["raw_input_rejections"]
    second_raw = second["raw_input_rejections"]
    assert first_raw["ledger_path"] != second_raw["ledger_path"]
    assert first_raw["reason_counts"] == {"precursor_missing": 1}
    assert second_raw["reason_counts"] == {"precursor_non_positive": 1}
