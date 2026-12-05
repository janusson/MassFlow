"""Rejected query spectra are counted per category in the report sidecar.

Reconciliation of independent review finding B-02 with issue #132: raw
precursor values that are missing, NaN, infinite, non-positive or non-numeric
are quarantined with distinct reasons, never scored. Before this change only
the total ``spectra_rejected`` reached the always-written report; the reason
categories lived only in the quarantine log (or the opt-in diagnostics file).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import yaml
from matchms import Spectrum
from matchms.exporting import save_as_msp

from MassFlow.config import (
    InputConfig,
    MassFlowConfig,
    ProcessingConfig,
    ProjectConfig,
    SimilarityConfig,
)
from MassFlow.workflow import run_annotation_pipeline

pytestmark = [pytest.mark.core]

FRAGMENTS = "42.0344 150\n83.0608 420\n110.0717 850\n138.0662 999\n"


def _mgf(entries: list[tuple[str, str | None]]) -> str:
    blocks = []
    for title, pepmass in entries:
        pepmass_line = f"PEPMASS={pepmass}\n" if pepmass is not None else ""
        blocks.append(
            f"BEGIN IONS\nTITLE={title}\n{pepmass_line}CHARGE=1+\n{FRAGMENTS}END IONS\n"
        )
    return "".join(blocks)


def _run(tmp_path: Path, entries: list[tuple[str, str | None]]) -> dict:
    query_path = tmp_path / "queries.mgf"
    library_path = tmp_path / "library.msp"
    query_path.write_text(_mgf(entries))
    save_as_msp(
        [
            Spectrum(
                mz=np.array([42.0344, 83.0608, 110.0717, 138.0662], dtype=np.float64),
                intensities=np.array([150.0, 420.0, 850.0, 999.0], dtype=np.float64),
                metadata={
                    "id": "ref",
                    "compound_name": "caffeine",
                    "precursor_mz": 195.0877,
                    "charge": 1,
                },
            )
        ],
        str(library_path),
    )
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=tmp_path / "results"),
        input=InputConfig(
            input_path=query_path, library_path=library_path, format="mgf"
        ),
        similarity=SimilarityConfig(
            min_score=0.5, min_matched_peaks=2, fdr_threshold=1.0
        ),
        processing=ProcessingConfig(min_peaks=1),
    )
    run_annotation_pipeline(config)
    reports = sorted((tmp_path / "results").glob("queries_*.report.yaml"))
    assert len(reports) == 1
    return yaml.safe_load(reports[0].read_text())


def test_every_precursor_rejection_category_reaches_the_report(tmp_path: Path) -> None:
    report = _run(
        tmp_path,
        [
            ("valid", "195.0877"),
            ("nan", "nan"),
            ("inf", "inf"),
            ("zero", "0"),
            ("negative", "-5"),
            ("missing", None),
        ],
    )
    assert report["spectra_loaded"] == 1
    assert report["spectra_rejected"] == 5
    counts = report["rejection_counts"]
    assert counts.get("Non-finite precursor_mz") == 2
    assert counts.get("Non-positive precursor_mz") == 2
    assert counts.get("Missing precursor_mz") == 1
    assert sum(counts.values()) == report["spectra_rejected"]


def test_non_numeric_pepmass_fails_the_file_explicitly(tmp_path: Path) -> None:
    """The MGF parser rejects a non-numeric PEPMASS for the whole file, loudly."""
    report = _run(tmp_path, [("valid", "195.0877"), ("text", "abc")])
    assert report["status"] == "failed"
    assert any("abc" in error for error in report["fatal_errors"])


def test_failed_file_report_keeps_rejection_categories(tmp_path: Path) -> None:
    report = _run(tmp_path, [("nan", "nan"), ("missing", None)])
    assert report["status"] == "failed"
    assert sum(report["rejection_counts"].values()) == report["spectra_rejected"] == 2


def test_raw_rejection_ledger_preserves_ordinals_and_hashes_on_rerun(tmp_path: Path):
    import hashlib
    import json

    report = _run(tmp_path, [("invalid", "nan"), ("valid", "195.0877")])
    raw = report["raw_input_rejections"]
    ledger = Path(raw["ledger_path"])
    data = ledger.read_bytes()
    (event,) = [json.loads(line) for line in data.splitlines()]
    assert event["source_ordinal"] == 0
    assert event["reason"] == "precursor_nonfinite"
    assert raw["reason_counts"] == {"precursor_nan": 1}
    assert raw["input_scan_complete"] is True
    assert raw["ledger_sha256"] == hashlib.sha256(data).hexdigest()
    assert (
        raw["source_sha256"]
        == hashlib.sha256((tmp_path / "queries.mgf").read_bytes()).hexdigest()
    )
    assert (
        Path(report["results_csv"])
        .read_text()
        .splitlines()[1]
        .startswith("queries_query_1,,1,")
    )
    raw_source = tmp_path / "queries.mgf"
    raw_source.write_text(raw_source.read_text().replace("PEPMASS=nan", "PEPMASS=inf"))
    from MassFlow.workflow import run_annotation_pipeline

    config = MassFlowConfig.model_validate(report["config"]["effective_config"])
    run_annotation_pipeline(config)
    assert ledger.read_bytes() == data
    assert len(list(ledger.parent.glob("*_raw_rejections*.jsonl"))) == 2


def test_parser_failure_marks_rejection_ledger_partial(tmp_path: Path):
    report = _run(tmp_path, [("nan", "nan"), ("bad", "abc")])
    assert report["status"] == "failed"
    assert report["spectra_rejected"] == 1
    assert report["raw_input_rejections"]["input_scan_complete"] is False
    assert report["raw_input_rejections"]["reason_counts"] == {"precursor_nan": 1}


def test_zero_hit_report_distinguishes_search_from_confidence(tmp_path: Path):
    report = _run(tmp_path, [("outside-window", "500.0")])
    assert report["hits_produced"] == 0
    evidence = report["search_execution"]
    assert evidence["effective_similarity"]["algorithm"] == "cosine"
    assert evidence["effective_similarity"]["ms2_tolerance"] == 0.02
    assert evidence["target_candidates_before_confidence"] == 0
    assert evidence["zero_hit_reason"] == "no_target_returned_by_search"
