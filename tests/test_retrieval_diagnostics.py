from __future__ import annotations

import hashlib
import json
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any

import numpy as np
import pytest
import yaml
from matchms import Spectrum

from MassFlow import io, processing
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
    RejectionSummary,
)
from MassFlow.similarity import SimilarityEngine
from MassFlow.workflow import FileExecutionResult, _write_analysis_report


def _spectrum(
    spectrum_id: str,
    precursor_mz: float,
    fragment_mz: tuple[float, ...] = (100.0, 150.0, 175.0),
    *,
    adduct: str | None = None,
    retention_time: float | None = None,
) -> Spectrum:
    metadata: dict[str, Any] = {
        "id": spectrum_id,
        "precursor_mz": precursor_mz,
        "charge": 1,
    }
    if adduct is not None:
        metadata["adduct"] = adduct
    if retention_time is not None:
        metadata["retention_time"] = retention_time
    return Spectrum(
        mz=np.asarray(fragment_mz, dtype=np.float64),
        intensities=np.arange(1, len(fragment_mz) + 1, dtype=np.float64),
        metadata=metadata,
    )


def _cosine_config(**overrides: Any) -> SimilarityConfig:
    values: dict[str, Any] = {
        "algorithm": "cosine",
        "ms1_tolerance": 0.02,
        "ms2_tolerance": 0.01,
        "min_score": 0.4,
        "min_matched_peaks": 3,
    }
    values.update(overrides)
    return SimilarityConfig(**values)


def test_diagnostics_are_opt_in_and_do_not_change_scores_or_results() -> None:
    query = _spectrum("query", 200.0)
    references = [
        _spectrum("ref-a", 200.0),
        _spectrum("ref-b", 200.01),
        _spectrum("ref-c", 300.0),
    ]
    plain_engine = SimilarityEngine(_cosine_config())
    diagnostic_engine = SimilarityEngine(
        _cosine_config(collect_retrieval_diagnostics=True)
    )

    plain_results = plain_engine.search([query], references, include_decoys=False)
    diagnostic_results = diagnostic_engine.search(
        [query], references, include_decoys=False
    )

    assert diagnostic_results == plain_results
    assert plain_engine.retrieval_diagnostics == {}
    funnel = diagnostic_engine.retrieval_diagnostics
    query_funnel = funnel["queries"]["query"]
    target = query_funnel["target"]
    assert target["reference_pairs_total"] == 3
    assert target["prefilter_pairs"] == target["scored_pairs"] == 2
    assert target["score_threshold_pass_pairs"] == 2
    assert target["matched_peak_pass_pairs"] == 2
    assert target["polarity_compatible_pairs"] == 2
    assert target["rt_eligible_pairs"] == 2
    assert target["eligible_before_top_n"] == 2
    assert target["returned_by_search"] == 2
    score_distribution = target["score_distribution"]
    assert sum(score_distribution["counts"]) == target["scored_pairs"]
    assert score_distribution["counts"][-1] == 2
    assert score_distribution["below_range"] == 0
    assert score_distribution["above_range"] == 0
    assert score_distribution["nonfinite"] == 0
    assert target["rejection_counts"] == {"prefilter_rejected": 1}
    assert query_funnel["terminal_outcome"] == DiagnosticReason.CANDIDATE_RETURNED.value


def test_pre_generated_decoys_use_effective_flags_in_pair_diagnostics() -> None:
    query = _spectrum("query", 200.0)
    target = _spectrum("target", 200.0)
    decoy = _spectrum("decoy", 200.0)
    engine = SimilarityEngine(_cosine_config(collect_retrieval_diagnostics=True))

    results = engine.search(
        [query],
        [target, decoy],
        include_decoys=False,
        ref_is_decoy=np.asarray([False, True], dtype=bool),
    )

    assert {row["reference_id"]: row["is_decoy"] for row in results} == {
        "target": False,
        "decoy": True,
    }
    funnel = engine.retrieval_diagnostics
    query_counts = funnel["queries"]["query"]
    assert query_counts["target"]["reference_pairs_total"] == 1
    assert query_counts["decoy"]["reference_pairs_total"] == 1
    assert query_counts["target"]["scored_pairs"] == 1
    assert query_counts["decoy"]["scored_pairs"] == 1
    assert query_counts["target"]["returned_by_search"] == 1
    assert query_counts["decoy"]["returned_by_search"] == 1
    assert funnel["pair_stages"]["target"]["reference_pairs_total"] == 1
    assert funnel["pair_stages"]["decoy"]["reference_pairs_total"] == 1


def test_no_precursor_candidate_is_a_distinct_terminal_outcome() -> None:
    engine = SimilarityEngine(_cosine_config(collect_retrieval_diagnostics=True))
    engine.search(
        [_spectrum("far-query", 500.0)],
        [_spectrum("ref", 200.0)],
        include_decoys=False,
    )

    query_funnel = engine.retrieval_diagnostics["queries"]["far-query"]
    assert query_funnel["target"]["prefilter_pairs"] == 0
    assert query_funnel["target"]["rejection_counts"] == {"prefilter_rejected": 1}
    assert (
        query_funnel["terminal_outcome"]
        == DiagnosticReason.NO_PRECURSOR_CANDIDATES.value
    )


def test_score_and_fragment_gates_are_reported_sequentially() -> None:
    query = _spectrum("query", 200.0)
    unrelated = _spectrum("unrelated", 200.0, (50.0, 60.0, 70.0))
    score_engine = SimilarityEngine(_cosine_config(collect_retrieval_diagnostics=True))
    score_engine.search([query], [unrelated], include_decoys=False)
    score_query = score_engine.retrieval_diagnostics["queries"]["query"]
    assert score_query["target"]["score_threshold_pass_pairs"] == 0
    assert score_query["target"]["rejection_counts"] == {"score_below_threshold": 1}
    assert (
        score_query["terminal_outcome"] == DiagnosticReason.SCORE_BELOW_THRESHOLD.value
    )

    one_match = _spectrum("one-match", 200.0, (60.0, 70.0, 100.0))
    fragment_engine = SimilarityEngine(
        _cosine_config(
            min_score=0.0,
            min_matched_peaks=2,
            collect_retrieval_diagnostics=True,
        )
    )
    fragment_engine.search([query], [one_match], include_decoys=False)
    fragment_query = fragment_engine.retrieval_diagnostics["queries"]["query"]
    assert fragment_query["target"]["score_threshold_pass_pairs"] == 1
    assert fragment_query["target"]["matched_peak_pass_pairs"] == 0
    assert fragment_query["target"]["rejection_counts"] == {
        "insufficient_fragment_matches": 1
    }
    assert (
        fragment_query["terminal_outcome"]
        == DiagnosticReason.INSUFFICIENT_FRAGMENT_MATCHES.value
    )


def test_polarity_rt_and_top_n_losses_have_distinct_pair_reasons() -> None:
    query = _spectrum("query", 200.0, adduct="[M+H]+", retention_time=10.0)
    opposite_polarity = _spectrum(
        "negative", 200.0, adduct="[M-H]-", retention_time=10.0
    )
    polarity_engine = SimilarityEngine(
        _cosine_config(collect_retrieval_diagnostics=True)
    )
    polarity_engine.search([query], [opposite_polarity], include_decoys=False)
    polarity_query = polarity_engine.retrieval_diagnostics["queries"]["query"]
    assert polarity_query["target"]["matched_peak_pass_pairs"] == 1
    assert polarity_query["target"]["polarity_compatible_pairs"] == 0
    assert polarity_query["target"]["rejection_counts"] == {"polarity_incompatible": 1}
    assert (
        polarity_query["terminal_outcome"]
        == DiagnosticReason.POLARITY_INCOMPATIBLE.value
    )

    late_reference = _spectrum("late", 200.0, adduct="[M+H]+", retention_time=20.0)
    rt_engine = SimilarityEngine(
        _cosine_config(
            rt_tolerance=5.0,
            collect_retrieval_diagnostics=True,
        )
    )
    rt_engine.search([query], [late_reference], include_decoys=False)
    rt_query = rt_engine.retrieval_diagnostics["queries"]["query"]
    assert rt_query["target"]["polarity_compatible_pairs"] == 1
    assert rt_query["target"]["rt_eligible_pairs"] == 0
    assert rt_query["target"]["rejection_counts"] == {"rt_outside_tolerance": 1}
    assert rt_query["terminal_outcome"] == DiagnosticReason.RT_OUTSIDE_TOLERANCE.value

    top_n_engine = SimilarityEngine(_cosine_config(collect_retrieval_diagnostics=True))
    ranked = top_n_engine.search(
        [query],
        [_spectrum("ref-b", 200.0), _spectrum("ref-a", 200.0)],
        include_decoys=False,
        top_n=1,
    )
    top_n_query = top_n_engine.retrieval_diagnostics["queries"]["query"]
    assert [row["reference_id"] for row in ranked] == ["ref-a"]
    assert top_n_query["target"]["eligible_before_top_n"] == 2
    assert top_n_query["target"]["returned_by_search"] == 1
    assert top_n_query["target"]["rejection_counts"] == {
        "candidate_ranked_below_limit": 1
    }


def test_lazy_library_diagnostics_merge_chunk_counts(monkeypatch) -> None:
    import MassFlow.similarity as similarity_module

    def one_reference_per_chunk(references, chunk_size):
        iterator = iter(references)
        while True:
            chunk = list(__import__("itertools").islice(iterator, 1))
            if not chunk:
                break
            yield chunk

    monkeypatch.setattr(
        similarity_module, "yield_fixed_chunks", one_reference_per_chunk
    )
    engine = SimilarityEngine(_cosine_config(collect_retrieval_diagnostics=True))
    results = engine.search(
        [_spectrum("query", 200.0)],
        iter([_spectrum("ref-a", 200.0), _spectrum("ref-b", 300.0)]),
        include_decoys=False,
    )

    assert len(results) == 1
    query_funnel = engine.retrieval_diagnostics["queries"]["query"]
    assert query_funnel["target"]["reference_pairs_total"] == 2
    assert query_funnel["target"]["prefilter_pairs"] == 1
    assert query_funnel["target"]["eligible_before_top_n"] == 1
    assert sum(query_funnel["target"]["score_distribution"]["counts"]) == 1
    aggregate_target = engine.retrieval_diagnostics["pair_stages"]["target"]
    assert aggregate_target["reference_pairs_total"] == 2
    assert sum(aggregate_target["score_distribution"]["counts"]) == 1


@pytest.mark.parametrize("algorithm", ["cosine", "spectral_entropy"])
def test_lazy_library_merges_scoring_failures_and_flags(
    monkeypatch, algorithm: str
) -> None:
    import MassFlow.similarity as similarity_module

    def one_spectrum_per_chunk(spectra, chunk_size):
        iterator = iter(spectra)
        while True:
            chunk = list(__import__("itertools").islice(iterator, 1))
            if not chunk:
                break
            yield chunk

    monkeypatch.setattr(similarity_module, "yield_fixed_chunks", one_spectrum_per_chunk)
    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    zero = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([0.0], dtype=np.float64),
        metadata={"id": "zero", "precursor_mz": 200.0, "charge": 1},
    )
    config_values = {
        "algorithm": algorithm,
        "min_score": 0.0,
        "min_matched_peaks": 0,
        "collect_retrieval_diagnostics": True,
    }
    list_engine = SimilarityEngine(SimilarityConfig(**config_values))
    list_results = list_engine.search([query], [good, zero], include_decoys=False)
    stream_engine = SimilarityEngine(SimilarityConfig(**config_values))
    stream_results = stream_engine.search(
        [query], iter([good, zero]), include_decoys=False
    )

    assert stream_results == list_results
    flag = f"{algorithm}_undefined_pairs"
    assert stream_engine.degraded_mode_flags == list_engine.degraded_mode_flags
    assert flag in stream_engine.degraded_mode_flags
    assert (
        stream_engine.retrieval_diagnostics["scoring_failures"]
        == list_engine.retrieval_diagnostics["scoring_failures"]
    )


@pytest.mark.parametrize("top_n, expected_hits", [(None, 1), (1, 0)])
def test_stream_decoy_diagnostics_follow_global_results(
    monkeypatch: pytest.MonkeyPatch,
    caplog: pytest.LogCaptureFixture,
    top_n: int | None,
    expected_hits: int,
) -> None:
    """Synthetic decoys isolate ranking and accounting from decoy generation."""
    import MassFlow.similarity as similarity_module

    def one_per_chunk(
        spectra: Iterable[Spectrum], chunk_size: int
    ) -> Iterator[list[Spectrum]]:
        return ([spectrum] for spectrum in spectra)

    def decoys(references: list[Spectrum], **kwargs: Any) -> list[Spectrum]:
        spectra = []
        for reference in references:
            identifier = reference.get("id")
            fragments = (
                (100.0, 150.0, 175.0) if identifier == "b" else (101.0, 151.0, 176.0)
            )
            decoy = _spectrum(f"{identifier}_decoy", 200.0, fragments)
            decoy.set("is_decoy", True)
            spectra.append(decoy)
        return spectra

    monkeypatch.setattr(similarity_module, "yield_fixed_chunks", one_per_chunk)
    monkeypatch.setattr(similarity_module, "generate_decoys", decoys)
    query = _spectrum("query", 200.0)
    references = [_spectrum("a", 200.0), _spectrum("b", 200.0, (102, 152, 177))]
    listed = SimilarityEngine(_cosine_config())
    streamed = SimilarityEngine(_cosine_config())
    list_rows = listed.search([query], references, top_n=top_n)
    caplog.clear()
    stream_rows = streamed.search([query], iter(references), top_n=top_n)
    assert {row["reference_id"] for row in stream_rows} == {
        row["reference_id"] for row in list_rows
    }
    assert streamed.decoy_diagnostics == listed.decoy_diagnostics
    assert streamed.decoy_diagnostics == {
        "n_decoy_pairs_scored": 2,
        "n_decoy_scores_above_min_score": 1,
        "n_decoy_scores_above_gates": 1,
        "n_decoy_hits": expected_hits,
        "best_decoy_score": pytest.approx(1.0),
        "decoy_null_empty": expected_hits == 0,
    }
    assert streamed.degraded_mode_flags == listed.degraded_mode_flags
    assert ("decoy_null_empty" in streamed.degraded_mode_flags) == (expected_hits == 0)
    assert sum("Empty decoy null" in record.message for record in caplog.records) == (
        expected_hits == 0
    )


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine", "spectral_entropy"])
def test_empty_reference_stream_clears_previous_search_diagnostics(
    algorithm: str,
) -> None:
    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    zero = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([0.0], dtype=np.float64),
        metadata={"id": "zero", "precursor_mz": 200.0, "charge": 1},
    )
    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm=algorithm,
            min_score=0.0,
            min_matched_peaks=0,
            collect_retrieval_diagnostics=True,
        )
    )
    engine.search([query], [good, zero], include_decoys=False)
    assert f"{algorithm}_undefined_pairs" in engine.degraded_mode_flags

    assert engine.search([query], iter([]), include_decoys=False) == []
    assert engine.degraded_mode_flags == []
    assert engine.retrieval_diagnostics == {}
    assert engine.decoy_diagnostics == {}


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
def test_meta_engines_propagate_subengine_undefined_diagnostics(
    algorithm: str,
) -> None:
    from MassFlow.similarity import CascadeEngine, ConsensusEngine

    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    zero = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([0.0], dtype=np.float64),
        metadata={"id": "zero", "precursor_mz": 200.0, "charge": 1},
    )
    flag = f"{algorithm}_undefined_pairs"

    consensus = ConsensusEngine(
        SimilarityConfig(
            algorithm="consensus",
            min_score=0.0,
            min_matched_peaks=0,
            ms1_tolerance=1.0,
            consensus_weights={algorithm: 1.0},
        )
    )
    consensus_results = consensus.search([query], [good, zero], include_decoys=False)
    assert [row["reference_id"] for row in consensus_results] == ["good-ref"]
    assert flag in consensus.degraded_mode_flags
    assert consensus.search([], []) == []
    assert consensus.degraded_mode_flags == []

    cascade = CascadeEngine(
        SimilarityConfig(
            algorithm="cascade",
            min_score=0.0,
            min_matched_peaks=0,
            ms1_tolerance=1.0,
            cascade_stages=[algorithm],
            cascade_lower_bound=0.0,
            cascade_upper_bound=0.0,
        )
    )
    cascade_results = cascade.search([query], [good, zero], include_decoys=False)
    assert [row["reference_id"] for row in cascade_results] == ["good-ref"]
    assert flag in cascade.degraded_mode_flags
    assert cascade.search([], []) == []
    assert cascade.degraded_mode_flags == []


def test_router_propagates_easy_engine_undefined_diagnostics() -> None:
    from MassFlow.similarity import MLRouter

    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    zero = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([0.0], dtype=np.float64),
        metadata={"id": "zero", "precursor_mz": 200.0, "charge": 1},
    )
    router = MLRouter(
        SimilarityConfig(
            algorithm="cosine",
            min_score=0.0,
            min_matched_peaks=0,
            ms1_tolerance=1.0,
            enable_routing=True,
            routing_easy_engine="cosine",
        )
    )
    results = router.route_and_search([query], [good, zero], include_decoys=False)
    assert [row["reference_id"] for row in results] == ["good-ref"]
    assert "cosine_undefined_pairs" in router.degraded_mode_flags
    assert router.route_and_search([], [], include_decoys=False) == []
    assert router.degraded_mode_flags == []


@pytest.mark.parametrize("algorithm", ["cosine", "modified_cosine"])
def test_batch_score_diagnostics_are_order_independent(algorithm: str) -> None:
    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    zero = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([0.0], dtype=np.float64),
        metadata={"id": "zero", "precursor_mz": 200.0, "charge": 1},
    )
    config = SimilarityConfig(
        algorithm=algorithm,
        min_score=0.0,
        min_matched_peaks=0,
        ms1_tolerance=1.0,
        collect_retrieval_diagnostics=True,
    )
    flag = f"{algorithm}_undefined_pairs"

    forward_engine = SimilarityEngine(config)
    forward_scores = forward_engine.batch_score([query, query], [good, zero])
    assert forward_scores[0] > 0.0
    assert np.isnan(forward_scores[1])
    assert flag in forward_engine.degraded_mode_flags
    forward_failures = forward_engine.retrieval_diagnostics["scoring_failures"]
    assert forward_failures["candidate_pairs"] == 2
    assert forward_failures["undefined_pairs"] == 1

    reverse_engine = SimilarityEngine(config)
    reverse_scores = reverse_engine.batch_score([query, query], [zero, good])
    assert np.isnan(reverse_scores[0])
    assert reverse_scores[1] > 0.0
    assert reverse_engine.degraded_mode_flags == forward_engine.degraded_mode_flags
    assert reverse_engine.retrieval_diagnostics["scoring_failures"] == forward_failures


def test_typed_rejection_events_are_bounded_and_preserve_details(
    tmp_path: Path,
) -> None:
    missing_precursor = Spectrum(
        mz=np.asarray([100.0, 150.0], dtype=np.float64),
        intensities=np.asarray([1.0, 2.0], dtype=np.float64),
        metadata={"id": "missing-precursor"},
    )
    events: list[RejectionEvent] = []
    loaded = list(
        io._validate_spectra_iterator(
            [missing_precursor],
            tmp_path / "input.msp",
            diagnostic_reporter=events.append,
        )
    )
    assert loaded == []
    assert events[0].reason is DiagnosticReason.PRECURSOR_MISSING
    assert events[0].stage is DiagnosticStage.INPUT_VALIDATION
    assert events[0].detail == "Missing precursor_mz"

    for precursor_mz, expected_reason, expected_detail_prefix in (
        (float("nan"), DiagnosticReason.PRECURSOR_NAN, "Non-finite precursor_mz"),
        (
            float("inf"),
            DiagnosticReason.PRECURSOR_POSITIVE_INFINITY,
            "Non-finite precursor_mz",
        ),
        (
            float("-inf"),
            DiagnosticReason.PRECURSOR_NEGATIVE_INFINITY,
            "Non-finite precursor_mz",
        ),
        (0.0, DiagnosticReason.PRECURSOR_NON_POSITIVE, "Non-positive precursor_mz"),
        (-1.0, DiagnosticReason.PRECURSOR_NON_POSITIVE, "Non-positive precursor_mz"),
        (
            "not-a-number",
            DiagnosticReason.PRECURSOR_NON_NUMERIC,
            "Non-numeric precursor_mz",
        ),
    ):
        spectrum = Spectrum(
            mz=np.asarray([100.0, 150.0], dtype=np.float64),
            intensities=np.asarray([1.0, 2.0], dtype=np.float64),
            metadata={
                "id": f"bad-{expected_reason.value}",
                "precursor_mz": precursor_mz,
            },
            metadata_harmonization=False,
        )
        bad_events: list[RejectionEvent] = []
        accepted = list(
            io._validate_spectra_iterator(
                [spectrum],
                tmp_path / "input.msp",
                diagnostic_reporter=bad_events.append,
            )
        )
        assert accepted == []
        assert bad_events[0].reason is expected_reason
        assert bad_events[0].stage is DiagnosticStage.INPUT_VALIDATION
        assert bad_events[0].detail.startswith(expected_detail_prefix)
        assert bad_events[0].spectrum_id == f"bad-{expected_reason.value}"

    too_few_peaks = _spectrum("short", 200.0, (100.0, 150.0))
    processing_events: list[RejectionEvent] = []
    processed = list(
        processing.process_spectra(
            [too_few_peaks],
            ProcessingConfig(filter_min_peaks=True, min_peaks=3),
            diagnostic_reporter=processing_events.append,
        )
    )
    assert processed == []
    assert processing_events[0].reason is DiagnosticReason.INSUFFICIENT_PEAKS
    assert processing_events[0].spectrum_id == "short"
    assert "peak_count=2" in processing_events[0].detail

    bounded = RejectionSummary(sample_limit=1)
    for number in range(3):
        bounded.record(
            RejectionEvent(
                stage=DiagnosticStage.PEAK_PROCESSING,
                reason=DiagnosticReason.INSUFFICIENT_PEAKS,
                detail=f"item={number}",
            )
        )
    assert bounded.as_dict()["reason_counts"] == {"insufficient_peaks": 3}
    assert bounded.as_dict()["samples"] == [
        {
            "stage": "peak_processing",
            "reason": "insufficient_peaks",
            "detail": "item=0",
            "spectrum_id": None,
        }
    ]


def test_json_diagnostic_sidecar_is_deterministic(tmp_path: Path) -> None:
    payload = {
        "schema_version": 1,
        "terminal_query_outcomes": {"no_precursor_candidates": 2},
        "missing_precursor_mz": None,
    }
    path = tmp_path / "query.diagnostics.json"
    io.save_retrieval_diagnostics_json(path, payload)
    first_write = path.read_text()
    io.save_retrieval_diagnostics_json(path, payload)
    assert path.read_text() == first_write
    assert json.loads(first_write) == payload


def test_workflow_writes_diagnostic_json_and_links_it_from_yaml(tmp_path: Path) -> None:
    query_path = tmp_path / "queries.mgf"
    library_path = tmp_path / "library.msp"
    query_path.write_text("query bytes")
    library_path.write_text("library bytes")
    config = MassFlowConfig(
        project=ProjectConfig(output_directory=tmp_path),
        input=InputConfig(input_path=query_path, library_path=library_path),
        similarity=SimilarityConfig(collect_retrieval_diagnostics=True),
    )
    result = FileExecutionResult(
        status="success",
        input_path=query_path,
        retrieval_diagnostics={
            "schema_version": 1,
            "terminal_query_outcomes": {"no_precursor_candidates": 1},
        },
    )
    report_path = tmp_path / "queries_results.report.yaml"

    _write_analysis_report(report_path, config, result)

    diagnostic_path = tmp_path / "queries_results.diagnostics.json"
    diagnostic_payload = json.loads(diagnostic_path.read_text())
    report_payload = yaml.safe_load(report_path.read_text())
    assert diagnostic_payload["terminal_query_outcomes"] == {
        "no_precursor_candidates": 1
    }
    assert diagnostic_payload["fingerprints"] == {
        "query_file_sha256": hashlib.sha256(b"query bytes").hexdigest(),
        "library_file_sha256": hashlib.sha256(b"library bytes").hexdigest(),
    }
    assert report_payload["retrieval_diagnostics_json"] == str(diagnostic_path)


def test_json_diagnostic_sidecar_rejects_nonfinite_values(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="Out of range float values"):
        io.save_retrieval_diagnostics_json(
            tmp_path / "invalid.diagnostics.json", {"score": float("nan")}
        )


def test_zero_score_and_zero_match_threshold_still_respects_ms1_prefilter() -> None:
    """A prefilter-rejected pair is never returned, even with both gates at zero.

    Until the 0.1.0a1 integration this test pinned the legacy behaviour (the
    zero-filled, unscored cell was returned and flagged ``unattributable``).
    The out-of-window reference is now excluded and attributed to the prefilter.
    """
    engine = SimilarityEngine(
        _cosine_config(
            min_score=0.0,
            min_matched_peaks=0,
            collect_retrieval_diagnostics=True,
        )
    )
    results = engine.search(
        [_spectrum("query", 500.0)],
        [_spectrum("outside-window", 200.0)],
        include_decoys=False,
    )

    assert results == []
    query_funnel = engine.retrieval_diagnostics["queries"]["query"]
    assert query_funnel["target"]["prefilter_pairs"] == 0
    assert query_funnel["target"]["eligible_before_top_n"] == 0
    assert query_funnel["target"]["unattributable_pairs"] == 0
    assert query_funnel["target"]["stage_accounting_consistent"] is True
    assert query_funnel["target"]["rejection_counts"] == {"prefilter_rejected": 1}
    assert (
        query_funnel["terminal_outcome"]
        == DiagnosticReason.NO_PRECURSOR_CANDIDATES.value
    )


def test_annotation_pipeline_exports_query_funnel_and_confidence_state(
    tmp_path: Path,
) -> None:
    from MassFlow.workflow import run_annotation_pipeline

    library_path = tmp_path / "library.msp"
    library_path.write_text(
        "NAME: ref\n"
        "ID: ref\n"
        "PRECURSOR_MZ: 200\n"
        "CHARGE: 1\n"
        "NUM PEAKS: 3\n"
        "100 1\n"
        "150 2\n"
        "175 3\n\n"
    )
    query_path = tmp_path / "query.mgf"
    query_path.write_text(
        "BEGIN IONS\n"
        "TITLE=query\n"
        "ID=query\n"
        "PEPMASS=200\n"
        "CHARGE=1+\n"
        "100 1\n"
        "150 2\n"
        "175 3\n"
        "END IONS\n"
    )
    output_directory = tmp_path / "output"
    config = MassFlowConfig(
        project=ProjectConfig(
            name="diagnostics-test", output_directory=output_directory
        ),
        input=InputConfig(
            input_path=query_path,
            library_path=library_path,
            format="mgf",
        ),
        processing=ProcessingConfig(filter_min_peaks=True, min_peaks=3),
        similarity=_cosine_config(
            collect_retrieval_diagnostics=True,
            fdr_threshold=1.0,
        ),
    )

    result = run_annotation_pipeline(config)[0]

    assert result.status in {"success", "degraded"}
    assert result.retrieval_diagnostics is not None
    assert result.retrieval_diagnostics["terminal_query_outcomes"] == {
        "candidate_returned": 1,
        "preprocessing_rejected": 0,
    }
    assert result.retrieval_diagnostics["confidence"]["state"] in {
        "unavailable",
        "estimated_uncalibrated",
    }
    json_sidecar = output_directory / "query_results.diagnostics.json"
    payload = json.loads(json_sidecar.read_text())
    assert payload["search"]["queries"]["query"]["target"]["returned_by_search"] == 1
    yaml_sidecar = output_directory / "query_results.report.yaml"
    assert str(json_sidecar) in yaml_sidecar.read_text()


def test_workflow_accounts_for_searches_without_engine_diagnostics(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from MassFlow.workflow import run_annotation_pipeline

    library_path = tmp_path / "library.msp"
    library_path.write_text(
        "NAME: ref\n"
        "ID: ref\n"
        "PRECURSOR_MZ: 200\n"
        "CHARGE: 1\n"
        "NUM PEAKS: 3\n"
        "100 1\n"
        "150 2\n"
        "175 3\n\n"
    )
    query_path = tmp_path / "query.mgf"
    query_path.write_text(
        "BEGIN IONS\n"
        "TITLE=query\n"
        "ID=query\n"
        "PEPMASS=200\n"
        "CHARGE=1+\n"
        "100 1\n"
        "150 2\n"
        "175 3\n"
        "END IONS\n"
    )
    config = MassFlowConfig(
        project=ProjectConfig(
            name="missing-diagnostics-test",
            output_directory=tmp_path / "output",
        ),
        input=InputConfig(
            input_path=query_path,
            library_path=library_path,
            format="mgf",
        ),
        processing=ProcessingConfig(filter_min_peaks=True, min_peaks=3),
        similarity=_cosine_config(
            collect_retrieval_diagnostics=True,
            fdr_threshold=1.0,
        ),
    )
    original_search = SimilarityEngine.search

    def search_without_diagnostics(
        engine: SimilarityEngine, *args: Any, **kwargs: Any
    ) -> Any:
        results = original_search(engine, *args, **kwargs)
        engine._retrieval_diagnostics = {}
        return results

    monkeypatch.setattr(SimilarityEngine, "search", search_without_diagnostics)
    result = run_annotation_pipeline(config)[0]

    assert result.retrieval_diagnostics is not None
    assert result.retrieval_diagnostics["search"]["status"] == "unavailable"
    assert result.retrieval_diagnostics["terminal_query_outcomes"] == {
        "preprocessing_rejected": 0,
        "unknown": 1,
    }
    confidence_state = result.retrieval_diagnostics["confidence"]["state"]
    assert result.retrieval_diagnostics["confidence_state_counts"] == {
        confidence_state: 1
    }
    assert result.retrieval_diagnostics["unknown_or_unattributable"] == 1


def test_modified_cosine_diagnostics_preserve_full_candidate_domain() -> None:
    query = _spectrum("query", 200.0)
    references = [
        _spectrum("same-precursor", 200.0),
        _spectrum("shifted-precursor", 300.0),
    ]
    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm="modified_cosine",
            ms1_tolerance=0.02,
            ms2_tolerance=0.01,
            min_score=0.4,
            min_matched_peaks=3,
            collect_retrieval_diagnostics=True,
        )
    )

    results = engine.search([query], references, include_decoys=False)

    query_funnel = engine.retrieval_diagnostics["queries"]["query"]
    assert {row["reference_id"] for row in results} == {
        "same-precursor",
        "shifted-precursor",
    }
    assert engine.retrieval_diagnostics["candidate_generation"] == "full_scoring"
    assert query_funnel["target"]["prefilter_pairs"] == 2
    assert query_funnel["target"]["score_distribution"]["counts"][-1] == 2


def test_streamed_library_preserves_list_ranking_and_tie_order(monkeypatch) -> None:
    import itertools

    import MassFlow.similarity as similarity_module

    def one_per_chunk(spectra, chunk_size):
        iterator = iter(spectra)
        while True:
            chunk = list(itertools.islice(iterator, 1))
            if not chunk:
                break
            yield chunk

    monkeypatch.setattr(similarity_module, "yield_fixed_chunks", one_per_chunk)
    queries = [_spectrum("query-a", 200.0), _spectrum("query-b", 200.0)]
    low = Spectrum(
        mz=np.asarray([100.0], dtype=np.float64),
        intensities=np.asarray([1.0], dtype=np.float64),
        metadata={"id": "m-low", "precursor_mz": 200.0, "charge": 1},
        metadata_harmonization=False,
    )
    references = [_spectrum("z-tie", 200.0), low, _spectrum("a-tie", 200.0)]
    config = _cosine_config(
        ms1_tolerance=10.0,
        min_score=0.0,
        min_matched_peaks=0,
        collect_retrieval_diagnostics=True,
    )

    listed = SimilarityEngine(config).search(queries, references, include_decoys=False)
    streamed_engine = SimilarityEngine(config)
    streamed = streamed_engine.search(queries, iter(references), include_decoys=False)

    def summary(rows):
        return [
            (row["query_id"], row["reference_id"], round(row["score"], 12))
            for row in rows
        ]

    assert summary(streamed) == summary(listed)
    assert [row["query_id"] for row in streamed] == [
        "query-a",
        "query-a",
        "query-a",
        "query-b",
        "query-b",
        "query-b",
    ]
    assert [row["reference_id"] for row in streamed[:3]] == [
        "a-tie",
        "z-tie",
        "m-low",
    ]

    listed_top = SimilarityEngine(config).search(
        queries, references, top_n=2, include_decoys=False
    )
    streamed_top_engine = SimilarityEngine(config)
    streamed_top = streamed_top_engine.search(
        queries, iter(references), top_n=2, include_decoys=False
    )
    assert summary(streamed_top) == summary(listed_top)
    assert len(streamed_top) == 4
    assert (
        streamed_top_engine.retrieval_diagnostics["queries"]["query-a"]["target"][
            "returned_by_search"
        ]
        == 2
    )


@pytest.mark.parametrize("domain", ["identity", "hybrid"])
def test_undefined_modified_cosine_decoy_is_not_counted_as_a_zero_score(domain) -> None:
    query = _spectrum("query", 200.0)
    good = _spectrum("good", 200.0)
    missing = Spectrum(
        mz=np.asarray([100.0, 150.0, 175.0], dtype=np.float64),
        intensities=np.asarray([1.0, 2.0, 3.0], dtype=np.float64),
        metadata={"id": "missing", "compound_name": "missing"},
        metadata_harmonization=False,
    )
    engine = SimilarityEngine(
        SimilarityConfig(
            algorithm="modified_cosine",
            search_domain=domain,
            ms1_tolerance=0.1,
            ms2_tolerance=0.01,
            min_score=0.0,
            min_matched_peaks=0,
            collect_retrieval_diagnostics=True,
        )
    )
    engine.search([query], [good, missing], include_decoys=True)

    # Four candidate decoy pairs (two targets x one query): the good decoy is
    # scored, while the missing-precursor target's decoy is undefined and must
    # not be counted as a computed 0.0 score.
    assert engine.decoy_diagnostics["n_decoy_pairs_scored"] == 1
    assert np.isfinite(engine.decoy_diagnostics["best_decoy_score"])
    assert engine.retrieval_diagnostics["scoring_failures"]["undefined_pairs"] == 2


def test_undefined_cosine_decoy_is_not_reported_as_computed_zero(monkeypatch) -> None:
    import MassFlow.similarity as similarity_module

    query = _spectrum("query", 200.0)
    good = _spectrum("good", 200.0)

    def zero_intensity_decoys(references, **kwargs):
        decoys = []
        for reference in references:
            decoy = Spectrum(
                mz=np.asarray([100.0], dtype=np.float64),
                intensities=np.asarray([0.0], dtype=np.float64),
                metadata={
                    "id": f"{reference.get('id')}_decoy",
                    "precursor_mz": 200.0,
                    "is_decoy": True,
                },
                metadata_harmonization=False,
            )
            decoys.append(decoy)
        return decoys

    monkeypatch.setattr(similarity_module, "generate_decoys", zero_intensity_decoys)
    engine = SimilarityEngine(
        _cosine_config(min_score=0.0, min_matched_peaks=0, ms1_tolerance=10.0)
    )
    results = engine.search([query], [good], include_decoys=True)

    assert [row["reference_id"] for row in results] == ["good"]
    assert engine.decoy_diagnostics["n_decoy_pairs_scored"] == 0
    assert engine.decoy_diagnostics["n_decoy_scores_above_min_score"] == 0
    assert engine.decoy_diagnostics["n_decoy_scores_above_gates"] == 0
    assert np.isnan(engine.decoy_diagnostics["best_decoy_score"])
    assert "decoy_null_empty" in engine.degraded_mode_flags


def test_workflow_does_not_fail_on_stored_reference_with_missing_precursor(
    tmp_path: Path,
) -> None:
    from MassFlow import workflow
    from MassFlow.storage import create_spectral_store

    query = _spectrum("query", 200.0)
    good = _spectrum("good-ref", 200.0)
    missing = Spectrum(
        mz=np.asarray([100.0, 150.0, 175.0], dtype=np.float64),
        intensities=np.asarray([1.0, 2.0, 3.0], dtype=np.float64),
        metadata={"id": "missing-precursor", "compound_name": "missing-precursor"},
        metadata_harmonization=False,
    )
    store = create_spectral_store(tmp_path / "library.db", backend="sqlite")
    try:
        store.add_spectra(iter([good, missing]), category="library")
    finally:
        store.close()
    io.save_spectra_to_mgf([query], tmp_path / "query.mgf")
    config = MassFlowConfig(
        project=ProjectConfig(
            name="missing-precursor-diagnostics",
            output_directory=tmp_path / "output",
        ),
        input=InputConfig(
            input_path=tmp_path / "query.mgf",
            library_path=tmp_path / "library.db",
            format="mgf",
        ),
        processing=ProcessingConfig(
            filter_min_peaks=False,
            repair_inchi_inchikey_smiles=False,
            derive_adduct_from_name=False,
            derive_formula_from_name=False,
        ),
        similarity=SimilarityConfig(
            algorithm="modified_cosine",
            ms1_tolerance=0.1,
            ms2_tolerance=0.01,
            min_score=0.0,
            min_matched_peaks=0,
            fdr_threshold=1.0,
            collect_retrieval_diagnostics=True,
        ),
    )

    result = workflow.run_annotation_pipeline(config)[0]

    assert result.status == "degraded"
    assert result.fatal_errors == []
    assert "modified_cosine_undefined_pairs" in result.degraded_mode_flags
    assert [row["reference_id"] for row in result.results] == ["good-ref"]
