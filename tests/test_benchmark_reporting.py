from __future__ import annotations

import pytest

from scripts.benchmark_reporting import (
    compare_benchmark_reports,
    evaluate_query_retrieval,
)
from scripts.benchmark_real_corpus import evaluate_real


@pytest.fixture
def labels() -> dict[str, dict[str, object]]:
    return {
        "q_ranked_wrong": {
            "connectivity": "A",
            "true_lib_records": ["A_ref"],
            "source": "QTOF",
            "peak_count": 4,
        },
        "q_gate_rejected": {
            "connectivity": "B",
            "true_lib_records": ["B_ref"],
            "source": "LTQ",
            "peak_count": 2,
        },
        "q_correct": {
            "connectivity": "C",
            "true_lib_records": ["C_ref"],
            "source": "LTQ",
            "peak_count": 5,
        },
        "q_ranked_wrong_2": {
            "connectivity": "D",
            "true_lib_records": ["D_ref"],
            "source": "QTOF",
            "peak_count": 3,
        },
    }


@pytest.fixture
def rows() -> list[dict[str, str]]:
    return [
        {
            "query_id": "q_ranked_wrong",
            "reference_name": "X_ref",
            "score": "0.95",
            "matched_peaks": "4",
            "q_value": "1.0",
        },
        {
            "query_id": "q_ranked_wrong",
            "reference_name": "A_ref",
            "score": "0.80",
            "matched_peaks": "3",
            "q_value": "1.0",
        },
        {
            "query_id": "q_correct",
            "reference_name": "C_ref",
            "score": "0.90",
            "matched_peaks": "3",
            "q_value": "1.0",
        },
        {
            "query_id": "q_ranked_wrong_2",
            "reference_name": "Y_ref",
            "score": "0.70",
            "matched_peaks": "3",
            "q_value": "1.0",
        },
    ]


def test_retrieval_metrics_use_explicit_query_denominators(
    labels: dict[str, dict[str, object]], rows: list[dict[str, str]]
) -> None:
    result = evaluate_query_retrieval(labels, rows, min_query_peaks=3)

    assert result["query_counts"] == {
        "selected": 4,
        "preprocessing_rejected": 1,
        "searched": 3,
        "searched_without_candidate": 0,
        "with_candidate": 3,
        "correct_top1": 1,
        "true_compound_in_candidates": 2,
        "true_compound_in_accepted_candidates": 2,
    }
    assert result["candidate_rows_exported"] == 4
    assert result["metrics"] == {
        "end_to_end_top1_accuracy": 0.25,
        "conditional_top1_accuracy": pytest.approx(1 / 3),
        "call_coverage_selected": 0.75,
        "call_coverage_searched": 1.0,
        "accepted_call_accuracy": pytest.approx(1 / 3),
        "true_compound_retrieval_rate_selected": 0.5,
        "accepted_true_compound_rate_selected": 0.5,
        "rank1_of_reachable": 0.5,
    }
    assert result["by_source"]["QTOF"]["query_counts"]["selected"] == 2
    assert result["by_source"]["LTQ"]["query_counts"]["preprocessing_rejected"] == 1


def test_retrieval_metrics_keep_undefined_rates_null_when_denominator_is_zero() -> None:
    labels = {
        "q1": {
            "connectivity": "A",
            "true_lib_records": ["A_ref"],
            "source": "LTQ",
            "peak_count": 1,
        }
    }

    result = evaluate_query_retrieval(labels, [], min_query_peaks=3)

    assert result["query_counts"]["preprocessing_rejected"] == 1
    assert result["metrics"]["end_to_end_top1_accuracy"] == 0.0
    assert result["metrics"]["conditional_top1_accuracy"] is None
    assert result["metrics"]["call_coverage_searched"] is None
    assert result["metrics"]["accepted_call_accuracy"] is None


def test_retrieval_metrics_reject_unaccounted_queries(
    labels: dict[str, dict[str, object]], rows: list[dict[str, str]]
) -> None:
    incomplete_rows = [row for row in rows if row["query_id"] != "q_correct"]

    with pytest.raises(ValueError, match="missing from the results"):
        evaluate_query_retrieval(labels, incomplete_rows, min_query_peaks=3)


def test_real_corpus_evaluator_reports_retrieval_metrics_without_weighted_labels(
    labels: dict[str, dict[str, object]], rows: list[dict[str, str]]
) -> None:
    result = evaluate_real(
        rows,
        labels,
        score_thresholds=(0.0,),
        q_thresholds=(float("inf"),),
        min_matched_peaks=1,
    )

    assert result["metrics"]["end_to_end_top1_accuracy"] == 0.25
    assert result["query_counts"]["preprocessing_rejected"] == 1
    assert result["sweep"][0]["accepted_call_accuracy"] == pytest.approx(1 / 3)
    assert "precision_weighted" not in result["sweep"][0]


def test_comparison_computes_row_ratio_and_flags_two_tolerance_changes() -> None:
    baseline = {
        "schema_version": 2,
        "dataset_fingerprint": "same-data",
        "runs": {
            "cosine": {
                "candidate_rows_exported": 5584,
                "wall_time_seconds": 75.65,
                "configuration": {"ms1_tolerance": 0.01, "ms2_tolerance": 0.01},
            }
        },
    }
    current = {
        "schema_version": 2,
        "dataset_fingerprint": "same-data",
        "runs": {
            "cosine": {
                "candidate_rows_exported": 30401,
                "wall_time_seconds": 78.92,
                "configuration": {"ms1_tolerance": 0.02, "ms2_tolerance": 0.02},
            }
        },
    }

    comparison = compare_benchmark_reports(baseline, current)
    result = comparison["runs"]["cosine"]

    assert result["candidate_row_ratio"] == pytest.approx(30401 / 5584)
    assert result["wall_time_change_percent"] == pytest.approx(
        (78.92 - 75.65) / 75.65 * 100
    )
    assert result["changed_tolerances"] == ["ms1_tolerance", "ms2_tolerance"]
    assert result["wall_time_comparable_runtime"] is True
    assert result["interpretation"] == "descriptive_both_tolerances_changed"


def test_comparison_rejects_different_dataset_fingerprints() -> None:
    baseline = {"schema_version": 2, "dataset_fingerprint": "dataset-a", "runs": {}}
    current = {"schema_version": 2, "dataset_fingerprint": "dataset-b", "runs": {}}

    with pytest.raises(ValueError, match="different benchmark datasets"):
        compare_benchmark_reports(baseline, current)


def test_comparison_flags_different_runtime_for_wall_time_context() -> None:
    baseline = {
        "schema_version": 2,
        "dataset_fingerprint": "same-data",
        "runtime": {"platform_system": "Linux", "platform_machine": "x86_64"},
        "runs": {
            "cosine": {
                "candidate_rows_exported": 1,
                "wall_time_seconds": 1.0,
                "configuration": {},
            }
        },
    }
    current = {
        **baseline,
        "runtime": {"platform_system": "Linux", "platform_machine": "aarch64"},
    }

    comparison = compare_benchmark_reports(baseline, current)

    assert comparison["changed_runtime_fields"] == ["platform_machine"]
    assert comparison["runs"]["cosine"]["wall_time_comparable_runtime"] is False


def test_retrieval_metrics_reject_finite_q_threshold_without_q_value_column(
    labels: dict[str, dict[str, object]], rows: list[dict[str, str]]
) -> None:
    rows_without_q = [
        {key: value for key, value in row.items() if key != "q_value"} for row in rows
    ]

    with pytest.raises(ValueError, match="requires a q_value column"):
        evaluate_query_retrieval(
            labels, rows_without_q, min_query_peaks=3, q_threshold=0.05
        )


def test_retrieval_metrics_reject_blank_q_value_under_finite_threshold(
    labels: dict[str, dict[str, object]], rows: list[dict[str, str]]
) -> None:
    rows_with_blank_q = [dict(row) for row in rows]
    rows_with_blank_q[0]["q_value"] = ""

    with pytest.raises(ValueError, match="have no q_value"):
        evaluate_query_retrieval(
            labels, rows_with_blank_q, min_query_peaks=3, q_threshold=0.05
        )


def test_candidate_reachability_is_measured_before_the_operating_point() -> None:
    labels = {
        "q1": {
            "connectivity": "A",
            "true_lib_records": ["A_ref"],
            "source": "QTOF",
            "peak_count": 4,
        }
    }
    rows = [
        {
            "query_id": "q1",
            "reference_name": "A_ref",
            "score": "0.20",
            "matched_peaks": "3",
            "q_value": "1.0",
        }
    ]

    strict = evaluate_query_retrieval(labels, rows, min_query_peaks=3, min_score=0.5)
    permissive = evaluate_query_retrieval(
        labels, rows, min_query_peaks=3, min_score=0.0
    )

    assert strict["query_counts"]["true_compound_in_candidates"] == 1
    assert strict["query_counts"]["true_compound_in_accepted_candidates"] == 0
    assert strict["query_counts"]["with_candidate"] == 0
    assert strict["metrics"]["true_compound_retrieval_rate_selected"] == 1.0
    assert strict["metrics"]["accepted_true_compound_rate_selected"] == 0.0
    assert strict["metrics"]["rank1_of_reachable"] == 0.0

    assert permissive["query_counts"]["true_compound_in_candidates"] == 1
    assert permissive["query_counts"]["true_compound_in_accepted_candidates"] == 1
    assert permissive["metrics"]["rank1_of_reachable"] == 1.0


def test_comparison_rejects_runs_that_recorded_no_metrics() -> None:
    baseline = {
        "schema_version": 2,
        "dataset_fingerprint": "same-data",
        "runs": {"cosine": {"error": "no rows"}},
    }

    with pytest.raises(ValueError, match="recorded no metrics"):
        compare_benchmark_reports(baseline, baseline)


def test_comparison_rejects_runs_missing_comparison_fields() -> None:
    baseline = {
        "schema_version": 2,
        "dataset_fingerprint": "same-data",
        "runs": {"cosine": {"candidate_rows_exported": 1, "configuration": {}}},
    }

    with pytest.raises(ValueError, match="missing"):
        compare_benchmark_reports(baseline, baseline)
