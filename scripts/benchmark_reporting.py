"""Reusable, data-only metric and comparison contracts for benchmark scripts."""

from __future__ import annotations

import math
from collections import defaultdict
from collections.abc import Mapping, Sequence
from typing import Any, Optional


REPORT_SCHEMA_VERSION = 2


def _column(rows: Sequence[Mapping[str, Any]], *names: str) -> Optional[str]:
    """Find an output column without depending on capitalization."""
    if not rows:
        return None
    keys = {str(key).lower(): str(key) for key in rows[0]}
    for name in names:
        if name.lower() in keys:
            return keys[name.lower()]
    return None


def _ratio(numerator: int, denominator: int) -> Optional[float]:
    """Return a rate, preserving undefined denominators as null values."""
    return numerator / denominator if denominator else None


def _to_float(value: Any, *, field_name: str, query_id: str) -> float:
    """Parse a numeric result field and identify the affected query on error."""
    try:
        return float(value)
    except (TypeError, ValueError) as error:
        raise ValueError(
            f"query {query_id!r} has a nonnumeric {field_name}: {value!r}"
        ) from error


def evaluate_query_retrieval(
    labels: Mapping[str, Mapping[str, Any]],
    rows: Sequence[Mapping[str, Any]],
    *,
    min_query_peaks: int,
    min_score: float = 0.0,
    q_threshold: float = math.inf,
    min_matched_peaks: int = 1,
) -> dict[str, Any]:
    """Compute query-level retrieval metrics from labels and exported rows.

    A query is searched when it passes the configured minimum-peak gate and
    appears in the exported result table. Queries rejected by that gate remain
    in the end-to-end denominator. The CSV contract requires one or more rows
    for every searched query, including queries with no candidate.

    Parameters
    ----------
    labels : Mapping[str, Mapping[str, Any]]
        Per-query truth labels. Each value requires ``connectivity``,
        ``true_lib_records``, ``source``, and ``peak_count``.
    rows : Sequence[Mapping[str, Any]]
        Rows from the result CSV. Candidate rows require ``reference_name``,
        ``score``, and ``matched_peaks``. A finite ``q_threshold`` additionally
        requires a numeric ``q_value`` on every candidate row; a missing column
        or blank value raises instead of silently excluding the candidate.
    min_query_peaks : int
        Preprocessing minimum-peak gate used by the benchmark run.
    min_score : float, default=0.0
        Minimum exported-candidate score used for this metric operating point.
    q_threshold : float, default=inf
        Maximum q-value; infinity disables q-value filtering.
    min_matched_peaks : int, default=1
        Minimum matched-fragment count used for this metric operating point.

    Returns
    -------
    dict[str, Any]
        Query accounting, retrieval metrics, source-stratified counts, and
        exported candidate-row count.

    Examples
    --------
    >>> evaluate_query_retrieval({}, [], min_query_peaks=3)["query_counts"]["selected"]
    0
    """
    if min_query_peaks < 0 or min_matched_peaks < 0:
        raise ValueError("peak-count thresholds must be nonnegative")

    query_column = _column(rows, "query_id", "query")
    reference_column = _column(rows, "reference_name", "reference_id")
    score_column = _column(rows, "score")
    matched_peaks_column = _column(rows, "matched_peaks")
    q_value_column = _column(rows, "q_value")
    if rows and query_column is None:
        raise ValueError("results are missing a query_id column")

    selected_ids = {str(query_id) for query_id in labels}
    rejected_ids: set[str] = set()
    for query_id, label in labels.items():
        if "peak_count" not in label:
            raise ValueError(
                "query labels are missing peak_count; rebuild the prepared "
                "benchmark data without --keep-data"
            )
        try:
            peak_count = int(label["peak_count"])
        except (TypeError, ValueError) as error:
            raise ValueError(f"query {query_id!r} has an invalid peak_count") from error
        if peak_count < min_query_peaks:
            rejected_ids.add(str(query_id))

    observed_ids = {
        str(row[query_column])
        for row in rows
        if query_column is not None and row.get(query_column) not in (None, "")
    }
    unknown_ids = observed_ids - selected_ids
    if unknown_ids:
        raise ValueError(f"results contain unknown query ids: {sorted(unknown_ids)}")
    rejected_with_rows = observed_ids & rejected_ids
    if rejected_with_rows:
        raise ValueError(
            "preprocessing-rejected queries unexpectedly appear in results: "
            f"{sorted(rejected_with_rows)}"
        )
    searched_ids = selected_ids - rejected_ids
    missing_ids = searched_ids - observed_ids
    if missing_ids:
        raise ValueError(
            f"searched queries are missing from the results: {sorted(missing_ids)}"
        )

    if rows and reference_column is None:
        raise ValueError("results are missing a reference_name column")
    candidate_rows: list[dict[str, Any]] = []
    if reference_column is not None:
        for row in rows:
            reference_name = row.get(reference_column)
            if reference_name in (None, ""):
                continue
            query_id = str(row[query_column]) if query_column is not None else ""
            if score_column is None or matched_peaks_column is None:
                raise ValueError(
                    "candidate rows require score and matched_peaks columns"
                )
            score = _to_float(
                row.get(score_column), field_name="score", query_id=query_id
            )
            try:
                matched_peaks = int(
                    _to_float(
                        row.get(matched_peaks_column),
                        field_name="matched_peaks",
                        query_id=query_id,
                    )
                )
            except (TypeError, ValueError) as error:
                raise ValueError(
                    f"query {query_id!r} has a nonnumeric matched_peaks"
                ) from error
            q_value = math.nan
            raw_q_value = (
                row.get(q_value_column) if q_value_column is not None else None
            )
            if raw_q_value not in (None, ""):
                q_value = _to_float(
                    raw_q_value, field_name="q_value", query_id=query_id
                )
            candidate_rows.append(
                {
                    "query_id": query_id,
                    "reference_name": str(reference_name),
                    "score": score,
                    "matched_peaks": matched_peaks,
                    "q_value": q_value,
                }
            )

    if candidate_rows and math.isfinite(q_threshold):
        if q_value_column is None:
            raise ValueError(
                "a finite q-value threshold requires a q_value column in the "
                "results; without it every candidate would be excluded"
            )
        without_q_value = sorted(
            {
                candidate["query_id"]
                for candidate in candidate_rows
                if not math.isfinite(candidate["q_value"])
            }
        )
        if without_q_value:
            raise ValueError(
                "candidates for these queries have no q_value, so a finite "
                f"q-value threshold cannot be applied: {without_q_value}"
            )

    hits_by_query: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for candidate in candidate_rows:
        if candidate["query_id"] not in rejected_ids:
            hits_by_query[candidate["query_id"]].append(candidate)

    for query_hits in hits_by_query.values():
        query_hits.sort(key=lambda candidate: -candidate["score"])

    threshold_hits: dict[str, list[dict[str, Any]]] = {}
    for query_id in searched_ids:
        query_hits = [
            candidate
            for candidate in hits_by_query.get(query_id, [])
            if candidate["score"] >= min_score
            and candidate["matched_peaks"] >= min_matched_peaks
            and (
                math.isinf(q_threshold)
                or (
                    math.isfinite(candidate["q_value"])
                    and candidate["q_value"] <= q_threshold
                )
            )
        ]
        threshold_hits[query_id] = query_hits

    def summarize(group_ids: set[str]) -> dict[str, Any]:
        group_rejected = group_ids & rejected_ids
        group_searched = group_ids - group_rejected
        group_with_candidate = {
            query_id for query_id in group_searched if threshold_hits.get(query_id)
        }
        correct_top1 = 0
        true_compound_in_candidates = 0
        true_compound_in_accepted = 0
        for query_id in group_searched:
            true_references = set(labels[query_id]["true_lib_records"])
            if any(
                candidate["reference_name"] in true_references
                for candidate in hits_by_query.get(query_id, [])
            ):
                true_compound_in_candidates += 1
            accepted_hits = threshold_hits[query_id]
            if not accepted_hits:
                continue
            if accepted_hits[0]["reference_name"] in true_references:
                correct_top1 += 1
            if any(
                candidate["reference_name"] in true_references
                for candidate in accepted_hits
            ):
                true_compound_in_accepted += 1
        call_count = len(group_with_candidate)
        selected_count = len(group_ids)
        searched_count = len(group_searched)
        return {
            "query_counts": {
                "selected": selected_count,
                "preprocessing_rejected": len(group_rejected),
                "searched": searched_count,
                "searched_without_candidate": searched_count - call_count,
                "with_candidate": call_count,
                "correct_top1": correct_top1,
                "true_compound_in_candidates": true_compound_in_candidates,
                "true_compound_in_accepted_candidates": true_compound_in_accepted,
            },
            "metrics": {
                "end_to_end_top1_accuracy": _ratio(correct_top1, selected_count),
                "conditional_top1_accuracy": _ratio(correct_top1, searched_count),
                "call_coverage_selected": _ratio(call_count, selected_count),
                "call_coverage_searched": _ratio(call_count, searched_count),
                "accepted_call_accuracy": _ratio(correct_top1, call_count),
                "true_compound_retrieval_rate_selected": _ratio(
                    true_compound_in_candidates, selected_count
                ),
                "accepted_true_compound_rate_selected": _ratio(
                    true_compound_in_accepted, selected_count
                ),
                "rank1_of_reachable": _ratio(correct_top1, true_compound_in_candidates),
            },
            "candidate_rows_at_operating_point": sum(
                len(threshold_hits.get(query_id, [])) for query_id in group_searched
            ),
        }

    summary = summarize(selected_ids)
    source_counts: dict[str, set[str]] = defaultdict(set)
    for query_id, label in labels.items():
        source_counts[str(label.get("source", "unknown"))].add(str(query_id))
    return {
        **summary,
        "candidate_rows_exported": len(candidate_rows),
        "by_source": {
            source: summarize(query_ids)
            for source, query_ids in sorted(source_counts.items())
        },
    }


def compare_benchmark_reports(
    baseline: Mapping[str, Any], current: Mapping[str, Any]
) -> dict[str, Any]:
    """Compare two compatible benchmark reports without implying causation.

    Reports must use this module's schema and identify the same exact query and
    library inputs. Configuration differences are returned explicitly; a
    two-tolerance change is labeled descriptive rather than attributable.

    Parameters
    ----------
    baseline : Mapping[str, Any]
        Earlier benchmark report.
    current : Mapping[str, Any]
        Later benchmark report with the same ``dataset_fingerprint``.

    Returns
    -------
    dict[str, Any]
        Per-algorithm candidate-row and wall-time comparisons.

    Examples
    --------
    >>> old = {"schema_version": 2, "dataset_fingerprint": "x", "runs": {}}
    >>> compare_benchmark_reports(old, old)["runs"]
    {}
    """
    if (
        baseline.get("schema_version") != REPORT_SCHEMA_VERSION
        or current.get("schema_version") != REPORT_SCHEMA_VERSION
    ):
        raise ValueError(
            f"both reports must use schema version {REPORT_SCHEMA_VERSION}; "
            "rerun older benchmarks before comparing them"
        )
    baseline_fingerprint = baseline.get("dataset_fingerprint")
    if not baseline_fingerprint or baseline_fingerprint != current.get(
        "dataset_fingerprint"
    ):
        raise ValueError("cannot compare different benchmark datasets")
    baseline_runs = baseline.get("runs")
    current_runs = current.get("runs")
    if not isinstance(baseline_runs, Mapping) or not isinstance(current_runs, Mapping):
        raise ValueError("benchmark reports must contain a runs mapping")
    missing_runs = set(baseline_runs) - set(current_runs)
    if missing_runs:
        raise ValueError(f"current report is missing runs: {sorted(missing_runs)}")

    baseline_runtime = baseline.get("runtime", {})
    current_runtime = current.get("runtime", {})
    if not isinstance(baseline_runtime, Mapping) or not isinstance(
        current_runtime, Mapping
    ):
        raise ValueError("benchmark reports contain invalid runtime metadata")
    runtime_fields = {"platform_system", "platform_machine", "python_version"}
    changed_runtime_fields = sorted(
        field
        for field in runtime_fields
        if baseline_runtime.get(field) != current_runtime.get(field)
    )

    compared: dict[str, Any] = {}
    for run_name, baseline_run in baseline_runs.items():
        current_run = current_runs[run_name]
        if not isinstance(baseline_run, Mapping) or not isinstance(
            current_run, Mapping
        ):
            raise ValueError(f"run {run_name!r} must be a mapping")
        for side, run in (("baseline", baseline_run), ("current", current_run)):
            if "error" in run:
                raise ValueError(
                    f"cannot compare {side} run {run_name!r}: it recorded no "
                    f"metrics ({run['error']})"
                )
            missing_fields = [
                field
                for field in ("candidate_rows_exported", "wall_time_seconds")
                if run.get(field) is None
            ]
            if missing_fields:
                raise ValueError(f"{side} run {run_name!r} is missing {missing_fields}")
        baseline_rows = int(baseline_run["candidate_rows_exported"])
        current_rows = int(current_run["candidate_rows_exported"])
        baseline_time = float(baseline_run["wall_time_seconds"])
        current_time = float(current_run["wall_time_seconds"])
        baseline_configuration = baseline_run.get("configuration", {})
        current_configuration = current_run.get("configuration", {})
        if not isinstance(baseline_configuration, Mapping) or not isinstance(
            current_configuration, Mapping
        ):
            raise ValueError(f"run {run_name!r} has invalid configuration metadata")
        config_keys = set(baseline_configuration) | set(current_configuration)
        changed_fields = sorted(
            field
            for field in config_keys
            if baseline_configuration.get(field) != current_configuration.get(field)
        )
        tolerance_fields = {"ms1_tolerance", "ms2_tolerance"}
        changed_tolerances = [
            field for field in changed_fields if field in tolerance_fields
        ]
        if len(changed_tolerances) == 2:
            interpretation = "descriptive_both_tolerances_changed"
        elif changed_fields == changed_tolerances and len(changed_tolerances) == 1:
            interpretation = "single_tolerance_changed"
        elif changed_fields:
            interpretation = "descriptive_other_configuration_changes"
        else:
            interpretation = "same_configuration"
        compared[str(run_name)] = {
            "baseline_candidate_rows": baseline_rows,
            "current_candidate_rows": current_rows,
            "candidate_row_ratio": (
                current_rows / baseline_rows if baseline_rows else None
            ),
            "baseline_wall_time_seconds": baseline_time,
            "current_wall_time_seconds": current_time,
            "wall_time_change_percent": (
                (current_time - baseline_time) / baseline_time * 100
                if baseline_time
                else None
            ),
            "changed_configuration_fields": changed_fields,
            "changed_tolerances": changed_tolerances,
            "changed_runtime_fields": changed_runtime_fields,
            "wall_time_comparable_runtime": not changed_runtime_fields,
            "interpretation": interpretation,
        }
    return {
        "dataset_fingerprint": baseline_fingerprint,
        "changed_runtime_fields": changed_runtime_fields,
        "runs": compared,
    }
