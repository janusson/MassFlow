"""Query-denominated retrieval metrics independent of the matching implementation."""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any

import numpy as np

REPORT_SCHEMA_VERSION = 1
TERMINAL_STATES = (
    "processing_failed_or_rejected",
    "searched_without_qualified_target",
    "searched_with_qualified_target",
)
SEARCHED_STATES = {
    "scored",
    "searched_without_qualified_target",
    "searched_with_qualified_target",
}


def _terminal_state(query: dict[str, Any], has_target: bool) -> str:
    """Return exactly one terminal accounting state per selected query."""
    explicit = query.get("terminal_state")
    state = query.get("state")
    if not isinstance(state, str) or not state:
        raise ValueError("Every selected query needs a non-empty state")
    if explicit is not None:
        if explicit not in TERMINAL_STATES:
            raise ValueError(f"Unknown terminal accounting state: {explicit!r}")
        if (
            explicit
            in {
                "searched_without_qualified_target",
                "searched_with_qualified_target",
            }
            and state not in SEARCHED_STATES
        ):
            raise ValueError("Terminal state contradicts query pipeline state")
        if explicit == "processing_failed_or_rejected" and state in SEARCHED_STATES:
            raise ValueError("Terminal state contradicts query pipeline state")
        if explicit == "searched_with_qualified_target" and not has_target:
            raise ValueError("Qualified terminal state requires a target candidate")
        if explicit == "searched_without_qualified_target" and has_target:
            raise ValueError("Empty terminal state disagrees with target candidate")
        return explicit
    if state in SEARCHED_STATES:
        return (
            "searched_with_qualified_target"
            if has_target
            else "searched_without_qualified_target"
        )
    return "processing_failed_or_rejected"


def _first_loss_stage(query: dict[str, Any], terminal: str) -> str:
    """Map only observed rejection reasons to an explicit loss stage."""
    if terminal == "searched_with_qualified_target":
        return "not_applicable"
    if terminal == "searched_without_qualified_target":
        return "candidate_generation_or_gates_unresolved"
    reasons = [str(reason) for reason in query.get("reasons", [])]
    for reason in reasons:
        if reason.startswith("physical_integrity:"):
            return "physical_integrity"
        if reason in {
            "io_validation",
            "metadata_processing",
            "peak_processing",
            "minimum_peak_count",
            "processing_drop_unclassified",
        }:
            return reason
    if query.get("state") == "pipeline_failed":
        return "pipeline_execution"
    return "processing_unclassified"


def _rate(numerator: int, denominator: int) -> dict[str, Any]:
    """Preserve numerator/denominator and distinguish undefined from numerical zero."""
    return {
        "numerator": numerator,
        "denominator": denominator,
        "value": numerator / denominator if denominator else None,
    }


def _distribution(values: list[float]) -> dict[str, Any]:
    """Summarize observed finite scores; do not imply a probability calibration."""
    array = np.asarray(values, dtype=np.float64)
    if not np.all(np.isfinite(array)):
        raise ValueError("Nonfinite score in benchmark output")
    return {
        "count": len(values),
        "min": float(np.min(array)) if values else None,
        "median": float(np.median(array)) if values else None,
        "max": float(np.max(array)) if values else None,
        "histogram_edges": np.linspace(0, 1, 11).tolist(),
        "histogram_counts": np.histogram(array, bins=np.linspace(0, 1, 11))[0].tolist(),
    }


def _summarize(
    queries: list[dict[str, Any]],
    rows: list[dict[str, Any]],
    identity_field: str = "inchikey",
) -> dict[str, Any]:
    """Compute rates once per selected query after structure-level collapse."""
    ids = {q["query_id"] for q in queries}
    if len(ids) != len(queries):
        raise ValueError("Repeated query identity in accounting ledger")
    if any(r.get("query_id") not in ids for r in rows):
        raise ValueError("Result contains unknown query")
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    all_target_rows = [row for row in rows if not row.get("is_decoy", False)]
    for row in all_target_rows:
        grouped[row["query_id"]].append(row)
    eligible = [q for q in queries if q["eligible"]]
    terminal_counts: Counter[str] = Counter()
    eligible_terminal_counts: Counter[str] = Counter()
    first_loss_counts: Counter[str] = Counter()
    for query in queries:
        has_target = bool(grouped.get(query["query_id"]))
        terminal = _terminal_state(query, has_target)
        terminal_counts[terminal] += 1
        first_loss_counts[_first_loss_stage(query, terminal)] += 1
        if query["eligible"]:
            eligible_terminal_counts[terminal] += 1
    if sum(terminal_counts.values()) != len(queries):
        raise ValueError("Terminal accounting does not cover every selected query")
    if sum(eligible_terminal_counts.values()) != len(eligible):
        raise ValueError("Terminal accounting does not cover every eligible query")
    counts: Counter[str] = Counter()
    outcomes = []
    for query in eligible:
        candidates = grouped.get(query["query_id"], [])
        structures: dict[str, float] = {}
        candidate_acquisitions: set[str] = set()
        for row in candidates:
            key = (
                row["inchikey"]
                if identity_field == "inchikey"
                else row["inchikey"].split("-")[0]
            )
            if not key:
                raise ValueError("Candidate lacks a usable chemical identity")
            score = float(row["score"])
            if not np.isfinite(score):
                raise ValueError("Nonfinite candidate score")
            structures[key] = max(score, structures.get(key, float("-inf")))
            if row.get("reference_id") is not None:
                candidate_acquisitions.add(str(row["reference_id"]))
        ranked = sorted(structures, key=lambda key: (-structures[key], key))
        truth = query[identity_field]
        rank = ranked.index(truth) + 1 if truth in ranked else None
        present = query["present"]
        scored = query["state"] in SEARCHED_STATES
        called = bool(ranked) and scored
        correct = called and present and ranked[0] == truth
        terminal = _terminal_state(query, bool(candidates))
        best_score = structures[ranked[0]] if ranked else None
        best_score_tie_count = (
            sum(1 for value in structures.values() if value == best_score)
            if best_score is not None
            else 0
        )
        counts["present" if present else "absent"] += 1
        counts["scored"] += scored
        counts["called"] += called
        counts["correct"] += correct
        counts["false_matches"] += called and not correct
        counts["top1"] += present and scored and rank == 1
        counts["top5"] += present and scored and rank is not None and rank <= 5
        counts["retrieved"] += present and scored and rank is not None
        counts["absent_scored"] += not present and scored
        counts["absent_called"] += not present and called
        counts["absent_rejected"] += not present and scored and not called
        counts["candidate_structures"] += len(structures)
        counts["candidate_acquisitions"] += len(candidate_acquisitions)
        outcomes.append(
            {
                "query_id": query["query_id"],
                "present": present,
                "terminal_state": terminal,
                "first_loss_stage": _first_loss_stage(query, terminal),
                "called": called,
                "correct_top1": bool(correct),
                "true_structure_rank": rank,
                "distinct_candidate_structures": len(ranked),
                "distinct_candidate_acquisitions": len(candidate_acquisitions),
                "score_tie_at_best": best_score_tie_count > 1,
                "top_structure": ranked[0] if ranked else None,
                "best_score": best_score,
            }
        )
    return {
        "schema_version": REPORT_SCHEMA_VERSION,
        "identity_endpoint": identity_field,
        "counts": {
            "attempted": len(queries),
            "eligible": len(eligible),
            "excluded": len(queries) - len(eligible),
            "successfully_scored": counts["scored"],
            "calls": counts["called"],
            "correct_top1": counts["correct"],
            "false_matches": counts["false_matches"],
            "missed_matches": counts["present"] - counts["correct"],
            "candidate_rows": len(rows),
            "target_candidate_rows": len(all_target_rows),
            "decoy_candidate_rows": len(rows) - len(all_target_rows),
            "distinct_candidate_structures": counts["candidate_structures"],
            "distinct_candidate_acquisitions": counts["candidate_acquisitions"],
            "terminal_states": dict(sorted(terminal_counts.items())),
            "eligible_terminal_states": dict(sorted(eligible_terminal_counts.items())),
            "first_loss_stages": dict(sorted(first_loss_counts.items())),
            "query_states": dict(Counter(q["state"] for q in queries)),
            "rejection_reasons": dict(
                Counter(reason for q in queries for reason in q.get("reasons", []))
            ),
        },
        "closed_set": {
            "top1": _rate(counts["top1"], counts["present"]),
            "top5": _rate(counts["top5"], counts["present"]),
            "retrieval_coverage": _rate(counts["retrieved"], counts["present"]),
            "recall": _rate(counts["correct"], counts["present"]),
        },
        "open_set": {
            "false_assignment_rate": _rate(counts["absent_called"], counts["absent"]),
            "searched_rejection_rate": _rate(
                counts["absent_rejected"], counts["absent_scored"]
            ),
            "searched_abstention_rate": _rate(
                counts["absent_rejected"], counts["absent_scored"]
            ),
        },
        "precision": _rate(counts["correct"], counts["called"]),
        "call_coverage": _rate(counts["called"], len(eligible)),
        "observed_fdp": _rate(counts["false_matches"], counts["called"]),
        "outcomes": outcomes,
    }


def evaluate(
    queries: list[dict[str, Any]], rows: list[dict[str, Any]]
) -> dict[str, Any]:
    """Evaluate selected queries, retaining operational failures in denominators.

    Parameters
    ----------
    queries : list[dict]
        Independent ledger with query ID, full/first-block truth, presence,
        eligibility and terminal pipeline state. Labels never affect scoring.
    rows : list[dict]
        Actual qualified candidate rows enriched with reference labels.

    Returns
    -------
    dict
        Versioned strict/connectivity rates, raw counts and source strata.

    Examples
    --------
    >>> evaluate([],[])['precision']['value'] is None
    True
    """
    result = _summarize(queries, rows)
    result["connectivity_endpoint"] = _summarize(queries, rows, "connectivity")
    strata = sorted({q["stratum"] for q in queries})
    result["by_stratum"] = {
        s: _summarize(
            [q for q in queries if q["stratum"] == s],
            [
                r
                for r in rows
                if any(
                    q["query_id"] == r["query_id"] and q["stratum"] == s
                    for q in queries
                )
            ],
        )
        for s in strata
    }
    result["score_distributions"] = {
        kind: _distribution(
            [float(r["score"]) for r in rows if bool(r.get("is_decoy", False)) == decoy]
        )
        for kind, decoy in [("targets", False), ("decoys", True)]
    }
    result["matched_peak_distributions"] = {
        kind: _matched_peak_distribution(
            [r for r in rows if bool(r.get("is_decoy", False)) == decoy]
        )
        for kind, decoy in [("targets", False), ("decoys", True)]
    }
    return result


def _matched_peak_distribution(rows: list[dict[str, Any]]) -> dict[str, Any]:
    """Summarize matched-fragment counts and state how many rows lack them."""
    values: list[int] = []
    missing = 0
    for row in rows:
        value = row.get("matched_peaks")
        if value is None:
            missing += 1
        else:
            values.append(int(value))
    distribution = _count_distribution(values)
    distribution["missing_matched_peaks"] = missing
    return distribution


def _count_distribution(values: list[int]) -> dict[str, Any]:
    """Summarize non-negative integer counts without inventing a rate."""
    array = np.asarray(values, dtype=np.int64)
    if array.size and np.any(array < 0):
        raise ValueError("Negative matched-peak count in benchmark output")
    maximum = int(array.max()) if array.size else 0
    edges = np.arange(0, maximum + 2) if maximum else np.array([0, 1])
    return {
        "count": int(array.size),
        "min": int(array.min()) if array.size else None,
        "median": float(np.median(array)) if array.size else None,
        "max": maximum if array.size else None,
        "histogram_edges": edges.tolist(),
        "histogram_counts": np.histogram(array, bins=edges)[0].tolist(),
    }
