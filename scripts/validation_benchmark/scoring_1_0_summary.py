"""Summarize the frozen 1.0 scoring comparison from existing benchmark runs.

Reads the identity and hybrid run directories produced by
``scripts.validation_benchmark.runner``. No score is recomputed, no candidate
is filtered and no threshold is selected from outcomes. The output adds
descriptive metrics that the minimal comparison ledger omits: top-10, mean
reciprocal rank, spectrum/acquisition and connectivity endpoints, candidate
pool summaries, acquisition strata and representative top-1 disagreements.

    uv run python -m scripts.validation_benchmark.scoring_1_0_summary \
      --identity-run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-identity-final-7a0fc7f" \
      --hybrid-run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-hybrid-final-7a0fc7f" \
      --output benchmarks/massbank-v1/scoring-1.0-analysis.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np

METHOD_PAIRS = (
    ("cosine", "modified_cosine"),
    ("cosine", "spectral_entropy_weighted"),
    ("cosine", "spectral_entropy_unweighted"),
    ("modified_cosine", "spectral_entropy_weighted"),
    ("modified_cosine", "spectral_entropy_unweighted"),
    ("spectral_entropy_weighted", "spectral_entropy_unweighted"),
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _rate(numerator: int, denominator: int) -> dict[str, Any]:
    return {
        "numerator": int(numerator),
        "denominator": int(denominator),
        "value": numerator / denominator if denominator else None,
    }


def _mean_reciprocal_rank(ranks: list[int | None]) -> dict[str, Any]:
    reciprocal_sum = sum(1.0 / rank for rank in ranks if rank is not None)
    return {
        "reciprocal_rank_sum": reciprocal_sum,
        "denominator": len(ranks),
        "value": reciprocal_sum / len(ranks) if ranks else None,
    }


def _collision_energy_group(stratum: str) -> str:
    energy = stratum.split(" | ", 1)[1]
    if "ramp" in energy.lower():
        return "ramp"
    try:
        value = float(energy.split()[0])
    except (ValueError, IndexError):
        return "unparsed"
    return "fixed_<=20_eV" if value <= 20.0 else "fixed_>=40_eV"


def _complexity_group(peak_count: int) -> str:
    if peak_count < 10:
        return "raw_1_9_peaks"
    if peak_count < 20:
        return "raw_10_19_peaks"
    return "raw_20_plus_peaks"


def _stratum_groups(query: dict[str, Any]) -> dict[str, str]:
    return {
        "collision_energy": _collision_energy_group(str(query["stratum"])),
        "instrument_class": str(query["stratum"]).split(" | ", 1)[0],
        "polarity": str(query["polarity"]),
        "spectral_complexity": _complexity_group(int(query["peak_count"])),
    }


def _load_candidates(path: Path) -> dict[str, list[dict[str, Any]]]:
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for line in path.read_text().splitlines():
        row = json.loads(line)
        if bool(row.get("is_decoy", False)):
            continue
        grouped[str(row["query_id"])].append(row)
    return grouped


def _ranked_structures(
    rows: list[dict[str, Any]], *, endpoint: str
) -> tuple[list[str], dict[str, dict[str, Any]]]:
    best: dict[str, dict[str, Any]] = {}
    for row in rows:
        inchikey = str(row.get("inchikey") or "")
        key = inchikey if endpoint == "full" else inchikey.split("-")[0]
        if not key:
            continue
        candidate: dict[str, Any] = {
            "score": float(row["score"]),
            "reference_id": str(row["reference_id"]),
            "reference_name": row.get("reference_name"),
            "matched_peaks": row.get("matched_peaks"),
        }
        previous = best.get(key)
        if previous is None or (
            -float(candidate["score"]),
            str(candidate["reference_id"]),
        ) < (-float(previous["score"]), str(previous["reference_id"])):
            best[key] = candidate
    ranked = sorted(best, key=lambda key: (-best[key]["score"], key))
    return ranked, best


def _ranked_acquisition_records(
    rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    best: dict[str, dict[str, Any]] = {}
    for row in rows:
        reference_id = str(row["reference_id"])
        candidate: dict[str, Any] = {
            "score": float(row["score"]),
            "reference_id": reference_id,
            "reference_name": row.get("reference_name"),
            "inchikey": row.get("inchikey"),
            "matched_peaks": row.get("matched_peaks"),
        }
        previous = best.get(reference_id)
        if previous is None or (
            -float(candidate["score"]),
            reference_id,
        ) < (-float(previous["score"]), str(previous["reference_id"])):
            best[reference_id] = candidate
    return sorted(
        best.values(),
        key=lambda row: (-row["score"], row["reference_id"]),
    )


def _retrieval_summary(
    queries: list[dict[str, Any]],
    candidates: dict[str, list[dict[str, Any]]],
    outcomes: dict[str, dict[str, Any]],
) -> tuple[dict[str, Any], dict[str, dict[str, Any]]]:
    present = [query for query in queries if query["eligible"] and query["present"]]
    absent = [query for query in queries if query["eligible"] and not query["present"]]
    computed: dict[str, dict[str, Any]] = {}
    for query in queries:
        query_id = str(query["query_id"])
        rows = candidates.get(query_id, [])
        called = query["state"] == "scored" and bool(rows)
        ranked_full, best_full = _ranked_structures(rows, endpoint="full")
        ranked_connectivity, best_connectivity = _ranked_structures(
            rows, endpoint="connectivity"
        )
        ranked_records = _ranked_acquisition_records(rows)
        truth = str(query["inchikey"])
        truth_connectivity = str(query["connectivity"])
        record_rank = next(
            (
                index
                for index, row in enumerate(ranked_records, start=1)
                if row["inchikey"] == truth
            ),
            None,
        )
        rank_full = ranked_full.index(truth) + 1 if truth in ranked_full else None
        rank_connectivity = (
            ranked_connectivity.index(truth_connectivity) + 1
            if truth_connectivity in ranked_connectivity
            else None
        )
        if query["eligible"]:
            expected_rank = outcomes[query_id]["true_structure_rank"]
            if rank_full != expected_rank:
                raise ValueError(
                    f"Full-key rank mismatch for {query_id}: "
                    f"{rank_full} vs {expected_rank}"
                )
        computed[query_id] = {
            "called": called,
            "rank_full": rank_full,
            "rank_connectivity": rank_connectivity,
            "rank_acquisition": record_rank,
            "top_structure": ranked_full[0] if ranked_full else None,
            "top_candidate": best_full.get(ranked_full[0]) if ranked_full else None,
            "distinct_structures": len(ranked_full),
            "target_rows": len(rows),
            "top_connectivity": ranked_connectivity[0] if ranked_connectivity else None,
            "top_connectivity_candidate": best_connectivity.get(ranked_connectivity[0])
            if ranked_connectivity
            else None,
            "top_acquisition": ranked_records[0] if ranked_records else None,
            "truth_reference_observed": record_rank is not None,
        }

    def _endpoint(rank_field: str) -> dict[str, Any]:
        ranks = [computed[str(query["query_id"])][rank_field] for query in present]
        top1 = sum(1 for rank in ranks if rank == 1)
        top5 = sum(1 for rank in ranks if rank is not None and rank <= 5)
        top10 = sum(1 for rank in ranks if rank is not None and rank <= 10)
        retrieved = sum(1 for rank in ranks if rank is not None)
        called_absent = sum(
            1 for query in absent if computed[str(query["query_id"])]["called"]
        )
        return {
            "present": {
                "denominator": len(present),
                "top1": _rate(top1, len(present)),
                "top5": _rate(top5, len(present)),
                "top10": _rate(top10, len(present)),
                "retrieved": _rate(retrieved, len(present)),
                "mean_reciprocal_rank": _mean_reciprocal_rank(ranks),
                "truth_reference_observed": _rate(
                    sum(
                        1
                        for query in present
                        if computed[str(query["query_id"])]["truth_reference_observed"]
                    ),
                    len(present),
                ),
            },
            "absent": {
                "denominator": len(absent),
                "calls": _rate(called_absent, len(absent)),
            },
        }

    distinct = [
        computed[str(query["query_id"])]["distinct_structures"] for query in queries
    ]
    target_rows = [computed[str(query["query_id"])]["target_rows"] for query in queries]
    eligible = [query for query in queries if query["eligible"]]
    called_queries = [
        query for query in eligible if computed[str(query["query_id"])]["called"]
    ]
    called_distinct = [
        computed[str(query["query_id"])]["distinct_structures"]
        for query in called_queries
    ]
    summary = {
        "compound_full_inchikey": _endpoint("rank_full"),
        "connectivity": _endpoint("rank_connectivity"),
        "spectrum_acquisition_record": _endpoint("rank_acquisition"),
        "candidate_pool": {
            "eligible_queries": len(eligible),
            "called_queries": len(called_queries),
            "call_coverage": _rate(len(called_queries), len(eligible)),
            "target_candidate_rows": int(sum(target_rows)),
            "mean_target_rows_per_eligible_query": float(np.mean(target_rows))
            if target_rows
            else None,
            "median_distinct_structures_per_eligible_query": float(np.median(distinct))
            if distinct
            else None,
            "mean_distinct_structures_per_eligible_query": float(np.mean(distinct))
            if distinct
            else None,
            "median_distinct_structures_per_called_query": float(
                np.median(called_distinct)
            )
            if called_distinct
            else None,
            "mean_distinct_structures_per_called_query": float(np.mean(called_distinct))
            if called_distinct
            else None,
        },
    }
    return summary, computed


def _strata_summary(
    queries: list[dict[str, Any]], computed: dict[str, dict[str, Any]]
) -> dict[str, Any]:
    groups: dict[str, dict[str, list[dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    for query in queries:
        if not query["eligible"]:
            continue
        for name, value in _stratum_groups(query).items():
            groups[name][value].append(query)
    output: dict[str, Any] = {}
    for name in sorted(groups):
        output[name] = {}
        for value in sorted(groups[name]):
            members = groups[name][value]
            present = [query for query in members if query["present"]]
            absent = [query for query in members if not query["present"]]
            ranks = [computed[str(query["query_id"])]["rank_full"] for query in present]
            output[name][value] = {
                "eligible": len(members),
                "present": {
                    "denominator": len(present),
                    "top1": _rate(sum(1 for rank in ranks if rank == 1), len(present)),
                    "top5": _rate(
                        sum(1 for rank in ranks if rank is not None and rank <= 5),
                        len(present),
                    ),
                    "top10": _rate(
                        sum(1 for rank in ranks if rank is not None and rank <= 10),
                        len(present),
                    ),
                    "mean_reciprocal_rank": _mean_reciprocal_rank(ranks),
                },
                "absent": {
                    "denominator": len(absent),
                    "calls": _rate(
                        sum(
                            1
                            for query in absent
                            if computed[str(query["query_id"])]["called"]
                        ),
                        len(absent),
                    ),
                },
            }
    return output


def _outcome_examples(
    arm_queries: list[dict[str, Any]],
    computed_by_method: dict[str, dict[str, dict[str, Any]]],
    left: str,
    right: str,
    limit: int,
) -> list[dict[str, Any]]:
    examples = []
    for query in sorted(arm_queries, key=lambda row: str(row["query_id"])):
        if not query["eligible"]:
            continue
        query_id = str(query["query_id"])
        left_row = computed_by_method[left][query_id]
        right_row = computed_by_method[right][query_id]
        if not (
            left_row["called"]
            and right_row["called"]
            and left_row["top_structure"] != right_row["top_structure"]
        ):
            continue
        examples.append(
            {
                "query_id": query_id,
                "present": bool(query["present"]),
                "truth_inchikey": query["inchikey"],
                "left_method": left,
                "left_top_structure": left_row["top_structure"],
                "left_top_candidate": left_row["top_candidate"],
                "left_rank": left_row["rank_full"],
                "left_correct_top1": left_row["rank_full"] == 1,
                "right_method": right,
                "right_top_structure": right_row["top_structure"],
                "right_top_candidate": right_row["top_candidate"],
                "right_rank": right_row["rank_full"],
                "right_correct_top1": right_row["rank_full"] == 1,
            }
        )
        if len(examples) >= limit:
            break
    return examples


def _disagreements(
    arm_queries: list[dict[str, Any]],
    computed_by_method: dict[str, dict[str, dict[str, Any]]],
    *,
    examples_per_pair: int,
) -> dict[str, Any]:
    output: dict[str, Any] = {}
    eligible = [query for query in arm_queries if query["eligible"]]
    for left, right in METHOD_PAIRS:
        counts = {
            "eligible_shared_queries": len(eligible),
            "both_uncalled": 0,
            "one_called_only": 0,
            "both_called_same_top_structure": 0,
            "both_called_different_top_structure": 0,
            "different_top_left_correct": 0,
            "different_top_right_correct": 0,
            "different_top_neither_correct": 0,
            "different_top_both_absent_truth": 0,
        }
        for query in eligible:
            query_id = str(query["query_id"])
            left_row = computed_by_method[left][query_id]
            right_row = computed_by_method[right][query_id]
            if not left_row["called"] and not right_row["called"]:
                counts["both_uncalled"] += 1
            elif left_row["called"] != right_row["called"]:
                counts["one_called_only"] += 1
            elif left_row["top_structure"] == right_row["top_structure"]:
                counts["both_called_same_top_structure"] += 1
            else:
                counts["both_called_different_top_structure"] += 1
                if not query["present"]:
                    counts["different_top_both_absent_truth"] += 1
                left_correct = left_row["rank_full"] == 1
                right_correct = right_row["rank_full"] == 1
                if left_correct:
                    counts["different_top_left_correct"] += 1
                elif right_correct:
                    counts["different_top_right_correct"] += 1
                else:
                    counts["different_top_neither_correct"] += 1
        output[f"{left}__vs__{right}"] = {
            "counts": counts,
            "examples": _outcome_examples(
                arm_queries, computed_by_method, left, right, examples_per_pair
            ),
        }
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--identity-run", type=Path, required=True)
    parser.add_argument("--hybrid-run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--examples-per-pair", type=int, default=3)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError(f"Refusing to overwrite {args.output}")

    domains = {"identity": args.identity_run, "hybrid": args.hybrid_run}
    payload: dict[str, Any] = {
        "schema_version": 1,
        "source_runs": {
            domain: str(path.resolve()) for domain, path in domains.items()
        },
        "definitions": {
            "compound_full_inchikey": (
                "maximum qualified score per full InChIKey; structures ranked by "
                "(-score, key)"
            ),
            "connectivity": "maximum qualified score per first InChIKey block",
            "spectrum_acquisition_record": (
                "qualified reference acquisition records ranked by (-score, "
                "reference_id); rank of the best record matching the query's full "
                "InChIKey"
            ),
            "mean_reciprocal_rank": (
                "sum of 1/rank over eligible present queries divided by all "
                "eligible present queries; a missing truth rank contributes 0"
            ),
            "collision_energy": (
                "grouped from the deposited collision-energy stratum: ramp when "
                "the value is a ramp, fixed <=20 eV, or fixed >=40 eV"
            ),
            "spectral_complexity": (
                "binned by raw query peak count before processing: 1-9, 10-19, "
                "20 or more peaks"
            ),
            "strata": "descriptive; no stratum was used to select a threshold",
            "ion_level": (
                "not separately ranked: every frozen record declares a single "
                "positive [M+H]+ ion and the truth endpoint is a deposited "
                "compound label; no independent ion-species truth is available"
            ),
        },
        "runs": {},
        "ranking_disagreements": {},
    }

    for domain, run_dir in domains.items():
        payload["runs"][domain] = {}
        payload["ranking_disagreements"][domain] = {}
        for arm in ("present", "mixed"):
            payload["runs"][domain][arm] = {}
            payload["ranking_disagreements"][domain][arm] = {}
            method_results: dict[str, dict[str, dict[str, Any]]] = {}
            arm_queries: list[dict[str, Any]] | None = None
            for result_path in sorted(run_dir.glob(f"{arm}-*/result.json")):
                method = result_path.parent.name[len(arm) + 1 :]
                suffix = f"_{domain}"
                if method.endswith(suffix):
                    method = method[: -len(suffix)]
                result = json.loads(result_path.read_text())
                queries = [
                    json.loads(line)
                    for line in (result_path.parent / "queries.jsonl")
                    .read_text()
                    .splitlines()
                ]
                if arm_queries is None:
                    arm_queries = queries
                elif [q["query_id"] for q in queries] != [
                    q["query_id"] for q in arm_queries
                ]:
                    raise ValueError("Query ledger changed between methods")
                outcomes = {
                    str(row["query_id"]): row for row in result["metrics"]["outcomes"]
                }
                candidates = _load_candidates(result_path.parent / "candidates.jsonl")
                retrieval, computed = _retrieval_summary(queries, candidates, outcomes)
                method_results[method] = computed
                payload["runs"][domain][arm][method] = {
                    "provenance": {
                        "application_commit": result["provenance"][
                            "application_commit"
                        ],
                        "dirty": result["provenance"]["dirty"],
                        "python": result["provenance"]["python"],
                        "platform": result["provenance"]["platform"],
                        "wall_seconds": result["provenance"]["wall_seconds"],
                        "peak_process_rss_bytes": result["provenance"][
                            "peak_process_rss_bytes"
                        ],
                        "memory_scope": result["provenance"]["memory_scope"],
                        "result_file_sha256": _sha256(result_path),
                        "candidate_file_sha256": _sha256(
                            result_path.parent / "candidates.jsonl"
                        ),
                    },
                    "file_status": result["file_status"],
                    "reference_records_after_processing": result[
                        "reference_records_after_processing"
                    ],
                    "candidate_rows": result["candidate_rows"],
                    "counts": result["metrics"]["counts"],
                    "retrieval": retrieval,
                    "strata": _strata_summary(queries, computed),
                }
            if arm_queries is None:
                raise ValueError(f"No methods found for {domain}/{arm}")
            payload["ranking_disagreements"][domain][arm] = _disagreements(
                arm_queries,
                method_results,
                examples_per_pair=args.examples_per_pair,
            )

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, indent=2, allow_nan=False, sort_keys=True) + "\n"
    )
    print(
        json.dumps(
            {
                domain: {
                    arm: {
                        method: {
                            "top1": payload["runs"][domain][arm][method]["retrieval"][
                                "compound_full_inchikey"
                            ]["present"]["top1"],
                            "top10": payload["runs"][domain][arm][method]["retrieval"][
                                "compound_full_inchikey"
                            ]["present"]["top10"],
                            "mrr": payload["runs"][domain][arm][method]["retrieval"][
                                "compound_full_inchikey"
                            ]["present"]["mean_reciprocal_rank"],
                        }
                        for method in payload["runs"][domain][arm]
                    }
                    for arm in payload["runs"][domain]
                }
                for domain in payload["runs"]
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
