"""Build a machine-readable comparison from a validation benchmark run.

Reads only the run's own result.json, candidates.jsonl and provenance. No score
is recomputed and no threshold is selected from the outcomes. The output keeps
per-query outcomes, method-pair top-1 agreement, runtime/memory and the
candidate-domain differences needed to interpret the comparison.

    uv run python -m scripts.validation_benchmark.compare_methods \
      --run "$HOME/.cache/massflow-validation/runs/ae-v1-scoring-hybrid-..." \
      --output benchmarks/massbank-v1/scoring-hybrid-comparison.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _top_candidate(candidates_path: Path) -> dict[str, dict[str, Any]]:
    best: dict[str, dict[str, Any]] = {}
    if not candidates_path.exists():
        return best
    for line in candidates_path.read_text().splitlines():
        row = json.loads(line)
        if row.get("is_decoy", False):
            continue
        query_id = row["query_id"]
        key = (-float(row["score"]), str(row["reference_id"]))
        previous = best.get(query_id)
        if previous is None or key < (
            -float(previous["score"]),
            str(previous["reference_id"]),
        ):
            best[query_id] = {
                "reference_id": str(row["reference_id"]),
                "score": float(row["score"]),
                "matched_peaks": int(row["matched_peaks"]),
                "inchikey": row.get("inchikey"),
            }
    return best


def _pairwise_top1_agreement(
    outcomes: dict[str, list[dict[str, Any]]],
) -> dict[str, Any]:
    names = sorted(outcomes)
    matrix: dict[str, Any] = {}
    for left in names:
        left_map = {row["query_id"]: row for row in outcomes[left]}
        matrix[left] = {}
        for right in names:
            right_map = {row["query_id"]: row for row in outcomes[right]}
            shared = sorted(set(left_map) & set(right_map))
            agree = sum(
                1
                for query_id in shared
                if left_map[query_id]["top_structure"]
                == right_map[query_id]["top_structure"]
            )
            matrix[left][right] = {
                "shared_queries": len(shared),
                "same_top_structure": agree,
                "agreement_rate": agree / len(shared) if shared else None,
            }
    return matrix


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError(f"Refusing to overwrite {args.output}")

    runs: dict[str, Any] = {}
    outcomes: dict[str, list[dict[str, Any]]] = {}
    per_query: dict[str, dict[str, Any]] = defaultdict(dict)
    for result_path in sorted(args.run.glob("*/result.json")):
        name = result_path.parent.name
        result = json.loads(result_path.read_text())
        top = _top_candidate(result_path.parent / "candidates.jsonl")
        outcomes[name] = result["metrics"]["outcomes"]
        runs[name] = {
            "file_status": result["file_status"],
            "error": result.get("error"),
            "candidate_rows": result.get("candidate_rows"),
            "counts": result["metrics"]["counts"],
            "closed_set": result["metrics"]["closed_set"],
            "open_set": result["metrics"]["open_set"],
            "precision": result["metrics"]["precision"],
            "call_coverage": result["metrics"]["call_coverage"],
            "observed_fdp": result["metrics"]["observed_fdp"],
            "score_distributions": result["metrics"]["score_distributions"],
            "matched_peak_distributions": result["metrics"][
                "matched_peak_distributions"
            ],
            "wall_seconds": result["provenance"]["wall_seconds"],
            "peak_process_rss_bytes": result["provenance"]["peak_process_rss_bytes"],
            "result_sha256": _sha256(result_path),
            "warnings": result.get("warnings", []),
        }
        for row in result["metrics"]["outcomes"]:
            per_query[row["query_id"]][name] = {
                **row,
                "top_candidate": top.get(row["query_id"]),
            }

    payload = {
        "schema_version": 1,
        "run_directory": str(args.run),
        "methods": runs,
        "pairwise_top1_agreement": _pairwise_top1_agreement(outcomes),
        "per_query": dict(sorted(per_query.items())),
        "interpretation": (
            "descriptive diagnostic comparison; thresholds were frozen before "
            "the run and not selected from outcomes"
        ),
        "limitations": [
            "deposited standard-compound labels are not independently authenticated",
            "this is not an identification validation or empirical FDR calibration",
            "the cohort is a frozen diagnostic selection, not a deployment population",
            "method-specific scores have different ranges and are not interchangeable thresholds",
            "runtime and RSS include whole-process history and concurrent system load",
            "modified cosine can shift fragments; cosine and entropy cannot, so a hybrid domain is not an equivalent scoring hypothesis for all methods",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, indent=2, allow_nan=False, sort_keys=True) + "\n"
    )
    print(
        json.dumps(
            {
                name: {
                    "counts": runs[name]["counts"],
                    "wall_seconds": runs[name]["wall_seconds"],
                }
                for name in runs
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
