"""Compare a frozen MassBank diagnostic run with the committed baseline outcomes.

Per-query comparison of every arm in a new run directory against
``benchmarks/massbank-v1/measured-2026-10-22/<arm>-outcomes.jsonl``. It uses only
the run's own ``result.json`` (``metrics.outcomes`` and ``queries``). No
thresholds, denominators or selections are recomputed or altered.

Usage: python compare_frozen.py <run_dir> <baseline_dir> <out_json>
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

ARMS = (
    "present-cosine",
    "present-modified_cosine",
    "mixed-cosine",
    "mixed-modified_cosine",
)
FIELDS = (
    "state",
    "eligible",
    "called",
    "correct_top1",
    "true_structure_rank",
    "top_structure",
    "distinct_candidate_structures",
)
SCORE_TOLERANCE = 1e-9


def _load_baseline(path: Path) -> dict[str, dict]:
    return {
        row["query_id"]: row for row in map(json.loads, path.read_text().splitlines())
    }


def _load_run(arm_dir: Path) -> dict[str, dict]:
    result = json.loads((arm_dir / "result.json").read_text())
    outcomes = {row["query_id"]: row for row in result["metrics"]["outcomes"]}
    merged = {}
    for query in result["queries"]:
        merged[query["query_id"]] = {**query, **outcomes.get(query["query_id"], {})}
    return merged


def _summary(rows: dict[str, dict]) -> dict:
    eligible = [r for r in rows.values() if r.get("eligible")]
    present = [r for r in eligible if r.get("present")]
    absent = [r for r in eligible if not r.get("present")]
    return {
        "exact_top1": f"{sum(bool(r.get('correct_top1')) for r in present)}/{len(present)}",
        "exact_top5": f"{sum((r.get('true_structure_rank') or 99) <= 5 and r.get('state') == 'scored' for r in present)}/{len(present)}",
        "candidate_calls": sum(bool(r.get("called")) for r in eligible),
        "absent_calls": f"{sum(bool(r.get('called')) for r in absent)}/{len(absent)}"
        if absent
        else None,
        "states": {
            state: sum(r.get("state") == state for r in rows.values())
            for state in sorted({str(r.get("state")) for r in rows.values()})
        },
    }


def main() -> None:
    run_dir, baseline_dir, out_path = map(Path, sys.argv[1:4])
    report: dict = {
        "run_dir": str(run_dir),
        "baseline_dir": str(baseline_dir),
        "arms": {},
    }
    for arm in ARMS:
        baseline = _load_baseline(baseline_dir / f"{arm}-outcomes.jsonl")
        current = _load_run(run_dir / arm)
        differences = []
        for query_id in sorted(set(baseline) | set(current)):
            before, after = baseline.get(query_id, {}), current.get(query_id, {})
            changed = {
                f: [before.get(f), after.get(f)]
                for f in FIELDS
                if before.get(f) != after.get(f)
            }
            b_score, a_score = before.get("best_score"), after.get("best_score")
            if b_score is None or a_score is None:
                scores_differ = (b_score is None) != (a_score is None)
            else:
                scores_differ = not math.isclose(
                    float(b_score), float(a_score), rel_tol=0, abs_tol=SCORE_TOLERANCE
                )
            if scores_differ:
                changed["best_score"] = [b_score, a_score]
            if changed:
                differences.append(
                    {
                        "query_id": query_id,
                        "accession": before.get("accession") or after.get("accession"),
                        "changed": changed,
                    }
                )
        report["arms"][arm] = {
            "baseline": _summary(baseline),
            "candidate": _summary(current),
            "per_query_differences": differences,
        }
    Path(out_path).write_text(json.dumps(report, indent=1, sort_keys=True) + "\n")
    for arm, data in report["arms"].items():
        print(
            arm,
            "baseline",
            data["baseline"],
            "\n   candidate",
            data["candidate"],
            "\n   per-query differences:",
            len(data["per_query_differences"]),
        )


if __name__ == "__main__":
    main()
