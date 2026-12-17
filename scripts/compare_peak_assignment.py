"""Compare greedy and optimal one-to-one cosine peak assignment.

Uses the existing matchms ``CosineGreedy`` and ``CosineHungarian`` implementations
on the frozen measured-spectrum diagnostic corpus. The comparison is a bounded
sample, not a full-library optimal reranking: every query is scored greedily
against the full reference library, then optimal assignment is applied to the
query's top greedy references, every reference sharing the query's full
InChIKey, and a deterministic fixed-seed random reference sample. The sampling
and its limitation are recorded in the output.

No production scoring method is introduced or changed. Run from the repository
root with the validation corpus cache available:

    uv run python -m scripts.compare_peak_assignment \
      --cache "$HOME/.cache/massflow-validation" \
      --manifest benchmarks/massbank-v1/manifest.json \
      --output benchmarks/massbank-v1/peak-assignment-comparison.json
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path
from typing import Any

import numpy as np
from matchms.similarity import CosineGreedy, CosineHungarian

from scripts.validation_benchmark import dataset


def _score_pair(similarity: Any, reference: Any, query: Any) -> tuple[float, int]:
    result = similarity.pair(reference, query)
    return float(result["score"]), int(result["matches"])


def _summary(values: list[float]) -> dict[str, Any]:
    array = np.asarray(values, dtype=np.float64)
    return {
        "count": int(array.size),
        "min": float(array.min()) if array.size else None,
        "median": float(np.median(array)) if array.size else None,
        "mean": float(array.mean()) if array.size else None,
        "max": float(array.max()) if array.size else None,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--top-greedy", type=int, default=30)
    parser.add_argument("--random-references", type=int, default=30)
    parser.add_argument("--seed", type=int, default=20261212)
    args = parser.parse_args()
    if args.output.exists():
        raise ValueError(f"Refusing to overwrite {args.output}")

    manifest = json.loads(args.manifest.read_text())
    records, _ = dataset._load_archive(dataset._fetch(args.cache))
    queries, library, _ = dataset._select(records, 20, 100)
    if [record.accession for record in queries] != [
        query["accession"] for query in manifest["queries"]
    ]:
        raise ValueError("Query selection changed")
    if [record.accession for record in library] != manifest["reference_accessions"]:
        raise ValueError("Library membership changed")

    query_spectra = [
        record.spectrum(f"query_{index:04d}", blind=True)
        for index, record in enumerate(queries)
    ]
    library_spectra = [record.spectrum(record.accession) for record in library]
    greedy = CosineGreedy(tolerance=0.02)
    optimal = CosineHungarian(tolerance=0.02)

    greedy_matrix = greedy.matrix(library_spectra, query_spectra, progress_bar=False)
    rng = np.random.default_rng(args.seed)
    per_query: list[dict[str, Any]] = []
    all_deltas: list[float] = []
    all_match_deltas: list[int] = []
    largest: list[dict[str, Any]] = []
    greedy_seconds = 0.0
    optimal_seconds = 0.0

    for query_index, query in enumerate(query_spectra):
        scores = np.asarray(greedy_matrix["score"][:, query_index], dtype=np.float64)
        order = np.argsort(-scores, kind="stable")
        selected = set(int(index) for index in order[: args.top_greedy])
        selected.update(
            index
            for index, record in enumerate(library)
            if record.inchikey == queries[query_index].inchikey
        )
        candidates = np.array(
            [index for index in range(len(library)) if index not in selected]
        )
        if candidates.size and args.random_references:
            selected.update(
                int(index)
                for index in rng.choice(
                    candidates,
                    size=min(args.random_references, candidates.size),
                    replace=False,
                )
            )
        rows: list[dict[str, Any]] = []
        for reference_index in sorted(selected):
            reference = library_spectra[reference_index]
            start = time.perf_counter()
            greedy_score, greedy_matches = _score_pair(greedy, reference, query)
            greedy_seconds += time.perf_counter() - start
            start = time.perf_counter()
            optimal_score, optimal_matches = _score_pair(optimal, reference, query)
            optimal_seconds += time.perf_counter() - start
            delta = optimal_score - greedy_score
            match_delta = optimal_matches - greedy_matches
            all_deltas.append(delta)
            all_match_deltas.append(match_delta)
            row = {
                "reference_accession": library[reference_index].accession,
                "inchikey": library[reference_index].inchikey,
                "truth": library[reference_index].inchikey
                == queries[query_index].inchikey,
                "greedy_score": greedy_score,
                "optimal_score": optimal_score,
                "score_delta": delta,
                "greedy_matches": greedy_matches,
                "optimal_matches": optimal_matches,
                "match_delta": match_delta,
            }
            rows.append(row)
            if abs(delta) > 1e-12 or match_delta:
                largest.append({"query_id": f"query_{query_index:04d}", **row})
        greedy_ranking = sorted(
            rows,
            key=lambda row: (
                -float(row["greedy_score"]),
                str(row["reference_accession"]),
            ),
        )
        optimal_ranking = sorted(
            rows,
            key=lambda row: (
                -float(row["optimal_score"]),
                str(row["reference_accession"]),
            ),
        )
        greedy_top = str(greedy_ranking[0]["reference_accession"])
        optimal_top = str(optimal_ranking[0]["reference_accession"])
        greedy_top_structure = str(greedy_ranking[0]["inchikey"])
        optimal_top_structure = str(optimal_ranking[0]["inchikey"])
        per_query.append(
            {
                "query_id": f"query_{query_index:04d}",
                "sampled_candidates": len(rows),
                "greedy_top1": greedy_top,
                "optimal_top1": optimal_top,
                "greedy_top1_inchikey": greedy_top_structure,
                "optimal_top1_inchikey": optimal_top_structure,
                "top1_changed": greedy_top != optimal_top,
                "top1_structure_changed": (
                    greedy_top_structure != optimal_top_structure
                ),
                "greedy_top1_truth": greedy_ranking[0]["truth"],
                "optimal_top1_truth": optimal_ranking[0]["truth"],
                "truth_rank_greedy": next(
                    (
                        rank
                        for rank, row in enumerate(greedy_ranking, start=1)
                        if row["truth"]
                    ),
                    None,
                ),
                "truth_rank_optimal": next(
                    (
                        rank
                        for rank, row in enumerate(optimal_ranking, start=1)
                        if row["truth"]
                    ),
                    None,
                ),
            }
        )

    all_deltas_array = np.asarray(all_deltas, dtype=np.float64)
    largest.sort(
        key=lambda row: (-abs(float(row["score_delta"])), str(row["query_id"]))
    )
    payload = {
        "schema_version": 1,
        "purpose": (
            "bounded assignment-algorithm comparison; not a replacement ranking "
            "of the full library and not an identification validation"
        ),
        "source": {
            "manifest": str(args.manifest),
            "manifest_digest": dataset.manifest_digest(manifest),
            "massbank_commit": dataset.SOURCE_COMMIT,
        },
        "parameters": {
            "tolerance_da": 0.02,
            "top_greedy_references": args.top_greedy,
            "random_references": args.random_references,
            "seed": args.seed,
            "sampling": (
                "per query: top greedy references, all full-InChIKey-matching "
                "references, and a deterministic fixed-seed random sample of the "
                "remaining references"
            ),
        },
        "greedy": "matchms CosineGreedy",
        "optimal": "matchms CosineHungarian",
        "summary": {
            "sampled_pairs": len(all_deltas),
            "pairs_with_any_score_difference": int(
                np.count_nonzero(np.abs(all_deltas_array) > 1e-12)
            ),
            "pairs_with_match_count_difference": int(
                np.count_nonzero(np.asarray(all_match_deltas))
            ),
            "score_delta": _summary(all_deltas),
            "match_delta": _summary([float(value) for value in all_match_deltas]),
            "top1_changes_within_sample": int(
                sum(1 for row in per_query if row["top1_changed"])
            ),
            "top1_structure_changes_within_sample": int(
                sum(1 for row in per_query if row["top1_structure_changed"])
            ),
            "queries": len(per_query),
            "greedy_seconds": greedy_seconds,
            "optimal_seconds": optimal_seconds,
            "optimal_to_greedy_seconds_ratio": (
                optimal_seconds / greedy_seconds if greedy_seconds else None
            ),
        },
        "per_query": per_query,
        "largest_score_differences": largest[:100],
        "limitations": [
            "optimal assignment was evaluated only on each query's bounded sample, not on the full library",
            "greedy is the production scorer; the optimal result is a diagnostic comparator",
            "deposited labels are not independently authenticated",
            "the corpus is a diagnostic cohort, not an identification validation",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(
        json.dumps(payload, indent=2, allow_nan=False, sort_keys=True) + "\n"
    )
    print(json.dumps(payload["summary"], indent=2))


if __name__ == "__main__":
    main()
